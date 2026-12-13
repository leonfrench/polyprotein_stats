import os

# Prevent OpenBLAS/OMP from spawning excessive thread pools on low-vCPU containers
# (e.g., Streamlit Community Cloud) before NumPy/SciPy are imported.
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import gc
import time

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import streamlit as st
from scipy import stats as scistats
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import hypergeom
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold
from statsmodels.stats import multitest

try:
    from bokeh.models import CustomJS, HoverTool
    from bokeh.plotting import figure

    has_bokeh = True
    bokeh_import_error = None
except Exception as e:
    has_bokeh = False
    bokeh_import_error = e

try:
    from streamlit_bokeh import streamlit_bokeh

    has_streamlit_bokeh = True
    streamlit_bokeh_import_error = None
except Exception as e:
    has_streamlit_bokeh = False
    streamlit_bokeh_import_error = e

st.set_page_config(layout="wide")
st.markdown(
    """
<style>
.main .block-container {
    max-width: 95%;
}
section[data-testid="stSidebar"] {
    width: 22rem !important;
}
section[data-testid="stSidebar"] > div:first-child {
    width: 22rem !important;
}
.gene-prop-table-wrapper { width: 100%; overflow-x: scroll; scrollbar-width: auto; }
.gene-prop-table-wrapper::-webkit-scrollbar { height: 13px; }
.gene-prop-table-wrapper::-webkit-scrollbar-thumb { background-color: rgba(0,0,0,0.3); border-radius: 6px; }
.gene-prop-table-wrapper::-webkit-scrollbar-track { background: rgba(0,0,0,0.08); }
table.gene-prop-table { width: 100%; table-layout: auto; }
table.gene-prop-table th, table.gene-prop-table td { white-space: nowrap; }
table.gene-prop-table th { text-align: left; }
</style>
""",
    unsafe_allow_html=True,
)

embedding_file_path_processed = os.path.join(os.path.dirname(__file__), "data", "processed")

CELLGEMMA_PARTS = (
    "CellGemma_E4B.gene_symbols.bf16.part1.npz",
    "CellGemma_E4B.gene_symbols.bf16.part2.npz",
    "CellGemma_E4B.gene_symbols.bf16.part3.npz",
)
CELLGEMMA_UMAP_FILE = "CellGemma_E4B.gene_symbols.UMAP.csv"
PROPORTIONS_FILE = "gene_symbol_summarized_proportions.csv"
K562_KO_PERT_FILE = "CellGemma_E4B.k562_cell0_ko_top200.npz"
TAHOE_DRUGS_PERT_FILE = "CellGemma_E4B.tahoe_cell0_drugs_top200.npz"


def _cpu_info_str():
    cpu_count = os.cpu_count()
    affinity = None
    if hasattr(os, "sched_getaffinity"):
        try:
            affinity = len(os.sched_getaffinity(0))
        except OSError:
            affinity = None
    return f"cpu_count={cpu_count}, sched_affinity={affinity}"


@st.cache_data
def get_file_with_cache(filename):
    return pd.read_csv(os.path.join(embedding_file_path_processed, filename))


@st.cache_resource
def load_cellgemma_embeddings():
    """Load split lossless BF16 shards once into a single shared read-only float32 matrix.

    Pre-filters to genes overlapping proportions (~18,846 x 2,560, ~193 MB float32) and
    decodes BF16 -> float32 once at load time so classification runs direct BLAS SGEMV
    without per-iteration BF16 decoding or float64 upcasts.
    """
    t0 = time.perf_counter()
    proportions_df = get_file_with_cache(PROPORTIONS_FILE)
    prop_genes = set(proportions_df["gene_symbol"])

    part_paths = [os.path.join(embedding_file_path_processed, p) for p in CELLGEMMA_PARTS]
    masks = []
    kept_genes = []
    total_rows = 0
    dim = None

    for path in part_paths:
        with np.load(path) as data:
            g = data["gene_symbol"]
            mask = np.isin(g, list(prop_genes))
            masks.append(mask)
            kept_genes.append(g[mask])
            total_rows += int(mask.sum())
            dim = data["embeddings_bf16"].shape[1]

    genes = np.concatenate(kept_genes)
    matrix_f32 = np.empty((total_rows, dim), dtype=np.float32)
    pos = 0
    for path, mask in zip(part_paths, masks):
        with np.load(path) as data:
            sub = data["embeddings_bf16"][mask]
            k = len(sub)
            u32 = matrix_f32[pos : pos + k].view(np.uint32)
            u32[:] = sub
            u32 <<= 16
            pos += k

    # Ensure deterministic alphabetical order matching proportions
    if not np.all(genes[:-1] <= genes[1:]):
        order = np.argsort(genes)
        genes = genes[order]
        matrix_f32 = np.ascontiguousarray(matrix_f32[order])

    matrix_f32.setflags(write=False)
    gene_to_row = {str(g): i for i, g in enumerate(genes)}
    gc.collect()
    elapsed = time.perf_counter() - t0
    print(
        f"[cellgemma] Loaded embeddings {matrix_f32.shape} {matrix_f32.dtype} "
        f"({matrix_f32.nbytes / 1e6:.1f} MB) in {elapsed:.2f}s ({_cpu_info_str()})",
        flush=True,
    )
    return genes, gene_to_row, matrix_f32


def fit_l2_logreg_f32(X_f32, y_bin, train_idx=None, C=1.0, max_iter=100, gtol=1e-2):
    """Fast, zero-copy L2-regularized logistic regression (L-BFGS-B) on a float32 matrix.

    Uses direct float32 BLAS SGEMV (no sklearn float64 upcast) and warm-starts the
    intercept to the training log-odds so L-BFGS-B converges in ~17 iterations.
    """
    n, d = X_f32.shape
    y_f64 = np.asarray(y_bin, dtype=np.float64)
    y_f32 = y_f64.astype(np.float32)
    y_signed = 2.0 * y_f64 - 1.0

    if train_idx is None:
        mask_f32 = None
        mask_f64 = None
        n_pos = float(y_f64.sum())
        n_neg = float(n - n_pos)
    else:
        mask_f32 = np.zeros(n, dtype=np.float32)
        mask_f32[train_idx] = 1.0
        mask_f64 = mask_f32.astype(np.float64)
        n_pos = float(y_f64[train_idx].sum())
        n_neg = float(len(train_idx) - n_pos)

    inv_c = 1.0 / C
    x0 = np.zeros(d + 1, dtype=np.float64)
    x0[d] = np.log(max(n_pos, 0.5) / max(n_neg, 0.5))

    def fun_and_grad(params):
        w = params[:d].astype(np.float32)
        b = params[d]
        z = X_f32.dot(w).astype(np.float64) + b
        sample_loss = np.logaddexp(0.0, -y_signed * z)
        if mask_f64 is None:
            loss = 0.5 * inv_c * float(np.dot(params[:d], params[:d])) + float(sample_loss.sum())
            r = expit(z).astype(np.float32) - y_f32
        else:
            loss = 0.5 * inv_c * float(np.dot(params[:d], params[:d])) + float(
                np.dot(mask_f64, sample_loss)
            )
            r = mask_f32 * (expit(z).astype(np.float32) - y_f32)
        gw = X_f32.T.dot(r).astype(np.float64) + inv_c * params[:d]
        grad = np.empty(d + 1, dtype=np.float64)
        grad[:d] = gw
        grad[d] = float(r.sum())
        return loss, grad

    res = minimize(
        fun_and_grad,
        x0,
        method="L-BFGS-B",
        jac=True,
        options={"maxiter": max_iter, "gtol": gtol, "ftol": 1e-9},
    )
    return res.x[:d].astype(np.float32), float(res.x[d]), int(res.nit)


@st.cache_data
def compute_aa_enrichment(target_genes_key, background_genes_key):
    proportions_df = get_file_with_cache(PROPORTIONS_FILE)
    bg_set = set(background_genes_key)
    tgt_set = set(target_genes_key)
    sub = proportions_df[proportions_df["gene_symbol"].isin(bg_set)].copy()
    sub["classification_target"] = sub["gene_symbol"].isin(tgt_set)

    residues = sorted(
        set(sub.columns.values).difference(("gene_symbol", "length", "classification_target"))
    )
    y_aa = sub["classification_target"].to_numpy()
    neg = sub[sub["classification_target"] == False]
    pos = sub[sub["classification_target"] == True]

    aa_auc = []
    for residue_a in residues:
        for residue_b in residues:
            if residue_a <= residue_b:
                auc = roc_auc_score(y_aa, sub[residue_a] + sub[residue_b])
                pvalue = scistats.mannwhitneyu(
                    (pos[residue_a] + pos[residue_b]).tolist(),
                    (neg[residue_a] + neg[residue_b]).tolist(),
                ).pvalue
                aa_auc.append(
                    {"residue A": residue_a, "residue B": residue_b, "auc": auc, "pvalue": pvalue}
                )

    aa_auc_square = (
        pd.DataFrame(aa_auc)
        .pivot(index=["residue B"], columns="residue A", values="auc")
        .sort_index(level=[1, 0])
        .fillna(0.5)
    )

    auc_for_length = roc_auc_score(y_aa, sub["length"])
    p_for_length = scistats.mannwhitneyu(neg["length"].tolist(), pos["length"].tolist()).pvalue
    aa_auc.append(
        {
            "residue A": "length",
            "residue B": "",
            "auc": auc_for_length,
            "pvalue": p_for_length,
            "pvalue_bonf": float("NaN"),
        }
    )
    aa_auc_df = pd.DataFrame(aa_auc)
    aa_auc_df.reset_index(inplace=True, drop=True)
    aa_auc_df.index = [""] * len(aa_auc_df)
    aa_auc_df["pvalue_bonf"] = multitest.multipletests(
        aa_auc_df["pvalue"].tolist(), method="bonferroni"
    )[1]
    aa_auc_df = aa_auc_df.sort_values("auc", ascending=False)
    return aa_auc_square, aa_auc_df


@st.cache_data
def run_cv_classification(target_genes_key, background_genes_key, n_splits=4):
    t_total = time.perf_counter()
    all_genes, gene_to_row, matrix_f32 = load_cellgemma_embeddings()
    proportions_df = get_file_with_cache(PROPORTIONS_FILE)

    bg_sorted = list(background_genes_key)
    tgt_set = set(target_genes_key)
    y_bool = np.array([g in tgt_set for g in bg_sorted], dtype=bool)

    # Zero-copy when using full default background; compact slice only for custom subsets
    if len(bg_sorted) == len(all_genes):
        X_bg = matrix_f32
    else:
        bg_indices = np.array([gene_to_row[g] for g in bg_sorted], dtype=np.int64)
        X_bg = np.ascontiguousarray(matrix_f32[bg_indices])

    props_sub = (
        proportions_df[proportions_df["gene_symbol"].isin(set(bg_sorted))]
        .sort_values("gene_symbol")
        .reset_index(drop=True)
    )
    x_props = props_sub.drop(["gene_symbol"], axis=1).to_numpy(dtype=np.float64)

    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=1)
    splits = list(skf.split(np.zeros(len(y_bool)), y_bool))

    auc_scores = []
    auprc_scores = []
    auc_scores_proportions = []
    best_predicted_genes = []

    emb_total_s = 0.0
    prop_total_s = 0.0
    print(
        f"[cellgemma] Starting {n_splits}-fold CV: n_bg={len(bg_sorted)}, n_pos={int(y_bool.sum())}, "
        f"dim={X_bg.shape[1]} ({_cpu_info_str()})",
        flush=True,
    )

    for fold_i, (train_idx, test_idx) in enumerate(splits, start=1):
        t_emb = time.perf_counter()
        w, b, nit = fit_l2_logreg_f32(X_bg, y_bool, train_idx=train_idx)
        probs = expit(X_bg[test_idx].dot(w).astype(np.float64) + b)
        dt_emb = time.perf_counter() - t_emb
        emb_total_s += dt_emb

        auc = float(roc_auc_score(y_bool[test_idx], probs))
        auprc = float(average_precision_score(y_bool[test_idx], probs))
        top_gene = str(bg_sorted[int(test_idx[int(np.argmax(probs))])])
        auc_scores.append(auc)
        auprc_scores.append(auprc)
        best_predicted_genes.append(top_gene)

        t_prop = time.perf_counter()
        model = LogisticRegression()
        model.fit(x_props[train_idx], y_bool[train_idx])
        probs_prop = model.predict_proba(x_props[test_idx])[:, 1]
        dt_prop = time.perf_counter() - t_prop
        prop_total_s += dt_prop
        auc_prop = float(roc_auc_score(y_bool[test_idx], probs_prop))
        auc_scores_proportions.append(auc_prop)

        print(
            f"[cellgemma] Fold {fold_i}/{n_splits}: emb={dt_emb:.2f}s ({nit} iters, AUC={auc:.4f}), "
            f"prop={dt_prop:.2f}s (AUC={auc_prop:.4f})",
            flush=True,
        )

    total_s = time.perf_counter() - t_total
    print(
        f"[cellgemma] Classification CV complete in {total_s:.2f}s "
        f"(embeddings={emb_total_s:.2f}s, proportions={prop_total_s:.2f}s, "
        f"mean_AUC={np.mean(auc_scores):.4f})",
        flush=True,
    )
    timing = {
        "total_s": total_s,
        "embeddings_s": emb_total_s,
        "proportions_s": prop_total_s,
    }
    gc.collect()
    return auc_scores, auprc_scores, auc_scores_proportions, best_predicted_genes, timing


@st.cache_data
def build_genome_wide_predictions_csv(target_genes_key, background_genes_key, mode):
    t0 = time.perf_counter()
    bg_sorted = list(background_genes_key)
    tgt_set = set(target_genes_key)
    y_bool = np.array([g in tgt_set for g in bg_sorted], dtype=bool)

    if mode == "embeddings":
        all_genes, gene_to_row, matrix_f32 = load_cellgemma_embeddings()
        if len(bg_sorted) == len(all_genes):
            X_bg = matrix_f32
        else:
            bg_indices = np.array([gene_to_row[g] for g in bg_sorted], dtype=np.int64)
            X_bg = np.ascontiguousarray(matrix_f32[bg_indices])
        w, b, nit = fit_l2_logreg_f32(X_bg, y_bool, train_idx=None)
        probs_true = expit(X_bg.dot(w).astype(np.float64) + b)
        print(
            f"[cellgemma] Full-dataset embeddings fit ({nit} iters) + CSV built in "
            f"{time.perf_counter() - t0:.2f}s",
            flush=True,
        )
    else:
        proportions_df = get_file_with_cache(PROPORTIONS_FILE)
        props_sub = (
            proportions_df[proportions_df["gene_symbol"].isin(set(bg_sorted))]
            .sort_values("gene_symbol")
            .reset_index(drop=True)
        )
        x_props = props_sub.drop(["gene_symbol"], axis=1).to_numpy(dtype=np.float64)
        model = LogisticRegression()
        model.fit(x_props, y_bool)
        probs_true = model.predict_proba(x_props)[:, 1]
        print(
            f"[cellgemma] Full-dataset proportions fit + CSV built in "
            f"{time.perf_counter() - t0:.2f}s",
            flush=True,
        )

    probas = pd.DataFrame(
        {
            "gene_symbol": bg_sorted,
            "pvalue_for_target_set": probs_true,
            "classification_target": y_bool,
        }
    ).sort_values("pvalue_for_target_set", ascending=False)
    return probas.to_csv(index=False).encode("utf-8")


@st.cache_resource
def load_perturbation_dataset(filename):
    """Load precomputed Stage 1 top-100 up / top-100 down uint16 perturbation indices."""
    path = os.path.join(embedding_file_path_processed, filename)
    if not os.path.exists(path):
        return None
    with np.load(path, allow_pickle=False) as d:
        perturbations = d["perturbations"].astype(str)
        genes_bg = d["genes_bg"].astype(str)
        up_idx = np.ascontiguousarray(d["up_idx"], dtype=np.uint16)
        down_idx = np.ascontiguousarray(d["down_idx"], dtype=np.uint16)
        pad_id = int(d["pad_id"])
        chembl_ids = d["chembl_ids"].astype(str) if "chembl_ids" in d.files else None
        smiles = d["smiles"].astype(str) if "smiles" in d.files else None
        drug_class = d["drug_class"].astype(str) if "drug_class" in d.files else None
        atc_codes = d["atc_codes"].astype(str) if "atc_codes" in d.files else None

    n_genes = len(genes_bg)
    up_safe = np.where(up_idx == pad_id, n_genes, up_idx).astype(np.uint16)
    down_safe = np.where(down_idx == pad_id, n_genes, down_idx).astype(np.uint16)

    # Deduplicated union of up and down per perturbation (sentinel = n_genes)
    dup_mask = (down_idx[:, :, None] == up_idx[:, None, :]).any(axis=2) & (down_idx != pad_id)
    down_dedup_safe = np.where(dup_mask, n_genes, down_safe).astype(np.uint16)
    either_safe = np.ascontiguousarray(np.concatenate([up_safe, down_dedup_safe], axis=1))

    up_n_full = (up_safe < n_genes).sum(axis=1).astype(np.int32)
    down_n_full = (down_safe < n_genes).sum(axis=1).astype(np.int32)
    either_n_full = (either_safe < n_genes).sum(axis=1).astype(np.int32)

    # Precomputed per-gene frequencies across all perturbations (for downstream KO testing)
    gene_freq_up = np.bincount(up_safe[up_safe < n_genes], minlength=n_genes).astype(np.int32)
    gene_freq_dn = np.bincount(down_safe[down_safe < n_genes], minlength=n_genes).astype(np.int32)
    gene_freq_either = np.bincount(
        either_safe[either_safe < n_genes], minlength=n_genes
    ).astype(np.int32)

    for arr in (
        up_idx,
        down_idx,
        up_safe,
        down_safe,
        either_safe,
        up_n_full,
        down_n_full,
        either_n_full,
        gene_freq_up,
        gene_freq_dn,
        gene_freq_either,
    ):
        arr.setflags(write=False)

    return {
        "perturbations": perturbations,
        "pert_to_idx": {p.upper(): i for i, p in enumerate(perturbations)},
        "genes_bg": genes_bg,
        "gene_to_idx": {g: i for i, g in enumerate(genes_bg)},
        "up_idx": up_idx,
        "down_idx": down_idx,
        "up_safe": up_safe,
        "down_safe": down_safe,
        "either_safe": either_safe,
        "up_n_full": up_n_full,
        "down_n_full": down_n_full,
        "either_n_full": either_n_full,
        "gene_freq_up": gene_freq_up,
        "gene_freq_dn": gene_freq_dn,
        "gene_freq_either": gene_freq_either,
        "pad_id": pad_id,
        "chembl_ids": chembl_ids,
        "smiles": smiles,
        "drug_class": drug_class,
        "atc_codes": atc_codes,
    }


def _format_pval(val):
    """Format p-values/FDR as plain decimals down to 1e-5, scientific notation below."""
    if pd.isna(val):
        return ""
    val = float(val)
    if val <= 0.0:
        return "0"
    if val >= 1.0:
        return "1"
    if val >= 1e-5:
        decimals = max(2, -int(np.floor(np.log10(val))) + 2)
        return f"{val:.{decimals}f}".rstrip("0").rstrip(".")
    return f"{val:.2e}"


def _vectorized_odds_ratio(k, m_target, n_list, n_total):
    a = k.astype(np.float64)
    b = (m_target - k).astype(np.float64)
    c = (n_list - k).astype(np.float64)
    d = np.maximum(0.0, (n_total - m_target - n_list + k).astype(np.float64))
    denom = b * c
    out = np.zeros_like(a)
    pos = a > 0
    finite = pos & (denom > 0)
    out[finite] = (a[finite] * d[finite]) / denom[finite]
    out[pos & (denom == 0)] = np.inf
    return out


def _format_matched_genes(idx_rows, row_indices, in_tgt, genes_bg, pad_id):
    out = []
    for r in row_indices:
        hits = [str(genes_bg[j]) for j in idx_rows[r] if j != pad_id and in_tgt[j]]
        out.append(", ".join(hits))
    return out


def _format_either_matched_genes(up_rows, dn_rows, row_indices, in_tgt, genes_bg, pad_id):
    out = []
    for r in row_indices:
        up_hits = [str(genes_bg[j]) for j in up_rows[r] if j != pad_id and in_tgt[j]]
        dn_hits = [str(genes_bg[j]) for j in dn_rows[r] if j != pad_id and in_tgt[j]]
        up_set = set(up_hits)
        dn_set = set(dn_hits)
        parts = []
        for g in up_hits:
            parts.append(f"+/-{g}" if g in dn_set else f"+{g}")
        for g in dn_hits:
            if g not in up_set:
                parts.append(f"-{g}")
        out.append(", ".join(parts))
    return out


@st.cache_data
def run_perturbation_fisher_screen(filename, target_genes_upper_key, custom_bg_upper_key):
    """Vectorized one-sided Fisher's exact test over up (100), down (100), and either (200) lists."""
    t0 = time.perf_counter()
    ds = load_perturbation_dataset(filename)
    if ds is None:
        return None

    genes_bg = ds["genes_bg"]
    gene_to_idx = ds["gene_to_idx"]
    n_genes_total = len(genes_bg)
    up_safe = ds["up_safe"]
    down_safe = ds["down_safe"]
    either_safe = ds["either_safe"]
    n_perts = len(ds["perturbations"])

    if custom_bg_upper_key is None:
        n_bg = n_genes_total
        n_up = ds["up_n_full"]
        n_dn = ds["down_n_full"]
        n_ei = ds["either_n_full"]
        tgt_ids = np.array(
            [gene_to_idx[g] for g in target_genes_upper_key if g in gene_to_idx],
            dtype=np.int32,
        )
    else:
        bg_ids = np.array(
            [gene_to_idx[g] for g in custom_bg_upper_key if g in gene_to_idx],
            dtype=np.int32,
        )
        n_bg = len(bg_ids)
        if n_bg == 0:
            return {"empty": True, "n_target_matched": 0, "n_bg": 0, "n_perts": n_perts}
        in_bg = np.zeros(n_genes_total + 1, dtype=np.bool_)
        in_bg[bg_ids] = True
        n_up = in_bg[up_safe].sum(axis=1, dtype=np.int32)
        n_dn = in_bg[down_safe].sum(axis=1, dtype=np.int32)
        n_ei = in_bg[either_safe].sum(axis=1, dtype=np.int32)
        valid_bg_ids = set(bg_ids.tolist())
        tgt_ids = np.array(
            [
                gene_to_idx[g]
                for g in target_genes_upper_key
                if g in gene_to_idx and gene_to_idx[g] in valid_bg_ids
            ],
            dtype=np.int32,
        )

    m_target = len(tgt_ids)
    if m_target == 0 or m_target >= n_bg:
        return {"empty": True, "n_target_matched": m_target, "n_bg": n_bg, "n_perts": n_perts}

    in_tgt = np.zeros(n_genes_total + 1, dtype=np.bool_)
    in_tgt[tgt_ids] = True

    k_up = in_tgt[up_safe].sum(axis=1, dtype=np.int32)
    k_dn = in_tgt[down_safe].sum(axis=1, dtype=np.int32)
    k_ei = in_tgt[either_safe].sum(axis=1, dtype=np.int32)

    p_up = np.ones(n_perts, dtype=np.float64)
    p_dn = np.ones(n_perts, dtype=np.float64)
    p_ei = np.ones(n_perts, dtype=np.float64)
    m_up = (k_up > 0) & (n_up > 0)
    m_dn = (k_dn > 0) & (n_dn > 0)
    m_ei = (k_ei > 0) & (n_ei > 0)
    if np.any(m_up):
        p_up[m_up] = hypergeom.sf(k_up[m_up] - 1, n_bg, m_target, n_up[m_up])
    if np.any(m_dn):
        p_dn[m_dn] = hypergeom.sf(k_dn[m_dn] - 1, n_bg, m_target, n_dn[m_dn])
    if np.any(m_ei):
        p_ei[m_ei] = hypergeom.sf(k_ei[m_ei] - 1, n_bg, m_target, n_ei[m_ei])

    # BH FDR across 2*P signed tests (up + down) and separately across P unsigned (either) tests
    fdr_signed = multitest.multipletests(np.concatenate([p_up, p_dn]), method="fdr_bh")[1]
    fdr_up = fdr_signed[:n_perts]
    fdr_dn = fdr_signed[n_perts:]
    fdr_ei = multitest.multipletests(p_ei, method="fdr_bh")[1]

    or_up = _vectorized_odds_ratio(k_up, m_target, n_up, n_bg)
    or_dn = _vectorized_odds_ratio(k_dn, m_target, n_dn, n_bg)
    or_ei = _vectorized_odds_ratio(k_ei, m_target, n_ei, n_bg)

    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    print(
        f"[cellgemma] Fisher screen {filename}: M={m_target}, N={n_bg:,}, P={n_perts:,} "
        f"in {elapsed_ms:.1f} ms",
        flush=True,
    )
    return {
        "empty": False,
        "n_target_matched": m_target,
        "n_bg": n_bg,
        "n_perts": n_perts,
        "elapsed_ms": elapsed_ms,
        "in_tgt": in_tgt,
        "k_up": k_up,
        "k_dn": k_dn,
        "k_ei": k_ei,
        "n_up": n_up,
        "n_dn": n_dn,
        "n_ei": n_ei,
        "p_up": p_up,
        "p_dn": p_dn,
        "p_ei": p_ei,
        "fdr_up": fdr_up,
        "fdr_dn": fdr_dn,
        "fdr_ei": fdr_ei,
        "or_up": or_up,
        "or_dn": or_dn,
        "or_ei": or_ei,
    }


def _recompute_fdr_for_subset(res, subset_indices):
    """Recompute BH FDR strictly within the filtered hypothesis universe subset_indices."""
    n_sub = len(subset_indices)
    out = dict(res)
    fdr_up = np.ones_like(res["fdr_up"])
    fdr_dn = np.ones_like(res["fdr_dn"])
    fdr_ei = np.ones_like(res["fdr_ei"])
    if n_sub > 0:
        fdr_signed = multitest.multipletests(
            np.concatenate([res["p_up"][subset_indices], res["p_dn"][subset_indices]]),
            method="fdr_bh",
        )[1]
        fdr_up[subset_indices] = fdr_signed[:n_sub]
        fdr_dn[subset_indices] = fdr_signed[n_sub:]
        fdr_ei[subset_indices] = multitest.multipletests(
            res["p_ei"][subset_indices], method="fdr_bh"
        )[1]
    out["fdr_up"] = fdr_up
    out["fdr_dn"] = fdr_dn
    out["fdr_ei"] = fdr_ei
    return out


def build_perturbation_display_df(
    filename, res, mode="all", top_n=50, subset_indices=None
):
    ds = load_perturbation_dataset(filename)
    perts = ds["perturbations"]
    genes_bg = ds["genes_bg"]
    pad_id = ds["pad_id"]
    in_tgt = res["in_tgt"]
    k_up, k_dn, k_ei = res["k_up"], res["k_dn"], res["k_ei"]
    n_up, n_dn, n_ei = res["n_up"], res["n_dn"], res["n_ei"]
    p_up, p_dn, p_ei = res["p_up"], res["p_dn"], res["p_ei"]
    fdr_up, fdr_dn, fdr_ei = res["fdr_up"], res["fdr_dn"], res["fdr_ei"]
    or_up, or_dn, or_ei = res["or_up"], res["or_dn"], res["or_ei"]

    cand = np.arange(len(perts), dtype=np.int32) if subset_indices is None else subset_indices
    limit = len(cand) if subset_indices is not None and len(cand) <= 200 else top_n

    if len(cand) == 0:
        order = np.array([], dtype=np.int32)
        is_up = np.array([], dtype=bool)
    elif mode == "up":
        order = cand[np.lexsort((-or_up[cand], -k_up[cand], p_up[cand]))][:limit]
        is_up = np.ones(len(order), dtype=bool)
    elif mode == "down":
        order = cand[np.lexsort((-or_dn[cand], -k_dn[cand], p_dn[cand]))][:limit]
        is_up = np.zeros(len(order), dtype=bool)
    elif mode == "either":
        order = cand[np.lexsort((-or_ei[cand], -k_ei[cand], p_ei[cand]))][:limit]
        is_up = np.zeros(len(order), dtype=bool)
    else:
        best_p = np.minimum(p_up[cand], p_dn[cand])
        best_k = np.where(p_up[cand] <= p_dn[cand], k_up[cand], k_dn[cand])
        best_or = np.where(p_up[cand] <= p_dn[cand], or_up[cand], or_dn[cand])
        order = cand[np.lexsort((-best_or, -best_k, best_p))][:limit]
        is_up = p_up[order] < p_dn[order]

    directions = []
    overlaps = []
    list_sizes = []
    odds_ratios = []
    pvals = []
    fdrs = []
    other_overlaps = []
    matched_lists = []

    if mode == "either":
        matched_lists = _format_either_matched_genes(
            ds["up_idx"], ds["down_idx"], order, in_tgt, genes_bg, pad_id
        )
        for idx in order:
            directions.append(f"{int(k_up[idx])}+ / {int(k_dn[idx])}-")
            overlaps.append(int(k_ei[idx]))
            list_sizes.append(int(n_ei[idx]))
            odds_ratios.append(float(or_ei[idx]))
            pvals.append(float(p_ei[idx]))
            fdrs.append(float(fdr_ei[idx]))
    else:
        for pos_i, idx in enumerate(order):
            if mode == "up" or (mode == "all" and is_up[pos_i]):
                d_label = "up (+)" if k_up[idx] > 0 else "none"
                overlaps.append(int(k_up[idx]))
                list_sizes.append(int(n_up[idx]))
                odds_ratios.append(float(or_up[idx]))
                pvals.append(float(p_up[idx]))
                fdrs.append(float(fdr_up[idx]))
                other_overlaps.append(int(k_dn[idx]))
                hits = [str(genes_bg[j]) for j in ds["up_idx"][idx] if j != pad_id and in_tgt[j]]
            else:
                if mode == "all" and k_up[idx] > 0 and p_up[idx] == p_dn[idx]:
                    d_label = "both (tie)"
                else:
                    d_label = "down (-)" if k_dn[idx] > 0 else "none"
                overlaps.append(int(k_dn[idx]))
                list_sizes.append(int(n_dn[idx]))
                odds_ratios.append(float(or_dn[idx]))
                pvals.append(float(p_dn[idx]))
                fdrs.append(float(fdr_dn[idx]))
                other_overlaps.append(int(k_up[idx]))
                hits = [str(genes_bg[j]) for j in ds["down_idx"][idx] if j != pad_id and in_tgt[j]]
            directions.append(d_label)
            matched_lists.append(", ".join(hits))

    is_drug = ds["chembl_ids"] is not None
    cols = {}
    cols["drug" if is_drug else "knockdown_gene"] = perts[order]
    if is_drug:
        if ds.get("drug_class") is not None:
            cols["drug_class"] = ds["drug_class"][order]
        cols["chembl_id"] = [
            f"https://www.ebi.ac.uk/chembl/compound_report_card/{cid}/"
            for cid in ds["chembl_ids"][order]
        ]
    cols["direction"] = directions
    cols["overlap"] = overlaps
    cols["list_size"] = list_sizes
    cols["odds_ratio"] = odds_ratios
    cols["pvalue"] = pvals
    cols["fdr_bh"] = fdrs
    if mode != "either":
        cols["other_dir_overlap"] = other_overlaps
    cols["matched_genes"] = matched_lists
    return pd.DataFrame(cols)


def build_drug_class_auroc_df(filename, res, mode="all", min_class_size=5):
    """Compute AUROC and two-sided Mann-Whitney U enrichment for broad drug classes
    among drugs with overlap > 0 in the active direction mode."""
    ds = load_perturbation_dataset(filename)
    if ds is None or ds.get("drug_class") is None:
        return None, 0

    perts = ds["perturbations"]
    drug_classes = ds["drug_class"]
    if mode == "up":
        active_p, active_k = res["p_up"], res["k_up"]
    elif mode == "down":
        active_p, active_k = res["p_dn"], res["k_dn"]
    elif mode == "either":
        active_p, active_k = res["p_ei"], res["k_ei"]
    else:
        active_p = np.minimum(res["p_up"], res["p_dn"])
        active_k = np.where(res["p_up"] <= res["p_dn"], res["k_up"], res["k_dn"])

    keep = active_k > 0
    n_kept = int(keep.sum())
    empty_df = pd.DataFrame(
        columns=["drug_class", "n_overlap", "n_total", "auroc", "pvalue", "fdr_bh", "top_drugs"]
    )
    if n_kept < min_class_size + 1:
        return empty_df, n_kept

    perts_sub = perts[keep]
    cls_sub = drug_classes[keep]
    p_sub = active_p[keep]
    k_sub = active_k[keep]

    # Higher score = more significantly enriched near the top of the ranked drugs table
    score = -p_sub
    all_tied = bool(np.all(score == score[0]))

    total_counts = {}
    for c in drug_classes.tolist():
        total_counts[c] = total_counts.get(c, 0) + 1

    rows = []
    for cls_name in sorted(set(cls_sub.tolist())):
        if cls_name == "Unclassified":
            continue
        mask = cls_sub == cls_name
        n_ov = int(mask.sum())
        if n_ov < min_class_size or n_ov >= n_kept:
            continue
        idx = np.flatnonzero(mask)
        if all_tied:
            auc = 0.5
            pv = 1.0
        else:
            auc = float(roc_auc_score(mask, score))
            pv = float(
                scistats.mannwhitneyu(
                    score[mask], score[~mask], alternative="two-sided"
                ).pvalue
            )
            if np.isnan(pv):
                pv = 1.0
        hit_order = idx[np.lexsort((-k_sub[idx], p_sub[idx]))]
        top_drugs = ", ".join(perts_sub[hit_order[:5]])
        rows.append(
            {
                "drug_class": cls_name,
                "n_overlap": n_ov,
                "n_total": int(total_counts.get(cls_name, n_ov)),
                "auroc": auc,
                "pvalue": pv,
                "top_drugs": top_drugs,
            }
        )

    if not rows:
        return empty_df, n_kept

    df = pd.DataFrame(rows)
    df["fdr_bh"] = multitest.multipletests(df["pvalue"].to_numpy(), method="fdr_bh")[1]
    auroc_arr = df["auroc"].to_numpy()
    pval_arr = df["pvalue"].to_numpy()
    sign = np.where(auroc_arr > 0.5, 1.0, np.where(auroc_arr < 0.5, -1.0, 0.0))
    signed_logp = sign * (-np.log10(np.clip(pval_arr, 1e-300, 1.0)))
    order = np.lexsort((-auroc_arr, -signed_logp))
    df = df.iloc[order][
        ["drug_class", "n_overlap", "n_total", "auroc", "pvalue", "fdr_bh", "top_drugs"]
    ]
    return df.reset_index(drop=True), n_kept


@st.cache_data
def build_perturbation_results_csv(
    filename, target_genes_upper_key, custom_bg_upper_key, only_input_genes=False
):
    ds = load_perturbation_dataset(filename)
    res = run_perturbation_fisher_screen(filename, target_genes_upper_key, custom_bg_upper_key)
    if ds is None or res is None or res.get("empty"):
        return b""

    if only_input_genes:
        pert_to_idx = ds["pert_to_idx"]
        cand = np.array(
            [pert_to_idx[g] for g in target_genes_upper_key if g in pert_to_idx],
            dtype=np.int32,
        )
        res = _recompute_fdr_for_subset(res, cand)
    else:
        cand = np.arange(len(ds["perturbations"]), dtype=np.int32)

    p_up, p_dn, p_ei = res["p_up"], res["p_dn"], res["p_ei"]
    best_p = np.minimum(p_up, p_dn)
    best_k = np.where(p_up <= p_dn, res["k_up"], res["k_dn"])
    order = cand[np.lexsort((-best_k[cand], best_p[cand]))] if len(cand) > 0 else cand

    direction = np.where(
        p_up[order] < p_dn[order],
        "up",
        np.where(p_dn[order] < p_up[order], "down", "none"),
    )
    in_tgt = res["in_tgt"]
    genes_bg = ds["genes_bg"]
    pad_id = ds["pad_id"]

    is_drug = ds["chembl_ids"] is not None
    data = {"drug" if is_drug else "knockdown_gene": ds["perturbations"][order]}
    if is_drug:
        if ds.get("drug_class") is not None:
            data["drug_class"] = ds["drug_class"][order]
        if ds.get("atc_codes") is not None:
            data["atc_code"] = ds["atc_codes"][order]
        data["chembl_id"] = ds["chembl_ids"][order]
        data["smiles"] = ds["smiles"][order]
    data.update(
        {
            "best_direction": direction,
            "best_pvalue": best_p[order],
            "best_fdr_bh": np.where(
                p_up[order] <= p_dn[order], res["fdr_up"][order], res["fdr_dn"][order]
            ),
            "up_overlap": res["k_up"][order],
            "up_list_size": res["n_up"][order],
            "up_odds_ratio": res["or_up"][order],
            "up_pvalue": p_up[order],
            "up_fdr_bh": res["fdr_up"][order],
            "down_overlap": res["k_dn"][order],
            "down_list_size": res["n_dn"][order],
            "down_odds_ratio": res["or_dn"][order],
            "down_pvalue": p_dn[order],
            "down_fdr_bh": res["fdr_dn"][order],
            "either_overlap": res["k_ei"][order],
            "either_list_size": res["n_ei"][order],
            "either_odds_ratio": res["or_ei"][order],
            "either_pvalue": p_ei[order],
            "either_fdr_bh": res["fdr_ei"][order],
            "up_matched_genes": _format_matched_genes(
                ds["up_idx"], order, in_tgt, genes_bg, pad_id
            ),
            "down_matched_genes": _format_matched_genes(
                ds["down_idx"], order, in_tgt, genes_bg, pad_id
            ),
        }
    )
    return pd.DataFrame(data).to_csv(index=False).encode("utf-8")


@st.cache_data
def run_downstream_ko_fisher_screen(filename, target_genes_upper_key, custom_bg_upper_key):
    """Treat input genes as knockouts and test which downstream genes are most commonly affected.

    For each downstream gene g, runs a vectorized one-sided Fisher's exact test comparing
    how many of the M input knockouts affect g versus all N background knockouts.
    """
    t0 = time.perf_counter()
    ds = load_perturbation_dataset(filename)
    if ds is None:
        return None

    pert_to_idx = ds["pert_to_idx"]
    n_perts_total = len(ds["perturbations"])
    n_genes = len(ds["genes_bg"])
    up_safe = ds["up_safe"]
    down_safe = ds["down_safe"]
    either_safe = ds["either_safe"]

    if custom_bg_upper_key is None:
        n_ko_bg = n_perts_total
        bg_up = ds["gene_freq_up"]
        bg_dn = ds["gene_freq_dn"]
        bg_ei = ds["gene_freq_either"]
        ko_rows = np.array(
            [pert_to_idx[g] for g in target_genes_upper_key if g in pert_to_idx],
            dtype=np.int32,
        )
    else:
        bg_ko_rows = np.array(
            [pert_to_idx[g] for g in custom_bg_upper_key if g in pert_to_idx],
            dtype=np.int32,
        )
        n_ko_bg = len(bg_ko_rows)
        if n_ko_bg == 0:
            return {"empty": True, "n_ko_matched": 0, "n_ko_bg": 0, "n_genes": n_genes}
        sub_up_bg = up_safe[bg_ko_rows]
        sub_dn_bg = down_safe[bg_ko_rows]
        sub_ei_bg = either_safe[bg_ko_rows]
        bg_up = np.bincount(sub_up_bg[sub_up_bg < n_genes], minlength=n_genes).astype(np.int32)
        bg_dn = np.bincount(sub_dn_bg[sub_dn_bg < n_genes], minlength=n_genes).astype(np.int32)
        bg_ei = np.bincount(sub_ei_bg[sub_ei_bg < n_genes], minlength=n_genes).astype(np.int32)
        bg_ko_set = set(bg_ko_rows.tolist())
        ko_rows = np.array(
            [
                pert_to_idx[g]
                for g in target_genes_upper_key
                if g in pert_to_idx and pert_to_idx[g] in bg_ko_set
            ],
            dtype=np.int32,
        )

    m_ko = len(ko_rows)
    if m_ko == 0 or m_ko >= n_ko_bg:
        return {"empty": True, "n_ko_matched": m_ko, "n_ko_bg": n_ko_bg, "n_genes": n_genes}

    sub_up = up_safe[ko_rows]
    sub_dn = down_safe[ko_rows]
    sub_ei = either_safe[ko_rows]

    k_up = np.bincount(sub_up[sub_up < n_genes], minlength=n_genes).astype(np.int32)
    k_dn = np.bincount(sub_dn[sub_dn < n_genes], minlength=n_genes).astype(np.int32)
    k_ei = np.bincount(sub_ei[sub_ei < n_genes], minlength=n_genes).astype(np.int32)

    p_up = np.ones(n_genes, dtype=np.float64)
    p_dn = np.ones(n_genes, dtype=np.float64)
    p_ei = np.ones(n_genes, dtype=np.float64)
    m_up = (k_up > 0) & (bg_up > 0)
    m_dn = (k_dn > 0) & (bg_dn > 0)
    m_ei = (k_ei > 0) & (bg_ei > 0)
    if np.any(m_up):
        p_up[m_up] = hypergeom.sf(k_up[m_up] - 1, n_ko_bg, m_ko, bg_up[m_up])
    if np.any(m_dn):
        p_dn[m_dn] = hypergeom.sf(k_dn[m_dn] - 1, n_ko_bg, m_ko, bg_dn[m_dn])
    if np.any(m_ei):
        p_ei[m_ei] = hypergeom.sf(k_ei[m_ei] - 1, n_ko_bg, m_ko, bg_ei[m_ei])

    fdr_signed = multitest.multipletests(np.concatenate([p_up, p_dn]), method="fdr_bh")[1]
    fdr_up = fdr_signed[:n_genes]
    fdr_dn = fdr_signed[n_genes:]
    fdr_ei = multitest.multipletests(p_ei, method="fdr_bh")[1]

    or_up = _vectorized_odds_ratio(k_up, m_ko, bg_up, n_ko_bg)
    or_dn = _vectorized_odds_ratio(k_dn, m_ko, bg_dn, n_ko_bg)
    or_ei = _vectorized_odds_ratio(k_ei, m_ko, bg_ei, n_ko_bg)

    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    print(
        f"[cellgemma] Downstream KO screen {filename}: M_ko={m_ko}, N_ko={n_ko_bg:,}, "
        f"G={n_genes:,} in {elapsed_ms:.1f} ms",
        flush=True,
    )
    return {
        "empty": False,
        "n_ko_matched": m_ko,
        "n_ko_bg": n_ko_bg,
        "n_genes": n_genes,
        "ko_rows": ko_rows,
        "elapsed_ms": elapsed_ms,
        "k_up": k_up,
        "k_dn": k_dn,
        "k_ei": k_ei,
        "bg_up": bg_up,
        "bg_dn": bg_dn,
        "bg_ei": bg_ei,
        "p_up": p_up,
        "p_dn": p_dn,
        "p_ei": p_ei,
        "fdr_up": fdr_up,
        "fdr_dn": fdr_dn,
        "fdr_ei": fdr_ei,
        "or_up": or_up,
        "or_dn": or_dn,
        "or_ei": or_ei,
    }


def _driving_knockouts_for_genes(ds, ko_rows, gene_indices, mode_per_row):
    perts = ds["perturbations"]
    up_sub = ds["up_idx"][ko_rows]
    dn_sub = ds["down_idx"][ko_rows]
    ko_names = [str(perts[r]) for r in ko_rows]
    out = []
    for g_idx, m in zip(gene_indices, mode_per_row):
        if m == "up":
            hits = [ko_names[i] for i in range(len(ko_rows)) if np.any(up_sub[i] == g_idx)]
        elif m == "down":
            hits = [ko_names[i] for i in range(len(ko_rows)) if np.any(dn_sub[i] == g_idx)]
        else:
            hits = []
            for i in range(len(ko_rows)):
                in_u = bool(np.any(up_sub[i] == g_idx))
                in_d = bool(np.any(dn_sub[i] == g_idx))
                if in_u and in_d:
                    hits.append(f"+/-{ko_names[i]}")
                elif in_u:
                    hits.append(f"+{ko_names[i]}")
                elif in_d:
                    hits.append(f"-{ko_names[i]}")
        out.append(", ".join(hits))
    return out


def build_downstream_ko_display_df(
    filename, res, mode="all", min_ko_hits=2, top_n=50, subset_indices=None
):
    ds = load_perturbation_dataset(filename)
    genes_bg = ds["genes_bg"]
    m_ko = res["n_ko_matched"]
    n_ko_bg = res["n_ko_bg"]
    ko_rows = res["ko_rows"]
    k_up, k_dn, k_ei = res["k_up"], res["k_dn"], res["k_ei"]
    bg_up, bg_dn, bg_ei = res["bg_up"], res["bg_dn"], res["bg_ei"]
    p_up, p_dn, p_ei = res["p_up"], res["p_dn"], res["p_ei"]
    fdr_up, fdr_dn, fdr_ei = res["fdr_up"], res["fdr_dn"], res["fdr_ei"]
    or_up, or_dn, or_ei = res["or_up"], res["or_dn"], res["or_ei"]

    base = np.arange(len(genes_bg), dtype=np.int32) if subset_indices is None else subset_indices
    limit = len(base) if subset_indices is not None and len(base) <= 200 else top_n

    if mode == "up":
        cand = base[k_up[base] >= min_ko_hits]
        order = cand[np.lexsort((-or_up[cand], -k_up[cand], p_up[cand]))][:limit] if len(cand) else cand
        row_modes = ["up"] * len(order)
    elif mode == "down":
        cand = base[k_dn[base] >= min_ko_hits]
        order = cand[np.lexsort((-or_dn[cand], -k_dn[cand], p_dn[cand]))][:limit] if len(cand) else cand
        row_modes = ["down"] * len(order)
    elif mode == "either":
        cand = base[k_ei[base] >= min_ko_hits]
        order = cand[np.lexsort((-or_ei[cand], -k_ei[cand], p_ei[cand]))][:limit] if len(cand) else cand
        row_modes = ["either"] * len(order)
    else:
        best_p = np.minimum(p_up, p_dn)
        best_k = np.where(p_up <= p_dn, k_up, k_dn)
        best_or = np.where(p_up <= p_dn, or_up, or_dn)
        cand = base[best_k[base] >= min_ko_hits]
        order = cand[np.lexsort((-best_or[cand], -best_k[cand], best_p[cand]))][:limit] if len(cand) else cand
        row_modes = ["up" if p_up[idx] < p_dn[idx] else "down" for idx in order]

    directions = []
    ko_hits = []
    ko_pcts = []
    bg_hits = []
    bg_pcts = []
    odds_ratios = []
    pvals = []
    fdrs = []
    other_hits = []

    for idx, rm in zip(order, row_modes):
        if rm == "either":
            directions.append(f"{int(k_up[idx])}+ / {int(k_dn[idx])}-")
            kh = int(k_ei[idx])
            bh = int(bg_ei[idx])
            odds_ratios.append(float(or_ei[idx]))
            pvals.append(float(p_ei[idx]))
            fdrs.append(float(fdr_ei[idx]))
        elif rm == "up":
            directions.append("up (+)")
            kh = int(k_up[idx])
            bh = int(bg_up[idx])
            odds_ratios.append(float(or_up[idx]))
            pvals.append(float(p_up[idx]))
            fdrs.append(float(fdr_up[idx]))
            other_hits.append(int(k_dn[idx]))
        else:
            if mode == "all" and k_up[idx] > 0 and p_up[idx] == p_dn[idx]:
                directions.append("both (tie)")
            else:
                directions.append("down (-)")
            kh = int(k_dn[idx])
            bh = int(bg_dn[idx])
            odds_ratios.append(float(or_dn[idx]))
            pvals.append(float(p_dn[idx]))
            fdrs.append(float(fdr_dn[idx]))
            other_hits.append(int(k_up[idx]))
        ko_hits.append(kh)
        ko_pcts.append(100.0 * kh / m_ko)
        bg_hits.append(bh)
        bg_pcts.append(100.0 * bh / n_ko_bg)

    drivers = _driving_knockouts_for_genes(ds, ko_rows, order, row_modes)
    cols = {
        "affected_gene": genes_bg[order],
        "direction": directions,
        "input_ko_hits": ko_hits,
        "input_ko_pct": ko_pcts,
        "bg_ko_hits": bg_hits,
        "bg_ko_pct": bg_pcts,
        "odds_ratio": odds_ratios,
        "pvalue": pvals,
        "fdr_bh": fdrs,
    }
    if mode != "either":
        cols["other_dir_hits"] = other_hits
    cols["driving_knockouts"] = drivers
    return pd.DataFrame(cols)


@st.cache_data
def build_downstream_ko_results_csv(
    filename, target_genes_upper_key, custom_bg_upper_key, only_input_genes=False
):
    ds = load_perturbation_dataset(filename)
    res = run_downstream_ko_fisher_screen(filename, target_genes_upper_key, custom_bg_upper_key)
    if ds is None or res is None or res.get("empty"):
        return b""

    if only_input_genes:
        gene_to_idx = ds["gene_to_idx"]
        cand = np.array(
            [gene_to_idx[g] for g in target_genes_upper_key if g in gene_to_idx],
            dtype=np.int32,
        )
        res = _recompute_fdr_for_subset(res, cand)
    else:
        cand = np.arange(len(ds["genes_bg"]), dtype=np.int32)

    p_up, p_dn, p_ei = res["p_up"], res["p_dn"], res["p_ei"]
    best_p = np.minimum(p_up, p_dn)
    best_k = np.where(p_up <= p_dn, res["k_up"], res["k_dn"])
    order = cand[np.lexsort((-best_k[cand], best_p[cand]))] if len(cand) > 0 else cand

    direction = np.where(
        p_up[order] < p_dn[order],
        "up",
        np.where(p_dn[order] < p_up[order], "down", "none"),
    )
    ko_rows = res["ko_rows"]
    nz_up = order[res["k_up"][order] > 0]
    nz_dn = order[res["k_dn"][order] > 0]
    up_driver_map = dict(
        zip(nz_up.tolist(), _driving_knockouts_for_genes(ds, ko_rows, nz_up, ["up"] * len(nz_up)))
    )
    dn_driver_map = dict(
        zip(
            nz_dn.tolist(),
            _driving_knockouts_for_genes(ds, ko_rows, nz_dn, ["down"] * len(nz_dn)),
        )
    )

    data = {
        "affected_gene": ds["genes_bg"][order],
        "best_direction": direction,
        "best_pvalue": best_p[order],
        "best_fdr_bh": np.where(
            p_up[order] <= p_dn[order], res["fdr_up"][order], res["fdr_dn"][order]
        ),
        "input_ko_total": res["n_ko_matched"],
        "bg_ko_total": res["n_ko_bg"],
        "up_input_ko_hits": res["k_up"][order],
        "up_bg_ko_hits": res["bg_up"][order],
        "up_odds_ratio": res["or_up"][order],
        "up_pvalue": p_up[order],
        "up_fdr_bh": res["fdr_up"][order],
        "down_input_ko_hits": res["k_dn"][order],
        "down_bg_ko_hits": res["bg_dn"][order],
        "down_odds_ratio": res["or_dn"][order],
        "down_pvalue": p_dn[order],
        "down_fdr_bh": res["fdr_dn"][order],
        "either_input_ko_hits": res["k_ei"][order],
        "either_bg_ko_hits": res["bg_ei"][order],
        "either_odds_ratio": res["or_ei"][order],
        "either_pvalue": p_ei[order],
        "either_fdr_bh": res["fdr_ei"][order],
        "up_driving_knockouts": [up_driver_map.get(int(g), "") for g in order],
        "down_driving_knockouts": [dn_driver_map.get(int(g), "") for g in order],
    }
    return pd.DataFrame(data).to_csv(index=False).encode("utf-8")


# Load cached shared resources
all_gene_symbols, _, _ = load_cellgemma_embeddings()
embedding_UMAP = get_file_with_cache(CELLGEMMA_UMAP_FILE)
proportions = get_file_with_cache(PROPORTIONS_FILE)


st.sidebar.write(
    """### Probe tool for CellGemma-E4B gene embeddings by Leon French

This uses the 2,560-dimensional gene token embeddings extracted from [google/cellgemma-e4b](https://huggingface.co/google/cellgemma-e4b) (Google DeepMind, Gemma 4 E4B architecture), covering the 19,721 newly added human protein-coding gene tokens (excluding the 160 gene symbols reused from the base Gemma 4 vocabulary).
"""
)


######################
# Input Text Boxes
######################

sequence_input = "CDCP1\nCHRDL1\nGDF15\nGM2A\nIGFBP7\nMARCKSL1\nNPPB\nPLA2G2A\nRNASE6\nSIGLEC7\nSVEP1\nTIMP4\nTNFRSF11B\nTREM2\nWFDC2"

target_genes_text = st.sidebar.text_area(
    "Target genes input (gene symbol per line)", sequence_input, height=100
)

background_genes_text = st.sidebar.text_area(
    "Background genes - leave blank for all protein coding genes", "", height=100
)


st.sidebar.write(
    """
#### Motivation

Given a set of proteins, this tool seeks to answer these questions:

* is there an enrichment of amino acid composition?
* can amino acid composition, plus sequence length discriminate the input proteins from the rest of the proteome?
* can the CellGemma-E4B gene embeddings, without finetuning, discriminate the input genes from the rest of the proteome?
* which CellGemma-E4B predicted single-gene knockdowns (K562) or approved small-molecule drugs (Tahoe) disrupt the input genes, and which downstream genes are most commonly affected when the input genes themselves are knocked out?

Source code is on [github](https://github.com/leonfrench/polyprotein_stats)

The default gene list is from the [Lindbohm et al.](https://alz-journals.onlinelibrary.wiley.com/doi/10.1002/alz.12419) study of cognitive decline and risk of dementia.
"""
)

target_genes = {g.strip() for g in target_genes_text.splitlines() if g.strip()}

background_matrices_genes = set(all_gene_symbols.tolist())

if background_genes_text.strip() == "":
    background_genes = background_matrices_genes
else:
    background_genes = {g.strip() for g in background_genes_text.splitlines() if g.strip()}

background_genes_found = background_genes.intersection(background_matrices_genes)
target_genes_found = target_genes.intersection(background_genes_found)

background_genes_key = tuple(sorted(background_genes_found))
target_genes_key = tuple(sorted(target_genes_found))


st.write(
    """
#### Amino acid composition enrichment tests

The figure and table below show results from testing if the given proteins are enriched for the proportions of amino acid pairs relative to the background proteins.
This is not testing bigrams but instead the composition or proportions of specific residues. In the figure, color represents the area under the receiver operating curve,
using the combined proportions of the amino acid pairs. The below table provides p-values with and without Bonferroni multiple test correction. Length is additionally added to the table to check if the input proteins are longer than the background set.

"""
)

if len(target_genes_found) > 0 and len(background_genes_found) > len(target_genes_found):
    aa_AUC_df_square, aa_AUC_df = compute_aa_enrichment(target_genes_key, background_genes_key)

    sns.set_theme()
    fig, ax = plt.subplots(figsize=(6.8, 5.4))
    sns.heatmap(aa_AUC_df_square, center=0.5, cmap="vlag", ax=ax)
    ax.tick_params(axis="both", labelsize=8)

    st.pyplot(fig, clear_figure=True, width=520)
    plt.close("all")

    st.write(
        aa_AUC_df.style.format(
            {"auc": "{:.2f}", "pvalue": _format_pval, "pvalue_bonf": _format_pval}
        )
    )
else:
    st.warning("Provide at least one valid target gene and one background gene to run enrichment tests.")


### Classification
best_predicted_genes = set()
n_splits = 4

if (
    len(target_genes_found) >= n_splits * 2
    and (len(background_genes_found) - len(target_genes_found)) >= n_splits
):
    with st.spinner("Running 4-fold cross-validation on 2,560-d CellGemma-E4B embeddings..."):
        auc_scores, auprc_scores, auc_scores_proportions, fold_top_genes, cv_timing = (
            run_cv_classification(target_genes_key, background_genes_key, n_splits=n_splits)
        )

    best_predicted_genes_all = set(fold_top_genes)
    top_predicted_hits = best_predicted_genes_all.intersection(target_genes_found)
    best_predicted_genes = best_predicted_genes_all.difference(target_genes_found)

    measures = {
        "number_of_input_genes": len(target_genes),
        "number_of_used_genes": len(target_genes_found),
        "number_of_input_background_genes": len(background_genes),
        "number_of_used_background_genes": len(background_genes_found),
        "area_under_precision_recall_curve_embeddings": float(np.mean(auprc_scores)),
        "AUC": float(np.mean(auc_scores)),
        "AUC standard dev": float(np.std(auc_scores)),
        "gain over proportions": float(np.mean(auc_scores) - np.mean(auc_scores_proportions)),
        "AUC_p_value versus 0.5": float(scistats.ttest_1samp(auc_scores, 0.5).pvalue),
        "AUC proportions": float(np.mean(auc_scores_proportions)),
        "AUC proportions p_value versus 0.5": float(
            scistats.ttest_1samp(auc_scores_proportions, 0.5).pvalue
        ),
        "AUC proportions vrs embeddings pvalue": float(
            scistats.ttest_rel(auc_scores, auc_scores_proportions).pvalue
        ),
        "top_false_positives_in_folds": best_predicted_genes,
        "top_true_positives_in_folds": top_predicted_hits,
    }

    st.write(
        """#### Classification results

To test if the input proteins can be discriminated from the background proteins based on their residue proportions (plus length) and
learned CellGemma-E4B embeddings, we train and evaluate an L2-regularized logistic regression model (4-fold stratified cross-validation,
C=1.0, float32 L-BFGS-B optimization). Given that the input genes are typically much fewer than the background genes, we report the AUC statistic.

"""
    )

    st.markdown(
        f"Using proportions and length alone, the average AUC is **{measures['AUC proportions']:.2f}**."
    )
    st.markdown(
        f"Using the learned embeddings (see sidepanel for details), the average AUC is **{measures['AUC']:.2f}**."
    )
    st.markdown(
        f"Testing if the embedding based AUC values for the {n_splits} folds deviate from the expected 0.5 reveals a p-value of **{_format_pval(measures['AUC_p_value versus 0.5'])}**."
    )
    st.markdown(
        f"The difference between the AUC values from the complex embeddings and simple proportions is {measures['gain over proportions']:.2g} (p-value = **{_format_pval(measures['AUC proportions vrs embeddings pvalue'])}**, paired t-test)."
    )
    st.caption(
        f"4-fold CV runtime: {cv_timing['total_s']:.2f}s "
        f"(embeddings: {cv_timing['embeddings_s']:.2f}s, proportions: {cv_timing['proportions_s']:.2f}s)"
    )

    st.write("More statistics from the classification tests are in the below dictionary:")
    st.write(measures)

    # Deferred data generation: full-dataset models are fit on demand when clicked
    st.download_button(
        "Download classification predictions for all proteins using embeddings",
        data=lambda: build_genome_wide_predictions_csv(
            target_genes_key, background_genes_key, "embeddings"
        ),
        file_name="embeddings_genome_wide_predictions.csv",
        mime="text/csv",
        key="embeddings-download-csv",
        on_click="ignore",
    )
    st.download_button(
        "Download classification predictions for all proteins using proportions",
        data=lambda: build_genome_wide_predictions_csv(
            target_genes_key, background_genes_key, "proportions"
        ),
        file_name="proportions_genome_wide_predictions.csv",
        mime="text/csv",
        key="proportions-download-csv",
        on_click="ignore",
    )

else:
    st.write("#### Classification results")
    st.write("Too few genes to run classification task - skipping")


st.write(
    """#### Embedding visualization

The below plot shows the 2D cosine UMAP visualization of the CellGemma-E4B embeddings of the input (red) and background proteins (grey). The blue dots mark top predicted
proteins for each fold of the classification model (also top_false_positives_in_folds in the above dictionary). These predicted genes may help understand what the classifier is learning from the input proteins.
Hover labels are color-coded to match each point type for a more compact view in dense regions. You can zoom and pan using the sidebar buttons.

"""
)

## Bokeh Plot for UMAP

x_col = "UMAP 0"
y_col = "UMAP 1"
if has_bokeh and has_streamlit_bokeh:
    embedding_umap_plot = embedding_UMAP[
        embedding_UMAP["gene_symbol"].isin(background_genes_found)
    ].copy()
    embedding_umap_plot["classification_target"] = embedding_umap_plot["gene_symbol"].isin(
        target_genes_found
    )
    embedding_umap_plot["plot_group"] = "background"
    embedding_umap_plot["plot_color"] = "#6e7781"
    embedding_umap_plot["plot_line_color"] = "#6e7781"
    embedding_umap_plot["plot_size"] = 4
    embedding_umap_plot["plot_fill_alpha"] = 0.20
    embedding_umap_plot["plot_line_alpha"] = 0.0
    embedding_umap_plot["plot_order"] = 0

    predicted_mask = embedding_umap_plot["gene_symbol"].isin(best_predicted_genes)
    target_mask = embedding_umap_plot["classification_target"]

    embedding_umap_plot.loc[
        predicted_mask,
        [
            "plot_group",
            "plot_color",
            "plot_line_color",
            "plot_size",
            "plot_fill_alpha",
            "plot_line_alpha",
            "plot_order",
        ],
    ] = [
        "predicted",
        "#1f77b4",
        "#ffffff",
        8,
        0.95,
        0.85,
        1,
    ]
    embedding_umap_plot.loc[
        target_mask,
        [
            "plot_group",
            "plot_color",
            "plot_line_color",
            "plot_size",
            "plot_fill_alpha",
            "plot_line_alpha",
            "plot_order",
        ],
    ] = [
        "target",
        "#d62728",
        "#ffffff",
        8,
        0.95,
        0.85,
        2,
    ]
    embedding_umap_plot = embedding_umap_plot.sort_values("plot_order", kind="stable")
    embedding_umap_plot["hover_label"] = (
        '<span style="font-size: 12px; font-weight: 600; color: '
        + embedding_umap_plot["plot_color"].astype(str)
        + ';">'
        + embedding_umap_plot["gene_symbol"].astype(str)
        + "</span>"
    )
    embedding_umap_plot["hover_sort"] = np.arange(len(embedding_umap_plot))

    p = figure(
        width=720,
        height=480,
        x_axis_label=x_col,
        y_axis_label=y_col,
        active_scroll="wheel_zoom",
    )

    hover = HoverTool(
        tooltips="""
        <div style="padding: 1px 4px;">
            @hover_label{safe}
        </div>
        """,
        point_policy="follow_mouse",
        sort_by=["@hover_sort"],
    )
    p.add_tools(hover)
    p.toolbar.active_inspect = hover

    p.scatter(
        source=embedding_umap_plot,
        x=x_col,
        y=y_col,
        marker="circle",
        size="plot_size",
        fill_color="plot_color",
        fill_alpha="plot_fill_alpha",
        line_color="plot_line_color",
        line_alpha="plot_line_alpha",
        line_width=0.7,
    )
    hover.renderers = [p.renderers[-1]]
    hover.callback = CustomJS(
        args=dict(source=p.renderers[-1].data_source),
        code="""
        const hovered = cb_data.index.indices ?? []
        const data = source.data
        const hover_sort = data.hover_sort
        if (!hover_sort) {
            return
        }

        const targets = []
        const predicteds = []
        const backgrounds = []
        for (const idx of hovered) {
            const group = data.plot_group[idx]
            if (group === "target") {
                targets.push(idx)
            } else if (group === "predicted") {
                predicteds.push(idx)
            } else {
                backgrounds.push(idx)
            }
        }

        const highlight_block = predicteds.concat(targets)
        const highlight_start = Math.floor(backgrounds.length / 2)
        const ordered = backgrounds
            .slice(0, highlight_start)
            .concat(highlight_block, backgrounds.slice(highlight_start))
        for (let rank = 0; rank < ordered.length; rank++) {
            hover_sort[ordered[rank]] = rank
        }
        source.change.emit()
        """,
    )

    streamlit_bokeh(
        p,
        use_container_width=True,
        theme="streamlit",
        key="embedding-umap",
    )
else:
    missing_components = []
    if not has_bokeh:
        missing_components.append(f"Bokeh ({bokeh_import_error})")
    if not has_streamlit_bokeh:
        missing_components.append(f"streamlit-bokeh ({streamlit_bokeh_import_error})")
    st.warning(
        "Embedding visualization skipped because the required Bokeh rendering "
        "components could not be imported in this environment: "
        + "; ".join(missing_components)
    )


st.write(
    """#### Predicted perturbation enrichment (CellGemma-E4B Stage 1)

Using precomputed CellGemma-E4B Stage 1 predictions (top 100 upregulated and top 100 downregulated residual genes per perturbation),
the tabs below run vectorized one-sided Fisher's exact tests in up (+), down (-), and combined either-direction (deduplicated full top 200) modes:
(1) upstream K562 gene knockdowns (19,881 genes) that disrupt the input gene set, (2) common downstream genes (18,238 genes) most affected when the input genes themselves are knocked out in K562,
and (3) approved small-molecule drugs (Tahoe, 2,081 compounds at 0.5 uM, annotated with broad WHO ATC / ChEMBL drug classes) that disrupt the input gene set.

"""
)

target_genes_upper_key = tuple(sorted({g.upper() for g in target_genes}))
custom_bg_upper_key = (
    None
    if background_genes_text.strip() == ""
    else tuple(sorted({g.upper() for g in background_genes}))
)

k562_pert_ds = load_perturbation_dataset(K562_KO_PERT_FILE)
tahoe_pert_ds = load_perturbation_dataset(TAHOE_DRUGS_PERT_FILE)


def _render_perturbation_tab(filename, tab_key, label_plural, download_name, is_drug=False):
    res = run_perturbation_fisher_screen(filename, target_genes_upper_key, custom_bg_upper_key)
    if res is None:
        st.info(f"Precomputed perturbation file {filename} not found.")
        return
    if res.get("empty"):
        st.warning(
            f"Provide at least one target gene present in the {res['n_bg']:,} background genes "
            f"(and fewer than the full background) to run perturbation enrichment."
        )
        return

    only_input_genes = False
    if is_drug:
        dir_choice = st.radio(
            "Direction filter",
            options=[
                "All (best direction)",
                "Upregulating (+)",
                "Downregulating (-)",
                "Either direction (full 200)",
            ],
            horizontal=True,
            key=f"pert-dir-{tab_key}",
            label_visibility="collapsed",
        )
    else:
        c1, c2 = st.columns([3, 1.3])
        with c1:
            dir_choice = st.radio(
                "Direction filter",
                options=[
                    "All (best direction)",
                    "Upregulating (+)",
                    "Downregulating (-)",
                    "Either direction (full 200)",
                ],
                horizontal=True,
                key=f"pert-dir-{tab_key}",
                label_visibility="collapsed",
            )
        with c2:
            only_input_genes = st.checkbox(
                "Only input genes (redo FDR)",
                value=False,
                key=f"pert-only-input-{tab_key}",
            )

    mode = (
        "up"
        if dir_choice == "Upregulating (+)"
        else (
            "down"
            if dir_choice == "Downregulating (-)"
            else ("either" if dir_choice == "Either direction (full 200)" else "all")
        )
    )

    subset_indices = None
    active_res = res
    if only_input_genes:
        ds = load_perturbation_dataset(filename)
        pert_to_idx = ds["pert_to_idx"]
        subset_indices = np.array(
            [pert_to_idx[g] for g in target_genes_upper_key if g in pert_to_idx],
            dtype=np.int32,
        )
        if len(subset_indices) == 0:
            st.info("None of the input genes are present as knockdowns in this dataset.")
            return
        active_res = _recompute_fdr_for_subset(res, subset_indices)

    if mode == "either":
        active_p, active_fdr = active_res["p_ei"], active_res["fdr_ei"]
    elif mode == "up":
        active_p, active_fdr = active_res["p_up"], active_res["fdr_up"]
    elif mode == "down":
        active_p, active_fdr = active_res["p_dn"], active_res["fdr_dn"]
    else:
        active_p = np.minimum(active_res["p_up"], active_res["p_dn"])
        active_fdr = np.where(
            active_res["p_up"] <= active_res["p_dn"],
            active_res["fdr_up"],
            active_res["fdr_dn"],
        )

    eval_p = active_p if subset_indices is None else active_p[subset_indices]
    eval_fdr = active_fdr if subset_indices is None else active_fdr[subset_indices]
    n_p01 = int((eval_p < 0.01).sum())
    n_fdr05 = int((eval_fdr < 0.05).sum())

    if subset_indices is None:
        universe_desc = f"{res['n_perts']:,} {label_plural} tested in {res['elapsed_ms']:.1f} ms"
        dl_label = f"Download all {res['n_perts']:,} {label_plural} Fisher's exact results"
        dl_name = download_name
    else:
        universe_desc = (
            f"{len(subset_indices):,}/{res['n_perts']:,} {label_plural} "
            f"(filtered to input genes, FDR recomputed)"
        )
        dl_label = f"Download {len(subset_indices):,} filtered {label_plural} Fisher's exact results"
        dl_name = download_name.replace(".csv", "_input_genes_only.csv")

    st.caption(
        f"Matched {res['n_target_matched']}/{len(target_genes_upper_key)} target genes in "
        f"{res['n_bg']:,} background genes | {universe_desc} | p < 0.01: {n_p01:,} | FDR < 0.05: {n_fdr05:,}"
    )

    display_df = build_perturbation_display_df(
        filename, active_res, mode=mode, top_n=50, subset_indices=subset_indices
    )
    styled_df = display_df.style.format(
        {
            "odds_ratio": "{:.2f}",
            "pvalue": _format_pval,
            "fdr_bh": _format_pval,
        }
    )
    col_cfg = {}
    if is_drug:
        col_cfg["chembl_id"] = st.column_config.LinkColumn(
            "chembl_id",
            display_text=r".*/(CHEMBL\d+)/",
        )

    st.dataframe(
        styled_df,
        hide_index=True,
        width="stretch",
        column_config=col_cfg or None,
    )

    st.download_button(
        dl_label,
        data=lambda fn=filename, only_in=only_input_genes: build_perturbation_results_csv(
            fn, target_genes_upper_key, custom_bg_upper_key, only_input_genes=only_in
        ),
        file_name=dl_name,
        mime="text/csv",
        key=f"pert-download-{tab_key}",
        on_click="ignore",
    )

    if is_drug:
        class_df, n_drugs_kept = build_drug_class_auroc_df(
            filename, active_res, mode=mode, min_class_size=5
        )
        if class_df is not None:
            st.write("##### Drug class enrichment (AUROC across overlapping drugs)")
            if len(class_df) == 0:
                st.info(
                    f"Only {n_drugs_kept:,} drugs had overlap > 0 in this direction; "
                    "no drug class had >= 5 overlapping drugs for AUROC enrichment."
                )
            else:
                n_cls_p05 = int((class_df["pvalue"] < 0.05).sum())
                n_cls_fdr05 = int((class_df["fdr_bh"] < 0.05).sum())
                st.caption(
                    f"{len(class_df)} broad drug classes with >= 5 overlapping drugs "
                    f"(excluding Unclassified) tested via AUROC and two-sided Mann-Whitney U "
                    f"across {n_drugs_kept:,} drugs with overlap > 0 | "
                    f"p < 0.05: {n_cls_p05} | FDR < 0.05: {n_cls_fdr05}"
                )
                styled_cls = class_df.style.format(
                    {
                        "auroc": "{:.3f}",
                        "pvalue": _format_pval,
                        "fdr_bh": _format_pval,
                    }
                )
                st.dataframe(
                    styled_cls,
                    hide_index=True,
                    width="stretch",
                )
                st.download_button(
                    f"Download all {len(class_df)} drug class AUROC results",
                    data=lambda df=class_df: df.to_csv(index=False).encode("utf-8"),
                    file_name=f"cellgemma_tahoe_drug_classes_auroc_{mode}.csv",
                    mime="text/csv",
                    key=f"pert-class-download-{tab_key}-{mode}",
                    on_click="ignore",
                )


def _render_downstream_ko_tab(filename, tab_key, download_name):
    res = run_downstream_ko_fisher_screen(filename, target_genes_upper_key, custom_bg_upper_key)
    if res is None:
        st.info(f"Precomputed perturbation file {filename} not found.")
        return
    if res.get("empty"):
        st.warning(
            f"Provide at least one input gene present in the {res['n_ko_bg']:,} K562 knockouts "
            f"(and fewer than the full knockout background) to run downstream target enrichment."
        )
        return

    c1, c2, c3 = st.columns([2.6, 1.1, 1.2])
    with c1:
        dir_choice = st.radio(
            "Direction filter",
            options=[
                "All (best direction)",
                "Upregulated (+)",
                "Downregulated (-)",
                "Either direction (full 200)",
            ],
            horizontal=True,
            key=f"downstream-dir-{tab_key}",
            label_visibility="collapsed",
        )
    with c2:
        require_common = st.checkbox(
            "Only common hits (>= 2 KOs)",
            value=res["n_ko_matched"] >= 2,
            disabled=res["n_ko_matched"] < 2,
            key=f"downstream-common-{tab_key}",
        )
    with c3:
        only_input_genes = st.checkbox(
            "Only input genes (redo FDR)",
            value=False,
            key=f"downstream-only-input-{tab_key}",
        )

    mode = (
        "up"
        if dir_choice == "Upregulated (+)"
        else (
            "down"
            if dir_choice == "Downregulated (-)"
            else ("either" if dir_choice == "Either direction (full 200)" else "all")
        )
    )
    min_hits = (
        2 if (require_common and res["n_ko_matched"] >= 2) else (0 if only_input_genes else 1)
    )

    subset_indices = None
    active_res = res
    if only_input_genes:
        ds = load_perturbation_dataset(filename)
        gene_to_idx = ds["gene_to_idx"]
        subset_indices = np.array(
            [gene_to_idx[g] for g in target_genes_upper_key if g in gene_to_idx],
            dtype=np.int32,
        )
        if len(subset_indices) == 0:
            st.info("None of the input genes are present in the downstream gene universe.")
            return
        active_res = _recompute_fdr_for_subset(res, subset_indices)

    if mode == "either":
        active_p, active_fdr, active_k = active_res["p_ei"], active_res["fdr_ei"], active_res["k_ei"]
    elif mode == "up":
        active_p, active_fdr, active_k = active_res["p_up"], active_res["fdr_up"], active_res["k_up"]
    elif mode == "down":
        active_p, active_fdr, active_k = active_res["p_dn"], active_res["fdr_dn"], active_res["k_dn"]
    else:
        active_p = np.minimum(active_res["p_up"], active_res["p_dn"])
        active_fdr = np.where(
            active_res["p_up"] <= active_res["p_dn"],
            active_res["fdr_up"],
            active_res["fdr_dn"],
        )
        active_k = np.where(
            active_res["p_up"] <= active_res["p_dn"],
            active_res["k_up"],
            active_res["k_dn"],
        )

    eval_p = active_p if subset_indices is None else active_p[subset_indices]
    eval_fdr = active_fdr if subset_indices is None else active_fdr[subset_indices]
    eval_k = active_k if subset_indices is None else active_k[subset_indices]
    eligible = eval_k >= min_hits
    n_p01 = int(((eval_p < 0.01) & eligible).sum())
    n_fdr05 = int(((eval_fdr < 0.05) & eligible).sum())

    if subset_indices is None:
        universe_desc = f"{res['n_genes']:,} downstream genes tested in {res['elapsed_ms']:.1f} ms"
        dl_label = f"Download all {res['n_genes']:,} downstream affected genes Fisher's exact results"
        dl_name = download_name
    else:
        universe_desc = (
            f"{len(subset_indices):,}/{res['n_genes']:,} downstream genes "
            f"(filtered to input genes, FDR recomputed)"
        )
        dl_label = f"Download {len(subset_indices):,} input-gene downstream Fisher's exact results"
        dl_name = download_name.replace(".csv", "_input_genes_only.csv")

    st.caption(
        f"Matched {res['n_ko_matched']}/{len(target_genes_upper_key)} input genes as K562 knockouts "
        f"(vs {res['n_ko_bg']:,} background knockouts) | {universe_desc} | "
        f">= {min_hits} KOs with p < 0.01: {n_p01:,} | FDR < 0.05: {n_fdr05:,}"
    )

    display_df = build_downstream_ko_display_df(
        filename,
        active_res,
        mode=mode,
        min_ko_hits=min_hits,
        top_n=50,
        subset_indices=subset_indices,
    )
    if len(display_df) == 0 and min_hits > 1:
        st.info(
            'No matching genes had >= 2 input knockouts; uncheck "Only common hits (>= 2 KOs)" to view all.'
        )
    else:
        styled_df = display_df.style.format(
            {
                "input_ko_pct": "{:.1f}%",
                "bg_ko_pct": "{:.1f}%",
                "odds_ratio": "{:.2f}",
                "pvalue": _format_pval,
                "fdr_bh": _format_pval,
            }
        )
        col_cfg = {
            "input_ko_pct": st.column_config.Column("input_ko_%"),
            "bg_ko_pct": st.column_config.Column("bg_ko_%"),
        }

        st.dataframe(
            styled_df,
            hide_index=True,
            width="stretch",
            column_config=col_cfg,
        )

    st.download_button(
        dl_label,
        data=lambda fn=filename, only_in=only_input_genes: build_downstream_ko_results_csv(
            fn, target_genes_upper_key, custom_bg_upper_key, only_input_genes=only_in
        ),
        file_name=dl_name,
        mime="text/csv",
        key=f"downstream-download-{tab_key}",
        on_click="ignore",
    )


if k562_pert_ds is not None or tahoe_pert_ds is not None:
    tab_k562, tab_downstream, tab_tahoe = st.tabs(
        [
            "Upstream knockdowns (K562, 19,881)",
            "Downstream targets of input KOs (K562, 18,238)",
            "Approved drugs (Tahoe, 2,081)",
        ]
    )
    with tab_k562:
        _render_perturbation_tab(
            K562_KO_PERT_FILE,
            tab_key="k562-ko",
            label_plural="gene knockdowns",
            download_name="cellgemma_k562_upstream_knockdowns_fisher.csv",
            is_drug=False,
        )
    with tab_downstream:
        _render_downstream_ko_tab(
            K562_KO_PERT_FILE,
            tab_key="k562-downstream",
            download_name="cellgemma_k562_downstream_targets_of_input_kos_fisher.csv",
        )
    with tab_tahoe:
        _render_perturbation_tab(
            TAHOE_DRUGS_PERT_FILE,
            tab_key="tahoe-drugs",
            label_plural="approved drugs",
            download_name="cellgemma_tahoe_drugs_fisher.csv",
            is_drug=True,
        )
else:
    st.info("Precomputed Stage 1 perturbation files were not found in data/processed.")
