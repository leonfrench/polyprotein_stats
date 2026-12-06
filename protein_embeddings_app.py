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
        aa_AUC_df.style.format({"auc": "{:.2f}", "pvalue": "{:.2g}", "pvalue_bonf": "{:.2g}"})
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
        f"Testing if the embedding based AUC values for the {n_splits} folds deviate from the expected 0.5 reveals a p-value of **{measures['AUC_p_value versus 0.5']:.2g}**."
    )
    st.markdown(
        f"The difference between the AUC values from the complex embeddings and simple proportions is {measures['gain over proportions']:.2g} (p-value = **{measures['AUC proportions vrs embeddings pvalue']:.2g}**, paired t-test)."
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
