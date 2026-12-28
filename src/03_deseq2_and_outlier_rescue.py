#!/usr/bin/env python3
"""
Stage 03: PyDESeq2 Differential Expression & Outlier Rescue Audit.
Fits three NB-GLM models (contrast: dox vs. DMSO, padj < 0.05 & |log2FC| >= 1.0):
  - Model A: Naive All-12 (no_len_corr, includes outlier DMSO_1)
  - Model B: Forensic QC-Passed n=11 (no_len_corr, excludes DMSO_1 — Primary Model)
             plus empirical Bayes shrinkage via stat_res.lfc_shrink()
  - Model B-Default: Counterfactual n=11 (default length correction)

Outputs:
  - results/tables/deseq2_naive_n12_results.csv
  - results/tables/deseq2_qc_n11_results.csv
  - results/tables/deseq2_default_lencorr_n11_results.csv
  - results/tables/model_comparison_summary.csv
  - results/tables/deseq2_comparison_summary.json
  - results/figures/fig2_naive_vs_qc_volcano.png (.svg)
  - results/figures/fig3_top_hsf1_degs_heatmap.png (.svg)
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from adjustText import adjust_text
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = ROOT / "data" / "processed"
TABLES_DIR = ROOT / "results" / "tables"
FIG_DIR = ROOT / "results" / "figures"

PADJ_THRESH = 0.05
LFC_THRESH = 1.0

COL_UP = "#D55E00"
COL_DOWN = "#0072B2"
COL_NS = "#CBD5E1"
COL_TEAL = "#009E73"
COL_OUTLIER = "#CC79A7"

CANONICAL_HSF1 = [
    "HSPA1A", "HSPA1B", "HSPH1", "HSP90AA1", "DNAJB1",
    "BAG3", "SERPINH1", "HSPD1", "HSPE1", "DEDD2", "HSPB1",
]


def run_deseq2(
    counts: pd.DataFrame,
    meta: pd.DataFrame,
    gene_map: pd.DataFrame,
    compute_shrinkage: bool = False,
) -> pd.DataFrame:
    meta_idx = meta.set_index("sample_id").loc[counts.columns].copy()
    meta_idx["condition"] = pd.Categorical(
        meta_idx["condition"], categories=["DMSO", "dox"], ordered=False
    )

    dds = DeseqDataSet(
        counts=counts.T,
        metadata=meta_idx[["condition"]],
        design="~condition",
        refit_cooks=True,
        quiet=True,
    )
    dds.deseq2()

    stat_res = DeseqStats(
        dds,
        contrast=["condition", "dox", "DMSO"],
        quiet=True,
    )
    stat_res.summary()
    df = stat_res.results_df.copy()

    if compute_shrinkage:
        lfc_mat = dds.varm["LFC"]
        lfc_cols = [c for c in lfc_mat.columns if "dox" in str(c)]
        coeff_name = lfc_cols[0] if lfc_cols else lfc_mat.columns[-1]
        stat_shr = DeseqStats(
            dds,
            contrast=["condition", "dox", "DMSO"],
            quiet=True,
        )
        stat_shr.summary()
        stat_shr.lfc_shrink(coeff=coeff_name)
        df["log2FC_shrunk"] = stat_shr.results_df["log2FoldChange"].reindex(df.index)
        df["shrink_coeff_used"] = str(coeff_name)

    df.index.name = "ensembl_id"
    df = df.reset_index().merge(
        gene_map[["ensembl_id", "gene_symbol", "biotype", "median_tx_length"]],
        on="ensembl_id",
        how="left",
    )
    df["gene_symbol"] = df["gene_symbol"].fillna(df["ensembl_id"])
    df["is_deg"] = (df["padj"].fillna(1.0) < PADJ_THRESH) & (
        df["log2FoldChange"].fillna(0.0).abs() >= LFC_THRESH
    )
    df["direction"] = np.where(
        ~df["is_deg"],
        "not_sig",
        np.where(df["log2FoldChange"] > 0, "up", "down"),
    )
    df = df.sort_values(["padj", "pvalue"], na_position="last").reset_index(drop=True)
    return df


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    meta_all = pd.read_csv(PROC_DIR / "metadata_all12.csv")
    meta_qc11 = pd.read_csv(PROC_DIR / "metadata_qc11.csv")
    gene_map = pd.read_csv(PROC_DIR / "ensembl_to_symbol.csv")

    counts_all12 = pd.read_csv(PROC_DIR / "counts_no_len_corr_all12.csv", index_col=0)
    counts_qc11 = pd.read_csv(PROC_DIR / "counts_no_len_corr_qc11.csv", index_col=0)
    counts_def11 = pd.read_csv(PROC_DIR / "counts_default_len_corr_qc11.csv", index_col=0)

    print("[FIT] Model A: Naive All-12 (no_len_corr)...")
    res_a = run_deseq2(counts_all12, meta_all, gene_map, compute_shrinkage=False)
    print("[FIT] Model B: Forensic QC-Passed n=11 (no_len_corr + lfc_shrink)...")
    res_b = run_deseq2(counts_qc11, meta_qc11, gene_map, compute_shrinkage=True)
    print("[FIT] Model B-Default: Counterfactual n=11 (default length correction)...")
    res_b_def = run_deseq2(counts_def11, meta_qc11, gene_map, compute_shrinkage=False)

    res_a.to_csv(TABLES_DIR / "deseq2_naive_n12_results.csv", index=False)
    res_b.to_csv(TABLES_DIR / "deseq2_qc_n11_results.csv", index=False)
    res_b_def.to_csv(TABLES_DIR / "deseq2_default_lencorr_n11_results.csv", index=False)

    # Compare Model A vs Model B
    degs_a = set(res_a.loc[res_a["is_deg"], "ensembl_id"])
    degs_b = set(res_b.loc[res_b["is_deg"], "ensembl_id"])
    degs_def = set(res_b_def.loc[res_b_def["is_deg"], "ensembl_id"])

    shared_ab = degs_a & degs_b
    rescued_b = degs_b - degs_a
    pruned_a = degs_a - degs_b
    union_ab = degs_a | degs_b
    jaccard_ab = len(shared_ab) / len(union_ab) if union_ab else 0.0

    # Distinguish true padj rescue vs threshold-boundary |log2FC| shifts (AGENTS.md Rule #4)
    idx_a = res_a.set_index("ensembl_id")
    idx_b = res_b.set_index("ensembl_id")
    rescued_padj_cross = sum(
        1 for g in rescued_b if g not in idx_a.index or float(idx_a.loc[g, "padj"] if pd.notna(idx_a.loc[g, "padj"]) else 1.0) >= PADJ_THRESH
    )
    rescued_lfc_shift = len(rescued_b) - rescued_padj_cross
    pruned_padj_lost = sum(
        1 for g in pruned_a if g not in idx_b.index or float(idx_b.loc[g, "padj"] if pd.notna(idx_b.loc[g, "padj"]) else 1.0) >= PADJ_THRESH
    )
    pruned_lfc_shift = len(pruned_a) - pruned_padj_lost

    common_ab = idx_a.index.intersection(idx_b.index)
    lfc_a_vec = idx_a.loc[common_ab, "log2FoldChange"].fillna(0.0).values
    lfc_b_vec = idx_b.loc[common_ab, "log2FoldChange"].fillna(0.0).values
    pearson_ab, _ = stats.pearsonr(lfc_a_vec, lfc_b_vec)
    spearman_ab, _ = stats.spearmanr(lfc_a_vec, lfc_b_vec)

    # Model B vs Model B-Default
    shared_b_def = degs_b & degs_def
    union_b_def = degs_b | degs_def
    jaccard_b_def = len(shared_b_def) / len(union_b_def) if union_b_def else 0.0

    comp_rows = [
        {
            "model": "Model A (Naive, n=12, noLenCorr)",
            "n_samples": 12,
            "n_genes_tested": int(len(res_a)),
            "n_degs_total": int(len(degs_a)),
            "n_up": int((res_a["direction"] == "up").sum()),
            "n_down": int((res_a["direction"] == "down").sum()),
            "n_shrunk_degs": None,
        },
        {
            "model": "Model B (QC-Passed, n=11, noLenCorr)",
            "n_samples": 11,
            "n_genes_tested": int(len(res_b)),
            "n_degs_total": int(len(degs_b)),
            "n_up": int((res_b["direction"] == "up").sum()),
            "n_down": int((res_b["direction"] == "down").sum()),
            "n_shrunk_degs": int(
                ((res_b["padj"].fillna(1.0) < PADJ_THRESH) & (res_b["log2FC_shrunk"].fillna(0.0).abs() >= LFC_THRESH)).sum()
            ),
        },
        {
            "model": "Model B-Default (QC-Passed, n=11, defaultLenCorr)",
            "n_samples": 11,
            "n_genes_tested": int(len(res_b_def)),
            "n_degs_total": int(len(degs_def)),
            "n_up": int((res_b_def["direction"] == "up").sum()),
            "n_down": int((res_b_def["direction"] == "down").sum()),
            "n_shrunk_degs": None,
        },
    ]
    pd.DataFrame(comp_rows).to_csv(TABLES_DIR / "model_comparison_summary.csv", index=False)

    # Top rescued / pruned genes
    rescued_df = res_b[res_b["ensembl_id"].isin(rescued_b)].sort_values("padj")
    pruned_df = res_a[res_a["ensembl_id"].isin(pruned_a)].sort_values("padj")
    top_rescued = rescued_df["gene_symbol"].head(8).tolist()
    top_pruned = pruned_df["gene_symbol"].head(8).tolist()

    # Track canonical HSF1 genes
    canon_rows = []
    for g in CANONICAL_HSF1:
        rb = res_b[res_b["gene_symbol"] == g]
        ra = res_a[res_a["gene_symbol"] == g]
        if not rb.empty:
            rbi = rb.iloc[0]
            rai = ra.iloc[0] if not ra.empty else None
            canon_rows.append(
                {
                    "gene_symbol": g,
                    "lfc_n12": round(float(rai["log2FoldChange"]), 3) if rai is not None else None,
                    "padj_n12": float(rai["padj"]) if (rai is not None and pd.notna(rai["padj"])) else None,
                    "lfc_n11": round(float(rbi["log2FoldChange"]), 3),
                    "lfc_n11_shrunk": round(float(rbi["log2FC_shrunk"]), 3),
                    "padj_n11": float(rbi["padj"]) if pd.notna(rbi["padj"]) else None,
                }
            )

    summary = {
        "thresholds": {"padj": PADJ_THRESH, "abs_log2fc": LFC_THRESH},
        "model_a_naive_n12": {
            "genes_tested": int(len(res_a)),
            "degs": int(len(degs_a)),
            "up": int((res_a["direction"] == "up").sum()),
            "down": int((res_a["direction"] == "down").sum()),
        },
        "model_b_qc_n11": {
            "genes_tested": int(len(res_b)),
            "degs": int(len(degs_b)),
            "up": int((res_b["direction"] == "up").sum()),
            "down": int((res_b["direction"] == "down").sum()),
            "shrunk_degs": comp_rows[1]["n_shrunk_degs"],
        },
        "model_b_default_lencorr_n11": {
            "genes_tested": int(len(res_b_def)),
            "degs": int(len(degs_def)),
            "up": int((res_b_def["direction"] == "up").sum()),
            "down": int((res_b_def["direction"] == "down").sum()),
        },
        "a_vs_b": {
            "shared_degs": int(len(shared_ab)),
            "rescued_in_b": int(len(rescued_b)),
            "rescued_padj_crossing": int(rescued_padj_cross),
            "rescued_lfc_boundary": int(rescued_lfc_shift),
            "pruned_from_a": int(len(pruned_a)),
            "pruned_padj_lost": int(pruned_padj_lost),
            "pruned_lfc_boundary": int(pruned_lfc_shift),
            "jaccard": round(float(jaccard_ab), 4),
            "net_deg_change_pct": round(100.0 * (len(degs_b) - len(degs_a)) / max(1, len(degs_a)), 1),
            "lfc_pearson_r": round(float(pearson_ab), 4),
            "lfc_spearman_rho": round(float(spearman_ab), 4),
            "top_rescued_genes": top_rescued,
            "top_pruned_genes": top_pruned,
        },
        "b_vs_default_lencorr": {
            "shared_degs": int(len(shared_b_def)),
            "only_no_len_corr": int(len(degs_b - degs_def)),
            "only_default_len_corr": int(len(degs_def - degs_b)),
            "jaccard": round(float(jaccard_b_def), 4),
        },
        "canonical_hsf1_panel": canon_rows,
    }
    (TABLES_DIR / "deseq2_comparison_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )

    # Render Figure 2: Side-by-side Volcano + LFC Recovery Scatter (pure editable vector SVG)
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial"],
            "font.size": 9,
            "svg.fonttype": "none",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#334155",
            "axes.linewidth": 0.9,
        }
    )
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.8), dpi=300)
    fig.patch.set_facecolor("white")

    CAP_Y = 85.0

    def plot_volcano(ax, df: pd.DataFrame, title: str, label_genes: list[str]) -> None:
        dfp = df.copy()
        pvals = dfp["padj"].fillna(1.0).clip(lower=1e-300)
        dfp["neglog10p"] = -np.log10(pvals)
        dfp["is_capped"] = dfp["neglog10p"] > CAP_Y
        dfp["y_plot"] = np.minimum(dfp["neglog10p"], CAP_Y)

        ns = dfp[dfp["direction"] == "not_sig"]
        up = dfp[(dfp["direction"] == "up") & (~dfp["is_capped"])]
        up_cap = dfp[(dfp["direction"] == "up") & (dfp["is_capped"])]
        dn = dfp[(dfp["direction"] == "down") & (~dfp["is_capped"])]
        dn_cap = dfp[(dfp["direction"] == "down") & (dfp["is_capped"])]

        ax.scatter(ns["log2FoldChange"], ns["y_plot"], s=8, c=COL_NS, alpha=0.55)
        ax.scatter(dn["log2FoldChange"], dn["y_plot"], s=16, c=COL_DOWN, alpha=0.88, label=f"Down ({int((dfp['direction']=='down').sum())})")
        ax.scatter(up["log2FoldChange"], up["y_plot"], s=16, c=COL_UP, alpha=0.88, label=f"Up ({int((dfp['direction']=='up').sum())})")
        if not up_cap.empty:
            ax.scatter(up_cap["log2FoldChange"], up_cap["y_plot"], s=42, marker="^", c=COL_UP, edgecolor="#1E293B", lw=0.6, zorder=4)
        if not dn_cap.empty:
            ax.scatter(dn_cap["log2FoldChange"], dn_cap["y_plot"], s=42, marker="^", c=COL_DOWN, edgecolor="#1E293B", lw=0.6, zorder=4)

        ax.axvline(-LFC_THRESH, color="#64748B", ls="--", lw=0.9)
        ax.axvline(LFC_THRESH, color="#64748B", ls="--", lw=0.9)
        ax.axhline(-np.log10(PADJ_THRESH), color="#64748B", ls="--", lw=0.9)
        ax.axhline(CAP_Y, color="#94A3B8", ls=":", lw=0.9)
        ax.text(
            0.98, 0.915, f"▲ capped at {int(CAP_Y)}",
            transform=ax.transAxes, ha="right", fontsize=7.0, color="#475569",
        )

        texts = []
        sub_lbl = (
            dfp[dfp["gene_symbol"].isin(label_genes) & dfp["is_deg"]]
            .drop_duplicates("gene_symbol")
            .head(9)
        )
        for _, r in sub_lbl.iterrows():
            texts.append(
                ax.text(
                    r["log2FoldChange"],
                    float(r["y_plot"]),
                    str(r["gene_symbol"]),
                    fontsize=7.3,
                    fontweight="bold",
                    color="#1E293B",
                )
            )
        if texts:
            adjust_text(
                texts,
                ax=ax,
                expand=(1.2, 1.35),
                force_text=(0.45, 0.65),
                arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.55),
            )
        ax.set_xlim(-4.8, 9.2)
        ax.set_ylim(-2, 96)
        ax.set_xlabel("log₂FoldChange (dox vs. DMSO)")
        ax.set_ylabel("−log₁₀(BH adjusted p-value)")
        ax.set_title(title, fontweight="bold", loc="left", fontsize=10.2, pad=8)
        ax.legend(
            frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", framealpha=0.95,
            fontsize=8.0, loc="upper left",
        )

    label_a = ["HSP90AA1", "HSPA1A", "HSPH1", "HSPB1", "DNAJB1", "BAG3", "SERPINH1", "HSPA1B"]
    label_b = ["HSP90AA1", "HSPA1A", "HSPH1", "HSPB1", "DNAJB1", "BAG3", "SERPINH1", "FKBP4", "PLOD1"]
    plot_volcano(
        axes[0],
        res_a,
        f"A. Model A — Naive All-12 ({len(degs_a)} DEGs)",
        label_a,
    )
    plot_volcano(
        axes[1],
        res_b,
        f"B. Model B — QC-Passed n=11 ({len(degs_b)} DEGs)",
        label_b,
    )

    # Panel C: Effect-size shift Model A -> Model B (pure vector, zero rasterization)
    axc = axes[2]
    comp_df = pd.DataFrame(
        {
            "ensembl_id": common_ab,
            "lfc_a": lfc_a_vec,
            "lfc_b": lfc_b_vec,
            "symbol": idx_b.loc[common_ab, "gene_symbol"].values,
        }
    )
    comp_df["status"] = "Other"
    comp_df.loc[comp_df["ensembl_id"].isin(shared_ab), "status"] = "Shared"
    comp_df.loc[comp_df["ensembl_id"].isin(rescued_b), "status"] = "Rescued (n=11)"
    comp_df.loc[comp_df["ensembl_id"].isin(pruned_a), "status"] = "Naive-only"

    for st, col, sz, alp in [
        ("Other", "#DCE3EB", 7, 0.55),
        ("Shared", "#475569", 18, 0.85),
        ("Naive-only", COL_OUTLIER, 28, 0.92),
        ("Rescued (n=11)", COL_TEAL, 30, 0.95),
    ]:
        sub = comp_df[comp_df["status"] == st]
        axc.scatter(sub["lfc_a"], sub["lfc_b"], s=sz, c=col, alpha=alp, label=f"{st} ({len(sub)})")
    axc.plot([-4.8, 6.5], [-4.8, 6.5], color="#1E293B", ls="--", lw=1.0)
    axc.set_xlim(-4.8, 6.5)
    axc.set_ylim(-4.8, 6.5)
    axc.set_xlabel("Model A log₂FC (n = 12, incl. DMSO_1)")
    axc.set_ylabel("Model B log₂FC (n = 11, DMSO_1 excluded)")
    axc.set_title("C. Outlier-Exclusion Effect-Size Rescue", fontweight="bold", loc="left", fontsize=10.2, pad=8)
    axc.legend(
        frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", framealpha=0.95,
        fontsize=7.8, loc="upper left",
    )
    axc.text(
        0.54, 0.05,
        f"Pearson r = {pearson_ab:.4f}\nSpearman ρ = {spearman_ab:.4f}\nJaccard = {jaccard_ab:.3f}",
        transform=axc.transAxes,
        fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", alpha=0.95, edgecolor="#CBD5E1"),
    )

    fig.suptitle(
        "GSE280707 PyDESeq2 Differential Expression: Naive All-12 vs. Forensic QC-Passed n = 11 (dox vs. DMSO)",
        fontsize=12.6,
        fontweight="bold",
        y=0.985,
    )
    fig.subplots_adjust(left=0.048, right=0.98, top=0.87, bottom=0.12, wspace=0.26)
    fig.savefig(FIG_DIR / "fig2_naive_vs_qc_volcano.png", dpi=300)
    fig.savefig(FIG_DIR / "fig2_naive_vs_qc_volcano.svg")
    plt.close(fig)

    # Render Figure 3: Clustered Z-score Heatmap of Top 35 Model B DEGs across ALL 12 libraries
    top35 = res_b[res_b["is_deg"]].head(35).copy()
    totals_12 = counts_all12.sum(axis=0)
    lcpm_12 = np.log2(counts_all12.div(totals_12, axis=1) * 1e6 + 1.0)
    heat_ids = [g for g in top35["ensembl_id"] if g in lcpm_12.index]
    heat_mat = lcpm_12.loc[heat_ids].copy()
    heat_mat.index = top35.set_index("ensembl_id").loc[heat_ids, "gene_symbol"].values
    heat_mat = heat_mat.loc[~heat_mat.index.duplicated(keep="first")]
    z_mat = heat_mat.sub(heat_mat.mean(axis=1), axis=0).div(heat_mat.std(axis=1).replace(0, 1), axis=0)
    z_mat = z_mat.clip(-2.5, 2.5)

    meta_idx12 = meta_all.set_index("sample_id").loc[z_mat.columns]
    col_colors = [
        COL_OUTLIER if sid == "par-cHSF1_37_DMSO_1" else (COL_UP if c == "dox" else COL_DOWN)
        for sid, c in zip(z_mat.columns, meta_idx12["condition"])
    ]
    short_cols = [
        sid.replace("par-cHSF1_37_", "") + (" [EXCL]" if sid == "par-cHSF1_37_DMSO_1" else "")
        for sid in z_mat.columns
    ]
    z_mat_disp = z_mat.copy()
    z_mat_disp.columns = short_cols

    g = sns.clustermap(
        z_mat_disp,
        cmap="RdBu_r",
        center=0,
        vmin=-2.5,
        vmax=2.5,
        col_colors=col_colors,
        row_cluster=True,
        col_cluster=True,
        linewidths=0.4,
        linecolor="#F8FAFC",
        figsize=(11.4, 10.8),
        dendrogram_ratio=(0.13, 0.13),
        colors_ratio=0.03,
        cbar_pos=(0.015, 0.875, 0.022, 0.09),
        cbar_kws={"label": "Row Z-score\nlog₂(CPM+1)"},
        xticklabels=True,
        yticklabels=True,
    )
    g.ax_heatmap.set_xticklabels(g.ax_heatmap.get_xticklabels(), rotation=38, ha="right", fontsize=8.5)
    g.ax_heatmap.set_yticklabels(g.ax_heatmap.get_yticklabels(), fontsize=8.0)
    g.fig.suptitle(
        "Top 35 Model B DEGs (n = 11 QC) Displayed Across All 12 Libraries — Exposing DMSO_1 Pre-Activation",
        fontsize=11.6,
        fontweight="bold",
        y=1.03,
    )
    from matplotlib.patches import Patch
    legend_handles = [
        Patch(facecolor=COL_DOWN, label="DMSO clean (n=5)"),
        Patch(facecolor=COL_OUTLIER, label="DMSO_1 excluded (included: 0)"),
        Patch(facecolor=COL_UP, label="dox treated (n=6)"),
    ]
    g.ax_col_dendrogram.legend(
        handles=legend_handles,
        loc="center",
        ncol=3,
        bbox_to_anchor=(0.5, 1.18),
        frameon=False,
        fontsize=9.0,
    )
    g.fig.savefig(FIG_DIR / "fig3_top_hsf1_degs_heatmap.png", dpi=300, bbox_inches="tight")
    g.fig.savefig(FIG_DIR / "fig3_top_hsf1_degs_heatmap.svg", bbox_inches="tight")
    plt.close(g.fig)

    print(
        f"[DONE] Stage 03 complete | Model A={len(degs_a)} DEGs | "
        f"Model B={len(degs_b)} DEGs (shrunk={comp_rows[1]['n_shrunk_degs']}) | "
        f"Rescued={len(rescued_b)} | Pruned={len(pruned_a)} | "
        f"Model B-Def={len(degs_def)} | Jaccard(A,B)={jaccard_ab:.4f}"
    )


if __name__ == "__main__":
    main()
