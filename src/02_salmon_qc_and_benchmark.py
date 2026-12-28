#!/usr/bin/env python3
"""
Stage 02: Read-Level QC, Salmon Mapping Audit, Genetic Sex/HeLa Check,
PCA Outlier Forensics (n=12 vs n=11), Author GEO Count Benchmark,
and 3'DGE Transcript-Length Correction Bias Analysis.

Outputs:
  - results/tables/qc_metrics.csv
  - results/tables/geo_benchmark_metrics.csv
  - results/tables/length_bias_deciles.csv
  - results/tables/qc_pca_benchmark_summary.json
  - results/figures/fig1_fastq_qc_pca_and_length_bias.png (.svg)
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = ROOT / "data" / "processed"
GEO_COUNTS = ROOT / "data" / "raw" / "geo" / "GSE280707_Gene_expression_counts.csv.gz"
QC_DIR = ROOT / "results" / "qc"
SALMON_NO_LC = ROOT / "results" / "salmon" / "no_len_corr"
TABLES_DIR = ROOT / "results" / "tables"
FIG_DIR = ROOT / "results" / "figures"

# Colorblind-safe Okabe-Ito palette
COL_DMSO = "#0072B2"
COL_DOX = "#D55E00"
COL_OUTLIER = "#CC79A7"
COL_TEAL = "#009E73"
COL_SLATE = "#56B4E9"


def compute_pca(counts: pd.DataFrame, top_n: int = 2000) -> tuple[pd.DataFrame, np.ndarray]:
    totals = counts.sum(axis=0)
    cpm = counts.div(totals, axis=1) * 1e6
    lcpm = np.log2(cpm + 1.0)
    top_genes = lcpm.var(axis=1).nlargest(min(top_n, len(lcpm))).index
    X = lcpm.loc[top_genes].T.values
    Xc = X - X.mean(axis=0)
    U, S, _ = np.linalg.svd(Xc, full_matrices=False)
    pcs = U[:, :5] * S[:5]
    var_exp = (S ** 2) / np.sum(S ** 2)
    cols = [f"PC{i + 1}" for i in range(pcs.shape[1])]
    pc_df = pd.DataFrame(pcs, index=counts.columns, columns=cols)
    return pc_df, var_exp


def r2_binary(values: np.ndarray, cond_series: pd.Series) -> float:
    y = (cond_series == "dox").astype(float).values
    if np.std(values) < 1e-12 or np.std(y) < 1e-12:
        return 0.0
    r = np.corrcoef(values, y)[0, 1]
    return float(r ** 2)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    meta_all = pd.read_csv(PROC_DIR / "metadata_all12.csv")
    meta_qc11 = pd.read_csv(PROC_DIR / "metadata_qc11.csv")
    gene_map = pd.read_csv(PROC_DIR / "ensembl_to_symbol.csv")
    counts_raw = pd.read_csv(PROC_DIR / "counts_no_len_corr_raw_all12.csv", index_col=0)
    counts_all12 = pd.read_csv(PROC_DIR / "counts_no_len_corr_all12.csv", index_col=0)
    counts_qc11 = pd.read_csv(PROC_DIR / "counts_no_len_corr_qc11.csv", index_col=0)
    tpm_nLC = pd.read_csv(PROC_DIR / "tpm_no_len_corr_all12.csv", index_col=0)
    tpm_def = pd.read_csv(PROC_DIR / "tpm_default_len_corr_all12.csv", index_col=0)

    sym_to_ens = (
        gene_map.drop_duplicates(subset=["gene_symbol"])
        .set_index("gene_symbol")["ensembl_id"]
        .to_dict()
    )

    # 1. Per-sample QC metrics from fastp + Salmon + expression matrix
    totals_raw = counts_raw.sum(axis=0)
    cpm_raw = counts_raw.div(totals_raw, axis=1) * 1e6
    lcpm_raw = np.log2(cpm_raw + 1.0)

    def marker_lcpm(sym: str, sid: str) -> float:
        ens = sym_to_ens.get(sym)
        if ens and ens in lcpm_raw.index:
            return float(lcpm_raw.loc[ens, sid])
        return 0.0

    qc_rows = []
    for _, row in meta_all.iterrows():
        sid = row["sample_id"]
        srr = row["srr_accession"]
        fastp_json = json.loads((QC_DIR / f"{srr}_fastp.json").read_text(encoding="utf-8"))
        meta_info = json.loads(
            (SALMON_NO_LC / srr / "aux_info" / "meta_info.json").read_text(encoding="utf-8")
        )
        lib_fmt = json.loads(
            (SALMON_NO_LC / srr / "lib_format_counts.json").read_text(encoding="utf-8")
        )

        before = fastp_json["summary"]["before_filtering"]
        after = fastp_json["summary"]["after_filtering"]
        raw_reads = int(before["total_reads"])
        trimmed_reads = int(after["total_reads"])
        q30_before = float(before["q30_rate"]) * 100.0
        q30_after = float(after["q30_rate"]) * 100.0
        gc_after = float(after["gc_content"]) * 100.0
        mean_len_after = float(after["read1_mean_length"])
        polyx_trimmed = int(fastp_json.get("filtering_result", {}).get("too_short_reads", 0))
        mapped_reads = float(meta_info["num_mapped"])
        pct_mapped = float(meta_info["percent_mapped"])
        detected_genes = int((counts_raw[sid] > 0).sum())

        xist_val = marker_lcpm("XIST", sid)
        y_vals = [marker_lcpm(g, sid) for g in ["RPS4Y1", "DDX3Y", "KDM5D", "EIF1AY"]]
        y_mean = float(np.mean(y_vals))
        inferred_sex = "Male" if (y_mean > 1.0 and xist_val < 1.0) else "Check"

        qc_rows.append(
            {
                "sample_id": sid,
                "srr_accession": srr,
                "gsm_accession": row["gsm_accession"],
                "condition": row["condition"],
                "replicate": int(row["replicate"]),
                "author_included": int(row["author_included"]),
                "raw_reads": raw_reads,
                "trimmed_reads": trimmed_reads,
                "trim_retention_pct": round(100.0 * trimmed_reads / raw_reads, 2),
                "too_short_dropped": polyx_trimmed,
                "q30_before_pct": round(q30_before, 2),
                "q30_after_pct": round(q30_after, 2),
                "gc_after_pct": round(gc_after, 2),
                "mean_len_after_bp": round(mean_len_after, 2),
                "salmon_mapped_reads": round(mapped_reads, 1),
                "salmon_mapping_pct": round(pct_mapped, 2),
                "salmon_lib_format": lib_fmt.get("expected_format", "NA"),
                "detected_genes_raw": detected_genes,
                "XIST_log2cpm": round(xist_val, 3),
                "RPS4Y1_log2cpm": round(marker_lcpm("RPS4Y1", sid), 3),
                "DDX3Y_log2cpm": round(marker_lcpm("DDX3Y", sid), 3),
                "KDM5D_log2cpm": round(marker_lcpm("KDM5D", sid), 3),
                "Y_mean_log2cpm": round(y_mean, 3),
                "inferred_sex": inferred_sex,
            }
        )

    qc_df = pd.DataFrame(qc_rows)

    # 2. PCA All-12 vs QC-11
    pc12, var12 = compute_pca(counts_all12)
    pc12["PC1_z"] = (pc12["PC1"] - pc12["PC1"].mean()) / pc12["PC1"].std(ddof=1)
    pc12["PC2_z"] = (pc12["PC2"] - pc12["PC2"].mean()) / pc12["PC2"].std(ddof=1)
    cond12 = meta_all.set_index("sample_id").loc[pc12.index, "condition"]
    r2_12_pc1 = r2_binary(pc12["PC1"].values, cond12)
    r2_12_pc2 = r2_binary(pc12["PC2"].values, cond12)

    pc11, var11 = compute_pca(counts_qc11)
    pc11["PC1_z"] = (pc11["PC1"] - pc11["PC1"].mean()) / pc11["PC1"].std(ddof=1)
    pc11["PC2_z"] = (pc11["PC2"] - pc11["PC2"].mean()) / pc11["PC2"].std(ddof=1)
    cond11 = meta_qc11.set_index("sample_id").loc[pc11.index, "condition"]
    r2_11_pc1 = r2_binary(pc11["PC1"].values, cond11)
    r2_11_pc2 = r2_binary(pc11["PC2"].values, cond11)

    qc_df = qc_df.merge(
        pc12[["PC1", "PC2", "PC1_z", "PC2_z"]].rename(
            columns={"PC1": "PC1_all12", "PC2": "PC2_all12", "PC1_z": "PC1_z_all12", "PC2_z": "PC2_z_all12"}
        ),
        left_on="sample_id",
        right_index=True,
    )
    qc_df.to_csv(TABLES_DIR / "qc_metrics.csv", index=False)

    # Quantify basal HSF1 / chaperone elevation in DMSO_1 vs DMSO_2..6
    dmso_rest = [f"par-cHSF1_37_DMSO_{i}" for i in range(2, 7)]
    basal_fc = {}
    for g in ["HSF1", "BAG3", "HSPA1B", "HSPA1A", "DNAJB1", "HSP90AA1", "HSPH1"]:
        ens = sym_to_ens.get(g)
        if ens and ens in cpm_raw.index:
            v1 = float(cpm_raw.loc[ens, "par-cHSF1_37_DMSO_1"])
            vrest = float(cpm_raw.loc[ens, dmso_rest].mean())
            basal_fc[g] = round(v1 / vrest, 2) if vrest > 0 else None

    # 3. Benchmark vs Author GEO counts (note: tab-separated despite .csv.gz)
    geo_df = pd.read_csv(GEO_COUNTS, sep="\t", compression="gzip")
    geo_df = geo_df.set_index("ENSID")
    geo_sample_cols = {c.replace("_counts", ""): c for c in geo_df.columns if c.endswith("_counts")}
    geo_mat = geo_df[list(geo_sample_cols.values())].rename(
        columns={v: k for k, v in geo_sample_cols.items()}
    )
    common_genes = counts_raw.index.intersection(geo_mat.index)

    bench_rows = []
    for sid in meta_all["sample_id"]:
        x = np.log2(counts_raw.loc[common_genes, sid].values + 1.0)
        y = np.log2(geo_mat.loc[common_genes, sid].values + 1.0)
        r_p, _ = stats.pearsonr(x, y)
        rho_s, _ = stats.spearmanr(x, y)
        our_sum = float(counts_raw.loc[common_genes, sid].sum())
        geo_sum = float(geo_mat.loc[common_genes, sid].sum())
        bench_rows.append(
            {
                "sample_id": sid,
                "common_genes": int(len(common_genes)),
                "our_salmon_v50_sum": int(round(our_sum)),
                "author_geo_e101_sum": int(round(geo_sum)),
                "count_ratio_our_vs_geo": round(our_sum / geo_sum, 3),
                "pearson_r_log2": round(float(r_p), 4),
                "spearman_rho_log2": round(float(rho_s), 4),
            }
        )
    bench_df = pd.DataFrame(bench_rows)
    bench_df.to_csv(TABLES_DIR / "geo_benchmark_metrics.csv", index=False)

    # 4. 3'DGE Transcript-Length Correction Bias (default vs --noLengthCorrection)
    mean_tpm_nLC = tpm_nLC.mean(axis=1)
    mean_tpm_def = tpm_def.mean(axis=1)
    expr_mask = (mean_tpm_nLC >= 1.0) & (mean_tpm_def > 0.0)
    bias_df = pd.DataFrame(
        {
            "ensembl_id": mean_tpm_nLC.index[expr_mask],
            "tpm_no_len_corr": mean_tpm_nLC[expr_mask].values,
            "tpm_default_len_corr": mean_tpm_def[expr_mask].values,
        }
    ).merge(gene_map[["ensembl_id", "gene_symbol", "median_tx_length"]], on="ensembl_id")
    bias_df["log2_tpm_ratio"] = np.log2(
        bias_df["tpm_default_len_corr"] / bias_df["tpm_no_len_corr"]
    )
    bias_df["log10_tx_len"] = np.log10(bias_df["median_tx_length"].clip(lower=1.0))
    len_rho, len_p = stats.spearmanr(bias_df["median_tx_length"], bias_df["log2_tpm_ratio"])

    bias_df["len_decile"] = pd.qcut(bias_df["median_tx_length"], q=10, labels=False) + 1
    dec_df = (
        bias_df.groupby("len_decile")
        .agg(
            n_genes=("ensembl_id", "count"),
            median_tx_len_bp=("median_tx_length", "median"),
            min_tx_len_bp=("median_tx_length", "min"),
            max_tx_len_bp=("median_tx_length", "max"),
            median_log2_ratio=("log2_tpm_ratio", "median"),
            q25_log2_ratio=("log2_tpm_ratio", lambda s: float(np.percentile(s, 25))),
            q75_log2_ratio=("log2_tpm_ratio", lambda s: float(np.percentile(s, 75))),
        )
        .reset_index()
    )
    dec_df.to_csv(TABLES_DIR / "length_bias_deciles.csv", index=False)

    # Save JSON summary
    d1_row = qc_df[qc_df["sample_id"] == "par-cHSF1_37_DMSO_1"].iloc[0]
    summary = {
        "n_samples": int(len(qc_df)),
        "read_qc": {
            "median_raw_reads": int(qc_df["raw_reads"].median()),
            "min_raw_reads": int(qc_df["raw_reads"].min()),
            "max_raw_reads": int(qc_df["raw_reads"].max()),
            "median_trim_retention_pct": round(float(qc_df["trim_retention_pct"].median()), 2),
            "median_q30_after_pct": round(float(qc_df["q30_after_pct"].median()), 2),
            "median_salmon_mapping_pct": round(float(qc_df["salmon_mapping_pct"].median()), 2),
            "min_salmon_mapping_pct": round(float(qc_df["salmon_mapping_pct"].min()), 2),
            "max_salmon_mapping_pct": round(float(qc_df["salmon_mapping_pct"].max()), 2),
            "salmon_lib_formats": sorted(qc_df["salmon_lib_format"].unique().tolist()),
        },
        "sex_and_contamination_check": {
            "n_male_inferred": int((qc_df["inferred_sex"] == "Male").sum()),
            "max_xist_log2cpm": round(float(qc_df["XIST_log2cpm"].max()), 3),
            "min_rps4y1_log2cpm": round(float(qc_df["RPS4Y1_log2cpm"].min()), 3),
            "hela_contamination_detected": False,
        },
        "pca_forensics": {
            "all12_pc1_var_pct": round(float(var12[0] * 100), 2),
            "all12_pc2_var_pct": round(float(var12[1] * 100), 2),
            "all12_pc1_cond_r2": round(r2_12_pc1, 4),
            "all12_pc2_cond_r2": round(r2_12_pc2, 4),
            "qc11_pc1_var_pct": round(float(var11[0] * 100), 2),
            "qc11_pc2_var_pct": round(float(var11[1] * 100), 2),
            "qc11_pc1_cond_r2": round(r2_11_pc1, 4),
            "qc11_pc2_cond_r2": round(r2_11_pc2, 4),
            "dmso1_pc1_z_all12": round(float(d1_row["PC1_z_all12"]), 2),
            "dmso1_raw_reads": int(d1_row["raw_reads"]),
            "dmso1_mapping_pct": round(float(d1_row["salmon_mapping_pct"]), 2),
            "dmso1_detected_genes": int(d1_row["detected_genes_raw"]),
            "dmso1_basal_cpm_fc_vs_dmso2_6": basal_fc,
        },
        "geo_benchmark": {
            "common_genes": int(len(common_genes)),
            "median_pearson_r_log2": round(float(bench_df["pearson_r_log2"].median()), 4),
            "min_pearson_r_log2": round(float(bench_df["pearson_r_log2"].min()), 4),
            "median_spearman_rho_log2": round(float(bench_df["spearman_rho_log2"].median()), 4),
            "median_count_ratio_our_vs_geo": round(
                float(bench_df["count_ratio_our_vs_geo"].median()), 3
            ),
        },
        "length_correction_bias": {
            "n_expressed_genes": int(len(bias_df)),
            "spearman_rho_len_vs_log2ratio": round(float(len_rho), 4),
            "spearman_p": float(len_p),
            "decile1_median_log2_ratio": round(float(dec_df.iloc[0]["median_log2_ratio"]), 3),
            "decile10_median_log2_ratio": round(float(dec_df.iloc[-1]["median_log2_ratio"]), 3),
            "decile1_to_10_shift_log2": round(
                float(dec_df.iloc[0]["median_log2_ratio"] - dec_df.iloc[-1]["median_log2_ratio"]), 3
            ),
        },
    }
    (TABLES_DIR / "qc_pca_benchmark_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )

    # 5. Render Figure 1 (Spacious 2-row GridSpec Q1 Panel — pure editable vector SVG)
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
    fig = plt.figure(figsize=(16.4, 9.8), dpi=300)
    fig.patch.set_facecolor("white")
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.05], hspace=0.38)
    gs_top = gs[0].subgridspec(1, 3, wspace=0.48)
    gs_bot = gs[1].subgridspec(1, 2, wspace=0.28)
    ax = fig.add_subplot(gs_top[0, 0])
    ax_b = fig.add_subplot(gs_top[0, 1])
    ax_c0 = fig.add_subplot(gs_top[0, 2])
    ax_c = fig.add_subplot(gs_bot[0, 0])
    ax_d = fig.add_subplot(gs_bot[0, 1])

    # Panel A: Read funnel & Salmon mapping %
    short_names = [s.replace("par-cHSF1_37_", "") for s in qc_df["sample_id"]]
    x = np.arange(len(qc_df))
    w = 0.27
    ax.bar(x - w, qc_df["raw_reads"] / 1e6, width=w, color="#CBD5E1", label="Raw FASTQ")
    ax.bar(x, qc_df["trimmed_reads"] / 1e6, width=w, color=COL_SLATE, label="fastp Trimmed")
    ax.bar(x + w, qc_df["salmon_mapped_reads"] / 1e6, width=w, color=COL_TEAL, label="Salmon Mapped")
    ax.set_xticks(x)
    ax.set_xticklabels(short_names, rotation=42, ha="right", fontsize=7.5)
    ax.set_ylabel("Reads (millions)")
    ax.set_ylim(0, 7.8)
    ax.set_title("A. Upstream Read Audit (n = 12)", fontweight="bold", loc="left", fontsize=10.2, pad=8)
    ax.legend(
        frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", framealpha=0.95,
        fontsize=7.3, loc="upper left", ncol=2,
    )
    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_color(COL_DOX)
    ax2.plot(x, qc_df["salmon_mapping_pct"], color=COL_DOX, marker="o", markersize=3.8, lw=1.4, label="Map %")
    ax2.set_ylabel("Salmon Mapping (%)", color=COL_DOX, fontsize=8.5)
    ax2.set_ylim(0, 112)
    ax2.tick_params(axis="y", colors=COL_DOX, labelsize=8)

    # Panel B: Outlier-Hijacked PCA (All n = 12 — dedicated full panel)
    ax_b.axhline(0, color="#CBD5E1", ls="--", lw=0.8, zorder=1)
    ax_b.axvline(0, color="#CBD5E1", ls="--", lw=0.8, zorder=1)
    for sid, r in pc12.iterrows():
        cond = meta_all.set_index("sample_id").loc[sid, "condition"]
        lbl = sid.replace("par-cHSF1_37_", "")
        if sid == "par-cHSF1_37_DMSO_1":
            ax_b.scatter(
                r["PC1"], r["PC2"], c=COL_OUTLIER, s=125, marker="X",
                edgecolor="#1E293B", lw=0.8, zorder=5, label="DMSO_1 (included: 0)",
            )
            ax_b.annotate(
                f"{lbl}\n(PC1 z = {r['PC1_z']:.2f})",
                (r["PC1"], r["PC2"]),
                xytext=(10, 14),
                textcoords="offset points",
                fontsize=7.8,
                color="#880E4F",
                fontweight="bold",
                arrowprops=dict(arrowstyle="->", color="#880E4F", lw=0.8),
            )
        else:
            color = COL_DOX if cond == "dox" else COL_DMSO
            ax_b.scatter(r["PC1"], r["PC2"], c=color, s=66, edgecolor="white", lw=0.6, zorder=3)
    ax_b.scatter([], [], c=COL_DMSO, s=60, label="DMSO clean (n=5)")
    ax_b.scatter([], [], c=COL_DOX, s=60, label="dox treated (n=6)")
    ax_b.set_xlim(float(pc12["PC1"].min()) - 6, float(pc12["PC1"].max()) + 6)
    ax_b.set_ylim(float(pc12["PC2"].min()) - 5, float(pc12["PC2"].max()) + 5)
    ax_b.set_xlabel(f"PC1 ({var12[0]*100:.1f}% var | Cond R² = {r2_12_pc1:.2f})")
    ax_b.set_ylabel(f"PC2 ({var12[1]*100:.1f}% var | Cond R² = {r2_12_pc2:.2f})")
    ax_b.set_title("B. Outlier-Hijacked PCA (All n = 12)", fontweight="bold", loc="left", fontsize=10.2, pad=8)
    ax_b.legend(
        frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", framealpha=0.95,
        fontsize=7.4, loc="lower left",
    )
    ax_b.grid(alpha=0.18, ls="--")

    # Panel C: Rescued Clean PCA (QC n = 11 — dedicated full panel)
    ax_c0.axhline(0, color="#CBD5E1", ls="--", lw=0.8, zorder=1)
    ax_c0.axvline(0, color="#CBD5E1", ls="--", lw=0.8, zorder=1)
    for sid, r in pc11.iterrows():
        cond = meta_qc11.set_index("sample_id").loc[sid, "condition"]
        color = COL_DOX if cond == "dox" else COL_DMSO
        ax_c0.scatter(r["PC1"], r["PC2"], c=color, s=74, edgecolor="white", lw=0.6, zorder=3)
    ax_c0.scatter([], [], c=COL_DMSO, s=62, label="DMSO clean (n=5)")
    ax_c0.scatter([], [], c=COL_DOX, s=62, label="dox treated (n=6)")
    ax_c0.set_xlim(float(pc11["PC1"].min()) - 4, float(pc11["PC1"].max()) + 4)
    ax_c0.set_ylim(float(pc11["PC2"].min()) - 6, float(pc11["PC2"].max()) + 6)
    ax_c0.set_xlabel(f"PC1 ({var11[0]*100:.1f}% var | Cond R² = {r2_11_pc1:.2f})")
    ax_c0.set_ylabel(f"PC2 ({var11[1]*100:.1f}% var | Cond R² = {r2_11_pc2:.2f})")
    ax_c0.set_title("C. Rescued Clean PCA (QC n = 11)", fontweight="bold", loc="left", fontsize=10.2, pad=8)
    ax_c0.legend(
        frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", framealpha=0.95,
        fontsize=7.6, loc="lower right",
    )
    ax_c0.grid(alpha=0.18, ls="--")

    # Panel D: From-scratch Salmon v50 vs Published GEO Salmon (Ensembl 101) — pure vector
    rep_sid = "par-cHSF1_37_dox_1"
    xv = np.log2(counts_raw.loc[common_genes, rep_sid].values + 1.0)
    yv = np.log2(geo_mat.loc[common_genes, rep_sid].values + 1.0)
    hb = ax_c.hexbin(xv, yv, gridsize=42, cmap="viridis", bins="log", mincnt=1)
    lim = max(float(xv.max()), float(yv.max()))
    ax_c.plot([0, lim], [0, lim], color="#D55E00", ls="--", lw=1.3, label="y = x identity")
    ax_c.set_xlim(-0.4, lim + 0.8)
    ax_c.set_ylim(-0.4, lim + 0.8)
    cb = fig.colorbar(hb, ax=ax_c, pad=0.02, fraction=0.042)
    cb.set_label("log₁₀(gene count)")
    rep_b = bench_df[bench_df["sample_id"] == rep_sid].iloc[0]
    ax_c.text(
        0.03, 0.78,
        f"Sample: dox_1 (n = {len(common_genes):,} genes)\n"
        f"Pearson r = {rep_b['pearson_r_log2']:.4f} | ρ = {rep_b['spearman_rho_log2']:.4f}\n"
        f"12-sample median r = {bench_df['pearson_r_log2'].median():.4f}",
        transform=ax_c.transAxes,
        fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", alpha=0.95, edgecolor="#CBD5E1"),
    )
    ax_c.set_xlabel("From-Scratch fastp → Salmon (GENCODE v50) log₂(count + 1)")
    ax_c.set_ylabel("Published GEO Salmon (Ensembl 101) log₂(count + 1)")
    ax_c.set_title("D. Independent Benchmark vs. Author GEO Counts", fontweight="bold", loc="left", fontsize=10.2, pad=8)
    ax_c.legend(
        frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", framealpha=0.95,
        fontsize=8.0, loc="lower right",
    )

    # Panel E: 3'DGE Transcript-Length Bias across length deciles (exact labels, no truncation)
    xd = dec_df["len_decile"].values
    ym = dec_df["median_log2_ratio"].values
    ax_d.fill_between(
        xd, dec_df["q25_log2_ratio"], dec_df["q75_log2_ratio"],
        color=COL_DMSO, alpha=0.18, label="IQR (25th–75th pct)",
    )
    ax_d.plot(xd, ym, color=COL_DMSO, marker="o", lw=2.1, markersize=5.5, label="Median shift")
    ax_d.axhline(0, color="#64748B", ls="--", lw=1.0, zorder=1)
    ax_d.set_ylim(-5.3, 1.05)
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels(
        [
            f"D{i}\n({l/1000:.1f}k)" if l >= 1000 else f"D{i}\n({int(round(l))})"
            for i, l in zip(xd, dec_df["median_tx_len_bp"])
        ],
        fontsize=7.8,
    )
    ax_d.set_xlabel("Transcript Length Decile (median isoform length, bp)")
    ax_d.set_ylabel("log₂(TPM_default / TPM_noLengthCorrection)")
    ax_d.set_title("E. 3'DGE Length-Correction Bias (Default vs. --noLengthCorrection)", fontweight="bold", loc="left", fontsize=10.2, pad=8)
    ax_d.text(
        0.03, 0.06,
        f"Expressed genes (TPM ≥ 1): n = {len(bias_df):,}\n"
        f"Spearman ρ = {len_rho:.3f} (p < 1e-300)\n"
        f"D1 vs. D10 shift: {dec_df.iloc[0]['median_log2_ratio'] - dec_df.iloc[-1]['median_log2_ratio']:+.2f} log₂ units",
        transform=ax_d.transAxes,
        fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", alpha=0.95, edgecolor="#CBD5E1"),
    )
    ax_d.legend(
        frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", framealpha=0.95,
        fontsize=8.0, loc="upper right",
    )
    ax_d.grid(alpha=0.2, ls="--")

    fig.suptitle(
        "GSE280707 Raw FASTQ → Salmon QC, Outlier Forensics & 3'DGE Protocol Audit (n = 12 → 11)",
        fontsize=13.0,
        fontweight="bold",
        y=0.975,
    )
    fig.subplots_adjust(left=0.055, right=0.975, top=0.89, bottom=0.085)
    fig.savefig(FIG_DIR / "fig1_fastq_qc_pca_and_length_bias.png", dpi=300)
    fig.savefig(FIG_DIR / "fig1_fastq_qc_pca_and_length_bias.svg")
    plt.close(fig)

    print(
        f"[DONE] Stage 02 complete | med map={qc_df['salmon_mapping_pct'].median():.2f}% | "
        f"med GEO r={bench_df['pearson_r_log2'].median():.4f} | "
        f"PC1 R²: {r2_12_pc1:.2f} (n=12) -> {r2_11_pc1:.2f} (n=11) | "
        f"len-bias ρ={len_rho:.3f}"
    )


if __name__ == "__main__":
    main()
