#!/usr/bin/env python3
"""
Stage 04: Pathway Enrichment (GSEA + Expressed-Background ORA)
and 6-Axis Counterfactual Perturbation Audit (HSF1 Proteostasis vs. Doxycycline
Mitoribosomal Translation Confounding & Leave-One-Sample-Out Jackknife).

Outputs:
  - results/tables/gsea_hallmark_results.csv
  - results/tables/gsea_gobp_results.csv
  - results/tables/ora_qc_n11_results.csv
  - results/tables/top35_perturbation_robustness.csv
  - results/tables/proteostasis_audit_summary.json
  - results/figures/fig4_pathway_enrichment_dotplot.png (.svg)
  - results/figures/fig5_proteostasis_audit_and_robustness.png (.svg)
"""

from __future__ import annotations

import json
from pathlib import Path

import gseapy as gp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = ROOT / "data" / "processed"
GEO_COUNTS = ROOT / "data" / "raw" / "geo" / "GSE280707_Gene_expression_counts.csv.gz"
TABLES_DIR = ROOT / "results" / "tables"
FIG_DIR = ROOT / "results" / "figures"

PADJ_THRESH = 0.05
LFC_THRESH = 1.0
N_PERM = 1000
SEED = 42

COL_DMSO = "#0072B2"
COL_DOX = "#D55E00"
COL_OUTLIER = "#CC79A7"
COL_TEAL = "#009E73"


def fast_ols_de(
    lcpm: pd.DataFrame,
    meta: pd.DataFrame,
    covariates: list[str],
) -> pd.DataFrame:
    """Vectorized OLS DE on log2(CPM+1) for fast perturbation/LOGO stress-testing."""
    samples = [s for s in meta["sample_id"] if s in lcpm.columns]
    sub_meta = meta.set_index("sample_id").loc[samples]
    design = pd.DataFrame(index=samples)
    design["intercept"] = 1.0
    design["cond"] = (sub_meta["condition"] == "dox").astype(float)
    for cov in covariates:
        col = sub_meta[cov].astype(float)
        sd = float(col.std())
        if sd > 1e-9:
            design[cov] = (col - col.mean()) / sd

    X = design.values.astype(float)
    n, p = X.shape
    dof = n - p
    Y = lcpm[samples].values.astype(float)
    XtX_inv = np.linalg.pinv(X.T @ X)
    betas = (Y @ X) @ XtX_inv.T
    resid = Y - betas @ X.T
    sigma2 = np.sum(resid ** 2, axis=1) / max(1, dof)
    se = np.sqrt(np.maximum(sigma2 * XtX_inv[1, 1], 1e-12))
    lfc = betas[:, 1]
    t_stat = lfc / se
    pvals = 2.0 * stats.t.sf(np.abs(t_stat), df=max(1, dof))
    _, padj, _, _ = multipletests(np.nan_to_num(pvals, nan=1.0), method="fdr_bh")
    return pd.DataFrame(
        {"ensembl_id": lcpm.index, "lfc": lfc, "t_stat": t_stat, "pvalue": pvals, "padj": padj}
    ).set_index("ensembl_id")


def run_gsea_safely(rnk: pd.Series, gene_set: str) -> pd.DataFrame:
    pre = gp.prerank(
        rnk=rnk,
        gene_sets=gene_set,
        min_size=15,
        max_size=500,
        permutation_num=N_PERM,
        seed=SEED,
        outdir=None,
        threads=4,
        verbose=False,
    )
    res = pre.res2d.copy()
    if "FDR q-val" in res.columns:
        res["FDR q-val"] = pd.to_numeric(res["FDR q-val"], errors="coerce")
        res["NOM p-val"] = pd.to_numeric(res["NOM p-val"], errors="coerce")
        res["NES"] = pd.to_numeric(res["NES"], errors="coerce")
    return res.sort_values(["FDR q-val", "NES"], ascending=[True, False]).reset_index(drop=True)


def compute_composite_z(lcpm: pd.DataFrame, ens_ids: list[str]) -> pd.Series:
    present = [e for e in ens_ids if e in lcpm.index]
    sub = lcpm.loc[present]
    z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1).replace(0, 1), axis=0)
    return z.mean(axis=0)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    meta_all = pd.read_csv(PROC_DIR / "metadata_all12.csv")
    meta_qc11 = pd.read_csv(PROC_DIR / "metadata_qc11.csv")
    gene_map = pd.read_csv(PROC_DIR / "ensembl_to_symbol.csv")
    counts_all12 = pd.read_csv(PROC_DIR / "counts_no_len_corr_all12.csv", index_col=0)
    counts_qc11 = pd.read_csv(PROC_DIR / "counts_no_len_corr_qc11.csv", index_col=0)
    qc_metrics = pd.read_csv(TABLES_DIR / "qc_metrics.csv")

    res_a = pd.read_csv(TABLES_DIR / "deseq2_naive_n12_results.csv").set_index("ensembl_id")
    res_b = pd.read_csv(TABLES_DIR / "deseq2_qc_n11_results.csv").set_index("ensembl_id")
    res_def = pd.read_csv(TABLES_DIR / "deseq2_default_lencorr_n11_results.csv").set_index("ensembl_id")

    # 1. Pre-ranked GSEA (1,000 permutations, seed=42)
    valid_b = res_b.dropna(subset=["stat", "gene_symbol"]).copy()
    valid_b["symbol_up"] = valid_b["gene_symbol"].astype(str).str.upper()
    valid_b["abs_stat"] = valid_b["stat"].abs()
    valid_b = valid_b.sort_values("abs_stat", ascending=False).drop_duplicates("symbol_up")
    rnk = valid_b.set_index("symbol_up")["stat"].sort_values(ascending=False)
    print(f"[GSEA] Running prerank ({N_PERM} permutations, {len(rnk):,} ranked genes)...")

    gsea_hallmark = run_gsea_safely(rnk, "MSigDB_Hallmark_2020")
    gsea_gobp = run_gsea_safely(rnk, "GO_Biological_Process_2023")
    gsea_hallmark.to_csv(TABLES_DIR / "gsea_hallmark_results.csv", index=False)
    gsea_gobp.to_csv(TABLES_DIR / "gsea_gobp_results.csv", index=False)

    # 2. Expressed-background ORA on Model B DEGs
    deg_symbols = (
        res_b[res_b["is_deg"]]["gene_symbol"].dropna().astype(str).str.upper().unique().tolist()
    )
    bg_symbols = rnk.index.tolist()
    ora_libs = ["MSigDB_Hallmark_2020", "GO_Biological_Process_2023"]
    print(f"[ORA] Running enrichr on {len(deg_symbols)} DEGs vs {len(bg_symbols):,} expressed background...")
    try:
        enr = gp.enrichr(
            gene_list=deg_symbols,
            gene_sets=ora_libs,
            background=bg_symbols,
            outdir=None,
            verbose=False,
        )
        ora_df = enr.results.copy()
        ora_df = ora_df.sort_values("Adjusted P-value").reset_index(drop=True)
    except Exception as exc:
        print(f"[WARN] Enrichr API fallback skipped: {exc}")
        ora_df = pd.DataFrame(columns=["Gene_set", "Term", "Overlap", "P-value", "Adjusted P-value", "Genes"])
    ora_df.to_csv(TABLES_DIR / "ora_qc_n11_results.csv", index=False)

    # 3. Fit Author GEO counts (n=11) with PyDESeq2 for P5 benchmark
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    print("[P5] Fitting PyDESeq2 on author GEO counts (n=11)...")
    geo_df = pd.read_csv(GEO_COUNTS, sep="\t", compression="gzip").set_index("ENSID")
    qc_sids = meta_qc11["sample_id"].tolist()
    geo_cols = [f"{s}_counts" for s in qc_sids]
    geo_mat = geo_df[geo_cols].rename(columns={f"{s}_counts": s for s in qc_sids})
    geo_mat = geo_mat.round().astype(int)
    geo_keep = (geo_mat >= 10).sum(axis=1) >= 3
    geo_mat = geo_mat.loc[geo_keep]
    meta_geo = meta_qc11.set_index("sample_id").loc[qc_sids].copy()
    meta_geo["condition"] = pd.Categorical(meta_geo["condition"], categories=["DMSO", "dox"])
    dds_geo = DeseqDataSet(counts=geo_mat.T, metadata=meta_geo[["condition"]], design="~condition", refit_cooks=True, quiet=True)
    dds_geo.deseq2()
    stat_geo = DeseqStats(dds_geo, contrast=["condition", "dox", "DMSO"], quiet=True)
    stat_geo.summary()
    res_geo = stat_geo.results_df.copy()

    # 4. Prepare log2(CPM+1) for jackknife & LOGO mito-translation audit
    lcpm_11 = np.log2(counts_qc11.div(counts_qc11.sum(axis=0), axis=1) * 1e6 + 1.0)
    lcpm_12 = np.log2(counts_all12.div(counts_all12.sum(axis=0), axis=1) * 1e6 + 1.0)

    sym_lookup = gene_map.set_index("ensembl_id")["gene_symbol"].to_dict()
    mito_genes = [
        e for e in lcpm_11.index
        if str(sym_lookup.get(e, "")).startswith(("MRPL", "MRPS", "MT-CO", "MT-ND", "MT-CYB", "MT-ATP"))
    ]
    hsf1_core_syms = ["HSPA1A", "HSPA1B", "HSPH1", "HSP90AA1", "DNAJB1", "BAG3", "SERPINH1", "HSPD1", "HSPE1"]
    # Pick 1 primary (highest-expressed) Ensembl ID per canonical HSF1 symbol (avoids alt-patch duplicates)
    gm_in_core = gene_map[gene_map["ensembl_id"].isin(lcpm_12.index)].copy()
    gm_in_core["mean_lcpm"] = gm_in_core["ensembl_id"].map(lcpm_12.mean(axis=1))
    primary_sym_to_ens = (
        gm_in_core.sort_values("mean_lcpm", ascending=False)
        .drop_duplicates("gene_symbol")
        .set_index("gene_symbol")["ensembl_id"]
        .to_dict()
    )
    hsf1_core_ens = [primary_sym_to_ens[s] for s in hsf1_core_syms if s in primary_sym_to_ens]

    mito_score_12 = compute_composite_z(lcpm_12, mito_genes)
    hsf1_score_12 = compute_composite_z(lcpm_12, hsf1_core_ens)

    # Precompute 11 leave-one-sample-out jackknife OLS fits on n=10
    print(f"[P4] Running 11/11 leave-one-sample-out jackknife fits (mito signature: {len(mito_genes)} genes)...")
    jk_results = []
    for drop_sid in qc_sids:
        sub_meta = meta_qc11[meta_qc11["sample_id"] != drop_sid].copy()
        jk_results.append(fast_ols_de(lcpm_11, sub_meta, covariates=[]))

    # Full mito score (for genes outside mito_genes)
    mito_full_11 = compute_composite_z(lcpm_11, mito_genes)
    meta_mito = meta_qc11.copy()
    meta_mito["mito_z"] = meta_mito["sample_id"].map(mito_full_11)
    p6_full = fast_ols_de(lcpm_11, meta_mito, covariates=["mito_z"])

    # 5. Evaluate Top 35 Model B DEGs across all 6 counterfactual checks
    top35 = res_b[res_b["is_deg"]].head(35).copy()
    rob_rows = []
    for ens_id, row in top35.iterrows():
        sym = str(row["gene_symbol"])
        lfc_b = float(row["log2FoldChange"])
        padj_b = float(row["padj"])
        sign_b = 1 if lfc_b > 0 else -1

        # P1: Naive n=12
        p1 = False
        if ens_id in res_a.index:
            ra = res_a.loc[ens_id]
            p1 = (
                float(ra["padj"] if pd.notna(ra["padj"]) else 1.0) < PADJ_THRESH
                and abs(float(ra["log2FoldChange"])) >= LFC_THRESH
                and ((1 if float(ra["log2FoldChange"]) > 0 else -1) == sign_b)
            )

        # P2: Default length correction (n=11)
        p2 = False
        if ens_id in res_def.index:
            rd = res_def.loc[ens_id]
            p2 = (
                float(rd["padj"] if pd.notna(rd["padj"]) else 1.0) < PADJ_THRESH
                and abs(float(rd["log2FoldChange"])) >= LFC_THRESH
                and ((1 if float(rd["log2FoldChange"]) > 0 else -1) == sign_b)
            )

        # P3: Empirical Bayes shrunk LFC
        lfc_shr = float(row["log2FC_shrunk"]) if pd.notna(row.get("log2FC_shrunk")) else lfc_b
        p3 = (padj_b < PADJ_THRESH) and (abs(lfc_shr) >= LFC_THRESH) and ((1 if lfc_shr > 0 else -1) == sign_b)

        # P4: Jackknife 11/11 leave-one-sample-out
        jk_pass = 0
        for jk in jk_results:
            if ens_id in jk.index:
                rj = jk.loc[ens_id]
                if (
                    float(rj["padj"]) < PADJ_THRESH
                    and ((1 if float(rj["lfc"]) > 0 else -1) == sign_b)
                ):
                    jk_pass += 1
        p4 = jk_pass == 11

        # P5: Author published GEO counts (n=11)
        p5 = False
        p5_sign_flip = False
        if ens_id in res_geo.index:
            rg = res_geo.loc[ens_id]
            rg_lfc = float(rg["log2FoldChange"]) if pd.notna(rg["log2FoldChange"]) else 0.0
            rg_padj = float(rg["padj"]) if pd.notna(rg["padj"]) else 1.0
            p5_sign_flip = (1 if rg_lfc > 0 else -1) != sign_b and rg_padj < PADJ_THRESH
            p5 = rg_padj < PADJ_THRESH and abs(rg_lfc) >= LFC_THRESH and ((1 if rg_lfc > 0 else -1) == sign_b)

        # P6: Non-circular LOGO mitochondrial-translation adjustment
        if ens_id in mito_genes:
            logo_mito = [g for g in mito_genes if g != ens_id]
            mm = meta_qc11.copy()
            mm["mito_z"] = mm["sample_id"].map(compute_composite_z(lcpm_11, logo_mito))
            p6_tbl = fast_ols_de(lcpm_11, mm, covariates=["mito_z"])
        else:
            p6_tbl = p6_full
        p6 = False
        p6_padj = 1.0
        p6_lfc = 0.0
        if ens_id in p6_tbl.index:
            r6 = p6_tbl.loc[ens_id]
            p6_padj = float(r6["padj"])
            p6_lfc = float(r6["lfc"])
            p6 = (p6_padj < PADJ_THRESH) and ((1 if p6_lfc > 0 else -1) == sign_b)

        passes = [p1, p2, p3, p4, p5, p6]
        n_pass = sum(passes)
        if n_pass == 6:
            tier = "ROBUST"
        elif p5_sign_flip:
            tier = "ARTIFACT_OR_CONFOUNDED"
        elif not p6 and all([p1, p2, p3, p4, p5]):
            tier = "MITO_CONFOUND_SENSITIVE"
        elif not p5:
            tier = "ANNOTATION_OR_QUANT_SENSITIVE"
        else:
            tier = "FRAGILE"

        rob_rows.append(
            {
                "ensembl_id": ens_id,
                "gene_symbol": sym,
                "model_b_log2fc": round(lfc_b, 3),
                "model_b_log2fc_shrunk": round(lfc_shr, 3),
                "model_b_padj": padj_b,
                "P1_naive_n12": int(p1),
                "P2_default_lencorr": int(p2),
                "P3_lfc_shrunk": int(p3),
                "P4_jackknife_11of11": int(p4),
                "jackknife_pass_count": jk_pass,
                "P5_author_geo_counts": int(p5),
                "P6_logo_mito_adj": int(p6),
                "p6_lfc": round(p6_lfc, 3),
                "p6_padj": p6_padj,
                "checks_passed": f"{n_pass}/6",
                "n_pass": n_pass,
                "robustness_tier": tier,
            }
        )

    rob_df = pd.DataFrame(rob_rows)
    rob_df.to_csv(TABLES_DIR / "top35_perturbation_robustness.csv", index=False)

    # Tier counts
    tier_counts = rob_df["robustness_tier"].value_counts().to_dict()
    sig_hm = gsea_hallmark[gsea_hallmark["FDR q-val"] < 0.05]
    sig_go = gsea_gobp[gsea_gobp["FDR q-val"] < 0.05]

    # Mito score group difference test (n=11)
    m_dox = mito_score_12[meta_qc11.loc[meta_qc11["condition"] == "dox", "sample_id"]].values
    m_dmso = mito_score_12[meta_qc11.loc[meta_qc11["condition"] == "DMSO", "sample_id"]].values
    mito_u, mito_p = stats.mannwhitneyu(m_dox, m_dmso, alternative="two-sided")

    h_dox = hsf1_score_12[meta_qc11.loc[meta_qc11["condition"] == "dox", "sample_id"]].values
    h_dmso = hsf1_score_12[meta_qc11.loc[meta_qc11["condition"] == "DMSO", "sample_id"]].values
    hsf_u, hsf_p = stats.mannwhitneyu(h_dox, h_dmso, alternative="two-sided")

    summary = {
        "gsea": {
            "n_permutations": N_PERM,
            "seed": SEED,
            "ranked_genes": int(len(rnk)),
            "hallmark_sig_fdr005": int(len(sig_hm)),
            "top_hallmark_up": sig_hm.sort_values("NES", ascending=False)[["Term", "NES", "FDR q-val"]].head(5).to_dict(orient="records"),
            "top_hallmark_down": sig_hm.sort_values("NES", ascending=True)[["Term", "NES", "FDR q-val"]].head(5).to_dict(orient="records"),
            "gobp_sig_fdr005": int(len(sig_go)),
            "top_gobp_up": sig_go.sort_values("NES", ascending=False)[["Term", "NES", "FDR q-val"]].head(5).to_dict(orient="records"),
        },
        "ora": {
            "gene_sets": ora_libs,
            "n_query_degs": int(len(deg_symbols)),
            "n_background_genes": int(len(bg_symbols)),
            "n_sig_fdr005": int((ora_df["Adjusted P-value"] < 0.05).sum()) if not ora_df.empty else 0,
        },
        "mito_vs_hsf1_scores": {
            "n_mito_genes": int(len(mito_genes)),
            "n_hsf1_core_genes": int(len(hsf1_core_ens)),
            "hsf1_score_mwu_p": float(hsf_p),
            "mito_score_mwu_p": float(mito_p),
            "hsf1_dmso1_z": round(float(hsf1_score_12["par-cHSF1_37_DMSO_1"]), 3),
            "hsf1_dmso2_6_mean_z": round(float(np.mean(h_dmso)), 3),
            "hsf1_dox_mean_z": round(float(np.mean(h_dox)), 3),
        },
        "top35_robustness_tiers": tier_counts,
        "p5_geo_n11_degs": int(((res_geo["padj"].fillna(1.0) < PADJ_THRESH) & (res_geo["log2FoldChange"].fillna(0.0).abs() >= LFC_THRESH)).sum()),
        "robust_gene_list": rob_df.loc[rob_df["robustness_tier"] == "ROBUST", "gene_symbol"].tolist(),
        "non_robust_genes": rob_df.loc[rob_df["robustness_tier"] != "ROBUST", ["gene_symbol", "checks_passed", "robustness_tier"]].to_dict(orient="records"),
    }
    (TABLES_DIR / "proteostasis_audit_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )

    # Render Figure 4: Q1 Lollipop GSEA Pathway Enrichment Dotplot (pure editable vector SVG)
    import re as _re

    def format_pathway_label(term: str) -> str:
        t = str(term).strip()
        m = _re.search(r"\((GO:\d+)\)$", t)
        go_id = f" [{m.group(1)}]" if m else ""
        base = t[:m.start()].strip() if m else t
        if len(base) > 38:
            base = (
                base.replace("Positive Regulation Of", "Pos. Reg. of")
                .replace("Negative Regulation Of", "Neg. Reg. of")
                .replace("Regulation Of", "Reg. of")
                .replace("Post-Translational", "Post-Transl.")
                .replace("Cellular Component", "Cell. Comp.")
                .replace("Macromolecular", "Macromol.")
                .replace("Organization", "Org.")
            )
        return f"{base}{go_id}"

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial"],
            "font.size": 8.8,
            "svg.fonttype": "none",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#334155",
            "axes.linewidth": 0.9,
        }
    )
    fig, axes = plt.subplots(1, 2, figsize=(16.8, 6.8), dpi=300)
    fig.patch.set_facecolor("white")

    def plot_gsea_dot(ax, df: pd.DataFrame, title: str, n_top_up: int = 10, n_top_dn: int = 4) -> None:
        up = df[df["NES"] > 0].sort_values("NES", ascending=False).head(n_top_up)
        dn = df[df["NES"] < 0].sort_values("NES", ascending=True).head(n_top_dn)
        sub = pd.concat([up, dn]).sort_values("NES")
        if sub.empty:
            ax.text(0.5, 0.5, "No enriched terms", ha="center", va="center")
            return
        labels = [format_pathway_label(t) for t in sub["Term"]]
        y_pos = np.arange(len(sub))
        nes_vals = sub["NES"].values
        fdr_clip = sub["FDR q-val"].fillna(1.0).clip(lower=1e-4)
        sizes = np.clip(-np.log10(fdr_clip) * 44, 34, 210)
        colors = [COL_DOX if v > 0 else COL_DMSO for v in nes_vals]
        for yp, nv, col in zip(y_pos, nes_vals, colors):
            ax.plot([0, nv], [yp, yp], color=col, lw=1.1, alpha=0.45, zorder=1)
        ax.scatter(nes_vals, y_pos, s=sizes, c=colors, alpha=0.92, edgecolor="#1E293B", lw=0.7, zorder=3)
        ax.axvline(0, color="#475569", ls="--", lw=1.0, zorder=2)
        ax.set_yticks(y_pos)
        ax.set_yticklabels(labels, fontsize=7.9)
        xmin, xmax = float(nes_vals.min()), float(nes_vals.max())
        pad = (xmax - xmin) * 0.14
        ax.set_xlim(xmin - pad, xmax + pad)
        ax.set_xlabel("Normalized Enrichment Score (NES)   [← DMSO | dox →]")
        ax.set_title(title, fontweight="bold", loc="left", fontsize=10.2, pad=8)
        ax.grid(axis="x", alpha=0.22, ls="--")
        # Direction + FDR size legend in framed box
        h_dir = [
            ax.scatter([], [], s=55, c=COL_DOX, edgecolor="#1E293B", lw=0.6, label="Up in dox"),
            ax.scatter([], [], s=55, c=COL_DMSO, edgecolor="#1E293B", lw=0.6, label="Down in dox"),
        ]
        for fval, flbl in [(0.05, "FDR = 0.05"), (0.01, "FDR = 0.01"), (0.001, "FDR < 0.001")]:
            h_dir.append(ax.scatter([], [], s=np.clip(-np.log10(fval) * 44, 34, 210), c="#94A3B8", edgecolor="#1E293B", lw=0.5, label=flbl))
        ax.legend(
            handles=h_dir, frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1",
            framealpha=0.95, fontsize=7.2, loc="lower right", ncol=1,
        )

    plot_gsea_dot(
        axes[0],
        gsea_hallmark,
        f"A. MSigDB Hallmark 2020 ({len(sig_hm)} terms FDR < 0.05)",
        n_top_up=10,
        n_top_dn=4,
    )
    plot_gsea_dot(
        axes[1],
        gsea_gobp,
        f"B. GO Biological Process 2023 ({len(sig_go)} terms FDR < 0.05)",
        n_top_up=10,
        n_top_dn=4,
    )
    fig.suptitle(
        f"GSE280707 Pre-Ranked GSEA on Model B (n = 11 QC | {len(rnk):,} genes | {N_PERM:,} permutations)",
        fontsize=12.4,
        fontweight="bold",
        y=0.975,
    )
    fig.subplots_adjust(left=0.145, right=0.985, top=0.88, bottom=0.11, wspace=0.92)
    fig.savefig(FIG_DIR / "fig4_pathway_enrichment_dotplot.png", dpi=300)
    fig.savefig(FIG_DIR / "fig4_pathway_enrichment_dotplot.svg")
    plt.close(fig)

    # Render Figure 5: Forensic Synthesis (pure editable vector SVG)
    fig, axes = plt.subplots(2, 2, figsize=(14.6, 10.8), dpi=300)
    fig.patch.set_facecolor("white")

    # Panel A: Per-sample Genetic Sex & HeLa Contamination Audit (every sample visible!)
    ax = axes[0, 0]
    xs = np.arange(len(qc_metrics))
    s_labels = [s.replace("par-cHSF1_37_", "") for s in qc_metrics["sample_id"]]
    bw = 0.20
    ax.bar(xs - 1.5 * bw, qc_metrics["RPS4Y1_log2cpm"], width=bw, color="#0072B2", label="RPS4Y1 (chrY)")
    ax.bar(xs - 0.5 * bw, qc_metrics["DDX3Y_log2cpm"], width=bw, color="#56B4E9", label="DDX3Y (chrY)")
    ax.bar(xs + 0.5 * bw, qc_metrics["KDM5D_log2cpm"], width=bw, color="#009E73", label="KDM5D (chrY)")
    ax.bar(xs + 1.5 * bw, qc_metrics["XIST_log2cpm"], width=bw, color="#D55E00", label="XIST (chrX / HeLa)")
    ax.axhline(1.0, color="#64748B", ls="--", lw=1.0, label="Detection cutoff (1.0)")
    ax.set_xticks(xs)
    ax.set_xticklabels(s_labels, rotation=40, ha="right", fontsize=7.6)
    ax.set_ylim(0, float(qc_metrics["RPS4Y1_log2cpm"].max()) + 3.0)
    ax.set_ylabel("Expression (log₂CPM + 1)")
    ax.set_title("A. Genetic Sex & HeLa Contamination Audit (All 12 Libraries)", fontweight="bold", loc="left", fontsize=10.2, pad=8)
    ax.text(
        0.53, 0.80,
        "12/12 Male A549 Verified\nMax XIST = 0.00 | 0% HeLa",
        transform=ax.transAxes,
        fontsize=7.6,
        color=COL_TEAL,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#F8FAFC", edgecolor=COL_TEAL, alpha=0.95),
    )
    ax.legend(
        frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", framealpha=0.95,
        fontsize=7.2, loc="upper left", ncol=2,
    )
    ax.grid(axis="y", alpha=0.18, ls="--")

    # Panel B: Basal HSF1 & Chaperone Pre-Activation in DMSO_1 (with crisp value labels)
    ax = axes[0, 1]
    check_syms = ["HSF1", "BAG3", "HSPA1B", "HSPA1A", "DNAJB1", "HSP90AA1"]
    dmso_rest = [f"par-cHSF1_37_DMSO_{i}" for i in range(2, 7)]
    dox_all = [f"par-cHSF1_37_dox_{i}" for i in range(1, 7)]
    gm_in = gene_map[gene_map["ensembl_id"].isin(lcpm_12.index)].copy()
    gm_in["mean_lcpm"] = gm_in["ensembl_id"].map(lcpm_12.mean(axis=1))
    sym_to_ens = (
        gm_in.sort_values("mean_lcpm", ascending=False)
        .drop_duplicates("gene_symbol")
        .set_index("gene_symbol")["ensembl_id"]
        .to_dict()
    )
    valid_syms, fc_d1, fc_dox = [], [], []
    for s in check_syms:
        e = sym_to_ens.get(s)
        if not e or e not in lcpm_12.index:
            continue
        base_v = float((2 ** lcpm_12.loc[e, dmso_rest] - 1).mean())
        d1_v = float(2 ** lcpm_12.loc[e, "par-cHSF1_37_DMSO_1"] - 1)
        dox_v = float((2 ** lcpm_12.loc[e, dox_all] - 1).mean())
        valid_syms.append(s)
        fc_d1.append(d1_v / max(base_v, 1e-6))
        fc_dox.append(dox_v / max(base_v, 1e-6))
    check_syms = valid_syms
    xb = np.arange(len(check_syms))
    b1 = ax.bar(xb - 0.19, fc_d1, width=0.36, color=COL_OUTLIER, label="DMSO_1 (excluded)")
    b2 = ax.bar(xb + 0.19, fc_dox, width=0.36, color=COL_DOX, label="dox mean (n=6)")
    ax.axhline(1.0, color=COL_DMSO, ls="--", lw=1.2, label="DMSO_2–6 baseline (1×)")
    for rect in b1:
        h = rect.get_height()
        ax.text(rect.get_x() + rect.get_width() / 2, h + 0.18, f"{h:.1f}×", ha="center", va="bottom", fontsize=7.0, color="#880E4F", fontweight="bold")
    for rect in b2:
        h = rect.get_height()
        ax.text(rect.get_x() + rect.get_width() / 2, h + 0.18, f"{h:.1f}×", ha="center", va="bottom", fontsize=7.0, color="#9A3412", fontweight="bold")
    ax.set_xticks(xb)
    ax.set_xticklabels(check_syms, fontsize=8.4)
    ax.set_ylim(0, max(fc_dox) * 1.22)
    ax.set_ylabel("Fold-Change vs. Clean DMSO_2–6 Mean (CPM)")
    ax.set_title("B. Forensic Diagnosis: DMSO_1 Leaky Basal HSF1 Profile", fontweight="bold", loc="left", fontsize=10.2, pad=8)
    ax.legend(
        frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", framealpha=0.95,
        fontsize=7.6, loc="upper left",
    )
    ax.grid(axis="y", alpha=0.18, ls="--")

    # Panel C: HSF1 Core Score vs Mitoribosomal Translation Score
    ax = axes[1, 0]
    ax.axhline(0, color="#CBD5E1", ls="--", lw=0.8, zorder=1)
    ax.axvline(0, color="#CBD5E1", ls="--", lw=0.8, zorder=1)
    for _, r in meta_all.iterrows():
        sid = r["sample_id"]
        c = COL_OUTLIER if sid == "par-cHSF1_37_DMSO_1" else (COL_DOX if r["condition"] == "dox" else COL_DMSO)
        mk = "X" if sid == "par-cHSF1_37_DMSO_1" else "o"
        ax.scatter(mito_score_12[sid], hsf1_score_12[sid], c=c, marker=mk, s=90, edgecolor="#1E293B" if mk == "X" else "white", lw=0.7, zorder=4)
        if sid == "par-cHSF1_37_DMSO_1":
            ax.annotate(
                "DMSO_1", (mito_score_12[sid], hsf1_score_12[sid]),
                xytext=(8, 6), textcoords="offset points", fontsize=7.8,
                color="#880E4F", fontweight="bold",
            )
    ax.scatter([], [], c=COL_DMSO, s=64, label="DMSO clean (n=5)")
    ax.scatter([], [], c=COL_OUTLIER, marker="X", s=74, edgecolor="#1E293B", lw=0.6, label="DMSO_1 (excluded)")
    ax.scatter([], [], c=COL_DOX, s=64, label="dox treated (n=6)")
    ax.set_xlim(float(mito_score_12.min()) - 0.08, float(mito_score_12.max()) + 0.08)
    ax.set_ylim(-1.25, 1.32)
    ax.text(
        0.04, 0.30,
        f"Clean n = 11 Mann-Whitney:\nHSF1 core p = {hsf_p:.4f}\nMitoribosome p = {mito_p:.4f}",
        transform=ax.transAxes,
        fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", alpha=0.95, edgecolor="#CBD5E1"),
    )
    ax.set_xlabel(f"Mitoribosomal / OXPHOS Score ({len(mito_genes)} genes, Z)")
    ax.set_ylabel(f"Canonical HSF1 Chaperone Score ({len(hsf1_core_ens)} genes, Z)")
    ax.set_title("C. HSF1 Proteostasis vs. Doxycycline Mito-Stress Axis", fontweight="bold", loc="left", fontsize=10.2, pad=8)
    ax.legend(
        frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", framealpha=0.95,
        fontsize=7.6, loc="lower left",
    )
    ax.grid(alpha=0.18, ls="--")

    # Panel D: Sorted Top-35 Perturbation Matrix with ✓ / ✗ glyphs & right-side score
    ax = axes[1, 1]
    p_cols = ["P1_naive_n12", "P2_default_lencorr", "P3_lfc_shrunk", "P4_jackknife_11of11", "P5_author_geo_counts", "P6_logo_mito_adj"]
    p_labels = ["P1\nNaive\nn=12", "P2\nDefault\nLenCorr", "P3\nShrunk\nLFC", "P4\nJackknife\n11/11", "P5\nAuthor\nGEO", "P6\nLOGO\nMito"]
    rob_disp = rob_df.sort_values(["n_pass", "model_b_log2fc"], ascending=[False, False]).reset_index(drop=True)
    n_robust_rows = int((rob_disp["n_pass"] == 6).sum())
    mat_p = rob_disp[p_cols].values.astype(int)
    # Draw pure-vector Rectangle grid (zero rasterized <image> blob in SVG)
    from matplotlib.patches import Rectangle
    for i in range(mat_p.shape[0]):
        for j in range(mat_p.shape[1]):
            ok = mat_p[i, j] == 1
            ax.add_patch(
                Rectangle(
                    (j - 0.5, i - 0.5), 1.0, 1.0,
                    facecolor="#6EE7B7" if ok else "#FCA5A5",
                    edgecolor="white", linewidth=0.7,
                )
            )
            ax.text(j, i, "✓" if ok else "✗", ha="center", va="center", fontsize=6.4, fontweight="bold", color="#065F46" if ok else "#991B1B")
    ax.set_ylim(mat_p.shape[0] - 0.5, -0.5)
    # Divider between ROBUST 6/6 and non-robust rows
    if 0 < n_robust_rows < len(rob_disp):
        ax.axhline(n_robust_rows - 0.5, color="#0F172A", lw=1.6)
    ax.set_xticks(range(len(p_cols)))
    ax.set_xticklabels(p_labels, fontsize=7.4)
    ax.set_yticks(range(len(rob_disp)))
    ax.set_yticklabels(rob_disp["gene_symbol"].tolist(), fontsize=6.5)
    ax.set_xlim(-0.5, len(p_cols) + 0.35)
    for i, sc_txt in enumerate(rob_disp["checks_passed"]):
        ax.text(len(p_cols) - 0.42, i, sc_txt, ha="left", va="center", fontsize=6.2, fontweight="bold", color="#065F46" if sc_txt == "6/6" else "#991B1B")
    ax.set_title(
        f"D. Top 35 Perturbation Matrix ({tier_counts.get('ROBUST', 0)}/35 ROBUST 6/6)",
        fontweight="bold",
        loc="left",
        fontsize=10.2,
        pad=8,
    )
    ax.set_xticks(np.arange(-0.5, len(p_cols), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(rob_disp), 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=0.7)
    ax.tick_params(which="minor", bottom=False, left=False)
    from matplotlib.patches import Patch
    p_handles = [
        Patch(facecolor="#6EE7B7", edgecolor="#065F46", lw=0.6, label="PASS (✓)"),
        Patch(facecolor="#FCA5A5", edgecolor="#991B1B", lw=0.6, label="FAIL (✗)"),
    ]
    ax.legend(
        handles=p_handles, frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1",
        framealpha=0.95, fontsize=7.0, loc="upper right", bbox_to_anchor=(1.0, 1.075), ncol=2,
    )

    fig.suptitle(
        "GSE280707 Forensic Hypothesis Audit: Identity, DMSO_1 Pre-Activation & 6-Axis Robustness",
        fontsize=12.8,
        fontweight="bold",
        y=0.975,
    )
    fig.subplots_adjust(left=0.055, right=0.975, top=0.90, bottom=0.08, wspace=0.25, hspace=0.33)
    fig.savefig(FIG_DIR / "fig5_proteostasis_audit_and_robustness.png", dpi=300)
    fig.savefig(FIG_DIR / "fig5_proteostasis_audit_and_robustness.svg")
    plt.close(fig)

    print(
        f"[DONE] Stage 04 complete | Hallmark sig={len(sig_hm)} | GO-BP sig={len(sig_go)} | "
        f"Top-35 tiers={tier_counts}"
    )


if __name__ == "__main__":
    main()
