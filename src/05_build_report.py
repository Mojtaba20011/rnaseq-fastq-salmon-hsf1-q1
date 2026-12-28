#!/usr/bin/env python3
"""
Stage 05: Standalone Audited HTML Report Generator (GSE280707).
Enforces zero-trust formatting rules:
  - Top 20 DEGs table strictly pre-filtered to padj < 0.05 & |log2FC| >= 1.0
  - Zero permutation p-values/FDR formatted strictly as '< 0.001' (1,000 permutations)
  - Embeds all 5 Q1 publication figures as self-contained base64 PNGs
"""

from __future__ import annotations

import base64
import html
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLES_DIR = ROOT / "results" / "tables"
FIG_DIR = ROOT / "results" / "figures"
OUT_HTML = ROOT / "results" / "report.html"


def img_to_data_uri(path: Path) -> str:
    b64 = base64.b64encode(path.read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def fmt_perm_p(val: float, n_perm: int = 1000) -> str:
    floor = 1.0 / n_perm
    if pd.isna(val):
        return "NA"
    if float(val) <= 0.0 or float(val) < floor:
        return f"&lt; {floor:.3f}"
    return f"{float(val):.4f}"


def fmt_sci(val: float) -> str:
    if pd.isna(val):
        return "NA"
    v = float(val)
    if v < 1e-4:
        return f"{v:.2e}"
    return f"{v:.4f}"


def main() -> None:
    audit = json.loads((TABLES_DIR / "audit_summary.json").read_text(encoding="utf-8"))
    qc_sum = json.loads((TABLES_DIR / "qc_pca_benchmark_summary.json").read_text(encoding="utf-8"))
    de_sum = json.loads((TABLES_DIR / "deseq2_comparison_summary.json").read_text(encoding="utf-8"))
    pr_sum = json.loads((TABLES_DIR / "proteostasis_audit_summary.json").read_text(encoding="utf-8"))

    qc_df = pd.read_csv(TABLES_DIR / "qc_metrics.csv")
    bench_df = pd.read_csv(TABLES_DIR / "geo_benchmark_metrics.csv")
    res_b = pd.read_csv(TABLES_DIR / "deseq2_qc_n11_results.csv")
    gsea_hm = pd.read_csv(TABLES_DIR / "gsea_hallmark_results.csv")
    rob_df = pd.read_csv(TABLES_DIR / "top35_perturbation_robustness.csv")

    n_perm = int(pr_sum["gsea"]["n_permutations"])

    # Strictly filtered Top 20 DEGs (ZERO not_sig rows)
    top20 = res_b[(res_b["padj"].fillna(1.0) < 0.05) & (res_b["log2FoldChange"].abs() >= 1.0)].head(20)
    top20_rows_html = "\n".join(
        f"<tr><td>{html.escape(str(r['gene_symbol']))}</td>"
        f"<td>{html.escape(str(r['ensembl_id']))}</td>"
        f"<td>{r['baseMean']:.1f}</td>"
        f"<td>{r['log2FoldChange']:+.3f}</td>"
        f"<td>{r['log2FC_shrunk']:+.3f}</td>"
        f"<td>{fmt_sci(r['padj'])}</td>"
        f"<td>{html.escape(str(r['direction']))}</td></tr>"
        for _, r in top20.iterrows()
    )

    # GSEA Hallmark table (top 15 by |NES| among FDR < 0.05)
    hm_sig = gsea_hm[gsea_hm["FDR q-val"] < 0.05].copy()
    hm_sig["abs_nes"] = hm_sig["NES"].abs()
    hm_top = hm_sig.sort_values("abs_nes", ascending=False).head(15)
    hm_rows_html = "\n".join(
        f"<tr><td>{html.escape(str(r['Term']))}</td>"
        f"<td>{r['NES']:+.3f}</td>"
        f"<td>{fmt_perm_p(r['NOM p-val'], n_perm)}</td>"
        f"<td>{fmt_perm_p(r['FDR q-val'], n_perm)}</td></tr>"
        for _, r in hm_top.iterrows()
    )

    # QC summary table
    qc_merge = qc_df.merge(bench_df[["sample_id", "pearson_r_log2", "spearman_rho_log2"]], on="sample_id")
    qc_rows_html = "\n".join(
        f"<tr class='{'excl-row' if r['author_included'] == 0 else ''}'>"
        f"<td>{html.escape(str(r['sample_id']))}</td>"
        f"<td>{html.escape(str(r['srr_accession']))}</td>"
        f"<td>{r['raw_reads'] / 1e6:.2f}M</td>"
        f"<td>{r['trim_retention_pct']:.1f}%</td>"
        f"<td>{r['salmon_mapping_pct']:.1f}%</td>"
        f"<td>{r['detected_genes_raw']:,}</td>"
        f"<td>{r['inferred_sex']}</td>"
        f"<td>{r['pearson_r_log2']:.4f}</td>"
        f"<td>{'Excluded (0)' if r['author_included'] == 0 else 'Included (1)'}</td></tr>"
        for _, r in qc_merge.iterrows()
    )

    # Robustness summary table (Top 35)
    rob_rows_html = "\n".join(
        f"<tr><td>{html.escape(str(r['gene_symbol']))}</td>"
        f"<td>{r['model_b_log2fc']:+.2f}</td>"
        f"<td>{r['model_b_log2fc_shrunk']:+.2f}</td>"
        f"<td>{fmt_sci(r['model_b_padj'])}</td>"
        f"<td>{r['jackknife_pass_count']}/11</td>"
        f"<td>{html.escape(str(r['checks_passed']))}</td>"
        f"<td><span class='badge badge-{html.escape(str(r['robustness_tier']).lower())}'>{html.escape(str(r['robustness_tier']))}</span></td></tr>"
        for _, r in rob_df.iterrows()
    )

    # Figures
    fig_specs = [
        ("Figure 1: Raw FASTQ → Salmon QC, Outlier-Hijacked PCA & 3'DGE Length Bias", "fig1_fastq_qc_pca_and_length_bias.png"),
        ("Figure 2: Naive All-12 vs. QC-Passed n=11 Volcano & Effect-Size Rescue", "fig2_naive_vs_qc_volcano.png"),
        ("Figure 3: Top 35 Model B DEGs Clustered Heatmap Across All 12 Libraries", "fig3_top_hsf1_degs_heatmap.png"),
        ("Figure 4: Pre-Ranked GSEA Pathway Enrichment Dotplot (Hallmark & GO BP)", "fig4_pathway_enrichment_dotplot.png"),
        ("Figure 5: Forensic Hypothesis Audit — Identity, DMSO_1 & 6-Axis Robustness", "fig5_proteostasis_audit_and_robustness.png"),
    ]
    figs_html = "\n".join(
        f"<div class='fig-card'><h3>{html.escape(title)} &nbsp; "
        f"<a class='svg-link' href='figures/{html.escape(Path(fn).with_suffix('.svg').name)}' target='_blank'>[Open Raw Vector SVG]</a></h3>"
        f"<img src='{img_to_data_uri(FIG_DIR / fn)}' alt='{html.escape(title)}' /></div>"
        for title, fn in fig_specs
        if (FIG_DIR / fn).exists()
    )

    tiers = pr_sum["top35_robustness_tiers"]
    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>GSE280707 Raw FASTQ → Salmon Forensic Audit Report</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; color: #1E293B; background: #F8FAFC; margin: 0; padding: 24px; line-height: 1.55; }}
  .container {{ max-width: 1180px; margin: 0 auto; background: #FFFFFF; padding: 36px 42px; border-radius: 12px; box-shadow: 0 2px 16px rgba(15,23,42,0.06); }}
  h1 {{ margin-top: 0; color: #0F172A; font-size: 26px; border-bottom: 3px solid #0072B2; padding-bottom: 10px; }}
  h2 {{ color: #0F172A; margin-top: 32px; border-left: 4px solid #009E73; padding-left: 10px; font-size: 20px; }}
  h3 {{ color: #334155; font-size: 15px; margin-bottom: 8px; }}
  .kpi-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(190px, 1fr)); gap: 14px; margin: 20px 0; }}
  .kpi {{ background: #F1F5F9; border-radius: 8px; padding: 14px 16px; border-top: 3px solid #0072B2; }}
  .kpi .val {{ font-size: 22px; font-weight: 700; color: #0F172A; }}
  .kpi .lbl {{ font-size: 12px; color: #475569; margin-top: 2px; }}
  .callout {{ background: #FEF3C7; border-left: 4px solid #D97706; padding: 12px 16px; border-radius: 6px; margin: 16px 0; font-size: 14px; }}
  table {{ width: 100%; border-collapse: collapse; margin: 14px 0; font-size: 12.5px; }}
  th, td {{ padding: 7px 9px; border-bottom: 1px solid #E2E8F0; text-align: left; }}
  th {{ background: #0F172A; color: #FFFFFF; font-weight: 600; }}
  tr:nth-child(even) {{ background: #F8FAFC; }}
  .excl-row {{ background: #FCE7F3 !important; font-weight: 600; }}
  .fig-card {{ margin: 22px 0; padding: 14px; border: 1px solid #E2E8F0; border-radius: 8px; background: #FFFFFF; }}
  .fig-card img {{ width: 100%; height: auto; border-radius: 4px; }}
  .svg-link {{ font-size: 12px; font-weight: 600; color: #0072B2; text-decoration: none; }}
  .svg-link:hover {{ text-decoration: underline; }}
  .badge {{ display: inline-block; padding: 2px 7px; border-radius: 4px; font-size: 11px; font-weight: 600; }}
  .badge-robust {{ background: #DCFCE7; color: #166534; }}
  .badge-fragile {{ background: #FEF3C7; color: #92400E; }}
  .badge-mito_confound_sensitive {{ background: #E0E7FF; color: #3730A3; }}
  .badge-annotation_or_quant_sensitive {{ background: #FCE7F3; color: #9D174D; }}
  .badge-artifact_or_confounded {{ background: #FEE2E2; color: #991B1B; }}
</style>
</head>
<body>
<div class="container">
  <h1>GSE280707 Raw FASTQ → Salmon Bulk RNA-seq Forensic Audit</h1>
  <p><strong>Primary Publication:</strong> Halim et al., <em>Molecular Cell</em> (Jan 22, 2026), 86(2):345–361.e6 —
     <em>"Dominant-negative TP53 mutations potentiated by the HSF1-regulated proteostasis network"</em>
     (DOI: <code>10.1016/j.molcel.2025.12.013</code> | PMID: <code>41539306</code> | PMCID: <code>PMC12917913</code> |
     GEO: <code>GSE280707</code>, SubSeries of <code>GSE304320</code> | BioProject: <code>PRJNA1180069</code>).</p>

  <div class="kpi-grid">
    <div class="kpi"><div class="val">{audit['n_fastq_verified']}/12 MD5</div><div class="lbl">Verified Raw FASTQs ({audit['total_fastq_gb']} GB)</div></div>
    <div class="kpi"><div class="val">{qc_sum['read_qc']['median_salmon_mapping_pct']:.1f}%</div><div class="lbl">Median Salmon Mapping Rate (v50)</div></div>
    <div class="kpi"><div class="val">r = {qc_sum['geo_benchmark']['median_pearson_r_log2']:.4f}</div><div class="lbl">Median Pearson vs. Author GEO Counts</div></div>
    <div class="kpi"><div class="val">{de_sum['model_a_naive_n12']['degs']} → {de_sum['model_b_qc_n11']['degs']}</div><div class="lbl">DEGs Rescued (n=12 → n=11 QC)</div></div>
    <div class="kpi"><div class="val">{tiers.get('ROBUST', 0)}/35</div><div class="lbl">Strict 6/6 ROBUST Core DEGs</div></div>
  </div>

  <div class="callout">
    <strong>Key Forensic Catch — Why <code>par-cHSF1_37_DMSO_1</code> (<code>GSM8604613</code>) Was Flagged <code>included: 0</code>:</strong>
    Despite normal depth ({qc_sum['pca_forensics']['dmso1_raw_reads']:,} reads, {qc_sum['pca_forensics']['dmso1_mapping_pct']:.1f}% mapped),
    <code>DMSO_1</code> hijacks PC1 (<code>z = {qc_sum['pca_forensics']['dmso1_pc1_z_all12']:.2f}</code>) and shows elevated basal HSF1/chaperone
    expression relative to clean <code>DMSO_2–6</code>. Excluding it shifts treatment <code>R²</code> on PC1 from
    <strong>{qc_sum['pca_forensics']['all12_pc1_cond_r2']:.2f}</strong> (n=12) to
    <strong>{qc_sum['pca_forensics']['qc11_pc1_cond_r2']:.2f}</strong> (n=11).
  </div>

  <h2>1. Upstream FASTQ → fastp → Salmon QC &amp; GEO Benchmark</h2>
  <table>
    <thead><tr><th>Sample ID</th><th>SRR</th><th>Raw Reads</th><th>fastp Ret.</th><th>Salmon Map</th><th>Detected Genes</th><th>Sex Check</th><th>GEO r (log₂)</th><th>Author Flag</th></tr></thead>
    <tbody>{qc_rows_html}</tbody>
  </table>

  <h2>2. Top 20 Model B DEGs (n = 11 QC, Strictly Filtered: padj &lt; 0.05 &amp; |log₂FC| ≥ 1.0)</h2>
  <p>Model B uses <code>PyDESeq2</code> (<code>~condition</code>, contrast <code>dox vs. DMSO</code>, {de_sum['model_b_qc_n11']['genes_tested']:,} filtered genes). Both unshrunk Wald LFCs and empirical Bayes shrunk LFCs (<code>lfc_shrink()</code>) are reported.</p>
  <table>
    <thead><tr><th>Symbol</th><th>Ensembl ID</th><th>baseMean</th><th>log₂FC</th><th>log₂FC (shrunk)</th><th>padj</th><th>Direction</th></tr></thead>
    <tbody>{top20_rows_html}</tbody>
  </table>

  <h2>3. Pathway Enrichment — MSigDB Hallmark 2020 (GSEA, {n_perm:,} Permutations)</h2>
  <p>Pre-ranked GSEA across {pr_sum['gsea']['ranked_genes']:,} unique ranked gene symbols (<code>seed=42</code>, <code>permutation_num={n_perm}</code>). Exact-zero permutation outputs are properly floored at <code>&lt; {1/n_perm:.3f}</code>. Expressed-background ORA was run against <code>MSigDB_Hallmark_2020</code> and <code>GO_Biological_Process_2023</code>.</p>
  <table>
    <thead><tr><th>Hallmark Term</th><th>NES</th><th>NOM p-val</th><th>FDR q-val</th></tr></thead>
    <tbody>{hm_rows_html}</tbody>
  </table>

  <h2>4. Publication-Grade Multi-Panel Figures</h2>
  {figs_html}

  <h2>5. Self-Audit — Top 35 DEG 6-Axis Counterfactual Perturbation Matrix</h2>
  <p>Each Top-35 Model B DEG is tested across: <code>P1</code> Naive n=12, <code>P2</code> Default Length Correction, <code>P3</code> Empirical Bayes Shrunk LFC (<code>|log₂FC_shrunk| ≥ 1.0</code>), <code>P4</code> Leave-One-Sample-Out Jackknife (11/11), <code>P5</code> Independent Author GEO Counts (n=11), and <code>P6</code> Non-Circular LOGO Mitoribosomal Stress Adjustment.</p>
  <table>
    <thead><tr><th>Symbol</th><th>log₂FC</th><th>log₂FC (shrunk)</th><th>padj</th><th>Jackknife</th><th>Checks</th><th>Tier</th></tr></thead>
    <tbody>{rob_rows_html}</tbody>
  </table>
</div>
</body>
</html>
"""
    OUT_HTML.write_text(html_doc, encoding="utf-8")
    print(f"[DONE] Stage 05 complete: wrote {OUT_HTML} ({OUT_HTML.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
