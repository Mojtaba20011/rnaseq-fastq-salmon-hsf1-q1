#!/usr/bin/env python3
"""
Stage 05: Standalone HTML Report Generator (GSE280707), DocOnce Tactile Black theme.
Enforces zero-trust formatting rules:
  - Top 20 DEGs table strictly pre-filtered to padj < 0.05 & |log2FC| >= 1.0
  - Zero permutation p-values/FDR formatted strictly as '< 0.001' (1,000 permutations)
  - Links figures/*.png directly for lightweight GitHub Pages loading
"""

from __future__ import annotations

import html
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLES_DIR = ROOT / "results" / "tables"
FIG_DIR = ROOT / "results" / "figures"
OUT_HTML = ROOT / "results" / "report.html"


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

    # Strictly filtered Top 20 DEGs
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

    fig_specs = [
        ("Figure 1.", "Raw FASTQ to Salmon QC, outlier-hijacked PCA, and 3'DGE length bias.", "fig1_fastq_qc_pca_and_length_bias.png"),
        ("Figure 2.", "Naive all-12 vs. QC-passed n=11 volcano plots and effect-size rescue.", "fig2_naive_vs_qc_volcano.png"),
        ("Figure 3.", "Top 35 Model B DEGs clustered heatmap across all 12 libraries.", "fig3_top_hsf1_degs_heatmap.png"),
        ("Figure 4.", "Pre-ranked GSEA pathway enrichment dotplot (Hallmark and GO BP).", "fig4_pathway_enrichment_dotplot.png"),
        ("Figure 5.", "Identity sex-check, DMSO_1 basal HSF1, and 6-axis robustness summary.", "fig5_proteostasis_audit_and_robustness.png"),
    ]
    figs_html = "\n".join(
        f"<figure>"
        f"<img src='figures/{html.escape(fn)}' alt='{html.escape(label + ' ' + cap)}' />"
        f"<figcaption><b>{html.escape(label)}</b> {html.escape(cap)} "
        f"<a href='figures/{html.escape(Path(fn).with_suffix('.svg').name)}' target='_blank'>[Vector SVG]</a></figcaption>"
        f"</figure>"
        for label, cap, fn in fig_specs
        if (FIG_DIR / fn).exists()
    )

    tiers = pr_sum["top35_robustness_tiers"]
    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>GSE280707: Raw FASTQ to Salmon Bulk RNA-seq Audit Report</title>
<style>
  *, *::before, *::after {{ box-sizing: border-box; }}
  html {{ scroll-behavior: smooth; }}
  body {{
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 16px;
    line-height: 1.58;
    color: #4f4f4f;
    background: #e7e7e7;
    text-shadow: 0 1px 0 rgba(255, 255, 255, 0.8);
    margin: 0 auto;
    padding: 44px 22px 56px;
    max-width: 760px;
  }}
  a {{ color: #d5000d; text-decoration: none; }}
  a:hover {{ color: #c5000c; text-decoration: underline; }}
  h1, h2, h3 {{ color: #303030; font-weight: bold; line-height: 1.25; }}
  h1 {{ font-size: 30px; margin: 0 0 12px; }}
  h2 {{ font-size: 22px; margin: 34px 0 10px; scroll-margin-top: 18px; }}
  h3 {{ font-size: 17px; margin: 22px 0 8px; }}
  p {{ margin: 10px 0 16px; text-align: justify; text-justify: inter-word; }}
  b, strong {{ font-weight: bold; color: #303030; }}
  code {{
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, "Courier New", monospace;
    font-size: 0.92em;
    color: #222;
    background: transparent;
    border: none;
    padding: 0;
    text-shadow: none;
  }}
  .doc-title-block {{ text-align: center; margin-bottom: 26px; }}
  .doc-title-block h1 {{ text-align: center; margin-bottom: 14px; }}
  .doc-author {{ font-size: 15px; color: #303030; margin: 4px 0; }}
  .doc-affiliation {{ font-size: 14px; color: #555; margin: 2px 0; }}
  .doc-date {{ font-size: 14px; color: #555; margin: 12px 0 0; }}
  .print-link {{
    margin-left: 10px; cursor: pointer; background: none; border: none;
    padding: 0; font: inherit; color: #d5000d; text-shadow: none;
  }}
  .print-link:hover {{ color: #c5000c; text-decoration: underline; }}
  .toc {{ margin: 18px 0 28px; }}
  .toc-links {{ line-height: 1.7; font-size: 15px; }}
  .alert {{
    padding: 12px 16px; margin: 18px 0 22px;
    text-shadow: 0 1px 0 rgba(255, 255, 255, 0.5);
    border: 1px solid #bababa; border-radius: 4px;
    color: #444; background-color: #f8f8f8;
    font-size: 15px; line-height: 1.55; text-align: justify; text-justify: inter-word;
  }}
  .table-wrap {{ width: 100%; overflow-x: auto; margin: 12px 0 22px; }}
  table {{
    width: 100%; border-collapse: collapse; border: 2px solid #d4d4d4;
    background: #f4f4f4; font-size: 13px; font-variant-numeric: tabular-nums; text-shadow: none;
  }}
  th, td {{ border: 2px solid #dcdcdc; padding: 6px 8px; text-align: center; color: #303030; vertical-align: middle; }}
  th {{ font-weight: 700; background: #ebebeb; white-space: nowrap; }}
  tbody tr:hover td {{ background: #ffffff; }}
  .excl-row td {{ background: #f3e6e6; font-weight: 600; }}
  table.summary-grid .val {{ font-size: 15.5px; font-weight: bold; }}
  figure {{ margin: 22px 0 26px; padding: 10px; background: #f8f8f8; border: 2px solid #d4d4d4; text-align: center; }}
  figure img {{ display: block; max-width: 100%; height: auto; margin: 0 auto; background: #ffffff; cursor: zoom-in; }}
  figcaption {{ font-size: 13.5px; color: #4f4f4f; margin-top: 8px; text-align: left; line-height: 1.48; }}
  .badge {{
    display: inline-block; padding: 1px 6px; border-radius: 3px; font-size: 11px; font-weight: 700;
    white-space: nowrap; border: 1px solid #bababa; background: #eeeeee; color: #303030;
  }}
  .badge-robust {{ border-color: #6b8e78; background: #e8f0eb; color: #21402d; }}
  .badge-fragile {{ border-color: #a68f5e; background: #f3eee1; color: #4d3d19; }}
  .badge-mito_confound_sensitive {{ border-color: #6e879c; background: #e8eef3; color: #1f3b52; }}
  .badge-annotation_or_quant_sensitive {{ border-color: #9e7b93; background: #f3e9f0; color: #4d2642; }}
  .badge-artifact_or_confounded {{ border-color: #a66c6c; background: #f3e6e6; color: #5c1f1f; }}
  footer {{ margin-top: 38px; padding-top: 16px; border-top: 1px solid #c6c6c6; font-size: 13px; color: #666; text-align: center; }}
  .lightbox {{
    position: fixed; inset: 0; z-index: 9999; display: none; align-items: center; justify-content: center;
    background: rgba(30, 30, 30, 0.88); padding: 20px; text-shadow: none;
  }}
  .lightbox.open {{ display: flex; }}
  .lightbox-inner {{
    max-width: 94vw; max-height: 92vh; background: #f8f8f8; border: 2px solid #bababa;
    border-radius: 4px; padding: 14px; display: flex; flex-direction: column; gap: 8px; position: relative;
  }}
  .lightbox-inner img {{ max-width: 100%; max-height: 76vh; object-fit: contain; background: #ffffff; cursor: zoom-out; }}
  .lightbox-caption {{ font-size: 13.5px; color: #303030; line-height: 1.45; }}
  .lightbox-close {{
    position: absolute; top: -13px; right: -13px; width: 30px; height: 30px; border-radius: 50%;
    border: 1px solid #999; background: #f8f8f8; color: #303030; font-size: 18px; line-height: 1; cursor: pointer;
  }}
  @media (max-width: 600px) {{
    body {{ padding: 24px 14px 40px; font-size: 15px; }}
    h1 {{ font-size: 24px; }}
    h2 {{ font-size: 19px; }}
    p, .alert {{ text-align: left; }}
  }}
  @media print {{
    body {{ background: #ffffff; color: #000000; text-shadow: none; max-width: none; padding: 0; font-size: 10pt; }}
    .print-link, .lightbox {{ display: none !important; }}
    figure, .alert, .table-wrap, tr {{ break-inside: avoid; }}
    h2, h3 {{ break-after: avoid; }}
    a {{ color: #000000; text-decoration: none; }}
  }}
</style>
</head>
<body>

<div class="doc-title-block">
  <h1>Raw FASTQ to Salmon Bulk RNA-seq Audit: GSE280707</h1>
  <p class="doc-author"><b>Mojtaba Rahmati</b> (<a href="mailto:mojtaba.rahmati.2001@gmail.com">mojtaba.rahmati.2001@gmail.com</a>)</p>
  <p class="doc-affiliation">Dataset: NCBI GEO <code>GSE280707</code> (SubSeries of <code>GSE304320</code>, BioProject <code>PRJNA1180069</code>)</p>
  <p class="doc-affiliation">Halim et al., <em>Molecular Cell</em> (Jan 22, 2026), 86(2):345-361.e6 &middot; PMID: <code>41539306</code> &middot; PMCID: <code>PMC12917913</code></p>
  <p class="doc-date">Reproducible fastp / FastQC / Salmon / PyDESeq2 Report &middot; <button type="button" class="print-link" onclick="window.print()">Print / Save PDF</button></p>
</div>

<p>
<b>Summary.</b> This report documents an upstream re-analysis of 12 raw single-end 3'DGE FASTQ files (<code>{audit['total_fastq_gb']} GB</code>) from <code>GSE280707</code> comparing <code>dox</code> against <code>DMSO</code> in <code>A549cHSF1</code> cells. All {audit['n_fastq_verified']}/12 ENA MD5 checksums matched. Median Salmon 2.14.0 mapping rate on GENCODE v50 was <b>{qc_sum['read_qc']['median_salmon_mapping_pct']:.1f}%</b>, with median Pearson <b>r = {qc_sum['geo_benchmark']['median_pearson_r_log2']:.4f}</b> against the authors' deposited GEO counts. Excluding outlier <code>DMSO_1</code> (<code>GSM8604613</code>) restored treatment variance to PC1 (R² from <b>{qc_sum['pca_forensics']['all12_pc1_cond_r2']:.2f}</b> to <b>{qc_sum['pca_forensics']['qc11_pc1_cond_r2']:.2f}</b>) and yielded <b>{de_sum['model_b_qc_n11']['degs']}</b> DEGs (<b>{tiers.get('ROBUST', 0)}/35</b> passing all six perturbation checks).
</p>

<div class="table-wrap">
  <table class="summary-grid" aria-label="Summary metrics">
    <thead>
      <tr>
        <th>Verified FASTQs</th>
        <th>Median Map Rate</th>
        <th>GEO Pearson r</th>
        <th>DEGs (n=12 → n=11)</th>
        <th>ROBUST (6/6)</th>
      </tr>
    </thead>
    <tbody>
      <tr>
        <td class="val">{audit['n_fastq_verified']}/12 MD5</td>
        <td class="val">{qc_sum['read_qc']['median_salmon_mapping_pct']:.1f}%</td>
        <td class="val">{qc_sum['geo_benchmark']['median_pearson_r_log2']:.4f}</td>
        <td class="val">{de_sum['model_a_naive_n12']['degs']} → {de_sum['model_b_qc_n11']['degs']}</td>
        <td class="val">{tiers.get('ROBUST', 0)}/35</td>
      </tr>
    </tbody>
  </table>
</div>

<div class="alert">
  <b>Outlier diagnosed: <code>par-cHSF1_37_DMSO_1</code> (<code>GSM8604613</code>, <code>included: 0</code>).</b> Despite normal sequencing depth ({qc_sum['pca_forensics']['dmso1_raw_reads']:,} reads, {qc_sum['pca_forensics']['dmso1_mapping_pct']:.1f}% mapped), <code>DMSO_1</code> shifts PC1 (<code>z = {qc_sum['pca_forensics']['dmso1_pc1_z_all12']:.2f}</code>) and shows elevated basal HSF1/chaperone expression relative to clean <code>DMSO_2-6</code>. Excluding it shifts treatment R² on PC1 from <b>{qc_sum['pca_forensics']['all12_pc1_cond_r2']:.2f}</b> (n=12) to <b>{qc_sum['pca_forensics']['qc11_pc1_cond_r2']:.2f}</b> (n=11).
</div>

<div class="toc">
  <h2 id="table_of_contents">Table of contents</h2>
  <div class="toc-links">
    <a href="#sec-1">1. Upstream FASTQ, fastp, Salmon QC and GEO benchmark</a><br>
    <a href="#sec-2">2. Top 20 Model B DEGs (n = 11 QC)</a><br>
    <a href="#sec-3">3. Pathway enrichment (MSigDB Hallmark 2020)</a><br>
    <a href="#sec-4">4. Multi-panel figures</a><br>
    <a href="#sec-5">5. Top 35 DEG 6-axis perturbation audit</a><br>
  </div>
</div>

<h2 id="sec-1">1. Upstream FASTQ, fastp, Salmon QC and GEO benchmark</h2>
<div class="table-wrap">
  <table>
    <thead><tr><th>Sample ID</th><th>SRR</th><th>Raw Reads</th><th>fastp Ret.</th><th>Salmon Map</th><th>Detected Genes</th><th>Sex Check</th><th>GEO r (log₂)</th><th>Author Flag</th></tr></thead>
    <tbody>{qc_rows_html}</tbody>
  </table>
</div>

<h2 id="sec-2">2. Top 20 Model B DEGs (n = 11 QC)</h2>
<p>Filtered to <code>padj &lt; 0.05</code> and <code>|log₂FC| ≥ 1.0</code>. Model B runs <code>PyDESeq2</code> (<code>~condition</code>, contrast <code>dox vs. DMSO</code>, {de_sum['model_b_qc_n11']['genes_tested']:,} filtered genes), reporting both unshrunk Wald LFCs and empirical Bayes shrunk LFCs (<code>lfc_shrink()</code>).</p>
<div class="table-wrap">
  <table>
    <thead><tr><th>Symbol</th><th>Ensembl ID</th><th>baseMean</th><th>log₂FC</th><th>log₂FC (shrunk)</th><th>padj</th><th>Direction</th></tr></thead>
    <tbody>{top20_rows_html}</tbody>
  </table>
</div>

<h2 id="sec-3">3. Pathway enrichment (MSigDB Hallmark 2020)</h2>
<p>Pre-ranked GSEA across {pr_sum['gsea']['ranked_genes']:,} unique gene symbols (<code>seed=42</code>, <code>permutation_num={n_perm}</code>). Exact-zero permutation outputs are floored at <code>&lt; {1/n_perm:.3f}</code>. Expressed-background ORA was run against <code>MSigDB_Hallmark_2020</code> and <code>GO_Biological_Process_2023</code>.</p>
<div class="table-wrap">
  <table>
    <thead><tr><th>Hallmark Term</th><th>NES</th><th>NOM p-val</th><th>FDR q-val</th></tr></thead>
    <tbody>{hm_rows_html}</tbody>
  </table>
</div>

<h2 id="sec-4">4. Multi-panel figures</h2>
{figs_html}

<h2 id="sec-5">5. Top 35 DEG 6-axis perturbation audit</h2>
<p>Each top-35 Model B DEG is tested across <code>P1</code> Naive n=12, <code>P2</code> default length correction, <code>P3</code> shrunk LFC (<code>|log₂FC_shrunk| ≥ 1.0</code>), <code>P4</code> leave-one-sample-out jackknife (11/11), <code>P5</code> author GEO counts (n=11), and <code>P6</code> Leave-One-Gene-Out mitoribosomal adjustment.</p>
<div class="table-wrap">
  <table>
    <thead><tr><th>Symbol</th><th>log₂FC</th><th>log₂FC (shrunk)</th><th>padj</th><th>Jackknife</th><th>Checks</th><th>Tier</th></tr></thead>
    <tbody>{rob_rows_html}</tbody>
  </table>
</div>

<footer>
  Dataset: NCBI GEO <code>GSE280707</code> &middot; DOI: <code>10.1016/j.molcel.2025.12.013</code><br>
  Reproducible report generated by <code>src/05_build_report.py</code> &middot; <a href="https://github.com/Mojtaba20011/rnaseq-fastq-salmon-hsf1-q1">Source repository</a>
</footer>

<div id="lightbox" class="lightbox" role="dialog" aria-modal="true" aria-label="Enlarged figure preview">
  <div class="lightbox-inner">
    <button type="button" class="lightbox-close" id="lightbox-close" aria-label="Close preview">&times;</button>
    <img id="lightbox-img" src="" alt="" />
    <div id="lightbox-caption" class="lightbox-caption"></div>
  </div>
</div>

<script>
  (function () {{
    const lb = document.getElementById("lightbox");
    const lbImg = document.getElementById("lightbox-img");
    const lbCap = document.getElementById("lightbox-caption");
    const closeBtn = document.getElementById("lightbox-close");
    function close() {{ lb.classList.remove("open"); lbImg.src = ""; }}
    document.querySelectorAll("figure img").forEach((img) => {{
      img.addEventListener("click", () => {{
        lbImg.src = img.src;
        lbImg.alt = img.alt;
        const fig = img.closest("figure");
        const cap = fig ? fig.querySelector("figcaption") : null;
        lbCap.innerHTML = cap ? cap.innerHTML : "";
        lb.classList.add("open");
      }});
    }});
    lb.addEventListener("click", (e) => {{ if (e.target === lb || e.target === lbImg) close(); }});
    closeBtn.addEventListener("click", close);
    document.addEventListener("keydown", (e) => {{ if (e.key === "Escape") close(); }});
  }})();
</script>
</body>
</html>
"""
    OUT_HTML.write_text(html_doc, encoding="utf-8")
    print(f"[DONE] Stage 05 complete: wrote {OUT_HTML} ({OUT_HTML.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
