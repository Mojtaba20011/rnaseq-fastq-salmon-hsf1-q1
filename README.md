# Raw FASTQ to Salmon bulk RNA-seq audit (`GSE280707`)

![Status](https://img.shields.io/badge/Status-Complete%20%26%20Self--Audited-009E73)
![Dataset](https://img.shields.io/badge/GEO-GSE280707%20%7C%20PRJNA1180069-0072B2)
![Workflow](https://img.shields.io/badge/Upstream-fastp%20%7C%20FastQC%20%7C%20Salmon%202.14%20%7C%20MultiQC-3776AB)
![Stats](https://img.shields.io/badge/Downstream-PyDESeq2%20%7C%20GSEA%20%7C%20Reviewer%20%232-E69F00)
![License](https://img.shields.io/badge/License-MIT-lightgrey)

A reproducible bulk RNA-seq pipeline starting from 12 raw FASTQ files (`2.377 GB`) on WSL2 Ubuntu-24.04 (`fastp 1.4.0`, `FastQC v0.13.0`, dual-mode `Salmon 2.14.0`, `MultiQC 1.35`, `PyDESeq2`, and GSEA/ORA). It verifies raw read integrity, audits quantification assumptions for 3'DGE libraries, benchmarks against published GEO counts, and tests top DEGs across six perturbation checks.

> **Interactive Report:** [View Live HTML Report (GitHub Pages)](https://mojtaba20011.github.io/rnaseq-fastq-salmon-hsf1-q1/) · Local file: [`results/report.html`](./results/report.html)

---

## Pitfalls caught

1. **Author-excluded outlier (`GSM8604613` / `par-cHSF1_37_DMSO_1`).** Although sequencing depth was normal (`5,677,351` reads, `89.05%` Salmon mapping rate, `20,215` detected genes), `DMSO_1` dominates `PC1` (`z = -2.96`) in the `n = 12` PCA. Relative to `DMSO_2–6`, it shows 4.72× higher basal `HSF1`, 2.72× `BAG3`, 1.76× `DNAJB1`, 1.55× `HSPA1A`, and 1.35× `HSP90AA1`, consistent with leaky basal cHSF1 or a pre-stressed well. Excluding `DMSO_1` moves treatment separation onto `PC1` (`R² = 0.114 → 0.9676`).
2. **3'DGE transcript-length bias in Salmon (`--noLengthCorrection` vs. default).** Because `GSE280707` uses `HT-3'DGE` (single-end 3'-end capture), default full-transcript length correction skews quantification across `12,086` expressed genes (`TPM ≥ 1`): Spearman `ρ = -0.6539`. Median `log₂(TPM_default / TPM_noLengthCorrection)` shifts by `+3.838` `log₂` units from short decile `D1` (`-0.627`) to long decile `D10` (`-4.465`), increasing Model B DEGs from `90` to `101` (`Jaccard = 0.7685`).
3. **GEO supplementary delimiter mismatch.** Both `GSE280707_Gene_expression_counts.csv.gz` (`60,279 × 15`) and `GSE280707_Gene_expression_log2TPM.csv.gz` use `.csv.gz` extensions and are labeled comma-separated in GEO metadata, yet contain tab-separated (`\t`) fields.
4. **Doxycycline mitoribosomal check (LOGO).** A 93-gene mitoribosomal/OXPHOS score differs between `dox` and clean `DMSO` (Mann-Whitney `p = 0.0043`), matching known tetracycline suppression of mitochondrial translation. Conditioning the top 35 DEGs on a Leave-One-Gene-Out (LOGO) mitoribosomal score flags 3 genes (`ZFAND2A`, `CNTN1`, `PPIF`) as `MITO_CONFOUND_SENSITIVE`; `28/35` pass all `6/6` checks (`ROBUST`).
5. **Cell-line identity and flowcell audit.** Genetic sex-checking (`XIST` vs. Y-chromosome markers) shows `12/12` male A549 libraries (`max XIST = 0.0`, `min RPS4Y1 = 8.891 log₂CPM+1`, no female `HeLa` contamination). FASTQ headers confirm all 12 runs share one flowcell (`NB501288:872:H57MLBGXJ`).

---

## Pipeline architecture

```mermaid
flowchart LR
    A["12 Raw FASTQs (2.377 GB)\nSRR31173428..SRR31173439"] --> B["00_fastq_to_salmon.sh (WSL2)\nfastp 1.4.0 → FastQC v0.13.0\n→ Dual Salmon 2.14.0 → MultiQC 1.35"]
    B --> C["01_verify_fastq_and_metadata.py\nENA MD5 (12/12), SHA-256,\nGENCODE v50 tx2gene & GEO Fetch"]
    C --> D["02_salmon_qc_and_benchmark.py\nQC, PCA (R² 0.11→0.97), GEO r=0.9555\n& 3'DGE Length Bias (ρ=-0.6539)"]
    D --> E["03_deseq2_and_outlier_rescue.py\nModel A (91) vs. Model B (90, shrunk 82)\nvs. Default LenCorr (101)"]
    E --> F["04_pathway_and_proteostasis_audit.py\nGSEA (1,000 perms), ORA & 6-Axis\nLOGO/Jackknife Audit (28/35 ROBUST)"]
    F --> G["05_build_report.py\nStandalone results/report.html\n+ Reviewer #2 Audit-Runs-LAST"]
```

---

## Executed results summary (`GSE280707`)

- **Primary publication:** Halim et al., *Molecular Cell* (Jan 22, 2026), `86(2):345-361.e6`, *"Dominant-negative TP53 mutations potentiated by the HSF1-regulated proteostasis network"* (DOI: `10.1016/j.molcel.2025.12.013`, PMID: `41539306`, PMCID: `PMC12917913`; GEO `GSE280707`, SubSeries of `GSE304320`; BioProject `PRJNA1180069`).
- **Upstream FASTQ to Salmon QC (`results/qc/multiqc_report.html`):**
  - `12/12` ENA MD5 and byte-size checks passed (`2,376,949,765` bytes total; flowcell `NB501288:872:H57MLBGXJ`).
  - Median raw reads: `5,348,302` (`3,772,425–6,296,419`); median `fastp` retention: `91.56%`; median post-trim Q30: `90.02%`.
  - Median `Salmon 2.14.0` selective-alignment mapping rate on GENCODE v50 (`670,670` transcripts → `86,411` Ensembl genes): `89.05%` (`87.85%–89.9%`); detected library format: `SF`.
- **Benchmark against author GEO counts (`58,854` shared Ensembl genes):**
  - Median Pearson `r = 0.9555` (`min = 0.9526`), median Spearman `ρ = 0.8898`, median total-count ratio `1.009`.
- **Differential expression (`PyDESeq2`, `dox vs. DMSO`, `padj < 0.05`, `|log₂FC| ≥ 1.0`):**
  - **Model A (naive all-12, `noLenCorr`, `10,883` genes):** `91` DEGs (`85` up, `6` down).
  - **Model B (QC-passed `n = 11`, `noLenCorr`, `10,622` genes; primary):** `90` DEGs (`83` up, `7` down); `82` DEGs after empirical Bayes shrinkage via `lfc_shrink()`.
  - **Model A vs. Model B:** `74` shared, `16` rescued (`13` newly crossing `padj < 0.05`, `3` boundary `|log₂FC|` shifts; top: `FKBP4`, `PLOD1`, `TNFRSF10D`, `BTBD6`), `17` pruned (`4` losing `padj < 0.05`, `13` boundary `|log₂FC|` shifts including `HSPD1`: `log₂FC = 1.054 → 0.984, padj = 9.79e-190`), `Jaccard = 0.6916`, genome-wide Pearson `r = 0.9214`, Spearman `ρ = 0.8329`.
  - **Model B-Default (`n = 11`, default length correction, `10,851` genes):** `101` DEGs (`96` up, `5` down); `83` shared with Model B (`Jaccard = 0.7685`).
- **Pathway enrichment (`10,512` unique ranked symbols, `1,000` permutations, `seed=42`):**
  - **GSEA `MSigDB_Hallmark_2020`:** `10` pathways (`FDR < 0.05`), led by *UV Response Up* (`NES = +2.24`, `FDR < 0.001`), *Apical Surface* (`+2.03`), *mTORC1 Signaling* (`+2.03`), and *E2F Targets* (`-1.88`).
  - **GSEA `GO_Biological_Process_2023`:** `60` pathways (`FDR < 0.05`), led by *Response To Unfolded Protein (GO:0006986)* (`NES = +2.77`, `FDR < 0.001`), *Cellular Response To Heat (GO:0034605)* (`+2.56`), and *Chaperone-Mediated Protein Complex Assembly (GO:0051131)* (`+2.49`).
  - **Expressed-background ORA (`MSigDB_Hallmark_2020`, `GO_Biological_Process_2023`, `90` DEGs vs. `10,512` background):** `57` significant terms (`FDR < 0.05`).
- **6-axis perturbation audit (top 35 Model B DEGs):**
  - **`ROBUST` (`6/6`):** `28/35` (including `HSP90AA1`, `HSP90AB1`, `HSPA1A`, `HSPA6`, `HSPH1`, `HSPB1`, `HSPB8`, `HSPE1`, `DNAJA1`, `DNAJB1`, `BAG3`, `SERPINH1`, `AHSA1`, `CHORDC1`, `CRYAB`, `CLU`, `HIKESHI`).
  - **`MITO_CONFOUND_SENSITIVE` (`5/6`):** `3/35` (`ZFAND2A`, `CNTN1`, `PPIF`).
  - **`ANNOTATION_OR_QUANT_SENSITIVE` (`5/6`):** `3/35` (`PCSK5`, `ENSG00000289839`, `DEFB1`).
  - **`FRAGILE` (`4/6`):** `1/35` (`FKBP4`).
- **Interactive report:** [Open Live GitHub Pages Report](https://mojtaba20011.github.io/rnaseq-fastq-salmon-hsf1-q1/) (or local [`results/report.html`](./results/report.html)).

---

## Scope and concordance with Halim et al. (2026)

This repository is an independent upstream FASTQ-to-DEG re-analysis of `GSE280707` (`A549cHSF1`, `dox vs. DMSO`). It does not reproduce the paper's `TP53` deep mutational scanning (`GSE304317`, sibling SubSeries under `GSE304320`). Because `PMC12917913` full-text XML could not be retrieved automatically (HTTP 500/embargo boundary), concordance checks rely on PubMed metadata, GEO records, and the deposited `GSE280707_Gene_expression_counts.csv.gz` (`P5`, `87` DEGs at `n = 11`, median `r = 0.9555`).

### Limitations and untested space
- **No empty-vector `dox`-only control:** Without `A549 + dox` lacking `cHSF1`, the LOGO mitoribosomal adjustment (`p = 0.0043`) is a sensitivity test rather than evidence of full independence from tetracycline effects.
- **Same-sex (`M↔M`) swaps and single cell line:** Sex-checking detects female/`HeLa` contamination (`0/12`), but cannot rule out same-sex sample swaps without SNP fingerprinting (`Somalier`/`VerifyBamID`). Results come from one male lung line (`A549cHSF1`).
- **Small sample size (`n = 5` vs. `6`):** Leave-one-out jackknife (`n = 10`) loses power near cutoff boundaries (e.g., `HSPD1`: `log₂FC = 1.054 → 0.984`, `padj = 9.79e-190`).
- **Transcriptome-only Salmon index:** Built without a genomic decoy (`num_decoy_targets = 0`) to fit WSL2 `7.7 GiB` RAM. Passage number, incubator gradients, RIN, and protein-level validation are outside the public deposit.

---

## Key figures (`results/figures/`)

Figures are saved as 300-DPI PNG and raw editable vector SVG (`svg.fonttype = "none"`, no embedded bitmaps):

![Figure 1: FASTQ QC, PCA Outlier Rescue & 3'DGE Length Bias](results/figures/fig1_fastq_qc_pca_and_length_bias.png)
[Raw vector SVG](results/figures/fig1_fastq_qc_pca_and_length_bias.svg)

![Figure 2: Naive All-12 vs QC-Passed n=11 Volcano Plots](results/figures/fig2_naive_vs_qc_volcano.png)
[Raw vector SVG](results/figures/fig2_naive_vs_qc_volcano.svg)

![Figure 3: Top 35 Model B DEGs Heatmap Across All 12 Libraries](results/figures/fig3_top_hsf1_degs_heatmap.png)
[Raw vector SVG](results/figures/fig3_top_hsf1_degs_heatmap.svg)

![Figure 4: Pre-Ranked GSEA Pathway Enrichment Dotplot](results/figures/fig4_pathway_enrichment_dotplot.png)
[Raw vector SVG](results/figures/fig4_pathway_enrichment_dotplot.svg)

![Figure 5: Sex/HeLa Audit, DMSO_1 Basal HSF1 & 6-Axis Robustness](results/figures/fig5_proteostasis_audit_and_robustness.png)
[Raw vector SVG](results/figures/fig5_proteostasis_audit_and_robustness.svg)

---

## Repository structure

```text
rnaseq-fastq-salmon-hsf1-q1/
├── data/
│   ├── raw/fastq/               # 12 ENA raw FASTQ.gz files (gitignored; MD5 verified)
│   ├── raw/geo/                 # Author GEO tab-delimited counts & log2TPM (gitignored)
│   ├── refs/                    # GENCODE v50 transcripts.fa.gz (gitignored)
│   └── processed/               # Metadata, tx2gene map & aggregated gene count matrices
├── docs/
│   ├── STUDY_DESIGN.md          # Provenance, hypotheses & observed findings
│   └── PIPELINE_SPEC.md         # Modular Stages 00–05 & verification gates
├── results/
│   ├── qc/                      # fastp, FastQC, MultiQC v1.35 & tool_versions.txt
│   ├── salmon/                  # Dual-mode Salmon 2.14.0 quant.sf (24 runs)
│   ├── tables/                  # Checksums, QC, benchmark, DEGs, GSEA/ORA & JSONs
│   ├── figures/                 # Multi-panel PNG (300 DPI) + vector SVG (Fig 1–5)
│   ├── audits/                  # Metadata forensics, hypothesis audit & Reviewer #2
│   └── report.html              # Standalone audited HTML report
├── src/
│   ├── 00_fastq_to_salmon.sh    # WSL2 fastp + FastQC + dual Salmon + MultiQC
│   ├── 01_verify_fastq_and_metadata.py
│   ├── 02_salmon_qc_and_benchmark.py
│   ├── 03_deseq2_and_outlier_rescue.py
│   ├── 04_pathway_and_proteostasis_audit.py
│   └── 05_build_report.py
├── environment.yml
├── requirements.txt
├── .gitignore
├── LICENSE
└── README.md
```

---

## Quickstart

```bash
# Stage 00 (inside WSL2 Ubuntu-24.04; bootstraps micromamba + rna-salmon env):
bash src/00_fastq_to_salmon.sh

# Stages 01–05 (Python 3.10+ with pinned requirements.txt):
pip install -r requirements.txt
python src/01_verify_fastq_and_metadata.py
python src/02_salmon_qc_and_benchmark.py
python src/03_deseq2_and_outlier_rescue.py
python src/04_pathway_and_proteostasis_audit.py
python src/05_build_report.py
```
