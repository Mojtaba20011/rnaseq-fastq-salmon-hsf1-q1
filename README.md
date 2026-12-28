# End-to-End Raw FASTQ → Salmon Bulk RNA-seq Forensic Audit (`GSE280707`)

![Status](https://img.shields.io/badge/Status-Complete%20%26%20Self--Audited-009E73)
![Dataset](https://img.shields.io/badge/GEO-GSE280707%20%7C%20PRJNA1180069-0072B2)
![Workflow](https://img.shields.io/badge/Upstream-fastp%20%7C%20FastQC%20%7C%20Salmon%202.14%20%7C%20MultiQC-3776AB)
![Stats](https://img.shields.io/badge/Downstream-PyDESeq2%20%7C%20GSEA%20%7C%20Reviewer%20%232-E69F00)
![License](https://img.shields.io/badge/License-MIT-lightgrey)

An end-to-end, reproducible bulk RNA-seq pipeline starting from **12 raw FASTQ files (`2.377 GB`)** on **WSL2 Ubuntu-24.04** (`fastp 1.4.0` → `FastQC v0.13.0` → dual-mode `Salmon 2.14.0` → `MultiQC 1.35` → `PyDESeq2` → `GSEA/ORA`) with zero-trust metadata forensics, protocol-aware quantification auditing, independent benchmarking against published GEO counts, and a 6-axis counterfactual perturbation audit.

---

## The "10% Biological & Technical Insight" — Pitfalls Caught

1. **Author-Excluded Outlier Diagnosed (`GSM8604613` / `par-cHSF1_37_DMSO_1`):** Despite normal sequencing depth (`5,677,351` reads, `89.05%` Salmon mapping rate, `20,215` detected genes), `DMSO_1` hijacks `PC1` (`z = -2.96`) in `n = 12` PCA and exhibits **4.72× elevated basal `HSF1`**, **2.72× `BAG3`**, **1.76× `DNAJB1`**, **1.55× `HSPA1A`**, and **1.35× `HSP90AA1`** relative to clean `DMSO_2–6` (leaky basal cHSF1 / pre-stressed well). Excluding `DMSO_1` restores treatment separation onto `PC1` (**`R² = 0.114 → 0.9676`**).
2. **3'DGE Transcript-Length Bias in Salmon (`--noLengthCorrection` vs. Default):** Because `GSE280707` uses `HT-3'DGE` (single-end 3'-end capture), running Salmon with default full-transcript length correction produces a massive length-dependent distortion across `12,086` expressed genes (`TPM ≥ 1`): **`Spearman ρ = -0.6539`**, shifting median `log₂(TPM_default / TPM_noLengthCorrection)` by **`+3.838` `log₂` units** from short decile `D1` (`-0.627`) to long decile `D10` (`-4.465`), and inflating Model B's DEG callset from **`90` to `101` DEGs** (`Jaccard = 0.7685`).
3. **GEO Supplementary Delimiter Trap:** Both `GSE280707_Gene_expression_counts.csv.gz` (`60,279 × 15`) and `GSE280707_Gene_expression_log2TPM.csv.gz` carry `.csv.gz` extensions and are described as comma-separated in GEO metadata, yet are **actually tab-separated (`\t`)**.
4. **Doxycycline Mitoribosomal Stress Check (Non-Circular LOGO):** A 93-gene mitoribosomal/OXPHOS score shifts significantly between `dox` and clean `DMSO` (**Mann-Whitney `p = 0.0043`**), reflecting expected doxycycline suppression of mitochondrial translation. Adjusting Top-35 DEGs via **Leave-One-Gene-Out (LOGO)** mitoribosomal regression flags **`3` genes (`ZFAND2A`, `CNTN1`, `PPIF`)** as `MITO_CONFOUND_SENSITIVE` while **`28/35`** pass `6/6` checks as strictly **`ROBUST`**.
5. **Cell-Line Identity & HeLa Contamination Audit:** Genetic sex-checking (`XIST` vs. Y-chromosome markers) confirms **`12/12` verified male A549 libraries** (`max XIST = 0.0`, `min RPS4Y1 = 8.891 log₂CPM+1`, zero female `HeLa` cross-contamination), and FASTQ headers confirm **1 single flowcell (`NB501288:872:H57MLBGXJ`)** across all 12 runs.

---

## Pipeline Architecture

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

## Executed Results Summary (`GSE280707`)

- **Primary Publication:** Halim et al., *Molecular Cell* (Jan 22, 2026), `86(2):345-361.e6` — *"Dominant-negative TP53 mutations potentiated by the HSF1-regulated proteostasis network"* (DOI: `10.1016/j.molcel.2025.12.013`, PMID: `41539306`, PMCID: `PMC12917913`; GEO `GSE280707` SubSeries of SuperSeries `GSE304320`; BioProject `PRJNA1180069`).
- **Upstream FASTQ → Salmon QC (`results/qc/multiqc_report.html`):**
  - `12/12` ENA MD5 & byte-size checksums passed (`2,376,949,765` bytes total; single flowcell `NB501288:872:H57MLBGXJ`).
  - Median raw reads: **`5,348,302`** (`3,772,425–6,296,419`); median `fastp` retention: **`91.56%`**; median post-trim Q30: **`90.02%`**.
  - Median `Salmon 2.14.0` selective-alignment mapping rate on GENCODE v50 (`670,670` transcripts → `86,411` Ensembl genes): **`89.05%`** (`87.85%–89.9%`), detected library format: **`SF`**.
- **Independent Benchmark vs. Author GEO Counts (`58,854` shared Ensembl genes):**
  - Median Pearson `r = 0.9555` (`min = 0.9526`), median Spearman `ρ = 0.8898`, median total-count ratio **`1.009`**.
- **Differential Expression (`PyDESeq2`, `dox vs. DMSO`, `padj < 0.05`, `|log₂FC| ≥ 1.0`):**
  - **Model A (Naive All-12, `noLenCorr`, `10,883` genes):** **`91`** DEGs (`85` Up, `6` Down).
  - **Model B (QC-Passed `n = 11`, `noLenCorr`, `10,622` genes — Primary):** **`90`** DEGs (`83` Up, `7` Down); **`82`** DEGs after empirical Bayes shrinkage via `lfc_shrink()`.
  - **Model A vs. Model B:** `74` shared | **`16` rescued** (`13` newly crossing `padj < 0.05`, `3` boundary `|log₂FC|` shifts; top: `FKBP4`, `PLOD1`, `TNFRSF10D`, `BTBD6`) | **`17` pruned** (`4` losing `padj < 0.05`, `13` boundary `|log₂FC|` shifts incl. `HSPD1`: `log₂FC = 1.054 → 0.984, padj = 9.79e-190`) | `Jaccard = 0.6916`, genome-wide Pearson `r = 0.9214`, Spearman `ρ = 0.8329`.
  - **Model B-Default (`n = 11`, default length correction, `10,851` genes):** **`101`** DEGs (`96` Up, `5` Down); `83` shared with Model B (`Jaccard = 0.7685`).
- **Pathway Enrichment (`10,512` unique ranked symbols, `1,000` permutations, `seed=42`):**
  - **GSEA `MSigDB_Hallmark_2020`:** **`10`** pathways (`FDR < 0.05`), led by *UV Response Up* (`NES = +2.24`, `FDR < 0.001`), *Apical Surface* (`+2.03`), *mTORC1 Signaling* (`+2.03`), and *E2F Targets* (`-1.88`).
  - **GSEA `GO_Biological_Process_2023`:** **`60`** pathways (`FDR < 0.05`), led by *Response To Unfolded Protein (GO:0006986)* (`NES = +2.77`, `FDR < 0.001`), *Cellular Response To Heat (GO:0034605)* (`+2.56`), and *Chaperone-Mediated Protein Complex Assembly (GO:0051131)* (`+2.49`).
  - **Expressed-Background ORA (`MSigDB_Hallmark_2020`, `GO_Biological_Process_2023`, `90` DEGs vs. `10,512` background):** **`57`** significant terms (`FDR < 0.05`).
- **6-Axis Counterfactual Self-Audit (`Top 35` Model B DEGs):**
  - **`ROBUST` (`6/6`):** **`28/35`** (including `HSP90AA1`, `HSP90AB1`, `HSPA1A`, `HSPA6`, `HSPH1`, `HSPB1`, `HSPB8`, `HSPE1`, `DNAJA1`, `DNAJB1`, `BAG3`, `SERPINH1`, `AHSA1`, `CHORDC1`, `CRYAB`, `CLU`, `HIKESHI`).
  - **`MITO_CONFOUND_SENSITIVE` (`5/6`):** **`3/35`** (`ZFAND2A`, `CNTN1`, `PPIF`).
  - **`ANNOTATION_OR_QUANT_SENSITIVE` (`5/6`):** **`3/35`** (`PCSK5`, `ENSG00000289839`, `DEFB1`).
  - **`FRAGILE` (`4/6`):** **`1/35`** (`FKBP4`).
- **Standalone Interactive Report:** Open [`results/report.html`](./results/report.html).

---

## Scope & Concordance with the Original Paper (Halim et al. 2026)

This repository is an independent **upstream FASTQ-to-DEG methodological re-analysis** of `GSE280707` (`A549cHSF1`, `dox vs. DMSO`), not a reproduction of the paper's `TP53` deep mutational scanning (`GSE304317` sibling SubSeries under `GSE304320`). Because `PMC12917913` full-text XML is currently unavailable via automated API fetch (HTTP 500/embargo boundary), concordance checks were grounded strictly against PubMed metadata, GEO series/sample records, and the authors' deposited `GSE280707_Gene_expression_counts.csv.gz` (`P5`, `87` DEGs at `n = 11`, median `r = 0.9555`).

### Limitations & Untested Space (Blind Spots)
- **No empty-vector `dox`-only control:** Without `A549 + dox` lacking `cHSF1`, the LOGO mitoribosomal adjustment (`p = 0.0043`) is a statistical sensitivity test rather than proof of complete causal independence from tetracycline mitochondrial effects.
- **Same-sex (`M↔M`) swaps & single cell line:** Transcriptomic sex-checking (`XIST` vs. Y-chr markers) detects female/`HeLa` contamination (`0/12`), but cannot exclude same-sex sample swaps without SNP fingerprinting (`Somalier`/`VerifyBamID`). Findings come from one engineered male lung line (`A549cHSF1`).
- **Small replicate power (`n = 5` vs. `6`):** Leave-one-out jackknife (`n = 10`) has limited power near threshold boundaries (e.g., `HSPD1`: `log₂FC = 1.054 → 0.984`, `padj = 9.79e-190`).
- **Transcriptome-only Salmon index & no wet-lab validation:** Indexed without a genomic decoy (`num_decoy_targets = 0`) to fit WSL2 `7.7 GiB` RAM, and unmeasured confounders (passage number, incubator gradient, RIN) or protein-level changes (Western/proteomics) are outside the public deposit.

---

## Generated Key Figures (`results/figures/`)

All figures are exported as **300 DPI PNG + 100% pure editable raw vector SVG** (`svg.fonttype = "none"`, zero embedded raster bitmaps):

![Figure 1: FASTQ QC, PCA Outlier Rescue & 3'DGE Length Bias](results/figures/fig1_fastq_qc_pca_and_length_bias.png)
📄 **[Raw Editable Vector SVG](results/figures/fig1_fastq_qc_pca_and_length_bias.svg)**

![Figure 2: Naive All-12 vs QC-Passed n=11 Volcano Plots](results/figures/fig2_naive_vs_qc_volcano.png)
📄 **[Raw Editable Vector SVG](results/figures/fig2_naive_vs_qc_volcano.svg)**

![Figure 3: Top 35 Model B DEGs Heatmap Across All 12 Libraries](results/figures/fig3_top_hsf1_degs_heatmap.png)
📄 **[Raw Editable Vector SVG](results/figures/fig3_top_hsf1_degs_heatmap.svg)**

![Figure 4: Pre-Ranked GSEA Pathway Enrichment Dotplot](results/figures/fig4_pathway_enrichment_dotplot.png)
📄 **[Raw Editable Vector SVG](results/figures/fig4_pathway_enrichment_dotplot.svg)**

![Figure 5: Sex/HeLa Audit, DMSO_1 Basal HSF1 & 6-Axis Robustness](results/figures/fig5_proteostasis_audit_and_robustness.png)
📄 **[Raw Editable Vector SVG](results/figures/fig5_proteostasis_audit_and_robustness.svg)**

---

## Repository Structure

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
│   ├── figures/                 # Q1 multi-panel PNG (300 DPI) + vector SVG (Fig 1–5)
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
