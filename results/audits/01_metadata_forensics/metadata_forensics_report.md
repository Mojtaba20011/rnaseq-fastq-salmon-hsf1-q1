# Zero-Trust Metadata Forensics Report (v2.0)

- **Metadata file:** `github_portfolio\rnaseq-fastq-salmon-hsf1-q1\data\processed\metadata_all12.csv` (12 raw rows, SHA-256 `b3d93cb4ee57f309`)
- **Evaluated unique samples:** `12`
- **Severity summary:** `BLOCKER=0` | `MAJOR=0` | `MINOR=0`

## 1. String Hygiene & Censoring Issues
- None detected.

## 2. Pseudoreplication, Within-Subject Consistency & ID Alignment
- Matrix columns: `12` | Matched raw: `12` | Orphans: `0`
- Pseudoreplication: **`NOT_CHECKED_NO_SUBJECT_COL`** | dedup_rule=`NA`

## 3. Covariate Confounding, Design Rank & VIF
- Categorical **`reported_sex`** vs `condition`: **DEGENERATE_SINGLE_LEVEL** (`NA`, `p=NA`, Cramér's `V=NA`)
- Continuous **`_auto_total_signal`** vs `condition`: **PASS_BALANCED** (`MannWhitneyU`, `p=0.4848`, Cliff's `d=-0.2778`, min-max=`[3315303.0, 4633469.0]`, Q5–Q95=`[3457175.25, 4603409.5]`)
- Continuous **`_auto_detected_features`** vs `condition`: **PASS_BALANCED** (`MannWhitneyU`, `p=0.5887`, Cliff's `d=-0.2222`, min-max=`[17770.0, 20215.0]`, Q5–Q95=`[17870.5, 19956.75]`)
- Design rank & VIF: **`SKIPPED_INSUFFICIENT_COMPLETE_ROWS`** (rank=`NA`/NA, high_vif=`[]`)

## 4. Genetic Sex-Check & Cross-Contamination
- Status: **COMPLETED** | Flag counts: `{'CONCORDANT': 12}`
- **Warning:** `UNIMODAL_POSSIBLE_SINGLE_SEX_COHORT`

## 5. Library QC, Robust MAD PCA & Pairwise Correlation
- Status: **WARNING_QC_OUTLIERS_DETECTED** | PC variance %: `{'PC1': 24.44, 'PC2': 12.9, 'PC3': 8.86, 'PC4': 8.32, 'PC5': 7.57}` | Flagged: `1`
- PC–Covariate `R²`: `{"condition": {"PC1": 0.072, "PC2": 0.8642, "PC3": 0.014, "PC4": 0.0401, "PC5": 0.0035}, "_auto_total_signal": {"PC1": 0.1014, "PC2": 0.108, "PC3": 0.3918, "PC4": 0.0217, "PC5": 0.3048}, "_auto_detected_features": {"PC1": 0.3904, "PC2": 0.1193, "PC3": 0.1849, "PC4": 0.006, "PC5": 0.2793}}`

## 6. Untested Space (Explicit Blind Spots)
- Pseudoreplication and within-subject consistency were NOT checked because no --subject-col was supplied.
- Same-sex sample swaps (Female<->Female or Male<->Male) CANNOT be detected by XIST/Y-chr expression; requires SNP fingerprinting (e.g., Somalier/VerifyBamID) from BAM/FASTQ.
- Unmeasured clinical/experimental confounders (medication, severity, onset time, comorbidities, operator) are NOT audited unless supplied as metadata columns.
- Assay-specific upstream QC (FASTQ adapter/base quality, RNA RIN/DV200, LC-MS retention drift, VCF build/MAPQ=0 mappability) requires external upstream checks.

---

## 7. Executive Forensic Decision Gate & Upstream FASTQ Findings

- **Raw FASTQ Cryptographic Verification (`PRJNA1180069`):** `12/12` files (`SRR31173428`–`SRR31173439`, `2,376,949,765` bytes / `2.377 GB`) passed official ENA MD5 and exact byte-size checks (`results/tables/fastq_checksum_ledger.csv`).
- **Flowcell & Lane Batch Check:** Sampling the first 2,000 read headers per FASTQ confirms a **single Illumina NextSeq 500 run/flowcell** (`NB501288:872:H57MLBGXJ`, lane `1`) across all 12 runs — zero flowcell batch confounding.
- **GEO Supplementary Delimiter Trap:** Both `GSE280707_Gene_expression_counts.csv.gz` (`708,067` bytes, `60,279 × 15`) and `GSE280707_Gene_expression_log2TPM.csv.gz` (`1,711,354` bytes) carry `.csv.gz` extensions and are labeled *"comma-separated file"* in GEO metadata, yet are **actually tab-separated (`\t`)**. Downstream ingestion explicitly enforces `sep="\t"`.
- **Decision Gate — `GSM8604613` (`par-cHSF1_37_DMSO_1`, `included: 0`):**
  - *Observed evidence:* Normal sequencing depth (`5,677,351` raw reads), normal mapping (`89.05%`), and highest detected gene count (`20,215`), yet flagged as the single PCA outlier (`PC1 z = -2.96` in `n = 12` PCA, depressing `PC1` condition `R²` to `0.114`) with elevated basal `HSF1` (`4.72×`), `BAG3` (`2.72×`), `DNAJB1` (`1.76×`), `HSPA1A` (`1.55×`), and `HSP90AA1` (`1.35×`) relative to clean `DMSO_2–6`.
  - *Trade-off & Resolution:* Retaining `DMSO_1` (`Model A`, `n = 12`, `91` DEGs) preserves replicate count (`6` vs. `6`) but masks `16` DEGs (`13` crossing `padj < 0.05`) and degrades `PC1 R²`. Excluding `DMSO_1` (`Model B`, `n = 11`, `90` DEGs; `82` shrunk) concordantly matches the authors' official `included: 0` GEO annotation and lifts `PC1 R²` to **`0.9676`**. Both models are retained side-by-side as counterfactual sensitivity checks.
