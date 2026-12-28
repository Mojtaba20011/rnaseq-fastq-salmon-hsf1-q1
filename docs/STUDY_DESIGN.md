# Study Design & Executed Forensic Audit (`GSE280707`)

> **Status:** Complete & Self-Audited — All Stages `00` through `05` executed from raw FASTQ reads (`PRJNA1180069`) through counterfactual audits and standalone HTML reporting.

---

## 1. Primary Source & Provenance

- **NCBI GEO Series:** `GSE280707` (SubSeries of SuperSeries `GSE304320`; sibling SubSeries: `GSE304317`)
- **ENA / SRA BioProject:** `PRJNA1180069`
- **Official PubMed Title:** *Dominant-negative TP53 mutations potentiated by the HSF1-regulated proteostasis network* (GEO series record appends `[1]`)
- **Authors & Journal:** Halim S, Sebastian RM, Liivak KE, Patrick JE, Hui T, ..., Shoulders MD — *Molecular Cell*, Jan 22, 2026; `86(2):345-361.e6`
- **Identifiers:** DOI `10.1016/j.molcel.2025.12.013` | PMID `41539306` | PMCID `PMC12917913`
- **GEO Supplementary Files (verified tab-delimited despite `.csv.gz` extension):**
  - `GSE280707_Gene_expression_counts.csv.gz` (`708,067` bytes, `60,279 × 15`)
  - `GSE280707_Gene_expression_log2TPM.csv.gz` (`1,711,354` bytes)

---

## 2. Experimental Design

- **Model System:** Human `A549cHSF1` lung alveolar adenocarcinoma cells (male donor line) expressing constitutively active HSF1 under a tet-repressor.
- **Contrast:** Doxycycline (`dox`, `1 µg/mL`, `24 h`) vs. Vehicle Control (`DMSO`), at `37 °C`.
- **Cohort:** `n = 12` raw single-end `~50 bp` `HT-3'DGE` libraries (`NB501288:872:H57MLBGXJ`, `2.377 GB` total gzipped FASTQ).
  - Control (`DMSO`): `GSM8604613` (`par-cHSF1_37_DMSO_1`, **`included: 0`** in GEO metadata), `GSM8604615`–`GSM8604621` (`DMSO_2`–`DMSO_6`).
  - Treated (`dox`): `GSM8604622`–`GSM8604629` (`dox_1`–`dox_6`).
- **Clean QC Cohort:** `n = 11` (`5` DMSO vs. `6` dox) after confirming the transcriptional outlier signature of `par-cHSF1_37_DMSO_1`.

---

## 3. Pre-Registered Hypotheses & Executed Verdicts

| Hypothesis | Test Executed | Key Measured Outcome | Verdict |
|---|---|---|---|
| **H1 — 3'DGE Length-Correction Bias** | Dual-mode `Salmon 2.14.0` (`--noLengthCorrection` vs. default) across `12,086` expressed genes (`TPM ≥ 1`) | `Spearman ρ = -0.6539`; `D1` to `D10` median shift `+3.838 log₂` units; DEGs `90 → 101` (`Jaccard = 0.7685`) | **CONFIRMED** |
| **H2 — Author-Excluded `DMSO_1` Forensics** | Read QC + mapping + PCA (`n=12` vs. `n=11`) + basal HSF1/chaperone CPM | Normal depth (`5.68M`, `89.05%` mapped) but `PC1 z = -2.96`, `4.72×` basal `HSF1`; excluding rescues `PC1 R²` from **`0.114 → 0.9676`** | **CONFIRMED** |
| **H3 — Independent Benchmark vs. GEO** | Per-sample correlation vs. deposited Ensembl 101 counts (`58,854` shared genes) | Median Pearson `r = 0.9555`, Spearman `ρ = 0.8898`, count ratio `1.009`; `P5` DEGs = `87` | **CONFIRMED** |
| **H4 — HSF1 Specificity vs. Doxycycline Mito-Stress** | 6-axis audit (`P1`–`P6`) incl. 11/11 jackknife & LOGO 93-gene mitoribosomal adjustment | Mitoribosome shift `p = 0.0043`; **`28/35` `ROBUST` (`6/6`)**, `3/35` `MITO_CONFOUND_SENSITIVE` (`ZFAND2A`, `CNTN1`, `PPIF`), `3/35` `ANNOTATION_OR_QUANT_SENSITIVE`, `1/35` `FRAGILE` (`FKBP4`) | **CONFIRMED** |
