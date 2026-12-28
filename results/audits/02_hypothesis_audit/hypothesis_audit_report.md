# Counterfactual Hypothesis & Perturbation Audit Report (Expression Mode, v2.0)

- **Severity summary:** `BLOCKER=0` | `MAJOR=0` | `MINOR=1`
- **DAG gate:** **`SKIPPED_NO_HYPOTHESIS_SPEC`**
- **Within-batch permutation null:** **`PASS_NULL_CALIBRATED`** (`{"status": "PASS_NULL_CALIBRATED", "n_permutations": 50, "observed_degs_fdr": 256, "null_median_degs_fdr": 0.0, "null_q95_degs_fdr": 1.0}`)
- **Residual PCA:** **`WARNING_UNMODELED_LATENT_CONFOUNDER`** (`{'rPC1': 26.15, 'rPC2': 10.73, 'rPC3': 10.05}`)

## 1. Pre-Fitted Model Concordance
- **ModelA_vs_ModelB**: Jaccard=`0.6981`, Shared=`74`, Pearson `r=0.9214`, Spearman `ρ=0.8329`, Sign-Flips=`0.0%`, Top-20 Retained=`18/20`
- **ModelA_vs_ModelB_DefaultLen**: Jaccard=`0.6574`, Shared=`71`, Pearson `r=0.8698`, Spearman `ρ=0.8014`, Sign-Flips=`2.22%`, Top-20 Retained=`18/20`
- **ModelB_vs_ModelB_DefaultLen**: Jaccard=`0.9222`, Shared=`83`, Pearson `r=0.934`, Spearman `ρ=0.9673`, Sign-Flips=`2.3%`, Top-20 Retained=`20/20`

## 2. Counterfactual Perturbation Matrix (Empirical Bayes limma-trend)
- **P0_BatchOnly_Full** (`n_case=6`, `n_ctrl=6`): DEGs (`|LFC|>=1.0`) = `69` | (`|LFC|>=0.5`) = `159` | `d0=6.89` — *Empirical Bayes reference batch-only model*
- **P1_FullClinical_AllSamples** (`n_case=6`, `n_ctrl=6`): DEGs (`|LFC|>=1.0`) = `69` | (`|LFC|>=0.5`) = `159` | `d0=6.89` — *Full covariate model (Empirical Bayes limma-trend)*

## 3. Perturbation Concordance vs. Reference Model
- **P1_FullClinical_AllSamples_vs_P0_BatchOnly_Full**: Jaccard=`1.0`, Pearson `r=1.0`, Spearman `ρ=1.0`, Sign-Flips=`0.0%`

## 4. Cell-Composition & Interaction Checks
- Composition: `{"status": "SKIPPED_NO_IMMUNE_CSV"}`
- Sex interaction: `{"status": "SKIPPED_NO_BINARY_SEX"}`

## 5. Top-35 Primary DEGs Robustness Summary
- Verdict counts: `{'ROBUST': 35}`

---

## 6. Claim–Baseline–Falsification Triplets (`H1`–`H4`)

| ID | Claim & Quantitative Target | Explicit Baseline & Scope | Falsification Criterion | Observed Outcome & Verdict |
|---|---|---|---|---|
| **H1** | Standard full-transcript length correction in Salmon systematically biases `HT-3'DGE` TPMs toward shorter transcripts (`|ρ| ≥ 0.30`). | `Salmon 2.14.0 --noLengthCorrection` on the same trimmed FASTQs (`12,086` genes, `TPM ≥ 1`). | `|Spearman ρ| < 0.15` or `p ≥ 0.01`. | `ρ = -0.6539`, `D1 → D10` median shift `+3.838 log₂` units; DEGs `90 → 101`. **CONFIRMED** |
| **H2** | `par-cHSF1_37_DMSO_1` (`included: 0`) is a transcriptional outlier (basal HSF1 pre-activation), not a failed sequencing run. | Clean `DMSO_2–6` (`n = 5`) on raw depth, mapping %, `PC1 R²`, and basal CPM. | Low depth (`<20%` median), low mapping (`<70%`), or basal HSF1 `≤ 1.2×`. | `5.68M` reads, `89.05%` mapped, `PC1 z = -2.96`, `4.72×` basal `HSF1`; dropping lifts `PC1 R²` `0.114 → 0.9676`. **CONFIRMED** |
| **H3** | Independent from-scratch `fastp → Salmon` (GENCODE v50) counts reproduce published GEO Ensembl 101 counts (`median r ≥ 0.90`). | Authors' `GSE280707_Gene_expression_counts.csv.gz` (`58,854` shared Ensembl genes). | `median Pearson r < 0.85` across 12 libraries. | Median `r = 0.9555` (`min = 0.9526`), median `ρ = 0.8898`, count ratio `1.009`. **CONFIRMED** |
| **H4** | Core HSF1 proteostasis induction survives 6/6 perturbations including jackknife (`11/11`) and non-circular LOGO mitoribosomal adjustment. | Model B (`n = 11`, `noLenCorr`, `PyDESeq2` `~condition`). | Fails any of `P1`–`P6` (`padj ≥ 0.05`, sign flip, or `|LFC| < 1.0`). | `28/35` **`ROBUST`** (`6/6`), `3/35` `MITO_CONFOUND_SENSITIVE` (`ZFAND2A`, `CNTN1`, `PPIF`), `3/35` `ANNOTATION_OR_QUANT_SENSITIVE`, `1/35` `FRAGILE` (`FKBP4`). **CONFIRMED** |

---

## 7. Formula-by-Formula & Causal DAG Justification

| Term / Step | Causal Role | Included In | Rationale |
|---|---|---|---|
| `condition` (`dox` vs. `DMSO`) | **Exposure** | Models A, B, B-Default | Primary experimental perturbation (`1 µg/mL` doxycycline, `24 h` vs. vehicle). |
| `DMSO_1` exclusion (`included: 0`) | **Technical/Pre-Treatment Outlier Gate** | Model B (`n = 11`) | Pre-stressed / leaky basal cHSF1 control well (`4.72×` `HSF1`, `PC1 z = -2.96`). Not a post-treatment collider; Model A (`n = 12`) kept as sensitivity check. |
| `mito_z` (93-gene mitoribosome/OXPHOS Z-score, LOGO) | **Competing Off-Target Pathway / Stress Mediator Check** | Stage 04 `P6` only | Doxycycline inhibits mitochondrial translation (`Mann-Whitney p = 0.0043`). Applied strictly via **Leave-One-Gene-Out (LOGO)** as a *stress test* (`P6`) rather than primary adjustment to avoid over-adjusting true total effects. |
| `flowcell_id` / `reported_sex` | **Constant (Rank-1)** | Audited, omitted from GLM | All 12 runs share `NB501288:872:H57MLBGXJ` lane 1 and are genetically male (`A549`). |

### Reconciliation Between `perturbation_audit.py` and Stage 04
The generic `perturbation_audit.py` script ran Empirical Bayes `limma-trend` on `all12` without external covariate columns, classifying `35/35` Model B top DEGs as `ROBUST` under that narrower check. Stage 04 (`src/04_pathway_and_proteostasis_audit.py`) enforces the **stricter 6-axis protocol-specific matrix** (`P1`–`P6`), properly downgrading `7/35` genes (`ZFAND2A`, `CNTN1`, `PPIF`, `PCSK5`, `ENSG00000289839`, `DEFB1`, `FKBP4`) so **only `28/35` (`6/6` passes)** carry the `ROBUST` label.

---

## 8. Explicit Untested Space & Human Scientific Judgment Questions

- **Untested Space:** No protein-level validation (Western/proteomics for HSP70/HSP90), no `dox`-only empty-vector control (A549 without `cHSF1` transgene) to definitively separate doxycycline mitochondrial off-targets from HSF1-driven metabolic crosstalk, no decoy genome during transcriptome-only indexing, and `PMC12917913` full-text methods remain behind API embargo.
- **Human Judgment Questions:**
  1. Should `HSPD1` (`log₂FC = 1.054 → 0.984`, `padj = 9.79e-190`) be discussed as a biologically retained chaperone despite dipping `0.016 log₂` below the hard `1.0` cutoff?
  2. For follow-up `RT-qPCR` validation, should priority go solely to the `28/35` `ROBUST` core or also include `FKBP4` (`16` rescued, `FRAGILE` `4/6`)?
  3. Given the `p = 0.0043` mitoribosomal shift, would you add an empty-vector `A549 + dox` control cohort if running a wet-lab replication?
