# Pipeline Specification & Executed Verification Gates (`GSE280707`)

> **Status:** Executed End-to-End — All Stages `00` through `05` verified with pinned versions and zero-trust post-run audits.

---

## Executed Module Summary

| Stage | Script | Environment & Key Parameters | Verified Key Outputs |
|---|---|---|---|
| **00** | `src/00_fastq_to_salmon.sh` | WSL2 Ubuntu-24.04 (`micromamba`); `fastp 1.4.0`, `FastQC v0.13.0`, `Salmon 2.14.0` (dual-mode `--noLengthCorrection` and default, GENCODE v50, library type `SF`), `MultiQC 1.35` | `results/qc/multiqc_report.html`, `results/qc/tool_versions.txt`, `24` `quant.sf` files |
| **01** | `src/01_verify_fastq_and_metadata.py` | ENA MD5 + SHA-256 verification (`12/12` PASS, `2.377 GB`); GEO delimiter check (`TAB` despite `.csv.gz`); GENCODE v50 `tx2gene` (`670,670 → 86,411`); filter `count ≥ 10` in `≥ 3` samples | `data/processed/*`, `results/tables/fastq_checksum_ledger.csv`, `audit_summary.json` |
| **02** | `src/02_salmon_qc_and_benchmark.py` | Per-sample read/mapping QC; genetic sex/HeLa check (`12/12` male); PCA (`n=12` vs `n=11`); GEO benchmark (`58,854` genes); 3'DGE length-decile bias | `results/tables/qc_metrics.csv`, `geo_benchmark_metrics.csv`, `length_bias_deciles.csv`, `fig1_*.png/.svg` |
| **03** | `src/03_deseq2_and_outlier_rescue.py` | `PyDESeq2` (`~condition`, `dox vs. DMSO`, `padj < 0.05`, `|log₂FC| ≥ 1.0`) for Model A (`n=12`, `91` DEGs), Model B (`n=11`, `90` DEGs; `82` after `lfc_shrink()`), Model B-Default (`n=11`, `101` DEGs) | `deseq2_*.csv`, `model_comparison_summary.csv`, `fig2_*.png/.svg`, `fig3_*.png/.svg` |
| **04** | `src/04_pathway_and_proteostasis_audit.py` | `gseapy.prerank` (`1,000` permutations, `seed=42`, `10,512` genes) on `MSigDB_Hallmark_2020` (`10` terms) & `GO_Biological_Process_2023` (`60` terms); expressed-background ORA (`MSigDB_Hallmark_2020`, `GO_Biological_Process_2023`, `57` terms); 6-axis perturbation matrix (`P1`–`P6`) | `gsea_*.csv`, `ora_qc_n11_results.csv`, `top35_perturbation_robustness.csv`, `proteostasis_audit_summary.json`, `fig4_*.png/.svg`, `fig5_*.png/.svg` |
| **05** | `src/05_build_report.py` | Standalone self-contained HTML with strictly filtered Top-20 DEGs (`0` `not_sig` rows), `< 0.001` permutation p-value floors, base64 300 DPI figures, and Section 5 Self-Audit | `results/report.html` |

---

## Audit-Runs-LAST Verification Gates

1. **`bio-metadata-forensics`:** `results/audits/01_metadata_forensics/` (`BLOCKER=0`, `MAJOR=0`, `MINOR=0`).
2. **`bio-hypothesis-auditor`:** `results/audits/02_hypothesis_audit/` (`BLOCKER=0`, `MAJOR=0`, `MINOR=1`).
3. **`bio-reviewer2-critic`:** `results/audits/03_reviewer2_critic/` — automated reconciliation lock confirms `BLOCKER=0`, `MAJOR=0`.
