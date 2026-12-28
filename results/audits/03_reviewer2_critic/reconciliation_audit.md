# Automated Anti-Hallucination & Reconciliation Audit (v2.0)

- **Project:** `C:\Users\xerkx\OneDrive\Desktop\bioinformatic\github_portfolio\rnaseq-fastq-salmon-hsf1-q1`
- **Severity Summary:** `BLOCKER=0` | `MAJOR=0` | `MINOR=6`
- **Tracked files locked (SHA-256):** `37`
- **Discovered upstream audits:** `{"stage1_forensics": ["results/audits/01_metadata_forensics/metadata_forensics_report.json"], "stage2_hypothesis": ["results/audits/02_hypothesis_audit/hypothesis_audit_report.json"], "critic_reports": ["results/audits/03_reviewer2_critic/reviewer2_critic_report.md"]}`

## Flagged Findings
- **[MINOR]** `results/tables/gsea_gobp_results.csv` (RAW_TABLE_ZERO_PERM_PVAL): Column `NOM p-val` has 70 exact-zero permutation values (format as `< 1/n_perm` in publication tables).
- **[MINOR]** `results/tables/gsea_gobp_results.csv` (RAW_TABLE_ZERO_PERM_PVAL): Column `FDR q-val` has 6 exact-zero permutation values (format as `< 1/n_perm` in publication tables).
- **[MINOR]** `results/tables/gsea_gobp_results.csv` (RAW_TABLE_ZERO_PERM_PVAL): Column `FWER p-val` has 6 exact-zero permutation values (format as `< 1/n_perm` in publication tables).
- **[MINOR]** `results/tables/gsea_hallmark_results.csv` (RAW_TABLE_ZERO_PERM_PVAL): Column `NOM p-val` has 7 exact-zero permutation values (format as `< 1/n_perm` in publication tables).
- **[MINOR]** `results/tables/gsea_hallmark_results.csv` (RAW_TABLE_ZERO_PERM_PVAL): Column `FDR q-val` has 1 exact-zero permutation values (format as `< 1/n_perm` in publication tables).
- **[MINOR]** `results/tables/gsea_hallmark_results.csv` (RAW_TABLE_ZERO_PERM_PVAL): Column `FWER p-val` has 1 exact-zero permutation values (format as `< 1/n_perm` in publication tables).

## Figure Format Audit (PNG + Vector)
- `fig1_fastq_qc_pca_and_length_bias`: PNG=910.0 KB | SVG=True | PDF=False
- `fig2_naive_vs_qc_volcano`: PNG=585.4 KB | SVG=True | PDF=False
- `fig3_top_hsf1_degs_heatmap`: PNG=255.6 KB | SVG=True | PDF=False
- `fig4_pathway_enrichment_dotplot`: PNG=484.7 KB | SVG=True | PDF=False
- `fig5_proteostasis_audit_and_robustness`: PNG=672.8 KB | SVG=True | PDF=False
