#!/usr/bin/env python3
"""
Stage 01: Raw FASTQ Integrity Verification, GEO Metadata Forensics,
GENCODE v50 tx2gene Parsing, and Dual-Mode Salmon Gene-Level Aggregation.

Outputs:
  - data/raw/geo/GSE280707_Gene_expression_counts.csv.gz (downloaded if absent)
  - data/raw/geo/GSE280707_Gene_expression_log2TPM.csv.gz (downloaded if absent)
  - data/processed/metadata_all12.csv
  - data/processed/metadata_qc11.csv
  - data/processed/ensembl_to_symbol.csv
  - data/processed/counts_no_len_corr_raw_all12.csv
  - data/processed/counts_no_len_corr_all12.csv
  - data/processed/counts_no_len_corr_qc11.csv
  - data/processed/counts_default_len_corr_qc11.csv
  - data/processed/tpm_no_len_corr_all12.csv
  - data/processed/tpm_default_len_corr_all12.csv
  - results/tables/fastq_checksum_ledger.csv
  - results/tables/audit_summary.json
"""

from __future__ import annotations

import gzip
import hashlib
import json
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
FASTQ_DIR = ROOT / "data" / "raw" / "fastq"
GEO_DIR = ROOT / "data" / "raw" / "geo"
REF_FASTA = ROOT / "data" / "refs" / "gencode.v50.transcripts.fa.gz"
PROC_DIR = ROOT / "data" / "processed"
TABLES_DIR = ROOT / "results" / "tables"
SALMON_NO_LC = ROOT / "results" / "salmon" / "no_len_corr"
SALMON_DEF_LC = ROOT / "results" / "salmon" / "default_len_corr"

BIOPROJECT = "PRJNA1180069"
GEO_SERIES = "GSE280707"
GEO_SUPPL_URLS = {
    "GSE280707_Gene_expression_counts.csv.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE280nnn/GSE280707/suppl/"
        "GSE280707_Gene_expression_counts.csv.gz"
    ),
    "GSE280707_Gene_expression_log2TPM.csv.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE280nnn/GSE280707/suppl/"
        "GSE280707_Gene_expression_log2TPM.csv.gz"
    ),
}

# Verified NCBI GEO accession mapping (GSE280707)
GEO_GSM_MAP = {
    "par-cHSF1_37_DMSO_1": ("GSM8604613", "DMSO", 1, 0),
    "par-cHSF1_37_DMSO_2": ("GSM8604615", "DMSO", 2, 1),
    "par-cHSF1_37_DMSO_3": ("GSM8604616", "DMSO", 3, 1),
    "par-cHSF1_37_DMSO_4": ("GSM8604618", "DMSO", 4, 1),
    "par-cHSF1_37_DMSO_5": ("GSM8604619", "DMSO", 5, 1),
    "par-cHSF1_37_DMSO_6": ("GSM8604621", "DMSO", 6, 1),
    "par-cHSF1_37_dox_1": ("GSM8604622", "dox", 1, 1),
    "par-cHSF1_37_dox_2": ("GSM8604624", "dox", 2, 1),
    "par-cHSF1_37_dox_3": ("GSM8604625", "dox", 3, 1),
    "par-cHSF1_37_dox_4": ("GSM8604626", "dox", 4, 1),
    "par-cHSF1_37_dox_5": ("GSM8604628", "dox", 5, 1),
    "par-cHSF1_37_dox_6": ("GSM8604629", "dox", 6, 1),
}

# Fallback official ENA metadata in case offline during re-run
FALLBACK_ENA = {
    "SRR31173428": ("par-cHSF1_37_dox_6", 238210029, "524251a26e70b28ca7b3d665d1079388"),
    "SRR31173429": ("par-cHSF1_37_dox_5", 230059267, "393e229bba8f4c401f418eedb8fe58e6"),
    "SRR31173430": ("par-cHSF1_37_dox_4", 204160298, "feaa53bb36b1d082b0f59f1a87258d3e"),
    "SRR31173431": ("par-cHSF1_37_dox_3", 142220500, "0ab0bc5d0edd4aca169f93fc99f668f7"),
    "SRR31173432": ("par-cHSF1_37_dox_2", 183799639, "2b00d1dc9e2388b58cf319304a44f3d0"),
    "SRR31173433": ("par-cHSF1_37_dox_1", 235888673, "bb6d6fe36fa1f19e32286747f8aa1d9f"),
    "SRR31173434": ("par-cHSF1_37_DMSO_6", 177869917, "d50c5610d2f83254935bb2f5698354ee"),
    "SRR31173435": ("par-cHSF1_37_DMSO_5", 149562389, "4852e91b8a081a38d6f0a903f1a072a4"),
    "SRR31173436": ("par-cHSF1_37_DMSO_4", 189675822, "84b9435c1be95fd3b454c7f59fe8212c"),
    "SRR31173437": ("par-cHSF1_37_DMSO_3", 214792331, "438f0244923d7775a90c1e5d2fb4830e"),
    "SRR31173438": ("par-cHSF1_37_DMSO_2", 197920389, "9034c5442dc69d70e83305c75ef7176f"),
    "SRR31173439": ("par-cHSF1_37_DMSO_1", 212790511, "2a73e81b9f4e945975a84c90d394db1d"),
}


def compute_hashes(path: Path) -> tuple[int, str, str]:
    md5 = hashlib.md5()
    sha256 = hashlib.sha256()
    size = 0
    with path.open("rb") as f:
        while chunk := f.read(1024 * 1024):
            size += len(chunk)
            md5.update(chunk)
            sha256.update(chunk)
    return size, md5.hexdigest(), sha256.hexdigest()


def fetch_ena_metadata() -> dict[str, tuple[str, int, str]]:
    url = (
        f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={BIOPROJECT}"
        "&result=read_run&fields=run_accession,sample_title,fastq_bytes,fastq_md5&format=json"
    )
    try:
        rows = json.loads(urllib.request.urlopen(url, timeout=15).read().decode("utf-8"))
        return {
            r["run_accession"]: (r["sample_title"], int(r["fastq_bytes"]), r["fastq_md5"])
            for r in rows
        }
    except Exception as exc:
        print(f"[WARN] Could not reach ENA API ({exc}); using cached verified checksums.")
        return FALLBACK_ENA


def sample_fastq_flowcell(fq_path: Path, max_reads: int = 2000) -> tuple[str, str]:
    flowcells = set()
    lanes = set()
    with gzip.open(fq_path, "rt") as f:
        for i in range(max_reads):
            hdr = f.readline()
            if not hdr:
                break
            f.readline()
            f.readline()
            f.readline()
            parts = hdr.strip().split()
            if len(parts) >= 2:
                toks = parts[1].split(":")
                if len(toks) >= 4:
                    flowcells.add(":".join(toks[:3]))
                    lanes.add(toks[3])
    return ",".join(sorted(flowcells)), ",".join(sorted(lanes))


def download_geo_supplementary() -> dict[str, dict]:
    GEO_DIR.mkdir(parents=True, exist_ok=True)
    geo_info = {}
    for fname, url in GEO_SUPPL_URLS.items():
        dst = GEO_DIR / fname
        if not dst.exists():
            print(f"[FETCH] Downloading {fname} from NCBI GEO...")
            urllib.request.urlretrieve(url, dst)
        sz, md5, sha256 = compute_hashes(dst)
        geo_info[fname] = {"bytes": sz, "md5": md5, "sha256": sha256}
        print(f"[OK] {fname}: {sz:,} bytes | sha256={sha256[:16]}...")
    # Confirm actual delimiter trap (tab-separated despite .csv.gz extension)
    counts_path = GEO_DIR / "GSE280707_Gene_expression_counts.csv.gz"
    with gzip.open(counts_path, "rt") as f:
        hdr = f.readline()
    delimiter_detected = "TAB" if hdr.count("\t") > hdr.count(",") else "COMMA"
    gdf = pd.read_csv(counts_path, sep="\t", compression="gzip")
    geo_info["delimiter_detected"] = delimiter_detected
    geo_info["author_counts_shape"] = list(gdf.shape)
    print(
        f"[FORENSIC] GEO counts file extension=.csv.gz | actual_delimiter={delimiter_detected} | shape={gdf.shape}"
    )
    return geo_info


def parse_gencode_tx2gene() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Parse GENCODE v50 FASTA headers into tx2gene and gene-level annotation table."""
    print(f"[PARSE] Parsing GENCODE headers from {REF_FASTA.name}...")
    tx_rows = []
    with gzip.open(REF_FASTA, "rt") as f:
        for line in f:
            if not line.startswith(">"):
                continue
            parts = line[1:].strip().split("|")
            if len(parts) < 8:
                continue
            tx_id = parts[0]
            gene_id_ver = parts[1]
            ensembl_id = gene_id_ver.split(".")[0]
            gene_symbol = parts[5]
            tx_len = int(parts[6])
            biotype = parts[7]
            tx_rows.append((tx_id, ensembl_id, gene_symbol, tx_len, biotype))

    tx_df = pd.DataFrame(
        tx_rows, columns=["tx_id", "ensembl_id", "gene_symbol", "tx_len", "biotype"]
    )
    gene_df = (
        tx_df.groupby("ensembl_id", sort=False)
        .agg(
            gene_symbol=("gene_symbol", "first"),
            biotype=("biotype", "first"),
            median_tx_length=("tx_len", "median"),
            max_tx_length=("tx_len", "max"),
            n_isoforms=("tx_id", "count"),
        )
        .reset_index()
    )
    print(f"[OK] Parsed {len(tx_df):,} transcripts -> {len(gene_df):,} unique Ensembl genes.")
    return tx_df, gene_df


def aggregate_salmon_mode(
    salmon_dir: Path,
    tx_to_gene: pd.Series,
    meta_df: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Sum transcript-level NumReads and TPM to gene-level (version-stripped Ensembl ID)."""
    reads_dict: dict[str, pd.Series] = {}
    tpm_dict: dict[str, pd.Series] = {}

    for _, row in meta_df.iterrows():
        srr = row["srr_accession"]
        sid = row["sample_id"]
        qpath = salmon_dir / srr / "quant.sf"
        if not qpath.exists():
            raise FileNotFoundError(f"Missing Salmon quant.sf: {qpath}")
        qdf = pd.read_csv(qpath, sep="\t", usecols=["Name", "TPM", "NumReads"])
        # Handle GENCODE pipe-delimited Name if present
        qdf["tx_id"] = qdf["Name"].astype(str).str.split("|").str[0]
        qdf["ensembl_id"] = qdf["tx_id"].map(tx_to_gene)
        if qdf["ensembl_id"].isna().any():
            n_miss = int(qdf["ensembl_id"].isna().sum())
            raise ValueError(f"{srr}: {n_miss} transcripts missing from tx2gene map")
        grp = qdf.groupby("ensembl_id", sort=True)[["NumReads", "TPM"]].sum()
        reads_dict[sid] = grp["NumReads"]
        tpm_dict[sid] = grp["TPM"]

    counts_raw = pd.DataFrame(reads_dict).fillna(0.0).round().astype(int)
    tpm_df = pd.DataFrame(tpm_dict).fillna(0.0)
    return counts_raw, tpm_df


def main() -> None:
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Verify all 12 FASTQs
    ena = fetch_ena_metadata()
    ledger_rows = []
    meta_rows = []

    for srr in sorted(ena.keys()):
        sample_id, exp_bytes, exp_md5 = ena[srr]
        fq_path = FASTQ_DIR / f"{srr}.fastq.gz"
        if not fq_path.exists():
            raise FileNotFoundError(f"Missing raw FASTQ file: {fq_path}")
        sz, md5, sha256 = compute_hashes(fq_path)
        size_ok = sz == exp_bytes
        md5_ok = md5 == exp_md5
        if not (size_ok and md5_ok):
            raise RuntimeError(
                f"Checksum mismatch on {srr}: size_ok={size_ok}, md5_ok={md5_ok}"
            )
        flowcell_id, lanes = sample_fastq_flowcell(fq_path)
        gsm, condition, replicate, author_included = GEO_GSM_MAP[sample_id]

        ledger_rows.append(
            {
                "srr_accession": srr,
                "sample_id": sample_id,
                "gsm_accession": gsm,
                "bytes": sz,
                "expected_bytes": exp_bytes,
                "md5": md5,
                "expected_md5": exp_md5,
                "sha256": sha256,
                "size_ok": size_ok,
                "md5_ok": md5_ok,
                "flowcell_id": flowcell_id,
                "lanes_sampled": lanes,
            }
        )
        meta_rows.append(
            {
                "sample_id": sample_id,
                "srr_accession": srr,
                "gsm_accession": gsm,
                "condition": condition,
                "replicate": replicate,
                "author_included": author_included,
                "reported_sex": "male",
                "cell_line": "A549cHSF1",
                "temperature_c": 37,
                "protocol": "HT-3'DGE",
                "flowcell_id": flowcell_id,
                "lanes_sampled": lanes,
            }
        )

    ledger_df = pd.DataFrame(ledger_rows).sort_values("sample_id").reset_index(drop=True)
    meta_all = pd.DataFrame(meta_rows).sort_values("sample_id").reset_index(drop=True)
    meta_qc11 = meta_all[meta_all["author_included"] == 1].reset_index(drop=True)

    ledger_df.to_csv(TABLES_DIR / "fastq_checksum_ledger.csv", index=False)
    meta_all.to_csv(PROC_DIR / "metadata_all12.csv", index=False)
    meta_qc11.to_csv(PROC_DIR / "metadata_qc11.csv", index=False)
    print(f"[OK] Verified 12/12 FASTQ files (total {ledger_df['bytes'].sum() / 1e9:.2f} GB).")
    print(
        f"[OK] Unique flowcells across 12 libraries: {sorted(meta_all['flowcell_id'].unique())}"
    )

    # 2. Verify GENCODE reference FASTA
    ref_bytes, ref_md5, ref_sha256 = compute_hashes(REF_FASTA)
    print(f"[OK] {REF_FASTA.name}: {ref_bytes:,} bytes | sha256={ref_sha256[:16]}...")

    # 3. Fetch & audit GEO supplementary files
    geo_info = download_geo_supplementary()

    # 4. Parse GENCODE v50 tx2gene
    tx_df, gene_df = parse_gencode_tx2gene()
    gene_df.to_csv(PROC_DIR / "ensembl_to_symbol.csv", index=False)
    tx_to_gene = tx_df.set_index("tx_id")["ensembl_id"]

    # 5. Aggregate dual-mode Salmon quant.sf to gene-level matrices
    counts_nLC_raw, tpm_nLC_all = aggregate_salmon_mode(SALMON_NO_LC, tx_to_gene, meta_all)
    counts_def_raw, tpm_def_all = aggregate_salmon_mode(SALMON_DEF_LC, tx_to_gene, meta_all)

    # Enforce strict column order matching metadata
    all_cols = meta_all["sample_id"].tolist()
    qc_cols = meta_qc11["sample_id"].tolist()
    counts_nLC_raw = counts_nLC_raw[all_cols]
    counts_def_raw = counts_def_raw[all_cols]
    tpm_nLC_all = tpm_nLC_all[all_cols]
    tpm_def_all = tpm_def_all[all_cols]

    # Filter lowly expressed genes: count >= 10 in >= 3 samples
    keep_all12 = (counts_nLC_raw >= 10).sum(axis=1) >= 3
    keep_qc11_nLC = (counts_nLC_raw[qc_cols] >= 10).sum(axis=1) >= 3
    keep_qc11_def = (counts_def_raw[qc_cols] >= 10).sum(axis=1) >= 3

    counts_nLC_raw.to_csv(PROC_DIR / "counts_no_len_corr_raw_all12.csv")
    counts_nLC_raw.loc[keep_all12].to_csv(PROC_DIR / "counts_no_len_corr_all12.csv")
    counts_nLC_raw.loc[keep_qc11_nLC, qc_cols].to_csv(PROC_DIR / "counts_no_len_corr_qc11.csv")
    counts_def_raw.loc[keep_qc11_def, qc_cols].to_csv(PROC_DIR / "counts_default_len_corr_qc11.csv")
    tpm_nLC_all.to_csv(PROC_DIR / "tpm_no_len_corr_all12.csv")
    tpm_def_all.to_csv(PROC_DIR / "tpm_default_len_corr_all12.csv")

    summary = {
        "geo_series": GEO_SERIES,
        "bioproject": BIOPROJECT,
        "n_fastq_verified": int(len(ledger_df)),
        "total_fastq_bytes": int(ledger_df["bytes"].sum()),
        "total_fastq_gb": round(float(ledger_df["bytes"].sum() / 1e9), 3),
        "all_md5_passed": bool(ledger_df["md5_ok"].all()),
        "all_bytes_passed": bool(ledger_df["size_ok"].all()),
        "unique_flowcells": sorted(meta_all["flowcell_id"].unique().tolist()),
        "gencode_fasta": {
            "filename": REF_FASTA.name,
            "bytes": ref_bytes,
            "md5": ref_md5,
            "sha256": ref_sha256,
            "n_transcripts": int(len(tx_df)),
            "n_genes": int(len(gene_df)),
        },
        "geo_supplementary": geo_info,
        "cohort_counts": {
            "all12_total": int(len(meta_all)),
            "all12_dmso": int((meta_all["condition"] == "DMSO").sum()),
            "all12_dox": int((meta_all["condition"] == "dox").sum()),
            "qc11_total": int(len(meta_qc11)),
            "qc11_dmso": int((meta_qc11["condition"] == "DMSO").sum()),
            "qc11_dox": int((meta_qc11["condition"] == "dox").sum()),
            "author_excluded_samples": meta_all.loc[
                meta_all["author_included"] == 0, "sample_id"
            ].tolist(),
        },
        "gene_matrix_shapes": {
            "raw_all12": [int(counts_nLC_raw.shape[0]), int(counts_nLC_raw.shape[1])],
            "filtered_no_len_corr_all12": [int(keep_all12.sum()), len(all_cols)],
            "filtered_no_len_corr_qc11": [int(keep_qc11_nLC.sum()), len(qc_cols)],
            "filtered_default_len_corr_qc11": [int(keep_qc11_def.sum()), len(qc_cols)],
        },
        "filter_rule": "count >= 10 in >= 3 samples",
    }
    (TABLES_DIR / "audit_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(
        f"[DONE] Stage 01 complete | filtered genes: all12={int(keep_all12.sum()):,}, "
        f"qc11(noLenCorr)={int(keep_qc11_nLC.sum()):,}, qc11(defaultLenCorr)={int(keep_qc11_def.sum()):,}"
    )


if __name__ == "__main__":
    main()
