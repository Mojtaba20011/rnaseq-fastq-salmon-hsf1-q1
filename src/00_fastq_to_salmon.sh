#!/usr/bin/env bash
# ==============================================================================
# 00_fastq_to_salmon.sh
# End-to-End Upstream Pipeline (WSL2 / Linux):
#   Raw Single-End FASTQ.gz -> fastp -> FastQC -> Dual-Mode Salmon -> MultiQC
#
# Runs inside WSL2 Ubuntu-24.04 using native ext4 scratch ($HOME/salmon_work)
# for fast I/O, copying compact QC & quant.sf artifacts back into the repo.
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

RAW_FASTQ_DIR="${REPO_ROOT}/data/raw/fastq"
REF_FASTA="${REPO_ROOT}/data/refs/gencode.v50.transcripts.fa.gz"
QC_DIR="${REPO_ROOT}/results/qc"
SALMON_OUT_NO_LC="${REPO_ROOT}/results/salmon/no_len_corr"
SALMON_OUT_DEF_LC="${REPO_ROOT}/results/salmon/default_len_corr"

WORK_DIR="${HOME}/salmon_work"
TRIM_DIR="${WORK_DIR}/trimmed"
INDEX_DIR="${WORK_DIR}/gencode_v50_index"
QUANT_NO_LC_DIR="${WORK_DIR}/quant_no_len_corr"
QUANT_DEF_LC_DIR="${WORK_DIR}/quant_default_len_corr"

MAMBA_ROOT="${HOME}/micromamba"
MAMBA_BIN="${HOME}/.local/bin/micromamba"
ENV_NAME="rna-salmon"
THREADS_INDEX=4
THREADS_RUN=8

mkdir -p "${QC_DIR}" "${SALMON_OUT_NO_LC}" "${SALMON_OUT_DEF_LC}" \
         "${TRIM_DIR}" "${QUANT_NO_LC_DIR}" "${QUANT_DEF_LC_DIR}" \
         "${HOME}/.local/bin"

echo "[INFO] REPO_ROOT:  ${REPO_ROOT}"
echo "[INFO] RAW_FASTQ:  ${RAW_FASTQ_DIR}"
echo "[INFO] REF_FASTA:  ${REF_FASTA}"
echo "[INFO] WORK_DIR:   ${WORK_DIR}"

if [[ ! -f "${REF_FASTA}" ]]; then
    echo "[ERROR] Reference FASTA not found: ${REF_FASTA}" >&2
    exit 1
fi

# 1. Bootstrap micromamba (no sudo required)
if [[ ! -x "${MAMBA_BIN}" ]]; then
    echo "[SETUP] Downloading micromamba static binary..."
    if ! curl -fsSL "https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-linux-64" -o "${MAMBA_BIN}"; then
        echo "[SETUP] Fallback download via micro.mamba.pm tarball..."
        TMP_TAR="${WORK_DIR}/micromamba.tar.bz2"
        curl -fsSL "https://micro.mamba.pm/api/micromamba/linux-64/latest" -o "${TMP_TAR}"
        python3 -c "import tarfile, shutil; tf=tarfile.open('${TMP_TAR}','r:bz2'); m=[x for x in tf.getmembers() if x.name.endswith('bin/micromamba')][0]; f=tf.extractfile(m); out=open('${MAMBA_BIN}','wb'); shutil.copyfileobj(f,out); out.close(); tf.close()"
        rm -f "${TMP_TAR}"
    fi
    chmod +x "${MAMBA_BIN}"
fi

# 2. Create rna-salmon env if missing
if [[ ! -d "${MAMBA_ROOT}/envs/${ENV_NAME}" ]]; then
    echo "[SETUP] Creating conda env '${ENV_NAME}' with salmon, fastp, fastqc, multiqc..."
    "${MAMBA_BIN}" create -r "${MAMBA_ROOT}" -n "${ENV_NAME}" -c conda-forge -c bioconda -y \
        salmon fastp fastqc multiqc
else
    echo "[SETUP] Conda env '${ENV_NAME}' already exists."
fi

MM_RUN=("${MAMBA_BIN}" run -r "${MAMBA_ROOT}" -n "${ENV_NAME}")

# Record exact tool versions
{
    echo "# Stage 00 Upstream Tool Versions"
    echo "date_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "salmon=$("${MM_RUN[@]}" salmon --version 2>&1 | head -n 1)"
    echo "fastp=$("${MM_RUN[@]}" fastp --version 2>&1 | head -n 1)"
    echo "fastqc=$("${MM_RUN[@]}" fastqc --version 2>&1 | head -n 1)"
    echo "multiqc=$("${MM_RUN[@]}" multiqc --version 2>&1 | head -n 1)"
} > "${QC_DIR}/tool_versions.txt"
cat "${QC_DIR}/tool_versions.txt"

# 3. Build GENCODE v50 Salmon Index on native ext4 (one-time)
if [[ ! -f "${INDEX_DIR}/pos.bin" && ! -f "${INDEX_DIR}/complete_ref_lens.bin" ]]; then
    echo "[INDEX] Building Salmon index for GENCODE v50 (threads=${THREADS_INDEX})..."
    "${MM_RUN[@]}" salmon index \
        -t "${REF_FASTA}" \
        -i "${INDEX_DIR}" \
        --gencode \
        -p "${THREADS_INDEX}"
else
    echo "[INDEX] Existing Salmon index found at ${INDEX_DIR}."
fi

# 4. Per-sample fastp -> FastQC -> Dual-mode Salmon quant
shopt -s nullglob
FASTQ_FILES=("${RAW_FASTQ_DIR}"/SRR*.fastq.gz)
if [[ ${#FASTQ_FILES[@]} -ne 12 ]]; then
    echo "[ERROR] Expected 12 SRR*.fastq.gz files, found ${#FASTQ_FILES[@]}." >&2
    exit 1
fi

for RAW_FQ in "${FASTQ_FILES[@]}"; do
    SRR="$(basename "${RAW_FQ}" .fastq.gz)"
    TRIM_FQ="${TRIM_DIR}/${SRR}.trim.fastq.gz"
    OUT_NO_LC="${QUANT_NO_LC_DIR}/${SRR}"
    OUT_DEF_LC="${QUANT_DEF_LC_DIR}/${SRR}"

    echo "================================================================"
    echo "[SAMPLE] ${SRR}"

    if [[ ! -f "${TRIM_FQ}" || ! -f "${QC_DIR}/${SRR}_fastp.json" ]]; then
        echo "[STEP 1/4] fastp trimming (${SRR})..."
        "${MM_RUN[@]}" fastp \
            -i "${RAW_FQ}" \
            -o "${TRIM_FQ}" \
            --trim_poly_g \
            --trim_poly_x \
            --poly_x_min_len 10 \
            --qualified_quality_phred 20 \
            --length_required 25 \
            --thread "${THREADS_RUN}" \
            --json "${QC_DIR}/${SRR}_fastp.json" \
            --html "${QC_DIR}/${SRR}_fastp.html"
    else
        echo "[STEP 1/4] fastp output exists (${SRR}); skipping."
    fi

    if [[ ! -f "${QC_DIR}/${SRR}.trim_fastqc.zip" ]]; then
        echo "[STEP 2/4] FastQC post-trim QC (${SRR})..."
        "${MM_RUN[@]}" fastqc \
            --threads "${THREADS_RUN}" \
            --outdir "${QC_DIR}" \
            "${TRIM_FQ}"
    else
        echo "[STEP 2/4] FastQC output exists (${SRR}); skipping."
    fi

    if [[ ! -f "${OUT_NO_LC}/quant.sf" ]]; then
        echo "[STEP 3/4] Salmon quant [noLengthCorrection] (${SRR})..."
        "${MM_RUN[@]}" salmon quant \
            -i "${INDEX_DIR}" \
            -l A \
            -r "${TRIM_FQ}" \
            --validateMappings \
            --noLengthCorrection \
            -p "${THREADS_RUN}" \
            -o "${OUT_NO_LC}"
    else
        echo "[STEP 3/4] Salmon [noLengthCorrection] exists (${SRR}); skipping."
    fi

    if [[ ! -f "${OUT_DEF_LC}/quant.sf" ]]; then
        echo "[STEP 4/4] Salmon quant [default length correction] (${SRR})..."
        "${MM_RUN[@]}" salmon quant \
            -i "${INDEX_DIR}" \
            -l A \
            -r "${TRIM_FQ}" \
            --validateMappings \
            -p "${THREADS_RUN}" \
            -o "${OUT_DEF_LC}"
    else
        echo "[STEP 4/4] Salmon [default length correction] exists (${SRR}); skipping."
    fi

    # Copy compact Salmon artifacts into repository
    for MODE_PAIR in "${OUT_NO_LC}:${SALMON_OUT_NO_LC}/${SRR}" "${OUT_DEF_LC}:${SALMON_OUT_DEF_LC}/${SRR}"; do
        SRC_D="${MODE_PAIR%%:*}"
        DST_D="${MODE_PAIR##*:}"
        mkdir -p "${DST_D}/aux_info" "${DST_D}/logs"
        cp -f "${SRC_D}/quant.sf" "${SRC_D}/cmd_info.json" "${SRC_D}/lib_format_counts.json" "${DST_D}/"
        cp -f "${SRC_D}/aux_info/meta_info.json" "${DST_D}/aux_info/"
        cp -f "${SRC_D}/logs/salmon_quant.log" "${DST_D}/logs/"
    done
done

# 5. MultiQC aggregation
echo "[SUMMARY] Running MultiQC..."
"${MM_RUN[@]}" multiqc "${QC_DIR}" "${SALMON_OUT_NO_LC}" -o "${QC_DIR}" -f

echo "[DONE] Stage 00 complete: 12 fastp + 12 FastQC + 24 Salmon quant.sf + MultiQC report generated."
