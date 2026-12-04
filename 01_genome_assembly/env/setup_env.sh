#!/bin/bash
# ==============================================================================
# Build the `genomeasm` conda environment for the Genome Assembly web module.
#
# Strategy: clone the existing `genomics` env (which already ships Flye, SPAdes,
# pilon, fastp/fastplong, bowtie2, bwa, minimap2, samtools, QUAST, seqkit,
# multiqc and BLAST) and then add the missing pieces in small, independent
# stages so that one failing solve does not block the rest.
#
# BUSCO goes into its own env on purpose: its pins (biopython / pandas / hmmer)
# routinely conflict with SPAdes + QUAST in a shared env.
# ==============================================================================
set -u

CONDA=/path/to/home/miniconda3/bin/conda
# This account's global config pins solver=classic, which takes tens of minutes
# on an environment this size. conda-libmamba-solver is installed, so ask for it
# per command rather than changing the user's global configuration.
SOLVER="--solver=libmamba"
SRC_ENV=genomics
ENV=genomeasm
BUSCO_ENV=BUSCO
SRA_ENV=genomeasm_sra
LOG_DIR="$(dirname "$(readlink -f "$0")")"

stage() {
    local name="$1"; shift
    echo ""
    echo "=============================================================="
    echo ">>> STAGE: ${name}"
    echo "=============================================================="
    if "$@"; then
        echo "<<< OK: ${name}"
    else
        echo "<<< FAILED: ${name} (continuing with the remaining stages)"
    fi
}

echo "### genomeasm environment build -- started"

if [ -d "/path/to/home/miniconda3/envs/${ENV}" ]; then
    echo ">>> ${ENV} already exists -- skipping the clone stage"
else
    stage "clone ${SRC_ENV} -> ${ENV}" \
        "${CONDA}" create -y -n "${ENV}" --clone "${SRC_ENV}"
fi

# Web stack + fast downloader + NCBI datasets CLI (all conda-forge)
stage "web stack (flask, psutil, aria2, ncbi-datasets-cli)" \
    "${CONDA}" install -y ${SOLVER} -n "${ENV}" -c conda-forge \
        flask psutil aria2 ncbi-datasets-cli

# Alignment tools missing from the source env.
# One install per package on purpose: a single transaction means one
# unsatisfiable dependency takes the whole batch down with it.
# Read QC needs nothing extra -- seqkit stats and MultiQC both come with the
# cloned environment.
stage "bwa-mem2" \
    "${CONDA}" install -y ${SOLVER} -n "${ENV}" -c bioconda -c conda-forge bwa-mem2

stage "entrez-direct" \
    "${CONDA}" install -y ${SOLVER} -n "${ENV}" -c bioconda -c conda-forge entrez-direct

# The cloned env carries sra-tools 2.9.6 and its zlib pin rules out 3.x, so the
# newer toolkit gets its own environment. This is only the fallback download
# path anyway -- the primary route pulls FASTQ straight from the ENA mirror
# with aria2c, which needs no SRA toolkit at all.
stage "sra-tools >= 3.0 (separate env: ${SRA_ENV})" \
    "${CONDA}" create -y ${SOLVER} -n "${SRA_ENV}" -c bioconda -c conda-forge \
        "sra-tools>=3.0"

# BUSCO in isolation (see note above). Pinned to >=5: an unpinned solve has
# previously backtracked all the way to BUSCO 2.0 (2016), which uses a
# completely different, incompatible CLI.
stage "busco (separate env: ${BUSCO_ENV})" \
    "${CONDA}" create -y ${SOLVER} -n "${BUSCO_ENV}" -c bioconda -c conda-forge "busco>=5"

echo ""
echo "=============================================================="
echo ">>> VERIFICATION"
echo "=============================================================="
BIN="/path/to/home/miniconda3/envs/${ENV}/bin"
for tool in flye spades.py pilon fastp fastplong bowtie2 bowtie2-build bwa bwa-mem2 \
            minimap2 samtools quast.py seqkit multiqc \
            datasets esearch aria2c flask; do
    if [ -x "${BIN}/${tool}" ]; then
        printf "  [ OK ] %s\n" "${tool}"
    else
        printf "  [MISS] %s\n" "${tool}"
    fi
done

for pair in "${SRA_ENV}:fasterq-dump" "${SRA_ENV}:prefetch"; do
    env_name="${pair%%:*}"; tool_name="${pair##*:}"
    if [ -x "/path/to/home/miniconda3/envs/${env_name}/bin/${tool_name}" ]; then
        printf "  [ OK ] %s (%s)\n" "${tool_name}" "${env_name}"
    else
        printf "  [MISS] %s (%s)\n" "${tool_name}" "${env_name}"
    fi
done

BUSCO_BIN="/path/to/home/miniconda3/envs/${BUSCO_ENV}/bin/busco"
if [ -x "${BUSCO_BIN}" ]; then
    printf "  [ OK ] busco (%s)\n" "${BUSCO_ENV}"
else
    printf "  [MISS] busco (%s)\n" "${BUSCO_ENV}"
fi

echo ""
echo "### genomeasm environment build -- finished"
