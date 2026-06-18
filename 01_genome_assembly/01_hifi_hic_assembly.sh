#!/bin/bash
#SBATCH --job-name=hifi_hic_asm
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=20
#SBATCH --time=150:00:00

set -euo pipefail

# ============================================================
# 01_hifi_hic_assembly.sh
#
# HiFi genome assembly and Hi-C scaffolding pipeline
#
# Main steps:
#   1. HiFi BAM -> FASTA
#   2. hifiasm assembly
#   3. GFA -> FASTA
#   4. N50 statistics
#   5. BUSCO assessment
#   6. Hi-C mapping and BAM filtering
#   7. HapHiC scaffolding
#   8. YAHs + JBAT preparation
#
# Note:
#   SALSA-style scaffolding workflow is not included.
# ============================================================


# ============================================================
# 0. User-defined parameters
# ============================================================

# Species name / sample prefix
SPECIES=Kcus

# Number of chromosomes
NCHRS=9

# Threads
THREADS=20

# Whether to run hifiasm with Hi-C reads
# 0 = HiFi only
# 1 = HiFi + Hi-C
USE_HIC_FOR_HIFIASM=1

# Working directory
WORKDIR=/data/00/user/user272/workspace/kcus-hic

# Input HiFi BAM
HIFI_BAM=${WORKDIR}/${SPECIES}.hifi.bam

# Converted HiFi FASTA
HIFI_FA=${WORKDIR}/${SPECIES}.hifi.fa

# Hi-C reads
HIC_R1=${WORKDIR}/${SPECIES}_HiC_R1.fq.gz
HIC_R2=${WORKDIR}/${SPECIES}_HiC_R2.fq.gz

# hifiasm output prefix
ASM_PREFIX=${WORKDIR}/${SPECIES}.asm

# Primary contig FASTA
P_CTG_FA=${WORKDIR}/${SPECIES}.p_ctg.fa

# Hi-C mapping output
HIC_BAM=${WORKDIR}/${SPECIES}.HiC.bam
HIC_FILTERED_BAM=${WORKDIR}/${SPECIES}.HiC.filtered.bam

# Software paths
HAPHIC_DIR=/data/00/user/user272/software/HapHiC
YAHSDIR=/data/00/user/user272/software/yahs
JUICER_TOOLS=${HAPHIC_DIR}/utils/juicer_tools.1.9.9_jcuda.0.8.jar

# BUSCO database
BUSCO_DB=/data/00/user/user272/database/BUSCO_database/embryophyta_odb10

# N50 statistics script
N50_SCRIPT=/data/01/user163/scripts/fastaFileStatics_NoBioPerl.pl


# ============================================================
# 1. Prepare working directory
# ============================================================

mkdir -p "${WORKDIR}"
cd "${WORKDIR}"

echo "============================================================"
echo "Species: ${SPECIES}"
echo "Workdir: ${WORKDIR}"
echo "Threads: ${THREADS}"
echo "Chromosome number: ${NCHRS}"
echo "============================================================"


# ============================================================
# 2. Convert HiFi BAM to FASTA
# ============================================================

echo "[Step 1] Convert HiFi BAM to FASTA"

if [ ! -s "${HIFI_FA}" ]; then
    samtools fasta \
        -@ "${THREADS}" \
        "${HIFI_BAM}" \
        > "${HIFI_FA}"
else
    echo "HiFi FASTA already exists: ${HIFI_FA}"
fi


# ============================================================
# 3. Run hifiasm assembly
# ============================================================

echo "[Step 2] Run hifiasm assembly"

if [ "${USE_HIC_FOR_HIFIASM}" -eq 1 ]; then

    echo "Running hifiasm with Hi-C reads"

    hifiasm \
        -o "${ASM_PREFIX}" \
        -t "${THREADS}" \
        --h1 "${HIC_R1}" \
        --h2 "${HIC_R2}" \
        "${HIFI_FA}"

else

    echo "Running hifiasm without Hi-C reads"

    hifiasm \
        -o "${ASM_PREFIX}" \
        -t "${THREADS}" \
        "${HIFI_FA}"

fi


# ============================================================
# 4. Convert hifiasm GFA to FASTA
# ============================================================

echo "[Step 3] Convert GFA to FASTA"

# hifiasm may generate different primary contig GFA names
if [ -s "${ASM_PREFIX}.bp.p_ctg.gfa" ]; then
    P_CTG_GFA=${ASM_PREFIX}.bp.p_ctg.gfa
elif [ -s "${ASM_PREFIX}.hic.p_ctg.gfa" ]; then
    P_CTG_GFA=${ASM_PREFIX}.hic.p_ctg.gfa
else
    echo "ERROR: Cannot find primary contig GFA file."
    echo "Checked:"
    echo "  ${ASM_PREFIX}.bp.p_ctg.gfa"
    echo "  ${ASM_PREFIX}.hic.p_ctg.gfa"
    exit 1
fi

echo "Using GFA file: ${P_CTG_GFA}"

awk '/^S/ {print ">"$2; print $3}' "${P_CTG_GFA}" > "${P_CTG_FA}"

samtools faidx "${P_CTG_FA}"


# ============================================================
# 5. Assembly statistics
# ============================================================

echo "[Step 4] Calculate assembly N50"

perl "${N50_SCRIPT}" "${P_CTG_FA}" > "${SPECIES}.N50.txt"


# ============================================================
# 6. BUSCO assessment
# ============================================================

echo "[Step 5] Run BUSCO"

busco \
    -i "${P_CTG_FA}" \
    -o "${SPECIES}.busco" \
    -l "${BUSCO_DB}" \
    -m geno \
    -c "${THREADS}"


# ============================================================
# 7. Hi-C mapping and filtering
# ============================================================

echo "[Step 6] Hi-C mapping and filtering"

bwa index "${P_CTG_FA}"

bwa mem \
    -5SP \
    -t "${THREADS}" \
    "${P_CTG_FA}" \
    "${HIC_R1}" \
    "${HIC_R2}" \
    | samblaster \
    | samtools view \
        -@ "${THREADS}" \
        -S -h -b \
        -F 3340 \
        -o "${HIC_BAM}"

"${HAPHIC_DIR}/utils/filter_bam" \
    "${HIC_BAM}" \
    1 \
    --nm 3 \
    --threads "${THREADS}" \
    | samtools view \
        -@ "${THREADS}" \
        -b \
        -o "${HIC_FILTERED_BAM}"

samtools index "${HIC_FILTERED_BAM}"


# ============================================================
# 8. HapHiC scaffolding
# ============================================================

echo "[Step 7] HapHiC scaffolding"

mkdir -p "${WORKDIR}/01.HapHiC"
cd "${WORKDIR}/01.HapHiC"

"${HAPHIC_DIR}/haphic" cluster \
    "${P_CTG_FA}" \
    "${HIC_FILTERED_BAM}" \
    "${NCHRS}"

echo "Please check HapHiC_cluster.log and modify BEST_INFLATION if necessary."

# Modify this value according to HapHiC_cluster.log
BEST_INFLATION=1.6

"${HAPHIC_DIR}/haphic" reassign \
    "${P_CTG_FA}" \
    full_links.pkl \
    mcl_inflation_${BEST_INFLATION}.clusters.txt \
    paired_links.clm \
    --nclusters "${NCHRS}"

"${HAPHIC_DIR}/haphic" sort \
    "${P_CTG_FA}" \
    HT_links.pkl \
    split_clms \
    reassignment/final_groups/group*.txt \
    --processes 8

"${HAPHIC_DIR}/haphic" build \
    "${P_CTG_FA}" \
    "${P_CTG_FA}" \
    "${HIC_FILTERED_BAM}" \
    ordering-orientation/group*.tour

"${HAPHIC_DIR}/haphic" plot \
    pseudomolecules/scaffolds.raw.agp \
    "${HIC_FILTERED_BAM}"


# ============================================================
# 9. YAHs + JBAT recommended workflow
# ============================================================

echo "[Step 8] YAHs + JBAT preparation"

mkdir -p "${WORKDIR}/02.YAHs_JBAT"
cd "${WORKDIR}/02.YAHs_JBAT"

samtools faidx "${P_CTG_FA}"

"${YAHSDIR}/yahs" \
    "${P_CTG_FA}" \
    "${HIC_FILTERED_BAM}"

"${YAHSDIR}/juicer" pre \
    -a \
    -o "${SPECIES}_JBAT" \
    yahs.out.bin \
    yahs.out_scaffolds_final.agp \
    "${P_CTG_FA}.fai" \
    > out_JBAT.log 2>&1

cat out_JBAT.log \
    | grep PRE_C_SIZE \
    | awk '{print $2" "$3}' \
    > chrom.sizes

java -jar -Xmx32G "${JUICER_TOOLS}" pre \
    "${SPECIES}_JBAT.txt" \
    "${SPECIES}_JBAT.hic.part" \
    chrom.sizes

mv "${SPECIES}_JBAT.hic.part" "${SPECIES}_JBAT.hic"


# ============================================================
# 10. Manual curation reminder
# ============================================================

echo "============================================================"
echo "YAHs JBAT files generated:"
echo "  ${SPECIES}_JBAT.hic"
echo "  ${SPECIES}_JBAT.assembly"
echo ""
echo "After manual curation in Juicebox, run:"
echo ""
echo "${YAHSDIR}/juicer post \\"
echo "    -o ${SPECIES}_JBAT \\"
echo "    ${SPECIES}_JBAT.review.assembly \\"
echo "    ${SPECIES}_JBAT.liftover.agp \\"
echo "    ${P_CTG_FA}"
echo "============================================================"

echo "Pipeline finished successfully."