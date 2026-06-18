#!/usr/bin/env bash

set -euo pipefail


# =========================
# 参数设置
# =========================

SPECIES=${SPECIES:-Kcus}
THREADS=${THREADS:-40}

PROJECT_DIR=${PROJECT_DIR:-$(pwd)}
INPUT_DIR=${INPUT_DIR:-${PROJECT_DIR}/input}
OUTDIR=${OUTDIR:-${PROJECT_DIR}/04.ncrna_annotation}

GENOME=${GENOME:-${INPUT_DIR}/${SPECIES}.genome.fa}

RFAM_CM=${RFAM_CM:-${INPUT_DIR}/database/Rfam/Rfam.cm}
RFAM_CLANIN=${RFAM_CLANIN:-${INPUT_DIR}/database/Rfam/Rfam.clanin}

# cmscan -Z 参数，单位为 Mb
GENOME_SIZE_MB=${GENOME_SIZE_MB:-1300}

# Spinacia oleracea rRNA 序列
SPINACIA_RRNA=${SPINACIA_RRNA:-${INPUT_DIR}/database/rRNA/Spinacia_oleracea.rRNA.fa}

CMSCAN=${CMSCAN:-cmscan}
CMPRESS=${CMPRESS:-cmpress}
TRNASCAN=${TRNASCAN:-tRNAscan-SE}
MAKEBLASTDB=${MAKEBLASTDB:-makeblastdb}
BLASTN=${BLASTN:-blastn}


# =========================
# 输入文件检查
# =========================

if [ ! -s "${GENOME}" ]; then
    echo "ERROR: genome file not found: ${GENOME}"
    exit 1
fi

if [ ! -s "${RFAM_CM}" ]; then
    echo "ERROR: Rfam.cm not found: ${RFAM_CM}"
    exit 1
fi

if [ ! -s "${RFAM_CLANIN}" ]; then
    echo "ERROR: Rfam.clanin not found: ${RFAM_CLANIN}"
    exit 1
fi

if [ ! -s "${SPINACIA_RRNA}" ]; then
    echo "ERROR: Spinacia oleracea rRNA file not found: ${SPINACIA_RRNA}"
    exit 1
fi


# =========================
# 目录准备
# =========================

mkdir -p "${OUTDIR}"

cd "${OUTDIR}"

mkdir -p \
    00.input \
    01.Rfam \
    02.tRNA \
    03.rRNA \
    04.result

ln -sf "${GENOME}" 00.input/${SPECIES}.genome.fa

GENOME_FA=${OUTDIR}/00.input/${SPECIES}.genome.fa


# =========================
# Rfam / Infernal cmscan
# =========================

cd "${OUTDIR}/01.Rfam"

ln -sf "${GENOME_FA}" ${SPECIES}.genome.fa
ln -sf "${RFAM_CM}" Rfam.cm
ln -sf "${RFAM_CLANIN}" Rfam.clanin

if [ ! -s Rfam.cm.i1m ]; then
    "${CMPRESS}" Rfam.cm
fi

"${CMSCAN}" \
    -Z "${GENOME_SIZE_MB}" \
    --cut_ga \
    --rfam \
    --nohmmonly \
    --fmt 2 \
    --cpu "${THREADS}" \
    --tblout ${SPECIES}.Rfam.tblout \
    -o ${SPECIES}.Rfam.result \
    --clanin Rfam.clanin \
    Rfam.cm \
    ${SPECIES}.genome.fa

grep -v "^#" ${SPECIES}.Rfam.tblout \
    > ${SPECIES}.Rfam.tblout.clean

awk '$3 ~ /miRNA/ || $3 ~ /microRNA/ || $2 ~ /miRNA/ || $2 ~ /microRNA/' \
    ${SPECIES}.Rfam.tblout.clean \
    > ${SPECIES}.miRNA.tblout || true

awk '$3 ~ /snRNA/ || $2 ~ /snRNA/' \
    ${SPECIES}.Rfam.tblout.clean \
    > ${SPECIES}.snRNA.tblout || true


# =========================
# tRNAscan-SE
# =========================

cd "${OUTDIR}/02.tRNA"

ln -sf "${GENOME_FA}" ${SPECIES}.genome.fa

"${TRNASCAN}" \
    -E \
    --thread "${THREADS}" \
    -o ${SPECIES}.tRNAscan.out \
    -f ${SPECIES}.tRNAscan.structure \
    -m ${SPECIES}.tRNAscan.stats \
    ${SPECIES}.genome.fa


# =========================
# rRNA / BLASTN
# =========================

cd "${OUTDIR}/03.rRNA"

ln -sf "${GENOME_FA}" ${SPECIES}.genome.fa
ln -sf "${SPINACIA_RRNA}" Spinacia_oleracea.rRNA.fa

"${MAKEBLASTDB}" \
    -in ${SPECIES}.genome.fa \
    -dbtype nucl \
    -out ${SPECIES}.genome

"${BLASTN}" \
    -query Spinacia_oleracea.rRNA.fa \
    -db ${SPECIES}.genome \
    -out ${SPECIES}.rRNA.blastn.out \
    -evalue 1e-5 \
    -outfmt 6 \
    -num_threads "${THREADS}"

awk 'BEGIN{OFS="\t"} {print $2,$9,$10,$1,$11,$12}' \
    ${SPECIES}.rRNA.blastn.out \
    | awk 'BEGIN{OFS="\t"} {
        if ($2 <= $3) {
            print $1,$2-1,$3,$4,$5,$6,"+"
        } else {
            print $1,$3-1,$2,$4,$5,$6,"-"
        }
    }' \
    | sort -k1,1 -k2,2n \
    > ${SPECIES}.rRNA.bed


# =========================
# 结果软连接
# =========================

cd "${OUTDIR}/04.result"

ln -sf ../01.Rfam/${SPECIES}.Rfam.tblout .
ln -sf ../01.Rfam/${SPECIES}.Rfam.tblout.clean .
ln -sf ../01.Rfam/${SPECIES}.miRNA.tblout .
ln -sf ../01.Rfam/${SPECIES}.snRNA.tblout .

ln -sf ../02.tRNA/${SPECIES}.tRNAscan.out .
ln -sf ../02.tRNA/${SPECIES}.tRNAscan.structure .
ln -sf ../02.tRNA/${SPECIES}.tRNAscan.stats .

ln -sf ../03.rRNA/${SPECIES}.rRNA.blastn.out .
ln -sf ../03.rRNA/${SPECIES}.rRNA.bed .
```
