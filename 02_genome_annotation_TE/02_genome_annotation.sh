#!/usr/bin/env bash

set -euo pipefail

# ============================================================
# 02_genome_annotation.sh
#
# Genome structural annotation pipeline
#
# Workflow:
#   1. EDTA repeat annotation
#   2. TEsorter reclassification of LTR/unknown elements
#   3. RepeatMasker soft-masking
#   4. Homology-based gene prediction using GeneWise
#   5. Transcriptome-based prediction using fastp, HISAT2,
#      StringTie and TransDecoder
#   6. Ab initio prediction using AUGUSTUS
#   7. Gene model integration using EvidenceModeler
#   8. BUSCO assessment
#   9. Transcription factor annotation using iTAK
#
# This script is prepared for GitHub release.
# No personal server paths are included.
# ============================================================


# ============================================================
# 0. User-defined parameters
# ============================================================

SPECIES=${SPECIES:-Kcus}
THREADS=${THREADS:-40}

# Project directory
PROJECT_DIR=${PROJECT_DIR:-$(pwd)}

# Input directory
INPUT_DIR=${INPUT_DIR:-${PROJECT_DIR}/input}

# Output directory
OUTDIR=${OUTDIR:-${PROJECT_DIR}/02.genome_annotation}

# Genome assembly
GENOME=${GENOME:-${INPUT_DIR}/${SPECIES}.genome.fa}

# RNA-seq reads from leaf and root tissues
LEAF_R1=${LEAF_R1:-${INPUT_DIR}/RNA/leaf_R1.fq.gz}
LEAF_R2=${LEAF_R2:-${INPUT_DIR}/RNA/leaf_R2.fq.gz}
ROOT_R1=${ROOT_R1:-${INPUT_DIR}/RNA/root_R1.fq.gz}
ROOT_R2=${ROOT_R2:-${INPUT_DIR}/RNA/root_R2.fq.gz}

# Homologous protein sequences
# Suggested sources:
#   Salicornia europaea
#   Spinacia oleracea
#   Beta vulgaris
#   Haloxylon ammodendron
HOMOLOG_PEP=${HOMOLOG_PEP:-${INPUT_DIR}/homolog/Amaranthaceae.homolog.pep.fa}

# AUGUSTUS species name
AUGUSTUS_SPECIES=${AUGUSTUS_SPECIES:-${SPECIES}}

# BUSCO lineage database
BUSCO_LINEAGE=${BUSCO_LINEAGE:-embryophyta_odb10}

# Software commands
# These commands should be available in PATH.
EDTA=${EDTA:-EDTA.pl}
TESORTER=${TESORTER:-TEsorter}
REPEATMASKER=${REPEATMASKER:-RepeatMasker}
FASTP=${FASTP:-fastp}
HISAT2=${HISAT2:-hisat2}
HISAT2_BUILD=${HISAT2_BUILD:-hisat2-build}
SAMTOOLS=${SAMTOOLS:-samtools}
STRINGTIE=${STRINGTIE:-stringtie}
GFFREAD=${GFFREAD:-gffread}
TRANSDECODER_LONGORFS=${TRANSDECODER_LONGORFS:-TransDecoder.LongOrfs}
TRANSDECODER_PREDICT=${TRANSDECODER_PREDICT:-TransDecoder.Predict}
AUGUSTUS=${AUGUSTUS:-augustus}
EVM=${EVM:-evidence_modeler.pl}
BUSCO=${BUSCO:-busco}
CDHIT=${CDHIT:-cd-hit}
ITAK=${ITAK:-iTAK.pl}


# ============================================================
# 1. Prepare directories
# ============================================================

mkdir -p "${OUTDIR}"
cd "${OUTDIR}"

mkdir -p \
    00.genome \
    01.EDTA \
    02.TEsorter \
    03.RepeatMasker \
    04.homology_GeneWise \
    05.RNAseq \
    06.AUGUSTUS \
    07.EVM \
    08.BUSCO \
    09.iTAK

ln -sf "${GENOME}" 00.genome/${SPECIES}.genome.fa
GENOME_FA=${OUTDIR}/00.genome/${SPECIES}.genome.fa

echo "============================================================"
echo "Genome structural annotation started"
echo "Species : ${SPECIES}"
echo "Genome  : ${GENOME_FA}"
echo "OUTDIR  : ${OUTDIR}"
echo "Threads : ${THREADS}"
echo "============================================================"


# ============================================================
# 2. Repeat annotation using EDTA
# ============================================================

echo "[Step 1] EDTA repeat annotation"

cd "${OUTDIR}/01.EDTA"

ln -sf "${GENOME_FA}" ${SPECIES}.genome.fa

perl "${EDTA}" \
    --genome ${SPECIES}.genome.fa \
    --sensitive 1 \
    --anno 1 \
    --threads "${THREADS}"

EDTA_TELIB=${OUTDIR}/01.EDTA/${SPECIES}.genome.fa.mod.EDTA.TElib.fa
EDTA_TE_GFF=${OUTDIR}/01.EDTA/${SPECIES}.genome.fa.mod.EDTA.TEanno.gff3

if [ ! -s "${EDTA_TELIB}" ]; then
    echo "ERROR: EDTA TE library was not generated."
    exit 1
fi


# ============================================================
# 3. Reclassify LTR/unknown using TEsorter
# ============================================================

echo "[Step 2] TEsorter reclassification"

cd "${OUTDIR}/02.TEsorter"

ln -sf "${EDTA_TELIB}" ${SPECIES}.EDTA.TElib.fa

"${TESORTER}" \
    ${SPECIES}.EDTA.TElib.fa \
    -db rexdb-plant \
    -p "${THREADS}"

echo "TEsorter finished."


# ============================================================
# 4. Genome soft-masking using RepeatMasker
# ============================================================

echo "[Step 3] RepeatMasker soft-masking"

cd "${OUTDIR}/03.RepeatMasker"

ln -sf "${GENOME_FA}" ${SPECIES}.genome.fa
ln -sf "${EDTA_TELIB}" ${SPECIES}.EDTA.TElib.fa

"${REPEATMASKER}" \
    -pa "${THREADS}" \
    -xsmall \
    -gff \
    -lib ${SPECIES}.EDTA.TElib.fa \
    ${SPECIES}.genome.fa

MASKED_GENOME=${OUTDIR}/03.RepeatMasker/${SPECIES}.genome.fa.masked

if [ ! -s "${MASKED_GENOME}" ]; then
    echo "ERROR: masked genome was not generated."
    exit 1
fi


# ============================================================
# 5. Homology-based gene prediction using GeneWise
# ============================================================

echo "[Step 4] Homology-based gene prediction using GeneWise"

cd "${OUTDIR}/04.homology_GeneWise"

ln -sf "${MASKED_GENOME}" ${SPECIES}.softmasked.fa
ln -sf "${HOMOLOG_PEP}" homolog.pep.fa

makeblastdb \
    -in ${SPECIES}.softmasked.fa \
    -dbtype nucl \
    -out ${SPECIES}.softmasked

tblastn \
    -query homolog.pep.fa \
    -db ${SPECIES}.softmasked \
    -evalue 1e-5 \
    -outfmt 6 \
    -num_threads "${THREADS}" \
    -out ${SPECIES}.homolog.tblastn.tsv

# GeneWise usually requires candidate genomic regions extracted from tblastn hits.
# The final GeneWise GFF3 should be prepared as:
#
#   04.homology_GeneWise/${SPECIES}.genewise.gff3
#
# This file will be used by EvidenceModeler.

GENEWISE_GFF=${OUTDIR}/04.homology_GeneWise/${SPECIES}.genewise.gff3

if [ ! -s "${GENEWISE_GFF}" ]; then
    echo "WARNING: GeneWise GFF3 not found:"
    echo "${GENEWISE_GFF}"
    echo "Please generate GeneWise gene models from tblastn candidate regions."
fi


# ============================================================
# 6. Transcriptome-based gene prediction
# ============================================================

echo "[Step 5] Transcriptome-based gene prediction"

cd "${OUTDIR}/05.RNAseq"

mkdir -p 01.clean 02.hisat2 03.stringtie 04.transdecoder

# 6.1 RNA-seq quality control

"${FASTP}" \
    -i "${LEAF_R1}" \
    -I "${LEAF_R2}" \
    -o 01.clean/leaf.clean.R1.fq.gz \
    -O 01.clean/leaf.clean.R2.fq.gz \
    -w "${THREADS}" \
    -h 01.clean/leaf.fastp.html \
    -j 01.clean/leaf.fastp.json

"${FASTP}" \
    -i "${ROOT_R1}" \
    -I "${ROOT_R2}" \
    -o 01.clean/root.clean.R1.fq.gz \
    -O 01.clean/root.clean.R2.fq.gz \
    -w "${THREADS}" \
    -h 01.clean/root.fastp.html \
    -j 01.clean/root.fastp.json


# 6.2 HISAT2 mapping

"${HISAT2_BUILD}" \
    -p "${THREADS}" \
    "${MASKED_GENOME}" \
    02.hisat2/${SPECIES}

"${HISAT2}" \
    -p "${THREADS}" \
    --max-intronlen 20000 \
    --dta \
    --score-min L,0.0,-0.4 \
    -x 02.hisat2/${SPECIES} \
    -1 01.clean/leaf.clean.R1.fq.gz \
    -2 01.clean/leaf.clean.R2.fq.gz \
    | "${SAMTOOLS}" sort -@ "${THREADS}" -o 02.hisat2/leaf.sorted.bam

"${HISAT2}" \
    -p "${THREADS}" \
    --max-intronlen 20000 \
    --dta \
    --score-min L,0.0,-0.4 \
    -x 02.hisat2/${SPECIES} \
    -1 01.clean/root.clean.R1.fq.gz \
    -2 01.clean/root.clean.R2.fq.gz \
    | "${SAMTOOLS}" sort -@ "${THREADS}" -o 02.hisat2/root.sorted.bam

"${SAMTOOLS}" index 02.hisat2/leaf.sorted.bam
"${SAMTOOLS}" index 02.hisat2/root.sorted.bam


# 6.3 Transcript assembly using StringTie

"${STRINGTIE}" \
    02.hisat2/leaf.sorted.bam \
    -p "${THREADS}" \
    -o 03.stringtie/leaf.gtf

"${STRINGTIE}" \
    02.hisat2/root.sorted.bam \
    -p "${THREADS}" \
    -o 03.stringtie/root.gtf

ls 03.stringtie/*.gtf > 03.stringtie/gtf.list

"${STRINGTIE}" \
    --merge \
    -p "${THREADS}" \
    -o 03.stringtie/${SPECIES}.merged.gtf \
    03.stringtie/gtf.list


# 6.4 Convert transcripts to FASTA

"${GFFREAD}" \
    03.stringtie/${SPECIES}.merged.gtf \
    -g "${MASKED_GENOME}" \
    -w 04.transdecoder/${SPECIES}.transcripts.fa


# 6.5 ORF prediction using TransDecoder

cd 04.transdecoder

"${TRANSDECODER_LONGORFS}" \
    -t ${SPECIES}.transcripts.fa

"${TRANSDECODER_PREDICT}" \
    -t ${SPECIES}.transcripts.fa

TRANSDECODER_GFF=${OUTDIR}/05.RNAseq/04.transdecoder/${SPECIES}.transcripts.fa.transdecoder.gff3
TRANSDECODER_PEP=${OUTDIR}/05.RNAseq/04.transdecoder/${SPECIES}.transcripts.fa.transdecoder.pep


# ============================================================
# 7. Ab initio gene prediction using AUGUSTUS
# ============================================================

echo "[Step 6] Ab initio gene prediction using AUGUSTUS"

cd "${OUTDIR}/06.AUGUSTUS"

ln -sf "${MASKED_GENOME}" ${SPECIES}.softmasked.fa

"${AUGUSTUS}" \
    --species="${AUGUSTUS_SPECIES}" \
    --allow_hinted_splicesites=gcag,atac \
    --min_intron_len=30 \
    --softmasking=1 \
    --gff3=on \
    ${SPECIES}.softmasked.fa \
    > ${SPECIES}.augustus.gff3

AUGUSTUS_GFF=${OUTDIR}/06.AUGUSTUS/${SPECIES}.augustus.gff3


# ============================================================
# 8. Gene model integration using EvidenceModeler
# ============================================================

echo "[Step 7] EvidenceModeler integration"

cd "${OUTDIR}/07.EVM"

ln -sf "${MASKED_GENOME}" ${SPECIES}.softmasked.fa

if [ ! -s "${GENEWISE_GFF}" ]; then
    echo "ERROR: GeneWise GFF3 is missing:"
    echo "${GENEWISE_GFF}"
    exit 1
fi

if [ ! -s "${TRANSDECODER_GFF}" ]; then
    echo "ERROR: TransDecoder GFF3 is missing:"
    echo "${TRANSDECODER_GFF}"
    exit 1
fi

if [ ! -s "${AUGUSTUS_GFF}" ]; then
    echo "ERROR: AUGUSTUS GFF3 is missing:"
    echo "${AUGUSTUS_GFF}"
    exit 1
fi

cp "${GENEWISE_GFF}" homology.genewise.gff3
cp "${TRANSDECODER_GFF}" transcript.transdecoder.gff3
cp "${AUGUSTUS_GFF}" abinitio.augustus.gff3

cat > weights.txt <<EOF
ABINITIO_PREDICTION	AUGUSTUS	1
PROTEIN	GeneWise	5
TRANSCRIPT	TransDecoder	10
EOF

"${EVM}" \
    --genome ${SPECIES}.softmasked.fa \
    --weights weights.txt \
    --gene_predictions abinitio.augustus.gff3 \
    --protein_alignments homology.genewise.gff3 \
    --transcript_alignments transcript.transdecoder.gff3 \
    --CPU "${THREADS}" \
    > ${SPECIES}.EVM.raw.gff3

FINAL_GFF3=${OUTDIR}/07.EVM/${SPECIES}.EVM.gff3

cp ${SPECIES}.EVM.raw.gff3 "${FINAL_GFF3}"

"${GFFREAD}" \
    "${FINAL_GFF3}" \
    -g "${MASKED_GENOME}" \
    -x ${SPECIES}.EVM.cds.fa \
    -y ${SPECIES}.EVM.pep.fa


# 8.1 Remove redundant protein models by amino acid identity >80%

"${CDHIT}" \
    -i ${SPECIES}.EVM.pep.fa \
    -o ${SPECIES}.EVM.pep.nr80.fa \
    -c 0.8 \
    -n 5 \
    -T "${THREADS}" \
    -M 0

FINAL_PEP=${OUTDIR}/07.EVM/${SPECIES}.EVM.pep.nr80.fa

cp "${FINAL_GFF3}" "${OUTDIR}/${SPECIES}.GeneModels.gff3"
cp "${FINAL_PEP}" "${OUTDIR}/${SPECIES}.pep.fa"


# ============================================================
# 9. BUSCO assessment
# ============================================================

echo "[Step 8] BUSCO assessment"

cd "${OUTDIR}/08.BUSCO"

"${BUSCO}" \
    -i "${OUTDIR}/${SPECIES}.pep.fa" \
    -o ${SPECIES}.pep.busco \
    -l "${BUSCO_LINEAGE}" \
    -m protein \
    -c "${THREADS}"