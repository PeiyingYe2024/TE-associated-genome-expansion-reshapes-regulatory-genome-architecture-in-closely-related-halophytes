#!/usr/bin/env bash

set -euo pipefail


# =========================
# 0. Parameters
# =========================

SP1=Hstr
SP2=Kcus
REF=Bvul

THREADS=40

WORKDIR=06.jcvi_synteny

SP1_GFF=input/gff/${SP1}.gff3
SP2_GFF=input/gff/${SP2}.gff3
REF_GFF=input/gff/${REF}.gff3

SP1_GENOME=input/genome/${SP1}.genome.fa
SP2_GENOME=input/genome/${SP2}.genome.fa
REF_GENOME=input/genome/${REF}.genome.fa


# =========================
# 1. Install jcvi
# =========================

# conda create -y -c bioconda -n jcvi jcvi
# conda activate jcvi


# =========================
# 2. Change GFF to BED
# =========================

mkdir -p ${WORKDIR}
cd ${WORKDIR}

python -m jcvi.formats.gff bed --type=mRNA --key=ID ../${SP1_GFF} > ${SP1}.bed
python -m jcvi.formats.gff bed --type=mRNA --key=ID ../${SP2_GFF} > ${SP2}.bed
python -m jcvi.formats.gff bed --type=mRNA --key=ID ../${REF_GFF} > ${REF}.bed


# =========================
# 3. Remove duplicated records in BED
# =========================

python -m jcvi.formats.bed uniq ${SP1}.bed
python -m jcvi.formats.bed uniq ${SP2}.bed
python -m jcvi.formats.bed uniq ${REF}.bed


# =========================
# 4. Extract protein sequences
# =========================

# conda activate gffread

gffread ../${SP1_GFF} -g ../${SP1_GENOME} -y ${SP1}.pep.fa
gffread ../${SP2_GFF} -g ../${SP2_GENOME} -y ${SP2}.pep.fa
gffread ../${REF_GFF} -g ../${REF_GENOME} -y ${REF}.pep.fa


# =========================
# 5. Extract CDS sequences
# =========================

gffread ../${SP1_GFF} -g ../${SP1_GENOME} -x ${SP1}.cds.fa
gffread ../${SP2_GFF} -g ../${SP2_GENOME} -x ${SP2}.cds.fa
gffread ../${REF_GFF} -g ../${REF_GENOME} -x ${REF}.cds.fa


# =========================
# 6. Keep genes retained in uniq BED
# =========================

seqkit grep -f <(cut -f 4 ${SP1}.uniq.bed) ${SP1}.cds.fa | seqkit seq -i > ${SP1}.cds
seqkit grep -f <(cut -f 4 ${SP2}.uniq.bed) ${SP2}.cds.fa | seqkit seq -i > ${SP2}.cds
seqkit grep -f <(cut -f 4 ${REF}.uniq.bed) ${REF}.cds.fa | seqkit seq -i > ${REF}.cds

seqkit grep -f <(cut -f 4 ${SP1}.uniq.bed) ${SP1}.pep.fa | seqkit seq -i > ${SP1}.pep
seqkit grep -f <(cut -f 4 ${SP2}.uniq.bed) ${SP2}.pep.fa | seqkit seq -i > ${SP2}.pep
seqkit grep -f <(cut -f 4 ${REF}.uniq.bed) ${REF}.pep.fa | seqkit seq -i > ${REF}.pep


# =========================
# 7. JCVI ortholog
# =========================

python -m jcvi.compara.catalog ortholog --no_strip_names ${SP1} ${REF}
python -m jcvi.compara.catalog ortholog --no_strip_names ${REF} ${SP2}


# =========================
# 8. Screen syntenic blocks
# =========================

python -m jcvi.compara.synteny screen --minspan=30 --simple ${SP1}.${REF}.anchors ${SP1}.${REF}.anchors.new
python -m jcvi.compara.synteny screen --minspan=30 --simple ${REF}.${SP2}.anchors ${REF}.${SP2}.anchors.new


# =========================
# 9. Convert simple anchors to links
# =========================

python simple2links.py ${SP1}.${REF}.anchors.simple
python simple2links.py ${REF}.${SP2}.anchors.simple


# =========================
# 10. Generate seqids
# =========================

cut -f 1 ${SP1}.bed | uniq | paste -sd "," - > seqids
cut -f 1 ${REF}.bed | uniq | paste -sd "," - >> seqids
cut -f 1 ${SP2}.bed | uniq | paste -sd "," - >> seqids

# =========================
# 11. JCVI karyotype plot
# =========================

python -m jcvi.graphics.karyotype seqids layout.parallel
python -m jcvi.graphics.karyotype seqids layout.triangle


# =========================
# 12. Synteny depth
# =========================

python -m jcvi.compara.synteny depth --histogram ${SP1}.${REF}.anchors
python -m jcvi.compara.synteny depth --histogram ${REF}.${SP2}.anchors

