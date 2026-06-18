```bash
#!/usr/bin/env bash

set -euo pipefail

# ============================================================
# 03_functional_annotation.sh
#
# Functional annotation
#
# Steps:
#   1. Filter protein sequences
#   2. InterProScan annotation
#   3. GO annotation
#   4. Swiss-Prot annotation
#   5. NCBI-NR annotation
#   6. KEGG annotation
#   7. COG/KOG annotation
#   8. Merge annotation results
# ============================================================


# ============================================================
# 0. Parameters
# ============================================================

SPECIES=${SPECIES:-Kcus}
THREADS=${THREADS:-40}

PROJECT_DIR=${PROJECT_DIR:-$(pwd)}
INPUT_DIR=${INPUT_DIR:-${PROJECT_DIR}/input}
SCRIPT_DIR=${SCRIPT_DIR:-${PROJECT_DIR}/scripts}
OUTDIR=${OUTDIR:-${PROJECT_DIR}/03.functional_annotation}

PEP=${PEP:-${INPUT_DIR}/${SPECIES}.pep.fa}

FILTER_PEP_SCRIPT=${FILTER_PEP_SCRIPT:-${SCRIPT_DIR}/00.filter.pep.pl}
MERGE_SCRIPT=${MERGE_SCRIPT:-${SCRIPT_DIR}/merge.pl}

NR_DB=${NR_DB:-${INPUT_DIR}/database/NR/nr}
SWISSPROT_DB=${SWISSPROT_DB:-${INPUT_DIR}/database/SwissProt/uniprot_sprot}
KEGG_DB=${KEGG_DB:-${INPUT_DIR}/database/KEGG/kegg}
COG_KOG_DB=${COG_KOG_DB:-${INPUT_DIR}/database/COG_KOG/kog}

DIAMOND=${DIAMOND:-diamond}
INTERPROSCAN=${INTERPROSCAN:-interproscan.sh}
KOBAS_ANNOTATE=${KOBAS_ANNOTATE:-kobas-annotate}


# ============================================================
# 1. Check input files
# ============================================================

if [ ! -s "${PEP}" ]; then
    echo "ERROR: protein file not found: ${PEP}"
    exit 1
fi

if [ ! -s "${FILTER_PEP_SCRIPT}" ]; then
    echo "ERROR: filter script not found: ${FILTER_PEP_SCRIPT}"
    exit 1
fi

if [ ! -s "${MERGE_SCRIPT}" ]; then
    echo "ERROR: merge script not found: ${MERGE_SCRIPT}"
    exit 1
fi


# ============================================================
# 2. Prepare directories
# ============================================================

mkdir -p "${OUTDIR}"

cd "${OUTDIR}"

mkdir -p \
    00.input \
    01.InterProScan \
    02.GO \
    03.SwissProt \
    04.NR \
    05.KEGG \
    06.COG_KOG \
    07.merge

ln -sf "${PEP}" 00.input/${SPECIES}.pep.fa

RAW_PEP=${OUTDIR}/00.input/${SPECIES}.pep.fa
FILTERED_PEP=${OUTDIR}/00.input/${SPECIES}.pep.flt


# ============================================================
# 3. Filter protein sequences
# ============================================================

echo "[Step 1] Filter protein sequences"

cd "${OUTDIR}/00.input"

perl "${FILTER_PEP_SCRIPT}" \
    "${RAW_PEP}" \
    > "${FILTERED_PEP}"


# ============================================================
# 4. InterProScan annotation
# ============================================================

echo "[Step 2] InterProScan annotation"

cd "${OUTDIR}/01.InterProScan"

"${INTERPROSCAN}" \
    -i "${FILTERED_PEP}" \
    -f tsv,gff3 \
    -dp \
    -cpu "${THREADS}" \
    -goterms \
    -iprlookup \
    -pa \
    -o ${SPECIES}.InterProScan.tsv

cut -f 1 ${SPECIES}.InterProScan.tsv \
    | sort \
    | uniq \
    > ${SPECIES}.InterProScan.result.txt


# ============================================================
# 5. GO annotation
# ============================================================

echo "[Step 3] GO annotation"

cd "${OUTDIR}/02.GO"

ln -sf ../01.InterProScan/${SPECIES}.InterProScan.tsv .

grep -v "^#" ${SPECIES}.InterProScan.tsv \
    | awk -F '\t' '{
        if ($14 != "" && $14 != "-") {
            split($14, a, "|");
            for (i in a) {
                print $1"\t"a[i]
            }
        }
    }' \
    | sort \
    | uniq \
    > ${SPECIES}.GO.tsv

cut -f 1 ${SPECIES}.GO.tsv \
    | sort \
    | uniq \
    > ${SPECIES}.GO.result.txt


# ============================================================
# 6. Swiss-Prot annotation
# ============================================================

echo "[Step 4] Swiss-Prot annotation"

cd "${OUTDIR}/03.SwissProt"

"${DIAMOND}" blastp \
    --query "${FILTERED_PEP}" \
    --db "${SWISSPROT_DB}" \
    --out ${SPECIES}.SwissProt.out \
    --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle \
    --evalue 1e-5 \
    --max-target-seqs 1 \
    --threads "${THREADS}"

cut -f 1 ${SPECIES}.SwissProt.out \
    | sort \
    | uniq \
    > ${SPECIES}.SwissProt.result.txt


# ============================================================
# 7. NCBI-NR annotation
# ============================================================

echo "[Step 5] NCBI-NR annotation"

cd "${OUTDIR}/04.NR"

mkdir -p tmp

"${DIAMOND}" blastp \
    --db "${NR_DB}" \
    --query "${FILTERED_PEP}" \
    --out ${SPECIES}.NR.out \
    --outfmt 6 \
    --more-sensitive \
    --max-target-seqs 500 \
    --evalue 1e-5 \
    --id 30 \
    --block-size 2.0 \
    --tmpdir ./tmp \
    --index-chunks 1 \
    --threads "${THREADS}"

cut -f 1 ${SPECIES}.NR.out \
    | sort \
    | uniq \
    > ${SPECIES}.NR.result.txt


# ============================================================
# 8. KEGG annotation
# ============================================================

echo "[Step 6] KEGG annotation"

cd "${OUTDIR}/05.KEGG"

"${DIAMOND}" blastp \
    --query "${FILTERED_PEP}" \
    --db "${KEGG_DB}" \
    --out ${SPECIES}.KEGG.out \
    --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle \
    --evalue 1e-5 \
    --max-target-seqs 1 \
    --threads "${THREADS}"

cut -f 1 ${SPECIES}.KEGG.out \
    | sort \
    | uniq \
    > ${SPECIES}.KEGG.result.txt


# ============================================================
# 9. COG/KOG annotation
# ============================================================

echo "[Step 7] COG/KOG annotation"

cd "${OUTDIR}/06.COG_KOG"

"${DIAMOND}" blastp \
    --query "${FILTERED_PEP}" \
    --db "${COG_KOG_DB}" \
    --out ${SPECIES}.COG_KOG.out \
    --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle \
    --evalue 1e-5 \
    --max-target-seqs 1 \
    --threads "${THREADS}"

cut -f 1 ${SPECIES}.COG_KOG.out \
    | sort \
    | uniq \
    > ${SPECIES}.COG_KOG.result.txt


# ============================================================
# 10. Merge annotation results
# ============================================================

echo "[Step 8] Merge annotation results"

cd "${OUTDIR}/07.merge"

ln -sf ../01.InterProScan/${SPECIES}.InterProScan.tsv .
ln -sf ../01.InterProScan/${SPECIES}.InterProScan.result.txt .

ln -sf ../02.GO/${SPECIES}.GO.tsv .
ln -sf ../02.GO/${SPECIES}.GO.result.txt .

ln -sf ../03.SwissProt/${SPECIES}.SwissProt.out .
ln -sf ../03.SwissProt/${SPECIES}.SwissProt.result.txt .

ln -sf ../04.NR/${SPECIES}.NR.out .
ln -sf ../04.NR/${SPECIES}.NR.result.txt .

ln -sf ../05.KEGG/${SPECIES}.KEGG.out .
ln -sf ../05.KEGG/${SPECIES}.KEGG.result.txt .

ln -sf ../06.COG_KOG/${SPECIES}.COG_KOG.out .
ln -sf ../06.COG_KOG/${SPECIES}.COG_KOG.result.txt .

perl "${MERGE_SCRIPT}"
```
