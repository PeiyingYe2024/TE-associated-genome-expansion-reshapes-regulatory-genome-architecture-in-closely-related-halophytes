#!/usr/bin/env bash

set -euo pipefail


# =========================
# 参数设置
# =========================

SPECIES_SET=${SPECIES_SET:-11species}
THREADS=${THREADS:-40}

PROJECT_DIR=${PROJECT_DIR:-$(pwd)}
INPUT_DIR=${INPUT_DIR:-${PROJECT_DIR}/input}
OUTDIR=${OUTDIR:-${PROJECT_DIR}/05.phylogeny_gene_family}

# 11 个物种的蛋白文件目录
# 每个物种一个 fasta 文件，例如：
# Hstr.pep.fa
# Kcus.pep.fa
# Bvul.pep.fa
# Solyc.pep.fa
# Gmax.pep.fa
# Ath.pep.fa
# Sbic.pep.fa
PEP_DIR=${PEP_DIR:-${INPUT_DIR}/pep}

# MCMCtree 校准树
CALIBRATION_TREE=${CALIBRATION_TREE:-${INPUT_DIR}/mcmctree/calibration.tree}

# CAFE5 使用的有时间标尺的物种树
DATED_TREE=${DATED_TREE:-${OUTDIR}/05.MCMCtree/mcmctree.dated.tree}

# topGO 输入文件
GO_ANNOTATION=${GO_ANNOTATION:-${INPUT_DIR}/GO/gene2go.tsv}
EXPANDED_FAMILY=${EXPANDED_FAMILY:-${OUTDIR}/06.CAFE5/expanded_gene_families.txt}
CONTRACTED_FAMILY=${CONTRACTED_FAMILY:-${OUTDIR}/06.CAFE5/contracted_gene_families.txt}

# 软件命令
ORTHOFINDER=${ORTHOFINDER:-orthofinder}
IQTREE=${IQTREE:-iqtree}
MAFFT=${MAFFT:-mafft}
TRIMAL=${TRIMAL:-trimal}
MCMCTREE=${MCMCTREE:-mcmctree}
CAFE5=${CAFE5:-cafe5}
Rscript=${Rscript:-Rscript}


# =========================
# 输入文件检查
# =========================

if [ ! -d "${PEP_DIR}" ]; then
    echo "ERROR: protein directory not found: ${PEP_DIR}"
    exit 1
fi

PEP_COUNT=$(find "${PEP_DIR}" -maxdepth 1 -type f \( -name "*.fa" -o -name "*.fasta" -o -name "*.faa" \) | wc -l)

if [ "${PEP_COUNT}" -lt 2 ]; then
    echo "ERROR: fewer than two protein fasta files were found in ${PEP_DIR}"
    exit 1
fi


# =========================
# 目录准备
# =========================

mkdir -p "${OUTDIR}"

cd "${OUTDIR}"

mkdir -p \
    00.pep \
    01.OrthoFinder \
    02.single_copy_alignment \
    03.IQ_TREE \
    04.MCMCtree_input \
    05.MCMCtree \
    06.CAFE5 \
    07.topGO


# =========================
# 蛋白文件准备
# =========================

cd "${OUTDIR}/00.pep"

for pep in "${PEP_DIR}"/*.fa "${PEP_DIR}"/*.fasta "${PEP_DIR}"/*.faa
do
    [ -e "${pep}" ] || continue

    base=$(basename "${pep}")
    sp=${base%%.*}

    awk '
    /^>/ {
        gsub(/^>/, "", $0);
        split($0, a, /[ \t]/);
        print ">"a[1];
        next
    }
    {
        print
    }' "${pep}" > ${sp}.pep.fa
done


# =========================
# OrthoFinder
# =========================

cd "${OUTDIR}/01.OrthoFinder"

"${ORTHOFINDER}" \
    -f "${OUTDIR}/00.pep" \
    -M msa \
    -t "${THREADS}" \
    -a "${THREADS}" \
    -oa

ORTHOFINDER_DIR=$(find "${OUTDIR}/01.OrthoFinder" -type d -name "Results_*" | sort | tail -n 1)

if [ -z "${ORTHOFINDER_DIR}" ]; then
    echo "ERROR: OrthoFinder result directory was not found."
    exit 1
fi

ORTHOGROUP_COUNT=${ORTHOFINDER_DIR}/Orthogroups/Orthogroups.GeneCount.tsv
SINGLE_COPY_LIST=${ORTHOFINDER_DIR}/Orthogroups/Orthogroups_SingleCopyOrthologues.txt
SPECIES_TREE_ALIGNMENT=${ORTHOFINDER_DIR}/MultipleSequenceAlignments/SpeciesTreeAlignment.fa

if [ ! -s "${ORTHOGROUP_COUNT}" ]; then
    echo "ERROR: Orthogroups.GeneCount.tsv not found."
    exit 1
fi

if [ ! -s "${SPECIES_TREE_ALIGNMENT}" ]; then
    echo "ERROR: SpeciesTreeAlignment.fa not found."
    exit 1
fi


# =========================
# 单拷贝直系同源基因比对结果整理
# =========================

cd "${OUTDIR}/02.single_copy_alignment"

ln -sf "${SINGLE_COPY_LIST}" .
ln -sf "${SPECIES_TREE_ALIGNMENT}" ${SPECIES_SET}.single_copy_supermatrix.fa


SCO_SEQ_DIR=${ORTHOFINDER_DIR}/Single_Copy_Orthologue_Sequences

if [ -d "${SCO_SEQ_DIR}" ]; then

    mkdir -p mafft trimal

    for fa in "${SCO_SEQ_DIR}"/*.fa
    do
        [ -e "${fa}" ] || continue

        og=$(basename "${fa}" .fa)

        "${MAFFT}" \
            --auto \
            --thread 1 \
            "${fa}" \
            > mafft/${og}.mafft.fa

        "${TRIMAL}" \
            -in mafft/${og}.mafft.fa \
            -out trimal/${og}.trimal.fa \
            -automated1
    done

fi


# =========================
# IQ-TREE 构建 ML 系统发育树
# =========================

cd "${OUTDIR}/03.IQ_TREE"

ln -sf "${SPECIES_TREE_ALIGNMENT}" ${SPECIES_SET}.SpeciesTreeAlignment.fa

"${IQTREE}" \
    -s ${SPECIES_SET}.SpeciesTreeAlignment.fa \
    -m MFP \
    -B 1000 \
    --bnni \
    -T AUTO


# =========================
# MCMCtree 输入文件准备
# =========================

cd "${OUTDIR}/04.MCMCtree_input"

ln -sf "${SPECIES_TREE_ALIGNMENT}" ${SPECIES_SET}.mcmctree.fa

if [ -s "${CALIBRATION_TREE}" ]; then
    ln -sf "${CALIBRATION_TREE}" calibration.tree
else
    echo "WARNING: calibration tree not found: ${CALIBRATION_TREE}"
    echo "Please prepare calibration.tree before running MCMCtree."
fi

cat > mcmctree.ctl <<EOF
seed = -1
seqfile = ${SPECIES_SET}.mcmctree.fa
treefile = calibration.tree
outfile = mcmctree.out

ndata = 1
seqtype = 2
usedata = 3

clock = 2
RootAge = <200

model = 2
alpha = 0.5
ncatG = 5

cleandata = 0

BDparas = 1 1 0
kappa_gamma = 6 2
alpha_gamma = 1 1
rgene_gamma = 2 20 1
sigma2_gamma = 1 10 1

finetune = 1: .1 .1 .1 .1 .1 .1

burnin = 50000
sampfreq = 50
nsample = 10000
EOF


# =========================
# MCMCtree 分歧时间估计
# =========================

cd "${OUTDIR}/05.MCMCtree"

ln -sf ../04.MCMCtree_input/${SPECIES_SET}.mcmctree.fa .
ln -sf ../04.MCMCtree_input/mcmctree.ctl .

if [ -s ../04.MCMCtree_input/calibration.tree ]; then
    ln -sf ../04.MCMCtree_input/calibration.tree .

    "${MCMCTREE}" mcmctree.ctl

    if [ -s FigTree.tre ]; then
        cp FigTree.tre mcmctree.dated.tree
    fi
else
    echo "MCMCtree was skipped because calibration.tree was not found."
fi


# =========================
# CAFE5 基因家族扩张收缩分析
# =========================

cd "${OUTDIR}/06.CAFE5"

ln -sf "${ORTHOGROUP_COUNT}" Orthogroups.GeneCount.tsv

if [ -s "${DATED_TREE}" ]; then

    ln -sf "${DATED_TREE}" species.dated.tree

    "${CAFE5}" \
        -i Orthogroups.GeneCount.tsv \
        -t species.dated.tree \
        -o cafe5_result \
        -p 0.01

else
    echo "WARNING: dated tree not found: ${DATED_TREE}"
    echo "Please provide a dated tree before running CAFE5."
fi


# =========================
# topGO 富集分析
# =========================

cd "${OUTDIR}/07.topGO"

if [ -s "${GO_ANNOTATION}" ] && [ -s "${EXPANDED_FAMILY}" ]; then

    "${Rscript}" - <<RSCRIPT
library(topGO)

gene2go <- read.table("${GO_ANNOTATION}", sep = "\t", header = FALSE, stringsAsFactors = FALSE)
colnames(gene2go) <- c("GeneID", "GO")

expanded <- read.table("${EXPANDED_FAMILY}", header = FALSE, stringsAsFactors = FALSE)[,1]

all_genes <- unique(gene2go\$GeneID)
gene_list <- factor(as.integer(all_genes %in% expanded))
names(gene_list) <- all_genes

geneID2GO <- split(gene2go\$GO, gene2go\$GeneID)

GOdata <- new(
    "topGOdata",
    ontology = "BP",
    allGenes = gene_list,
    annot = annFUN.gene2GO,
    gene2GO = geneID2GO
)

result <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")

tab <- GenTable(
    GOdata,
    weightFisher = result,
    topNodes = length(score(result))
)

write.table(
    tab,
    file = "expanded_family.topGO.BP.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)
RSCRIPT

fi

if [ -s "${GO_ANNOTATION}" ] && [ -s "${CONTRACTED_FAMILY}" ]; then

    "${Rscript}" - <<RSCRIPT
library(topGO)

gene2go <- read.table("${GO_ANNOTATION}", sep = "\t", header = FALSE, stringsAsFactors = FALSE)
colnames(gene2go) <- c("GeneID", "GO")

contracted <- read.table("${CONTRACTED_FAMILY}", header = FALSE, stringsAsFactors = FALSE)[,1]

all_genes <- unique(gene2go\$GeneID)
gene_list <- factor(as.integer(all_genes %in% contracted))
names(gene_list) <- all_genes

geneID2GO <- split(gene2go\$GO, gene2go\$GeneID)

GOdata <- new(
    "topGOdata",
    ontology = "BP",
    allGenes = gene_list,
    annot = annFUN.gene2GO,
    gene2GO = geneID2GO
)

result <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")

tab <- GenTable(
    GOdata,
    weightFisher = result,
    topNodes = length(score(result))
)

write.table(
    tab,
    file = "contracted_family.topGO.BP.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)
RSCRIPT

fi