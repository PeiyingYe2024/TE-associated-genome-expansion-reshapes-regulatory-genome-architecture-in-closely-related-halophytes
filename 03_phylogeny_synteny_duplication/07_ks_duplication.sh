#!/usr/bin/env bash

set -euo pipefail

SP1=Hstr
SP2=Kcus
REF=Bvul
THREADS=40


# =========================
# 1. WGDI Ks
# =========================

awk 'BEGIN{OFS="\t"} !/^#/ {print $1,$2}' ${SP1}.${SP1}.anchors > ${SP1}.${SP1}.anchor_pairs.tsv
awk 'BEGIN{OFS="\t"} !/^#/ {print $1,$2}' ${SP2}.${SP2}.anchors > ${SP2}.${SP2}.anchor_pairs.tsv
awk 'BEGIN{OFS="\t"} !/^#/ {print $1,$2}' ${SP1}.${SP2}.anchors > ${SP1}.${SP2}.anchor_pairs.tsv
awk 'BEGIN{OFS="\t"} !/^#/ {print $1,$2}' ${SP1}.${REF}.anchors > ${SP1}.${REF}.anchor_pairs.tsv
awk 'BEGIN{OFS="\t"} !/^#/ {print $1,$2}' ${SP2}.${REF}.anchors > ${SP2}.${REF}.anchor_pairs.tsv

wgdi -ks ${SP1}.${SP1}.ks.conf
wgdi -ks ${SP2}.${SP2}.ks.conf
wgdi -ks ${SP1}.${SP2}.ks.conf
wgdi -ks ${SP1}.${REF}.ks.conf
wgdi -ks ${SP2}.${REF}.ks.conf


# =========================
# 2. DupGen_finder
# =========================

DupGen_finder.pl -i input -t ${SP1} -c ${REF} -o ${SP1}.DupGen_finder -e 1e-10
DupGen_finder.pl -i input -t ${SP2} -c ${REF} -o ${SP2}.DupGen_finder -e 1e-10
