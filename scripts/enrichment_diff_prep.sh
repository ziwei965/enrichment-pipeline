BASE=/n/scratch/users/z/ziz597/cwas/summary/work/revision/enrichment/work/output
TARGET=eQTLs
QTL=Adipose_Subcutaneous.qtl.hg19
OUT="enrichment_diff"

mkdir -p ${BASE}/${OUT}
CFK4_DIR=${BASE}/run_cfChIP_H3K4me3/${TARGET}/${QTL}/rand
CFK27_DIR=${BASE}/run_cfChIP_H3K27ac/${TARGET}/${QTL}/rand
WB_DIR=${BASE}/run_wb/${TARGET}/${QTL}/rand

# aggregate all permutation enrichments for each assay
cat ${CFK4_DIR}/group.*.bg.enrich  > ${BASE}/${TARGET}.${QTL}.cfK4.rand.bg.txt
cat ${CFK27_DIR}/group.*.bg.enrich > ${BASE}/${TARGET}.${QTL}.cfK27.rand.bg.txt
cat ${WB_DIR}/group.*.bg.enrich    > ${BASE}/${TARGET}.${QTL}.wb.rand.bg.txt

CFK4_FG=${BASE}/run_cfChIP_H3K4me3/${TARGET}/${QTL}/fg/fg.enrich.txt
CFK27_FG=${BASE}/run_cfChIP_H3K27ac/${TARGET}/${QTL}/fg/fg.enrich.txt
WB_FG=${BASE}/run_wb/${TARGET}/${QTL}/fg/fg.enrich.txt
