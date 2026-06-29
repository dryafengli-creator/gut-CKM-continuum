#!/usr/bin/env bash
# Merge 1000G EUR per-chr plink into one genome-wide fileset, and write panel list.
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
WD=/share/home/fsby1lyf/gutmb_med
B=/share/home/fsby1lyf/data/QJun/data/04_delta_multiancestry_MR
LDDIR=/share/home/fsby1lyf/data/QJun/data/01_alpha_gsMap/gsMap_resource/LD_Reference_Panel/1000G_EUR_Phase3_plink
PLINK=~/software/miniconda3/envs/mr/bin/plink
mkdir -p $WD/ld $WD/l4_smr $WD/l3_smr

# merge LD reference
if [ ! -s $WD/ld/1000G.EUR.allchr.bed ]; then
  : > $WD/ld/merge_list.txt
  for c in $(seq 2 22); do echo "$LDDIR/1000G.EUR.QC.$c" >> $WD/ld/merge_list.txt; done
  $PLINK --bfile $LDDIR/1000G.EUR.QC.1 --merge-list $WD/ld/merge_list.txt \
         --make-bed --out $WD/ld/1000G.EUR.allchr
fi
echo "LD merged: $(wc -l < $WD/ld/1000G.EUR.allchr.bim) SNPs"

# L4 panel list (CKM-relevant GTEx tissues + decode pQTL)
GT=$B/gtex_eqtl/besd/eQTL_besd_lite
: > $WD/panels_l4.txt
for t in Kidney_Cortex Heart_Atrial_Appendage Heart_Left_Ventricle \
         Artery_Aorta Artery_Coronary Artery_Tibial Liver \
         Colon_Sigmoid Colon_Transverse Small_Intestine_Terminal_Ileum \
         Pancreas Adipose_Subcutaneous Adipose_Visceral_Omentum \
         Muscle_Skeletal Whole_Blood; do
  echo -e "GTEx_$t\t$GT/$t.lite" >> $WD/panels_l4.txt
done
echo -e "deCODE_pQTL\t$B/decode_pqtl/decode_pqtl" >> $WD/panels_l4.txt
echo "panels_l4: $(wc -l < $WD/panels_l4.txt)"
