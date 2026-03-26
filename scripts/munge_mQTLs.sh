#!/usr/bin/env bash
set -euo pipefail

# Path to your chain file
CHAIN="../../../../ENCODE/data/hg38ToHg19.over.chain"

for f in \
  BreastMammaryTissue.regular.perm.fdr.txt \
  KidneyCortex.regular.perm.fdr.txt \
  Ovary.regular.perm.fdr.txt \
  WholeBlood.regular.perm.fdr.txt \
  ColonTransverse.regular.perm.fdr.txt \
  Lung.regular.perm.fdr.txt \
  Prostate.regular.perm.fdr.txt
do
  echo "Processing $f"

  prefix="${f%%.regular.perm.fdr.txt}"           # e.g. BreastMammaryTissue
  hg38_bed="${prefix}.mQTL.hg38.bed"
  out_bed="${prefix}.mQTL.bed"
  unmapped_bed="${prefix}.mQTL.unmapped.bed"

  # 1) extract SNP coords from variant_id (col 2) to hg38 BED
  awk 'NR > 1 {
      # variant_id example: chr3_46620089_T_C_b38
      split($2, a, "_");
      chr = a[1];
      pos = a[2] + 0;      # 1-based
      start = pos - 1;     # BED 0-based
      end   = pos;         # BED 1-based end
      if (start < 0) start = 0;
      print chr, start, end;
  }' OFS='\t' "$f" \
    | sort -k1,1 -k2,2n \
    | uniq \
    > "$hg38_bed"

  # 2) liftover hg38 -> hg19
  liftOver "$hg38_bed" "$CHAIN" "$out_bed" "$unmapped_bed"

  echo "  -> wrote $out_bed (and $unmapped_bed)"
done

echo "Done."
