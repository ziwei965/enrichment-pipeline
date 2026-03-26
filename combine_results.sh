BASE="/n/scratch/users/z/ziz597/cwas/summary/work/revision/enrichment/work/output"
OUT="${BASE}/enrichment.stats.with_fg.summary.tsv"

mkdir -p "$BASE"

first=$(find "$BASE" -type f -name "enrichment.stats.with_fg.txt" | head -n 1)

if [ -z "$first" ]; then
  echo "No enrichment.stats.with_fg.txt found under: $BASE" >&2
  exit 1
fi

{
  echo -e "assay\tcategory\ttarget\t$(head -n 1 "$first")"

  find "$BASE" -type f -name "enrichment.stats.with_fg.txt" | sort | while read -r f; do
    target=$(basename "$(dirname "$f")")
    category=$(basename "$(dirname "$(dirname "$f")")")
    assay_dir=$(basename "$(dirname "$(dirname "$(dirname "$f")")")")
    assay=${assay_dir#run_}   # run_wb -> wb, run_cfChIP_H3K27ac -> cfChIP_H3K27ac

    tail -n +2 "$f" | awk -v a="$assay" -v c="$category" -v t="$target" 'BEGIN{OFS="\t"}{print a,c,t,$0}'
  done
} > "$OUT"

echo "Wrote: $OUT"