library(data.table)

files <- list.files(
  pattern = "^full_summstats_.*_250kb\\.txt\\.gz$",
  full.names = TRUE
)

for (f in files) {
  message("Processing: ", f)

  dt <- fread(f, select = c("peak", "chr", "pos", "PVALUE_RE2"))
  dt <- dt[!is.na(PVALUE_RE2)]

  if (nrow(dt) == 0L) {
    warning("No valid rows in ", f)
    next
  }

  ## BH FDR on PVALUE_RE2
  dt[, q_RE2 := p.adjust(PVALUE_RE2, method = "BH")]

  ## keep only q < 0.05
  dt_sig <- dt[q_RE2 < 0.05]
  if (nrow(dt_sig) == 0L) {
    warning("No q_RE2 < 0.05 SNPs in ", f)
    next
  }

  ## top SNP per peak (smallest PVALUE_RE2)
  setorder(dt_sig, peak, PVALUE_RE2)
  top <- dt_sig[, .SD[1L], by = peak]

  ## build BED: chr, start, end
  bed <- top[, .(
    chr,
    start = pmax(pos - 1L, 0L),  # 0-based start
    end   = pos                  # 1-based end
  )]

  ## remove exact duplicates (same chr/start/end)
  bed <- unique(bed)

  ## sort BED
  setorder(bed, chr, start)

  ## output name: sc_caQTLs_B_250kb_topSNPs.bed etc.
  base <- basename(f)
  id <- sub("^full_summstats_", "", base)
  id <- sub("\\.txt\\.gz$", "", id)
  out <- sprintf("sc_caQTLs_%s_topSNPs.bed", id)

  fwrite(bed, file = out, sep = "\t", col.names = FALSE)
  message("  -> wrote: ", out)
}

message("Done.")
