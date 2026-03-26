#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(purrr)
})

## ---------------------------------------------------------------
## Usage:
##   enrichment_diff.R BASE TARGET QTL [OUT]
##
## Example:
##   Rscript enrichment_diff.R \
##     /n/scratch/users/z/ziz597/cwas/summary/work/revision/enrichment/work/output \
##     eQTLs \
##     Adipose_Subcutaneous.qtl.hg19 \
##     enrichment_diff
## ---------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: enrichment_diff.R BASE TARGET QTL [OUT]\n", call. = FALSE)
}

BASE   <- args[1]
TARGET <- args[2]
QTL    <- args[3]
OUT    <- ifelse(length(args) >= 4, args[4], "enrichment_diff")

cat("BASE  :", BASE,   "\n")
cat("TARGET:", TARGET, "\n")
cat("QTL   :", QTL,    "\n")
cat("OUT   :", OUT,    "\n\n")

fp <- function(...) file.path(..., fsep = "/")

out_dir <- fp(BASE, OUT)
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
}
cat("Output directory:", out_dir, "\n\n")

## ---------------------------------------------------------------
## 1) Aggregate permutation enrichments for each assay
##    (equivalent to the shell cat group.*.bg.enrich > ...)
## ---------------------------------------------------------------

CFK4_DIR  <- fp(BASE, "run_cfChIP_H3K4me3", TARGET, QTL, "rand")
CFK27_DIR <- fp(BASE, "run_cfChIP_H3K27ac", TARGET, QTL, "rand")
WB_DIR    <- fp(BASE, "run_wb",             TARGET, QTL, "rand")

cat("CFK4_DIR :", CFK4_DIR,  "\n")
cat("CFK27_DIR:", CFK27_DIR, "\n")
cat("WB_DIR   :", WB_DIR,    "\n\n")

aggregate_bg <- function(dir_in, out_file) {
  if (!dir.exists(dir_in)) {
    stop("Directory does not exist: ", dir_in, call. = FALSE)
  }
  files <- list.files(dir_in, pattern = "^group\\..*\\.bg\\.enrich$", full.names = TRUE)
  if (length(files) == 0) {
    stop("No group.*.bg.enrich files found in ", dir_in, call. = FALSE)
  }
  cat("  Aggregating", length(files), "files from", dir_in, "into", out_file, "\n")
  all_lines <- unlist(lapply(files, readLines))
  writeLines(all_lines, con = out_file)
}

cfk4_bg_file  <- fp(BASE, sprintf("%s.%s.cfK4.rand.bg.txt",  TARGET, QTL))
cfk27_bg_file <- fp(BASE, sprintf("%s.%s.cfK27.rand.bg.txt", TARGET, QTL))
wb_bg_file    <- fp(BASE, sprintf("%s.%s.wb.rand.bg.txt",    TARGET, QTL))

cat("Aggregating permutation backgrounds:\n")
aggregate_bg(CFK4_DIR,  cfk4_bg_file)
aggregate_bg(CFK27_DIR, cfk27_bg_file)
aggregate_bg(WB_DIR,    wb_bg_file)
cat("Done aggregating permutation backgrounds.\n\n")

## ---------------------------------------------------------------
## 2) Foreground enrichment files
## ---------------------------------------------------------------

cfk4_fg_file  <- fp(BASE, "run_cfChIP_H3K4me3", TARGET, QTL, "fg", "fg.enrich.txt")
cfk27_fg_file <- fp(BASE, "run_cfChIP_H3K27ac", TARGET, QTL, "fg", "fg.enrich.txt")
wb_fg_file    <- fp(BASE, "run_wb",             TARGET, QTL, "fg", "fg.enrich.txt")

cat("Foreground enrichment files:\n")
cat("  CFK4_FG :", cfk4_fg_file,  "\n")
cat("  CFK27_FG:", cfk27_fg_file, "\n")
cat("  WB_FG   :", wb_fg_file,    "\n\n")

## ---------------------------------------------------------------
## 3) Read bg + fg, compute per-permutation relative enrichment
## ---------------------------------------------------------------

# read bg enrichment vectors
cfk4_bg  <- scan(cfk4_bg_file,  quiet = TRUE)
cfk27_bg <- scan(cfk27_bg_file, quiet = TRUE)
wb_bg    <- scan(wb_bg_file,    quiet = TRUE)

# read fg_enrich (assume col 4 after header; adapt if needed)
read_fg <- function(path) {
  fg_tab <- fread(path, header = TRUE)
  if ("fg_enrich" %in% names(fg_tab)) {
    as.numeric(fg_tab$fg_enrich[1])
  } else {
    as.numeric(fg_tab[[4]][1])
  }
}

cfk4_fg  <- read_fg(cfk4_fg_file)
cfk27_fg <- read_fg(cfk27_fg_file)
wb_fg    <- read_fg(wb_fg_file)

cat("Foreground enrichments:\n")
cat("  cfK4_fg  =", cfk4_fg,  "\n")
cat("  cfK27_fg =", cfk27_fg, "\n")
cat("  wb_fg    =", wb_fg,    "\n\n")

# per-permutation relative enrichment (fg / bg)
cfk4_rel  <- cfk4_fg  / cfk4_bg
cfk27_rel <- cfk27_fg / cfk27_bg
wb_rel    <- wb_fg    / wb_bg

# combine to long data frame
boot_rel <- dplyr::bind_rows(
  tibble::tibble(assay = "cfChIP_H3K4me3", rel = cfk4_rel),
  tibble::tibble(assay = "cfChIP_H3K27ac", rel = cfk27_rel),
  tibble::tibble(assay = "wb",             rel = wb_rel)
)

## ---------------------------------------------------------------
## 4) Bootstrap comparison between assays
## ---------------------------------------------------------------

rel_list <- split(boot_rel$rel, boot_rel$assay)

boot_diff_two <- function(x, y, B = 10000) {
  n_x <- length(x)
  n_y <- length(y)
  
  diffs <- replicate(B, {
    mean(sample(x, size = n_x, replace = TRUE)) -
      mean(sample(y, size = n_y, replace = TRUE))
  })
  
  mean_diff <- mean(diffs)
  sd_diff   <- sd(diffs)
  ci        <- quantile(diffs, c(0.025, 0.975))
  p_raw     <- 2 * min(mean(diffs >= 0), mean(diffs <= 0))
  # avoid literal 0; lower bound is 1/B
  p_num     <- max(p_raw, 1 / B)
  
  list(
    mean_diff   = mean_diff,
    se_diff     = sd_diff,
    ci_low      = ci[1],
    ci_high     = ci[2],
    p_boot      = p_num,
    p_boot_disp = if (p_raw == 0) {
      paste0("P-value < ", format(1 / B, scientific = FALSE, trim = TRUE))
    } else {
      format(p_num, scientific = FALSE, digits = 4, trim = TRUE)
    }
  )
}

res_cfk27_vs_wb   <- boot_diff_two(rel_list[["cfChIP_H3K27ac"]], rel_list[["wb"]])
res_cfk4_vs_wb    <- boot_diff_two(rel_list[["cfChIP_H3K4me3"]], rel_list[["wb"]])
res_cfk27_vs_cfk4 <- boot_diff_two(rel_list[["cfChIP_H3K27ac"]], rel_list[["cfChIP_H3K4me3"]])

pair_res <- tibble::tibble(
  TARGET   = TARGET,
  QTL      = QTL,
  contrast = c("cfK27ac - wb", "cfK4me3 - wb", "cfK27ac - cfK4me3"),
  mean_diff = c(res_cfk27_vs_wb$mean_diff,
                res_cfk4_vs_wb$mean_diff,
                res_cfk27_vs_cfk4$mean_diff),
  se_diff   = c(res_cfk27_vs_wb$se_diff,
                res_cfk4_vs_wb$se_diff,
                res_cfk27_vs_cfk4$se_diff),
  ci_low    = c(res_cfk27_vs_wb$ci_low,
                res_cfk4_vs_wb$ci_low,
                res_cfk27_vs_cfk4$ci_low),
  ci_high   = c(res_cfk27_vs_wb$ci_high,
                res_cfk4_vs_wb$ci_high,
                res_cfk27_vs_cfk4$ci_high),
  p_boot    = c(res_cfk27_vs_wb$p_boot,
                res_cfk4_vs_wb$p_boot,
                res_cfk27_vs_cfk4$p_boot),
  p_boot_disp = c(res_cfk27_vs_wb$p_boot_disp,
                  res_cfk4_vs_wb$p_boot_disp,
                  res_cfk27_vs_cfk4$p_boot_disp)
)

print(pair_res)

## ---------------------------------------------------------------
## 5) Save results
## ---------------------------------------------------------------

out_file <- fp(out_dir, sprintf("%s.%s.enrichment.diff.rand.bg.txt", TARGET, QTL))

write.table(
  pair_res,
  file = out_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("\nWrote pairwise enrichment difference summary to:\n  ", out_file, "\n")
