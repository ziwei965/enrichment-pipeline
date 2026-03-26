# Enrichment Pipeline

A permutation-based genomic enrichment pipeline for testing whether cfChIP-seq peaks (foreground) are enriched for variants from QTL studies, using both universe-background and covariate-matched random backgrounds to control for genomic confounders.

## Overview

The pipeline tests whether a set of significant genomic peaks (e.g., differentially accessible H3K4me3 or H3K27ac sites from cfChIP-seq) are enriched for variants affecting molecular traits (mQTLs, caQTLs, eQTLs). Statistical significance is assessed by comparing observed enrichment against two null distributions:

1. **Universe null** — random draws from all tested peaks (same assay background)
2. **Matched-random null** — synthetic backgrounds matched to foreground on GC content, distance to TSS, mappability, accessibility, length, and chromosome

## Requirements

### Software

Create and activate the conda environment:

```bash
conda env create -f envs/enrich-matched-bg.yml
conda activate enrich-matched-bg
```

Key dependencies: `bedtools`, `R` (with `nullranges`, `GenomicRanges`, `data.table`), `ucsc-bigwigaverageoverbed`, `gawk`

### External references (not included)

| Resource | Default path | Notes |
|---|---|---|
| hg19 chromosome sizes | `/home/ziz597/ref/hg19/hg19.chrom.sizes.nochr` | No `chr` prefix |
| hg19 FASTA | `/home/ziz597/ref/hg19/hg19.fa` | Required for GC content calculation |
| Mappability bigWig (35 bp) | `data/resources/wgEncodeDukeMapabilityUniqueness35bp.bigWig` | ENCODE Duke uniqueness track |
| Mappability bigWig (100 bp) | `data/resources/wgEncodeCrgMapabilityAlign100mer.bigWig` | ENCODE CRG align track |

### Included data resources

Located in `data/resources/`:

- `hg19-blacklist.v2.bed` — ENCODE blacklist regions
- `refGene_hg19_TSS.bed` — RefSeq gene TSS coordinates (hg19)
- `wgEncodeCrgMapabilityAlign100mer.bigWig` — ENCODE mappability track

## Directory Structure

```
enrichment_pipeline/
├── run_code.sh                  # Entry point: set parameters and submit jobs
├── combine_results.sh           # Aggregate per-target results into summary table
├── envs/
│   └── enrich-matched-bg.yml   # Conda environment
├── data/
│   ├── foreground/              # Significant peaks (input FG)
│   ├── background/              # Universe of all tested peaks (input BG)
│   ├── target/                  # Target variant BED files (one per trait/cell type)
│   └── resources/               # Genomic annotations and reference tracks
├── scripts/
│   ├── enrichment_array.sh      # SLURM array job: runs the full pipeline per target
│   ├── enrich.sh                # Compute foreground enrichment
│   ├── enrich.permute.sh        # Compute permutation enrichment (null distribution)
│   ├── make_matched_random_bg.sh  # Generate covariate-matched random background
│   ├── make_matched_random_bg.R   # R: stratified matching via nullranges
│   ├── enrichment_diff.R        # Bootstrap comparison across assays
│   ├── enrichment_diff_prep.sh  # Prepare inputs for enrichment_diff.R
│   └── *.awk                    # Utility scripts (mean, SD, SE, quantile, sum)
├── logs/                        # SLURM logs (runtime)
└── work/                        # Output directory (runtime)
```

## Running the Pipeline

### Step 1 — Configure `run_code.sh`

Edit `run_code.sh` to set your paths and parameters:

```bash
# Input data
FG=data/foreground/cfChIP_H3K27ac.combined.sig.bed      # Significant peaks
BG_UNIV=data/background/cfChIP_H3K27ac.consensus.peaks.bed  # All tested peaks
TARGET_DIR=data/target/mQTLs                             # Directory of target BED files

# Output
OUTDIR=run_cfChIP_H3K27ac   # Results go to work/$OUTDIR/

# External references
GENOME_SIZES=/home/ziz597/ref/hg19/hg19.chrom.sizes.nochr
FASTA=/home/ziz597/ref/hg19/hg19.fa

# Permutation settings
NBATCHES=50       # Number of permutation batches (×100 permutations each = 5,000 total)
CAND_MULT=50      # Candidate pool multiplier for matched background generation
SEED_OFFSET=0     # Random seed offset (increment for independent runs)
TMPROOT=/tmp      # Fast local scratch space for temp files
```

### Step 2 — Submit jobs

```bash
conda activate enrich-matched-bg
bash run_code.sh
```

This discovers all `.bed` files under `TARGET_DIR`, then submits one SLURM array job per target (up to 30 running simultaneously):

```
sbatch --array=1-{NTARGETS}%30 scripts/enrichment_array.sh
```

### Step 3 — Collect results

After all jobs complete:

```bash
bash combine_results.sh
```

Outputs a single TSV: `enrichment.stats.with_fg.summary.tsv`

## Pipeline Logic (per target)

Each SLURM task in `enrichment_array.sh` runs the following for one target BED file:

```
1. Compute foreground enrichment (enrich.sh)
   └── fg_enrich = (FG ∩ target basepairs) / total FG basepairs × 1000

2. Universe null (NBATCHES × 100 permutations)
   └── For each permutation: sample fg_num regions from BG_UNIV → enrich.permute.sh

3. Matched-random null (NBATCHES permutations)
   └── make_matched_random_bg.sh → generate matched BG → enrich.permute.sh

4. Summarize
   └── Empirical p-value, relative enrichment, 95% CI (delta method + empirical quantiles)
```

Output per target: `work/$OUTDIR/<category>/<target>/enrichment.stats.with_fg.txt`

### Output columns

| Column group | Columns | Description |
|---|---|---|
| Foreground | `fg_tot`, `fg_hit`, `fg_num`, `fg_enrich` | Observed enrichment |
| Universe null | `bg_mean`, `bg_sd`, `bg_se`, `bg_ci_lo`, `bg_ci_hi`, `rel_enrich`, `rel_se`, `rel_ci_lo`, `rel_ci_hi`, `pval` | Permutation stats vs. universe background |
| Matched-random null | `bg_mean_rand` … `pval_rand` | Same 10 metrics vs. matched-random background |

## Enrichment Metric

Enrichment is measured as basepairs of overlap per 1,000 bp of foreground:

```
enrichment = (foreground basepairs overlapping target) / (total foreground basepairs) × 1000
```

Relative enrichment (`rel_enrich`) is the ratio of the observed value to the permutation mean.

## Cross-Assay Comparison

To compare enrichment across assays (e.g., H3K4me3 vs. H3K27ac vs. whole blood), use:

```bash
bash scripts/enrichment_diff_prep.sh   # Collects permutation files
Rscript scripts/enrichment_diff.R      # Bootstrap pairwise comparison (B=10,000)
```

Output columns: `mean_diff`, `se_diff`, `ci_low`, `ci_high`, `p_boot`

## Notes

- Chromosome names must lack the `chr` prefix (pipeline strips it internally)
- SLURM resource requests are in `enrichment_array.sh` — adjust for your cluster
- Temporary files are written to `$TMPROOT` and cleaned up after each job
- The matched-random background uses `set.seed(1)` in R for reproducibility; use `SEED_OFFSET` in `run_code.sh` for independent replicates
