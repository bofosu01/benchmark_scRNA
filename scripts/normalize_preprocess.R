# https://nbisweden.github.io/excelerate-scRNAseq/session-de/session-de-methods.html
# QC, normalize, and downsample the monocyte data to build the
# sample-size imbalance gradient.
# Saves cleaned matrices + manifest to dataset/preproc/.

library(Matrix)        # sparse matrix ops (rowSums, colSums on dgCMatrix)
library(data.table)    # fread/fwrite and fast tables
library(Seurat)        # CreateSeuratObject + NormalizeData


if (basename(getwd()) == "scripts") setwd("..")

set.seed(42)           # reproducibility for all the sampling below

# load the counts matrix (genes x cells) and metadata (cells x rows)
counts <- readRDS("dataset/counts_mono_core.rds")
meta   <- readRDS("dataset/meta_mono_core.rds")

# the three disease groups
groups <- c("control", "mild/moderate", "severe/critical")

# how many unique donors per group (before filtering)
print(table(meta$group[!duplicated(meta$donor)]))

# QC
cat("\n[QC]\n")

# keep genes detected in at least 10 cells, drop the rest
keep_genes <- Matrix::rowSums(counts > 0) >= 10
cat("Genes kept:", sum(keep_genes), "of", length(keep_genes), "\n")

# per-cell QC stats: genes detected, library size, mito fraction
n_genes  <- Matrix::colSums(counts > 0)      # genes per cell
lib_size <- Matrix::colSums(counts)          # total counts per cell
mito     <- grep("^MT-", rownames(counts), value = TRUE)   # mito gene names
mito_frac <- Matrix::colSums(counts[mito, , drop = FALSE]) / lib_size  # mito %

# keep cells with >=200 genes, <15% mitochondrion fraction, library size within 3 MADs
keep_cells <- n_genes   >= 200 &
              mito_frac <  0.15 &
              lib_size  >  median(lib_size) - 3 * mad(lib_size) &
              lib_size  <  median(lib_size) + 3 * mad(lib_size)

# cell names that passed QC
cells_qc <- colnames(counts)[keep_cells]
cat("Cells kept:", length(cells_qc), "of", ncol(counts), "\n")

# drop donors with fewer than 100 cells (mostly shallow Batch09 severe donors)
donor_n     <- table(meta[cells_qc, "donor"])        # cells per donor after QC
good_donors <- names(donor_n)[donor_n >= 100]        # donors with enough cells
cells_qc    <- cells_qc[meta[cells_qc, "donor"] %in% good_donors]

# subset the counts and metadata to the QC-passed cells and genes
counts_qc <- counts[keep_genes, cells_qc]
meta_qc   <- meta[cells_qc, ]

cat("Post-QC:", nrow(counts_qc), "genes x", ncol(counts_qc), "cells\n")
print(table(meta_qc$group))            # group sizes after QC
print(table(meta_qc$group, meta_qc$batch))  # check batch balance

# Normalization
# lognorm for Wilcoxon and MAST, raw for NEBULA
cat("\n[Normalization]\n")

# CP10K + log1p via Seurat
srt <- CreateSeuratObject(counts_qc)
srt <- NormalizeData(srt, normalization.method = "LogNormalize",
                     scale.factor = 1e4, verbose = FALSE)

lognorm    <- srt[["RNA"]]$data      # log-normalized matrix
raw_counts <- counts_qc              # raw counts kept for NEBULA

# Downsampling design
cat("\n[Downsampling]\n")
outdir <- "dataset/preproc"          # where the .rds files go
dir.create(outdir, showWarnings = FALSE)

# We want to test what happens when there are different numbers of patients per group.
# donor arm: fix anchor at 10 so the donor arm can reach 1:1:2.5
# (26/10 = 2.6, so 1:1:2.5 is the highest feasible rung)
# anchoring at min(donors_qc)=17 would cap the donor arm at 1:1:1 only
donors_qc <- table(meta_qc$group[!duplicated(meta_qc$donor)])  # donors per group
anchor    <- 10                                                # fixed anchor
largest   <- max(donors_qc)                                    # biggest group size
cat("Anchor:", anchor, " max feasible ratio:", floor(largest / anchor), "\n")

# ratio rungs: control : mild : severe donor counts
# capped at 1:1:2.5 because donor pool cannot support higher ratios
donor_ratios <- list(
  "1:1:1"   = c(anchor, anchor, anchor),               # balanced
  "1:1:2"   = c(anchor, anchor, 2 * anchor),           # 10 / 10 / 20
  "1:1:2.5" = c(anchor, anchor, round(2.5 * anchor))   # 10 / 10 / 25
)

# drop rungs the largest group can't support
keep_rung    <- sapply(donor_ratios, function(r) all(r <= as.numeric(donors_qc)))
donor_ratios <- donor_ratios[keep_rung]
cat("Donor ratios:", paste(names(donor_ratios), collapse = ", "), "\n")

# cell arm: floor of 100 cells keeps Batch09 shallow donors in
# cell arm reaches 1:1:10 because we can always sample more cells per donor
cell_targets <- list(
  "1:1:1"  = c(100, 100, 100),      # balanced
  "1:1:2"  = c(100, 100, 200),      # mild imbalance
  "1:1:5"  = c(100, 100, 500),      # strong imbalance
  "1:1:10" = c(100, 100, 1000)      # extreme imbalance
)

# empty data.frame to collect one row per saved subset
manifest <- data.frame()

# save one subset (raw + lognorm + meta) and return a manifest row
save_subset <- function(cells, arm, ratio) {
  raw_sub  <- raw_counts[, cells]    # raw counts for this subset
  log_sub  <- lognorm[, cells]       # log-normalized for this subset
  meta_sub <- meta_qc[cells, ]       # metadata for this subset

  # filename tag like donor_1_1_10
  tag <- paste0(arm, "_", gsub(":", "_", ratio))

  # write three files: raw counts, lognorm, metadata
  saveRDS(raw_sub,  file.path(outdir, paste0("counts_raw_",     tag, ".rds")))
  saveRDS(log_sub,  file.path(outdir, paste0("counts_lognorm_", tag, ".rds")))
  saveRDS(meta_sub, file.path(outdir, paste0("meta_",           tag, ".rds")))

  # return a one-row summary for the manifest
  data.frame(
    arm     = arm,      # "donor" or "cell"
    ratio   = ratio,    # e.g. "1:1:10"
    n_cells = ncol(raw_sub),   # total cells in this subset
    d_ctrl  = length(unique(meta_sub$donor[meta_sub$group == groups[1]])),  # donors control
    d_mild  = length(unique(meta_sub$donor[meta_sub$group == groups[2]])),  # donors mild
    d_sev   = length(unique(meta_sub$donor[meta_sub$group == groups[3]]))   # donors severe
  )
}

# donor arm: pick N donors per group, keep all their cells
cat("\nWriting donor arm\n")
for (r in names(donor_ratios)) {
  n_per  <- donor_ratios[[r]]     # target donor counts for this rung
  donors <- unlist(lapply(1:3, function(i) {
    # pool of donors in group i, then sample n_per[i] of them
    sample(unique(meta_qc$donor[meta_qc$group == groups[i]]), n_per[i])
  }))
  # all cells belonging to the chosen donors
  cells    <- rownames(meta_qc)[meta_qc$donor %in% donors]
  manifest <- rbind(manifest, save_subset(cells, "donor", r))   # save + record
  cat("  ", r, "->", length(cells), "cells\n")
}

# cell arm: keep all donors, pick N cells per group
cat("\nWriting cell arm\n")
for (r in names(cell_targets)) {
  target <- cell_targets[[r]]     # target cell counts for this rung
  cells  <- unlist(lapply(1:3, function(i) {
    # pool of cells in group i, then sample min(target, pool) of them
    pool <- rownames(meta_qc)[meta_qc$group == groups[i]]
    sample(pool, min(target[i], length(pool)))
  }))
  manifest <- rbind(manifest, save_subset(cells, "cell", r))    # save + record
  cat("  ", r, "->", length(cells), "cells\n")
}

# write the manifest so downstream scripts know what exists
fwrite(manifest, file.path(outdir, "manifest.csv"))

# print it 
print(manifest)