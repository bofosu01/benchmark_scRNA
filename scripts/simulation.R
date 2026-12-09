# simulation.R
# Simulates control vs severe scRNA-seq data with Splatter.
#
# For every scenario x replicate, ONE pool of cells is simulated and each
# ratio is a subset of it, so the DE genes and baseline expression are the
# same at every ratio and only the imbalance changes:
#   * 10 donors per group; each donor is a Splatter batch (donor effect) and
#     belongs to one group only;
#   * control cells are identical at every ratio; severe cells are nested
#     (1:1 within 1:5 within 1:10);
#   * truth = genes whose DE factors differ between the two groups 
#
# Saves dataset/sim/sim_<scenario>_<ratio>_rep<k>.rds and dataset/sim/index.csv

suppressPackageStartupMessages({
  library(splatter)              # simulate scRNA-seq counts
  library(SingleCellExperiment)  # container for the simulated data
  library(Matrix)                # sparse matrices
})
if (basename(getwd()) == "scripts") setwd("..") 
source("scripts/settings.R")                     

dir.create(sim_dir, showWarnings = FALSE, recursive = TRUE) # make output dir
old <- list.files(sim_dir, pattern = "^sim_.*\\.rds$", full.names = TRUE) # previous sim files
if (length(old)) invisible(file.remove(old))    # clear them so we start fresh

# Donors and cells each one needs
n_ctrl  <- unique(sapply(ratios, `[[`, "control")) # control size, same at every ratio
max_sev <- max(sapply(ratios, `[[`, "severe"))     # biggest severe size (1:10)
stopifnot(length(n_ctrl) == 1, all(unlist(ratios) %% n_donors == 0)) # sanity: one control size, divisible by donors

donors <- data.frame(group = rep(c("control", "severe/critical"), each = n_donors), # 10 control + 10 severe donors
                     idx   = rep(seq_len(n_donors), 2), stringsAsFactors = FALSE)    # donor index within group
donors$donor <- sprintf("SimDonor_%s_%02d", ifelse(donors$group == "control", "ctrl", "sev"), donors$idx) # donor IDs
donors$need  <- ifelse(donors$group == "control", n_ctrl, max_sev) / n_donors # cells each donor must supply at the biggest ratio
# Splatter puts ~half of each donor's cells in each group; keep only the
# donor's own group, so simulate a little over twice what is needed
donors$pool  <- ceiling(donors$need * 2 * 1.3) + 20 # pool size with safety margin
cat("Simulating", sum(donors$pool), "cells x", n_genes, "genes per scenario and replicate\n") # progress line

index <- list()                             # collect one row per saved file
for (rep in seq_len(n_reps)) {              # loop over replicates
  seed <- base_seed + rep - 1               # seed per replicate
  for (scn in names(scenarios)) {           # loop over scenarios (with/without donor effect)
    cat(sprintf("\n=== %s, replicate %d (seed %d) ===\n", scn, rep, seed)) # progress header

    params <- newSplatParams()              # default Splatter params
    params <- setParams(params,             # override with our settings
                        seed           = seed,                  # reproducibility
                        nGenes         = n_genes,               # number of genes
                        batchCells     = donors$pool,           # cells per donor/batch
                        group.prob     = c(0.5, 0.5),           # two groups, equal size
                        de.prob        = de_prob,               # fraction of DE genes
                        batch.facLoc   = scenarios[[scn]][["loc"]],   # donor effect location
                        batch.facScale = scenarios[[scn]][["scale"]]) # donor effect spread
    sim <- splatSimulate(params, method = "groups", verbose = FALSE) # simulate

    # Truth (both groups' DE factors)
    rd <- rowData(sim)                                                      # per-gene metadata
    true_lfc <- data.frame(gene = rownames(sim), lfc = log2(rd$DEFacGroup2 / rd$DEFacGroup1)) # log2 fold change group2 vs group1
    de_genes <- true_lfc$gene[abs(true_lfc$lfc) > 1e-8]                     # genes that actually differ

    # Keep each donor's own group
    donor_i  <- as.integer(sub("Batch", "", as.character(sim$Batch)))       # which batch/donor each cell came from
    cell_grp <- ifelse(sim$Group == "Group1", "control", "severe/critical") # map Splatter groups to our labels
    keep     <- cell_grp == donors$group[donor_i]                           # keep cells matching their donor's group
    meta <- data.frame(cell = colnames(sim)[keep], group = cell_grp[keep],  # cell metadata
                       donor = donors$donor[donor_i[keep]], stringsAsFactors = FALSE)
    counts_all <- as(counts(sim)[, keep], "dgCMatrix")                      # sparse counts for kept cells
    rm(sim); invisible(gc())                                                # free memory

    # Random order within each donor; each ratio takes the first n cells
    set.seed(seed)                                  # reproducible shuffling
    meta <- meta[sample(nrow(meta)), ]              # shuffle all cells
    meta <- meta[order(meta$donor), ]               # then sort by donor
    meta$pos <- ave(seq_len(nrow(meta)), meta$donor, FUN = seq_along) # position within donor

    have  <- table(factor(meta$donor, levels = donors$donor)) # cells available per donor
    short <- donors$donor[have < donors$need]                 # donors that don't have enough
    if (length(short)) stop("Too few cells for ", paste(short, collapse = ", "), # fail loudly if short
                            ". Increase the 1.3 safety factor in donors$pool.")

    for (ratio in names(ratios)) {                  # loop over imbalance ratios
      per_donor <- ratios[[ratio]] / n_donors       # cells per donor at this ratio
      take <- (meta$group == "control" & meta$pos <= per_donor[["control"]]) |   # control cells to keep
              (meta$group == "severe/critical" & meta$pos <= per_donor[["severe"]]) # severe cells to keep
      m <- meta[take, c("cell", "group", "donor")]  # subset metadata
      rownames(m) <- m$cell                         # name rows by cell
      f <- file.path(sim_dir, sprintf("sim_%s_%s_rep%d.rds", scn, gsub(":", "_", ratio), rep)) # output path
      saveRDS(list(counts = counts_all[, m$cell], meta = m, de_genes = de_genes, true_lfc = true_lfc, # save counts + truth
                   scenario = scn, ratio = ratio, rep = rep, seed = seed), f)
      index[[length(index) + 1]] <- data.frame(file = f, scenario = scn, ratio = ratio, rep = rep, # track file in index
                                               n_cells = nrow(m))
      cat(sprintf("  %-5s control %4d cells, severe %4d cells, %d + %d donors\n", ratio, # progress line
                  sum(m$group == "control"), sum(m$group != "control"),
                  length(unique(m$donor[m$group == "control"])),
                  length(unique(m$donor[m$group != "control"]))))
    }
    cat(sprintf("  True DE genes: %d (%.1f%%)\n", length(de_genes), 100 * length(de_genes) / n_genes)) # how many true DE genes
    rm(counts_all, meta); invisible(gc()) # free memory before next scenario
  }
}

index <- do.call(rbind, index)                                  # combine all index rows
write.csv(index, file.path(sim_dir, "index.csv"), row.names = FALSE) # save index

