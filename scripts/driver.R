 # driver.R
# Runs every method on every simulated file.
#   * One job = one file x method, saved to results/sim/runs/<job>.csv.gz.
#     Rerunning the script skips finished jobs, so it can resume after a stop.
#   * All methods test the same genes (detected in >= min_pct of cells in
#     either group); untested genes are kept with pval = NA, so they count as
#     missed when computing TPR.
#   * Jobs run in parallel (n_cores); slow MAST-RE jobs start first.
#   * At the end everything is stacked into results/sim/all_runs.csv.

suppressPackageStartupMessages({
  library(data.table)   # fast data frames
  library(Matrix)       # sparse matrices
  library(parallel)     # mclapply for parallel jobs
})
if (basename(getwd()) == "scripts") setwd("..")  
source("scripts/settings.R")                      # shared settings
source("scripts/methods.R")                       # DE method functions
dir.create(run_dir, showWarnings = FALSE, recursive = TRUE)  # make runs folder

index_file <- file.path(sim_dir, "index.csv")                # list of sim files
if (!file.exists(index_file)) stop("No ", index_file, ". Run simulation.R first.")  # need sims first
index <- fread(index_file)                                   # read the index

# Jobs
jobs <- index[, .(method = methods), by = .(file, scenario, ratio, rep)]  # one row per file x method
jobs[, id  := sprintf("%s__%s__rep%d__%s", scenario, gsub(":", "-", ratio), rep, method)]  # unique job id
jobs[, out := file.path(run_dir, paste0(id, ".csv.gz"))]                  # where each job saves
jobs[, order_key := match(method, c("mast_re", "nebula", "mast", "wilcox"))]  # slowest methods first
setorder(jobs, order_key, -rep)                                          # sort by priority then rep
todo <- jobs[!file.exists(out)]                                          # only jobs not done yet
cat(nrow(jobs), "jobs,", nrow(jobs) - nrow(todo), "already done,", nrow(todo), "to run on", n_cores, "cores\n")  # progress

# One job
run_job <- function(i) {
  j <- todo[i]                                                           # this job
  tryCatch({
    x      <- readRDS(j$file)                                            # load sim file
    counts <- x$counts                                                   # counts matrix
    is_sev <- x$meta$group == "severe/critical"                          # TRUE for severe cells
    donor  <- x$meta$donor                                               # donor per cell
    lib    <- Matrix::colSums(counts)                                    # library size per cell (all genes)

    det  <- counts > 0                                                   # detected (nonzero) matrix
    keep <- pmax(Matrix::rowMeans(det[, !is_sev]), Matrix::rowMeans(det[, is_sev])) >= min_pct  # genes detected in >= min_pct of either group

    fun <- get(paste0("run_", j$method))                                 # pick the method function
    t0  <- Sys.time()                                                    # start timer
    p   <- fun(counts[keep, ], lib, is_sev, donor)                       # run DE on kept genes
    runtime <- as.numeric(difftime(Sys.time(), t0, units = "secs"))      # elapsed seconds

    # Observed log2 fold change, severe vs control (same for every method)
    cp  <- lognorm(counts, lib)                                          # normalized counts
    lfc <- log2((Matrix::rowMeans(cp[, is_sev]) + 0.01) / (Matrix::rowMeans(cp[, !is_sev]) + 0.01))  # log2 FC with small pseudocount
    res <- data.table(gene = rownames(counts), logFC = lfc, pval = NA_real_, converged = NA)  # full gene table, NA by default
    hit <- match(p$gene, res$gene)                                       # map tested genes back
    res[hit, `:=`(pval = p$pval, converged = p$converged)]               # fill in p-values for tested genes
    res[, padj := p.adjust(pval, method = "BH")]                         # BH-adjust (NA genes ignored)
    res[, `:=`(method = j$method, runtime_s = runtime, scenario = j$scenario, ratio = j$ratio,  # add job metadata
               rep = j$rep, de_gene_true = gene %in% x$de_genes,         # mark true DE genes
               n_cells = ncol(counts), n_tested = sum(keep))]            # cell and tested-gene counts

    tmp <- paste0(j$out, ".tmp.gz")                                      # write to temp first
    fwrite(res, tmp)                                                     # save temp file
    file.rename(tmp, j$out)                                              # atomic rename when done
    sprintf("ok     %-45s %8.1f s", j$id, runtime)                       # success message
  }, error = function(e) {
    msg <- sprintf("ERROR  %-45s %s", j$id, conditionMessage(e))         # error message
    cat(msg, "\n", file = file.path(run_dir, "errors.log"), append = TRUE)  # log it
    msg
  })
}

# Run
if (nrow(todo)) {                                                        # only if there's work
  t_start <- Sys.time()                                                  # overall timer
  status <- unlist(mclapply(seq_len(nrow(todo)), function(i) {           # run jobs in parallel
    s <- run_job(i)                                                      # run one job
    message(format(Sys.time(), "%H:%M:%S"), "  ", s)                     # log progress
    s
  }, mc.cores = n_cores, mc.preschedule = FALSE))                        # n_cores workers, no pre-scheduling
  cat(sprintf("\nFinished %d jobs in %.1f h: %d ok, %d errors\n", length(status),  # summary
              as.numeric(difftime(Sys.time(), t_start, units = "hours")),
              sum(startsWith(status, "ok")), sum(startsWith(status, "ERROR"))))
  if (any(startsWith(status, "ERROR"))) cat("See", file.path(run_dir, "errors.log"), "\n")  # point to errors
}

# Stack
done <- jobs[file.exists(out)]                                           # jobs that finished
all_runs <- rbindlist(lapply(done$out, fread), use.names = TRUE, fill = TRUE)  # stack all outputs
fwrite(all_runs, file.path(res_dir, "all_runs.csv"))                     # save combined table
cat("Saved", file.path(res_dir, "all_runs.csv"), ":", nrow(done), "of", nrow(jobs), "runs\n")  # report
if (nrow(done) < nrow(jobs)) cat("Some runs are missing: rerun this script to finish them.\n")  # warn if incomplete
