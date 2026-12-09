# methods.R
# The four DE methods. Every function takes
#   counts:  raw counts (genes x cells, sparse) of the genes to test
#   lib:     library size of each cell (computed on ALL genes)
#   is_sev:  TRUE for severe cells, FALSE for control cells
#   donor:   donor of each cell
# and returns data.frame(gene, pval, converged).

suppressPackageStartupMessages({
  library(Matrix)              
})

lognorm <- function(counts, lib, scale = 1e4) t(t(counts) / lib) * scale # divide by lib size, rescale (CP10k = Counts Per 10 thousand)

# Wilcoxon rank-sum test per gene on log-normalised expression. Vectorised;
# gives the same p-values as wilcox.test(exact = FALSE, correct = TRUE).
run_wilcox <- function(counts, lib, is_sev, donor) {
  X  <- as.matrix(log1p(lognorm(counts, lib)))        # log1p of CP10k
  n1 <- sum(!is_sev); n2 <- sum(is_sev); N <- n1 + n2 # n control, n severe, total
  R  <- matrixStats::rowRanks(X, ties.method = "average") # rank each gene across cells, average ties
  U  <- rowSums(R[, is_sev, drop = FALSE]) - n2 * (n2 + 1) / 2 # Mann-Whitney U for severe
  ties  <- apply(X, 1, function(v) { t <- tabulate(match(v, unique(v))); sum(t^3 - t) }) # tie correction per gene
  sigma <- sqrt(n1 * n2 / 12 * ((N + 1) - ties / (N * (N - 1)))) # sd of U with ties
  d <- U - n1 * n2 / 2                                 # U minus its expected value
  z <- (d - 0.5 * sign(d)) / sigma                     # z-score, continuity corrected
  data.frame(gene = rownames(counts), pval = 2 * pnorm(-abs(z)), converged = NA) # two-sided p
}

# MAST hurdle model on log2(CPM + 1), with the cellular detection rate
# (cngeneson) as covariate.
# random = TRUE adds a donor random effect (MAST-RE).
run_mast <- function(counts, lib, is_sev, donor, random = FALSE) {
  suppressPackageStartupMessages(library(MAST))        # load MAST
  options(mc.cores = 1)                                # keep it single-core
  X <- as.matrix(log2(lognorm(counts, lib, 1e6) + 1))  # log2(CPM + 1)
  cdat <- data.frame(wellKey   = colnames(counts),     # one row per cell
                     group     = factor(ifelse(is_sev, "severe", "control"), levels = c("control", "severe")), # group
                     donor     = factor(donor),        # donor as factor
                     cngeneson = as.numeric(scale(Matrix::colSums(counts > 0)))) # scaled genes detected
  sca <- suppressMessages(FromMatrix(X, cData = cdat, fData = data.frame(primerid = rownames(counts)), # MAST object
                                     check_sanity = FALSE))
  fit <- suppressMessages(suppressWarnings(
    if (random) {                                      # MAST-RE with donor random effect
      zlm(~ group + cngeneson + (1 | donor), sca, method = "glmer", ebayes = FALSE, # glmer fit
          strictConvergence = FALSE)
    } else {                                           # plain MAST
      zlm(~ group + cngeneson, sca)                    # fixed effects only
    }))
  lr <- suppressMessages(suppressWarnings(lrTest(fit, "group"))) # LRT for group
  data.frame(gene = dimnames(lr)[[1]], pval = lr[, "hurdle", "Pr(>Chisq)"], converged = NA) # hurdle p
}

run_mast_re <- function(counts, lib, is_sev, donor) run_mast(counts, lib, is_sev, donor, random = TRUE) # MAST with random effect

# NEBULA negative binomial mixed model with a donor random effect. The offset
# is the library size . Convergence codes 1 and
# -10 are successful fits; -20 or lower flags a possible failure.
run_nebula <- function(counts, lib, is_sev, donor) {
  suppressPackageStartupMessages(library(nebula))      # load NEBULA
  o <- order(donor)                                    # sort cells by donor 
  pred <- cbind("(Intercept)" = 1, group = as.numeric(is_sev[o])) # intercept + group
  fit <- suppressMessages(suppressWarnings(
    nebula(counts[, o], id = donor[o], pred = pred, offset = lib[o], model = "NBGMM", # NB mixed model
           cpc = 0, ncore = 1, verbose = FALSE)))
  data.frame(gene = fit$summary$gene, pval = fit$summary$p_group, # p per gene for group
             converged = fit$convergence > -20)        # TRUE unless convergence bad
}
