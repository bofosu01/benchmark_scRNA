# settings.R
# Shared settings for the control vs severe simulation benchmark.
# Sourced by simulation.R, methods.R, driver.R and figures.R.

#  Folders 
sim_dir <- "dataset/sim"               # simulated data
res_dir <- "results/sim"               # results
run_dir <- file.path(res_dir, "runs")  # one file per DE run (lets the driver resume)
fig_dir <- file.path(res_dir, "figures")

# Simulation 
n_reps    <- 3         # replicates per scenario (seeds 42, 43, 44)
base_seed <- 42
n_genes   <- 10000   # number of genes to simulate
de_prob   <- 0.1       # chance a gene is DE in each group (Splatter default effect sizes)
n_donors  <- 10        # donors per group

# Scenarios differ only in donor-to-donor variation. Each donor is a Splatter
# batch; "donor_effect" uses Splatter's default batch effect size.
scenarios <- list(
  no_donor_effect = c(loc = 0,   scale = 0),
  donor_effect    = c(loc = 0.1, scale = 0.1)
)

# Control : severe cell counts. Same 10 donors per group at every ratio, so
# imbalance = more severe cells per donor (10 -> 100).
ratios <- list(
  "1:1"  = c(control = 100, severe = 100), #balanced
  "1:5"  = c(control = 100, severe = 500), # 5x more severe cells
  "1:10" = c(control = 100, severe = 1000) # 10x more severe cells
)

#  DE methods to compare
methods <- c("wilcox", "mast", "mast_re", "nebula")
min_pct <- 0.10        # test genes detected in >= 10% of cells of either group (same genes for all methods)
n_cores <- 20          # parallel runs

#  Metrics and figures 
alpha      <- 0.05                       # significance threshold
top_n_grid <- seq(30, 300, by = 30)      # top-N cutoffs for precision/recall curves

method_colors <- c(wilcox = "#1f77b4", mast = "#ff7f0e", mast_re = "#2ca02c", nebula = "#d62728") # colors per method
method_shapes <- c(wilcox = 16, mast = 5, mast_re = 2, nebula = 3) # point shapes per method
method_labels <- c(wilcox = "Wilcoxon", mast = "MAST", mast_re = "MAST (RE)", nebula = "NEBULA") # plot labels per method
scenario_labels <- c(no_donor_effect = "No donor effect", donor_effect = "Donor effect") # plot labels per scenario