# figures.R
# Computes metrics from results/sim/all_runs.csv and draws the figures.
# FDR, TPR, Type I error, AUROC, AUPRC, runtime, and the simulation design

suppressPackageStartupMessages({
  library(data.table)   # fast data frames
  library(ggplot2)      # plots
  library(Matrix)       # sparse count matrices
  library(pROC)         # ROC / AUROC
  library(PRROC)        # precision-recall / AUPRC
})
if (basename(getwd()) == "scripts") setwd("..")   # run from the project folder
source("scripts/settings.R")                      # shared settings

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)  # make figures folder
old <- list.files(fig_dir, pattern = "\\.png$", full.names = TRUE)  # old figures
if (length(old)) invisible(file.remove(old))      # clear them

runs  <- fread(file.path(res_dir, "all_runs.csv"))  # all method results
index <- fread(file.path(sim_dir, "index.csv"))     # list of simulated datasets
runs[, sig := !is.na(padj) & padj < alpha]          # significant call at padj < alpha
runs[, truth := toupper(as.character(de_gene_true)) %in% c("TRUE", "T", "1")]  # simulated true DE genes
keys <- c("scenario", "ratio", "rep", "method")     # grouping keys

ratio_levels <- names(ratios)                       # ratio order for plotting
scn <- function(x) factor(scenario_labels[x], levels = scenario_labels[names(scenarios)])  # scenario labels for facets
meth <- function(x) factor(x, levels = intersect(names(method_colors), unique(x)))  # method order
fmt_n <- function(x) format(round(x), big.mark = ",", trim = TRUE)  # 1100 -> "1,100"
fmt_time <- function(s) ifelse(s >= 3600, sprintf("%.1f h", s / 3600), sprintf("%.0f min", s / 60))  # seconds to h/min
x_lab <- "Imbalance ratio (control : severe)"       # x axis label
ratio_lab <- labeller(ratio = function(x) paste("Ratio", x))  # panel titles "Ratio 1:5"

sc_method <- list(                                  # shared method color/shape scales
  scale_colour_manual(values = method_colors, labels = method_labels, breaks = names(method_colors), name = NULL),
  scale_shape_manual(values = method_shapes, labels = method_labels, breaks = names(method_colors), name = NULL))
theme_sim <- theme_bw(base_size = 12) +             # shared plot theme
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey92", colour = "black"),
        strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold", hjust = 0.5),
        legend.position = "top")

save_png <- function(p, name, w = 10, h = 5.5) {    # helper to save a figure
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  cat("Saved", paste0(name, ".png"), "\n")
}

table_png <- function(df, title, name, col_widths = NULL, w = 12) {  # helper to draw a table as a figure
  df <- as.data.frame(df)
  nr <- nrow(df); nc <- ncol(df)                    # rows and columns
  if (is.null(col_widths)) col_widths <- rep(1, nc) # equal widths by default
  x_mid <- cumsum(col_widths) - col_widths / 2      # centre of each column
  cells <- data.table(row = rep(seq_len(nr), nc), col = rep(seq_len(nc), each = nr),
                      lab = as.character(unlist(df, use.names = FALSE)))  # one entry per cell
  cells[, x := x_mid[col]]                          # x position of each cell
  head  <- data.table(lab = names(df), x = x_mid)   # column headers
  bands <- data.table(row = seq_len(nr))[row %% 2 == 1]  # shade every other row
  p <- ggplot() +
    geom_rect(data = bands, aes(xmin = 0, xmax = sum(col_widths), ymin = row - 0.5, ymax = row + 0.5),
              fill = "#F1F3F6") +                   # row shading
    annotate("rect", xmin = 0, xmax = sum(col_widths), ymin = -0.6, ymax = 0.5, fill = "#DDE4EE") +  # header band
    geom_text(data = head, aes(x, -0.05, label = lab), fontface = "bold", size = 4.2, lineheight = 0.9) +  # headers
    geom_text(data = cells, aes(x, row, label = lab), size = 4.2) +  # cell values
    scale_y_reverse() + scale_x_continuous(expand = c(0, 0)) +       # first row at top
    labs(title = title) +
    theme_void(base_size = 13) +                    # no axes
    theme(plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 10)),
          plot.margin = margin(15, 15, 15, 15))
  save_png(p, name, w, 1.2 + 0.45 * (nr + 1.2))     # height grows with rows
}

# 1. Simulation design
design <- list()                                    # one row per simulated dataset
for (i in seq_len(nrow(index))) {                   # loop over datasets
  x <- readRDS(index$file[i])                       # counts, cell info and true DE genes
  m <- as.data.table(x$meta)                        # cell info: group and donor
  design[[i]] <- data.table(
    scenario = index$scenario[i], ratio = index$ratio[i], rep = index$rep[i],  # which dataset
    ctrl_cells  = sum(m$group == "control"),        # control cells
    sev_cells   = sum(m$group != "control"),        # severe cells
    ctrl_donors = uniqueN(m[group == "control", donor]),  # control donors
    sev_donors  = uniqueN(m[group != "control", donor]),  # severe donors
    n_genes     = nrow(x$counts),                   # genes simulated
    n_true_de   = length(x$de_genes))               # simulated true DE genes
}
design <- rbindlist(design)                         # stack into one table
tested <- unique(runs[, .(scenario, ratio, rep, n_tested)])  # genes left after filtering
design <- merge(design, tested, by = c("scenario", "ratio", "rep"), all.x = TRUE)  # add genes tested

dt <- design[, .(ctrl_cells  = round(mean(ctrl_cells)),  sev_cells  = round(mean(sev_cells)),   # cells
                 ctrl_donors = round(mean(ctrl_donors)), sev_donors = round(mean(sev_donors)),  # donors
                 n_genes     = round(mean(n_genes)),                                            # genes
                 de_mean = mean(n_true_de), de_min = min(n_true_de), de_max = max(n_true_de),   # true DE genes
                 tested  = mean(n_tested, na.rm = TRUE)),                                       # genes tested
             by = ratio]                            # one row per ratio
dt <- dt[match(ratio_levels, ratio)]                # order 1:1, 1:5, 1:10
fwrite(dt, file.path(res_dir, "design_table.csv"))  # save design table

table_png(dt[, .(Ratio = ratio,
                 `Control\ncells` = fmt_n(ctrl_cells),
                 `Severe\ncells`  = fmt_n(sev_cells),
                 `Total\ncells`   = fmt_n(ctrl_cells + sev_cells),
                 `Donors\n(ctrl + sev)` = paste(ctrl_donors, "+", sev_donors),
                 `Cells per donor\n(ctrl / sev)` = paste(round(ctrl_cells / ctrl_donors), "/",
                                                         round(sev_cells / sev_donors)),
                 `Genes\nsimulated` = fmt_n(n_genes),
                 `True DE genes\nmean (range)` = sprintf("%s (%s-%s)", fmt_n(de_mean), fmt_n(de_min), fmt_n(de_max)),
                 `Genes\ntested` = fmt_n(tested))],
          "Simulation Design", "design_table",
          col_widths = c(0.8, 1, 1, 0.9, 1.2, 1.5, 1, 1.7, 0.9), w = 13)  # design table figure

# 2. Metrics
metrics <- runs[, {
  tested <- !is.na(pval)                            # genes that were actually tested
  tp <- sum(sig & truth); fp <- sum(sig & !truth); fn <- sum(!sig & truth)  # confusion counts
  y <- as.integer(truth[tested]); score <- -pval[tested]  # truth labels and score (small p = high score)
  ok <- any(y == 1) && any(y == 0)                  # need both classes for AUROC/AUPRC
  list(
    n_tested     = sum(tested),                     # number of tested genes
    n_true       = tp + fn,                         # true DE genes among tested
    n_sig        = tp + fp, tp = tp, fp = fp, fn = fn,  # calls and confusion counts
    fdr          = if (tp + fp > 0) fp / (tp + fp) else 0,  # false discovery rate
    tpr          = tp / (tp + fn),                  # true positive rate (recall)
    type1_error  = mean(pval[tested & !truth] < 0.05),  # fraction of non-DE with raw p < 0.05
    auroc        = if (ok) as.numeric(auc(roc(y, score, levels = c(0, 1), direction = "<", quiet = TRUE))) else NA_real_,  # AUROC
    auprc        = if (ok) pr.curve(scores.class0 = score[y == 1], scores.class1 = score[y == 0])$auc.integral else NA_real_,  # AUPRC
    auprc_random = mean(y),                         # AUPRC of random ranking (baseline)
    runtime_s    = max(runtime_s)                   # runtime per run (same for all genes)
  )
}, by = keys]
fwrite(metrics, file.path(res_dir, "metrics_runs.csv"))  # save per-run metrics

vals <- c("fdr", "tpr", "type1_error", "auroc", "auprc", "runtime_s")  # metrics to summarize
summ <- metrics[, c(list(n_reps = .N),              # number of replicates
                    setNames(lapply(.SD, mean), paste0(vals, "_mean")),  # means
                    setNames(lapply(.SD, sd),   paste0(vals, "_sd"))),   # SDs
                by = .(scenario, ratio, method), .SDcols = vals]
fwrite(summ, file.path(res_dir, "metrics_summary.csv"))  # save summary

cat("Mean over replicates\n")
print(summ[order(scenario, match(ratio, ratio_levels), method),  # print summary table
           .(scenario, ratio, method, fdr = round(fdr_mean, 3), tpr = round(tpr_mean, 3),
             type1 = round(type1_error_mean, 3), auroc = round(auroc_mean, 3),
             auprc = round(auprc_mean, 3), runtime = round(runtime_s_mean, 1))])

# 3. Figures
metrics[, `:=`(ratio = factor(ratio, levels = ratio_levels), scenario = scn(scenario))]  # factor for plots

metric_plot <- function(col, ylab, title, hline = NULL) {  # generic metric plot
  s <- metrics[, .(m = mean(get(col))), by = .(scenario, ratio, method)]  # mean over replicates
  p <- ggplot(s, aes(ratio, m, colour = method, shape = method, group = method)) +
    geom_line(linewidth = 1) +                      # lines per method
    geom_point(size = 3, stroke = 1.2) +            # points
    facet_wrap(~ scenario) + sc_method +            # one panel per scenario
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +  # y starts at 0
    labs(x = x_lab, y = ylab, title = title) + theme_sim
  if (!is.null(hline)) p <- p + geom_hline(yintercept = hline, linetype = "dashed", colour = "grey30")  # reference line
  p
}

save_png(metric_plot("fdr", "FDR", "False Discovery Rate", hline = alpha), "fdr")  # FDR plot
save_png(metric_plot("tpr", "TPR", "True Positive Rate"), "tpr")  # TPR plot

# Type I error heatmap
t1 <- metrics[, .(t1 = mean(type1_error)), by = .(scenario, ratio, method)]  # mean over replicates
t1[, method := factor(method, levels = rev(levels(meth(method))))]  # first method at the top
p <- ggplot(t1, aes(ratio, method, fill = t1)) +
  geom_tile(colour = "white", linewidth = 1.5) +    # coloured tiles
  geom_text(aes(label = sprintf("%.1f%%", 100 * t1), colour = t1 > 0.15), size = 5, fontface = "bold") +  # values
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +  # white text on dark tiles
  scale_fill_gradientn(colours = c("#F7F7F7", "#F7F7F7", "#FDBB84", "#E34A33", "#7F0000"),  # light = good, dark red = bad
                       values = c(0, 0.2, 0.4, 0.7, 1), limits = c(0, 0.25), oob = scales::squish,
                       labels = function(x) paste0(100 * x, "%"), name = "Type I error") +
  scale_y_discrete(labels = method_labels) +        # method names
  facet_wrap(~ scenario) +                          # one panel per scenario
  labs(x = x_lab, y = NULL, title = "Type I Error") +
  theme_sim + theme(panel.grid = element_blank(), legend.position = "right")
save_png(p, "type1_error", 10, 4.5)                 # save type I error figure

# ROC and PR curves (per replicate on a common grid, then averaged)
grid01 <- seq(0, 1, by = 0.01)                      # common x grid
ranked <- runs[!is.na(pval)][order(pval)]           # genes ranked by p-value within each run
curves <- ranked[, {
  nt <- sum(truth); nn <- sum(!truth)               # true DE and non-DE counts
  if (nt == 0 || nn == 0) NULL else {
    ctp <- cumsum(truth); cfp <- cumsum(!truth)     # cumulative TPs and FPs
    fpr <- c(0, cfp / nn); tpr <- c(0, ctp / nt)    # ROC points
    rec <- ctp / nt; prec <- ctp / seq_along(ctp)   # PR points
    .(x   = grid01,
      roc = approx(fpr, tpr, xout = grid01, ties = max, rule = 2)$y,                      # ROC on the grid
      pr  = approx(c(0, rec), c(prec[1], prec), xout = grid01, ties = max, rule = 1)$y)  # PR on the grid
  }
}, by = keys]
curves <- curves[, .(roc = mean(roc), pr = mean(pr, na.rm = TRUE)), by = .(scenario, ratio, method, x)]  # mean over reps
curves[is.nan(pr), pr := NA_real_]                  # empty points
curves[, `:=`(ratio = factor(ratio, levels = ratio_levels), scenario = scn(scenario))]  # factor for facets

auc_labels <- function(col, name) {                 # AUROC/AUPRC values in the corner of each panel
  a <- metrics[, .(v = mean(get(col), na.rm = TRUE)), by = .(scenario, ratio, method)]  # mean value
  a[, rank := frank(match(method, names(method_colors)), ties.method = "first"), by = .(scenario, ratio)]  # method order
  a[, n := .N, by = .(scenario, ratio)]             # methods per panel
  a[, `:=`(x = 0.97, y = 0.05 + 0.08 * (n - rank), lab = sprintf("%s = %.2f", name, v))]  # position and text
  geom_text(data = a, aes(x, y, label = lab, colour = method), hjust = 1, size = 3.6,
            fontface = "bold", show.legend = FALSE, inherit.aes = FALSE)
}

p <- ggplot(curves, aes(x, roc, colour = method, group = method)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey50") +  # random ranking
  geom_line(linewidth = 1) +                        # ROC curves
  auc_labels("auroc", "AUROC") +                    # AUROC values
  facet_grid(scenario ~ ratio, labeller = ratio_lab) + sc_method +  # grid of panels
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +     # square panels
  labs(x = "False positive rate", y = "True positive rate", title = "ROC Curves") + theme_sim
save_png(p, "roc", 11, 8)                           # save ROC figure

base <- metrics[, .(b = mean(auprc_random)), by = .(scenario, ratio)]  # random-ranking AUPRC baseline
p <- ggplot(curves[!is.na(pr)], aes(x, pr, colour = method, group = method)) +
  geom_hline(data = base, aes(yintercept = b), linetype = "dotted", colour = "grey50") +  # random ranking
  geom_line(linewidth = 1) +                        # PR curves
  auc_labels("auprc", "AUPRC") +                    # AUPRC values
  facet_grid(scenario ~ ratio, labeller = ratio_lab) + sc_method +  # grid of panels
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +     # square panels
  labs(x = "Recall", y = "Precision", title = "Precision-Recall Curves") + theme_sim
save_png(p, "pr", 11, 8)                            # save PR figure

# Total runtime per method
rt <- metrics[, .(seconds = sum(runtime_s), per_run = mean(runtime_s)), by = method]  # total and average per method
rt[, method := factor(method, levels = rt[order(-seconds), method])]  # fastest at the top
rt[, lab := sprintf("%s  (%s per run)", fmt_time(seconds), fmt_time(per_run))]  # label next to bar
p <- ggplot(rt, aes(seconds / 3600, method, fill = method)) +  # horizontal bars in hours
  geom_col(width = 0.65) +
  geom_text(aes(label = lab), hjust = -0.05, size = 4.5) +  # total labels
  scale_fill_manual(values = method_colors, guide = "none") +  # method colours
  scale_y_discrete(labels = method_labels) +        # method names
  scale_x_continuous(expand = expansion(mult = c(0, 0.45))) +  # room for labels
  labs(x = "Total runtime (hours)", y = NULL, title = "Runtime") +
  theme_sim + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 13))
save_png(p, "runtime", 9, 4.5)                      # save runtime figure

cat("\nFigures saved in", fig_dir, "\n")
