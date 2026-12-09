# figures.R
# Computes metrics from results/sim/all_runs.csv and draws the figures.
# FDR, TPR, Type I error, AUROC, AUPRC, runtime, and the simulation design 

suppressPackageStartupMessages({
  library(data.table)   # fast data frames
  library(ggplot2)      # plots
  library(pROC)         # ROC / AUROC
  library(PRROC)        # precision-recall / AUPRC
})
if (basename(getwd()) == "scripts") setwd("..")  
source("scripts/settings.R")                      # shared settings

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)  # make figures folder
old <- list.files(fig_dir, pattern = "\\.png$", full.names = TRUE)  # old figures
if (length(old)) invisible(file.remove(old))      # clear them

runs <- fread(file.path(res_dir, "all_runs.csv"))  # all method results
runs[, sig := !is.na(padj) & padj < alpha]         # significant call at padj < alpha
runs[, truth := toupper(as.character(de_gene_true)) %in% c("TRUE", "T", "1")]  # simulated true DE genes
keys <- c("scenario", "ratio", "rep", "method")    # grouping keys

# 1. Metrics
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

cat("=== Mean over replicates ===\n")
print(summ[order(scenario, match(ratio, names(ratios)), method),  # print summary table
           .(scenario, ratio, method, fdr = round(fdr_mean, 3), tpr = round(tpr_mean, 3),
             type1 = round(type1_error_mean, 3), auroc = round(auroc_mean, 3),
             auprc = round(auprc_mean, 3), runtime = round(runtime_s_mean, 1))])

# 2. Figures
ratio_levels <- names(ratios)                       # ratio order for plotting
scn <- function(x) factor(scenario_labels[x], levels = scenario_labels[names(scenarios)])  # scenario labels for facets
metrics[, `:=`(ratio = factor(ratio, levels = ratio_levels), scenario = scn(scenario))]  # factor for plots

sc_method <- list(                                  # shared method color/shape scales
  scale_colour_manual(values = method_colors, labels = method_labels, breaks = names(method_colors), name = NULL),
  scale_shape_manual(values = method_shapes, labels = method_labels, breaks = names(method_colors), name = NULL))
theme_sim <- theme_bw(base_size = 12) +             # shared plot theme
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey92", colour = "black"),
        strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 9, hjust = 0.5),
        legend.position = "top")
dodge <- position_dodge(width = 0.3)                # separate points per method
fmt_time <- function(s) ifelse(s >= 3600, sprintf("%.1f h", s / 3600), sprintf("%.0f min", s / 60))  # seconds to h/min
x_lab <- "Imbalance ratio (control : severe)"       # x axis label
note  <- sprintf("Mean +/- SD over %d replicates", n_reps)  # subtitle note

save_png <- function(p, name, w = 10, h = 5.5) {    # helper to save a figure
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  cat("Saved", paste0(name, ".png"), "\n")
}

metric_plot <- function(col, ylab, title, subtitle = note, hline = NULL, unit = TRUE) {  # generic metric plot
  s <- metrics[, .(m = mean(get(col)), sd = sd(get(col))), by = .(scenario, ratio, method)]  # mean +/- SD
  s[is.na(sd), sd := 0]                             # SD 0 when single rep
  p <- ggplot(s, aes(ratio, m, colour = method, shape = method, group = method)) +
    geom_line(linewidth = 0.8, position = dodge) +  # lines per method
    geom_errorbar(aes(ymin = m - sd, ymax = m + sd), width = 0.15, position = dodge) +  # error bars
    geom_point(size = 2.5, stroke = 1, position = dodge) +  # points
    facet_wrap(~ scenario) + sc_method +            # one panel per scenario
    labs(x = x_lab, y = ylab, title = title, subtitle = subtitle) + theme_sim
  if (!is.null(hline)) p <- p + geom_hline(yintercept = hline, linetype = "dashed", colour = "grey30")  # reference line
  if (unit) p <- p + coord_cartesian(ylim = c(0, 1))  # 0-1 scale for proportions
  p
}

# Top-N curves (per replicate, then averaged) — simulation design view
ranked <- runs[!is.na(pval)][order(pval)]           # genes ranked by p-value within each run
n_true <- runs[, .(n_true = sum(truth)), by = keys] # true DE count per run
curves <- ranked[, { ctp <- cumsum(truth); ns <- top_n_grid[top_n_grid <= .N]; .(N = ns, tp = ctp[ns]) },  # cumulative TPs at top-N
                 by = keys]
curves <- merge(curves, n_true, by = keys)          # attach true DE count
curves <- curves[, .(fdr = mean(1 - tp / N), tpr = mean(tp / n_true)), by = .(scenario, ratio, method, N)]  # mean FDR/TPR over reps
curves[, `:=`(ratio = factor(ratio, levels = ratio_levels), scenario = scn(scenario))]  # factor for facets

curve_plot <- function(col, ylab, title, hline = NULL) {  # top-N curve plot
  p <- ggplot(curves, aes(N, .data[[col]], colour = method, shape = method, group = method)) +
    geom_line(linewidth = 0.7) + geom_point(size = 2, stroke = 0.9) +  # lines and points
    facet_grid(scenario ~ ratio, labeller = labeller(ratio = function(x) paste("Ratio", x))) +  # grid of panels
    sc_method + coord_cartesian(ylim = c(0, 1)) +
    labs(x = "No. of top DE genes", y = ylab, title = title, subtitle = note) + theme_sim
  if (!is.null(hline)) p <- p + geom_hline(yintercept = hline, linetype = "dashed", colour = "grey30")  # reference
  p
}

save_png(curve_plot("fdr", "FDR", "FDR among Top-N Genes", alpha), "fdr_topN", 11, 7)  # FDR vs top-N
save_png(curve_plot("tpr", "TPR", "TPR among Top-N Genes"), "tpr_topN", 11, 7)  # TPR vs top-N

save_png(metric_plot("fdr", "Observed FDR", sprintf("FDR of Calls at padj < %.2f", alpha),  # FDR summary plot
                     paste(note, "| dashed line = 0.05 target"), hline = alpha), "fdr")
save_png(metric_plot("tpr", "TPR", sprintf("TPR of Calls at padj < %.2f", alpha)), "tpr")  # TPR summary plot
save_png(metric_plot("type1_error", "Non-DE genes with p < 0.05", "Type I Error",  # Type I error plot
                     paste(note, "| dashed line = 0.05, expected for a calibrated test"), hline = 0.05),
         "type1_error")
save_png(metric_plot("auroc", "AUROC", "AUROC", hline = 0.5), "auroc")  # AUROC plot
base <- metrics[, .(b = mean(auprc_random)), by = scenario]  # random-ranking AUPRC baseline
save_png(metric_plot("auprc", "AUPRC", "AUPRC", paste(note, "| dashed line = random ranking")) +  # AUPRC plot
           geom_hline(data = base, aes(yintercept = b), linetype = "dashed", colour = "grey30"),
         "auprc")

# Trade-off: top-N curves with the padj < alpha operating point
op <- metrics[, .(fdr = mean(fdr), tpr = mean(tpr), n_sig = mean(n_sig)), by = .(scenario, ratio, method)]  # operating point
p <- ggplot(curves[order(N)], aes(fdr, tpr, colour = method, shape = method, group = method)) +
  geom_path(linewidth = 0.7) + geom_point(size = 2, stroke = 0.9) +  # top-N path
  geom_point(data = op, size = 4.5, shape = 1, stroke = 1.2, show.legend = FALSE) +  # padj operating point
  geom_text(data = op, aes(label = round(n_sig)), size = 3, vjust = -1.3, show.legend = FALSE) +  # call count label
  geom_vline(xintercept = alpha, linetype = "dashed", colour = "grey30") +  # alpha line
  facet_grid(scenario ~ ratio, labeller = labeller(ratio = function(x) paste("Ratio", x))) +
  sc_method + coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "FDR", y = "TPR", title = "FDR-TPR Trade-off",
       subtitle = sprintf("Lines: top %d-%d genes. Open circle: calls at padj < %.2f, labelled with the number of calls.",
                          min(top_n_grid), max(top_n_grid), alpha)) + theme_sim
save_png(p, "tradeoff", 11, 7)                      # save trade-off plot

# Total runtime per method
rt <- metrics[, .(seconds = sum(runtime_s), n = .N), by = .(method, ratio)]  # total time per method/ratio
rt[, method := factor(method, levels = intersect(names(method_colors), unique(method)))]  # method order
rt_tot <- rt[, .(seconds = sum(seconds), n = sum(n)), by = method]  # total per method
rt_tot[, lab := sprintf("%s\n(%d runs)", fmt_time(seconds), n)]  # label above bar
p <- ggplot(rt, aes(method, seconds / 60, fill = ratio)) +  # stacked bar in minutes
  geom_col(position = position_stack(reverse = TRUE), colour = "black", width = 0.7) +
  geom_text(data = rt_tot, aes(method, seconds / 60, label = lab), vjust = -0.3, size = 3.5,  # total labels
            fontface = "bold", lineheight = 0.9, inherit.aes = FALSE) +
  scale_fill_manual(values = setNames(colorRampPalette(c("#c6dbef", "#08306b"))(length(ratio_levels)),  # blue gradient
                                      ratio_levels), name = "Ratio") +
  scale_x_discrete(labels = method_labels) +        # method names
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +  # headroom for labels
  labs(x = NULL, y = "Total runtime (minutes)", title = "Total Runtime per Method",
       subtitle = "Summed over scenarios, ratios and replicates; model fitting only") +
  theme_sim + theme(legend.title = element_text())
save_png(p, "runtime", 8, 5.5)                      # save runtime figure

cat("\nFigures saved in", fig_dir, "\n")
