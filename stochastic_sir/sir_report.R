## Aggregate the stochastic SIR comparison (LF-GO-OED vs ABC + KDE vs GradBED
## NWJ, three goals) into tables and plots: utility curves, across-replicate
## variability, optimal design stability, and computational cost.
##
## Usage: Rscript sir_report.R [--out=results]

suppressMessages(library(ggplot2))

script_dir <- local({
  a <- commandArgs(FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
args <- commandArgs(TRUE)
hit <- grep("^--out=", args, value = TRUE)
outdir <- if (length(hit)) sub("^--out=", "", hit[1]) else file.path(script_dir, "results")

method_label <- c(dre = "LF-GO-OED",
                  kde = "ABC + KDE",
                  nwj = "GradBED NWJ lower bound")
axis_method_label <- c(dre = "LF-GO-OED", kde = "ABC-KDE", nwj = "GradBED NWJ")
goal_label <- c(paraminf = "Parameter estimation",
                nonlin = expression(paste("Nonlinear QoI: ", beta, "SI")),
                recovered = "Recovered count")
goal_text <- c(paraminf = "Parameter estimation",
               nonlin = "Nonlinear QoI (beta*S*I)",
               recovered = "Recovered count")

long <- list()
for (f in list.files(outdir, pattern = "^res_rep.*\\.rds$", full.names = TRUE)) {
  r <- readRDS(f)
  k <- which(!is.na(r$u_mean))
  if (!length(k)) next
  long[[length(long) + 1]] <- data.frame(
    replicate = r$replicate, goal = r$goal, method = r$method,
    design_idx = k, d = r$design[k],
    u = r$u_mean[k], u_pos = r$u_pos[k], n_eff = r$n_eff[k])
}
if (!length(long)) stop("No results found in ", outdir)
res <- do.call(rbind, long)
res$method <- factor(res$method, levels = names(method_label))
res$goal <- factor(res$goal, levels = names(goal_text))
write.csv(res, file.path(outdir, "utility_long.csv"), row.names = FALSE)

# ------------------------------------------------------------ utility curves --
agg <- aggregate(cbind(u, n_eff) ~ goal + method + design_idx + d, res,
                 function(x) c(m = mean(x), s = sd(x)))
agg <- do.call(data.frame, agg)
names(agg) <- c("goal", "method", "design_idx", "d", "mean", "sd", "n_mean", "n_sd")
agg$sd[is.na(agg$sd)] <- 0
write.csv(agg, file.path(outdir, "utility_summary.csv"), row.names = FALSE)

facet_lab <- labeller(goal = goal_text)

p_raw <- ggplot(agg, aes(d, mean, colour = method, fill = method)) +
  geom_ribbon(aes(ymin = mean - sd, ymax = mean + sd), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~goal, scales = "free_y", labeller = facet_lab) +
  scale_colour_discrete(labels = method_label) +
  scale_fill_discrete(labels = method_label) +
  labs(x = expression(paste("Design, ", italic(d))),
       y = expression(paste("Utility, ", italic(U[z](d)))), colour = NULL, fill = NULL) +
  theme_minimal(base_size = 12) + theme(legend.position = "top")

norm01 <- function(x) if (diff(range(x, na.rm = TRUE)) == 0) x * 0 else
  (x - min(x, na.rm = TRUE)) / diff(range(x, na.rm = TRUE))
agg$mean_n <- ave(agg$mean, agg$goal, agg$method, FUN = norm01)

p_norm <- ggplot(agg, aes(d, mean_n, colour = method)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~goal, labeller = facet_lab) +
  scale_colour_discrete(labels = method_label) +
  labs(x = expression(paste("Design, ", italic(d))),
       y = "Utility (min-max normalised)", colour = NULL) +
  theme_minimal(base_size = 12) + theme(legend.position = "top")

# effective sample size across the design grid, the main confounder
p_neff <- ggplot(agg, aes(d, n_mean, colour = method)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~goal, labeller = facet_lab) +
  scale_colour_discrete(labels = method_label) +
  labs(x = expression(paste("Design, ", italic(d))),
       y = "Effective ABC iterations", colour = NULL) +
  theme_minimal(base_size = 12) + theme(legend.position = "top")

ggsave(file.path(outdir, "sir_method_comparison_utility_raw.pdf"),
  p_raw, width = 12, height = 4.5)
ggsave(file.path(outdir, "sir_method_comparison_utility_normalised.pdf"),
  p_norm, width = 12, height = 4.5)
ggsave(file.path(outdir, "sir_method_comparison_effective_abc.pdf"),
  p_neff, width = 12, height = 4.5)

combined_pdf <- file.path(outdir, "sir_method_comparison.pdf")
opened_pdf <- try(pdf(combined_pdf, width = 12, height = 4.5), silent = TRUE)
if (inherits(opened_pdf, "try-error")) {
  combined_pdf <- file.path(outdir, sprintf("sir_method_comparison_%s.pdf",
              format(Sys.time(), "%Y%m%d_%H%M%S")))
  pdf(combined_pdf, width = 12, height = 4.5)
}
print(p_raw); print(p_norm); print(p_neff)

# ------------------------------------------------------------- variability ---
best <- do.call(rbind, lapply(split(res, list(res$goal, res$method, res$replicate),
                                    drop = TRUE), function(d) {
  if (all(is.na(d$u))) return(NULL)
  data.frame(goal = d$goal[1], method = d$method[1], replicate = d$replicate[1],
             d_star = d$d[which.max(d$u)], u_max = max(d$u, na.rm = TRUE))
}))

variability <- do.call(rbind, lapply(split(best, list(best$goal, best$method),
                                           drop = TRUE), function(x) {
  s <- agg[agg$goal == x$goal[1] & agg$method == x$method[1], ]
  data.frame(goal = x$goal[1], method = x$method[1], replicates = nrow(x),
             d_star_mean = round(mean(x$d_star), 3),
             d_star_sd = round(sd(x$d_star), 4),
             d_star_range = paste0(min(x$d_star), "-", max(x$d_star)),
             u_max_mean = round(mean(x$u_max), 3),
             u_max_cv = round(sd(x$u_max) / abs(mean(x$u_max)), 4),
             mean_pointwise_sd = round(mean(s$sd, na.rm = TRUE), 4))
}))
row.names(variability) <- NULL
write.csv(variability, file.path(outdir, "variability_summary.csv"), row.names = FALSE)

p_best <- ggplot(best, aes(method, d_star, colour = method)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.12, height = 0, alpha = 0.7) +
  facet_wrap(~goal, labeller = facet_lab) +
  scale_x_discrete(labels = axis_method_label) +
  labs(x = NULL, y = expression(paste("Optimal design ", italic(d^"*")))) +
  theme_minimal(base_size = 12) + theme(legend.position = "none")

ggsave(file.path(outdir, "sir_method_comparison_optimal_designs.pdf"),
       p_best, width = 12, height = 4.5)
print(p_best)

# --------------------------------------- robustness to effective sample size --
thresholds <- c(0, round(quantile(res$n_eff, c(0.4, 0.7), na.rm = TRUE)))
thr_tab <- do.call(rbind, lapply(thresholds, function(thr) {
  r <- res[res$n_eff >= thr, ]
  if (!nrow(r)) return(NULL)
  b <- do.call(rbind, lapply(split(r, list(r$goal, r$method, r$replicate), drop = TRUE),
    function(d) data.frame(goal = d$goal[1], method = d$method[1],
                           d_star = d$d[which.max(d$u)])))
  if (is.null(b)) return(NULL)
  do.call(rbind, lapply(split(b, list(b$goal, b$method), drop = TRUE), function(x)
    data.frame(threshold = thr, goal = x$goal[1], method = x$method[1],
               d_star_mean = round(mean(x$d_star), 3),
               d_star_sd = round(sd(x$d_star), 4))))
}))
row.names(thr_tab) <- NULL
write.csv(thr_tab, file.path(outdir, "dstar_by_neff_threshold.csv"), row.names = FALSE)

corr <- do.call(rbind, lapply(split(res, list(res$goal, res$method), drop = TRUE),
  function(d) data.frame(goal = d$goal[1], method = d$method[1],
                         cor_U_neff = round(cor(d$u, d$n_eff, use = "complete.obs"), 3))))
row.names(corr) <- NULL

# ------------------------------------------------------------------ timing ---
tf <- file.path(outdir, "timings_r.csv")
if (file.exists(tf)) {
  tim <- read.csv(tf)
  cost <- aggregate(seconds ~ goal + method + stage, tim,
                    function(x) c(mean = mean(x), sd = sd(x), total = sum(x)))
  cost <- do.call(data.frame, cost)
  names(cost)[grep("^seconds\\.", names(cost))] <- c("mean_s", "sd_s", "total_s")
  cost$mean_min <- round(cost$mean_s / 60, 2)
  write.csv(cost, file.path(outdir, "timing_summary.csv"), row.names = FALSE)

  tu <- tim[tim$stage == "utility", ]
  if (nrow(tu)) {
    tu$goal <- factor(tu$goal, levels = names(goal_text))
    p_timing <- ggplot(tu, aes(method, seconds / 60, fill = method)) +
      stat_summary(fun = mean, geom = "col", alpha = 0.85) +
      geom_jitter(width = 0.1, height = 0, alpha = 0.6, size = 1) +
      facet_wrap(~goal, labeller = facet_lab) +
      scale_x_discrete(labels = axis_method_label) +
      labs(x = NULL, y = "Utility-estimation time per replicate (min)") +
      theme_minimal(base_size = 12) + theme(legend.position = "none")

    ggsave(file.path(outdir, "sir_method_comparison_timing.pdf"),
           p_timing, width = 12, height = 4.5)
    print(p_timing)
  }
  cat("\n--- computational cost (seconds per replicate) ---\n"); print(cost)
}
dev.off()

cat("\n--- across-replicate variability ---\n"); print(variability)
cat("\n--- d* by effective-sample-size threshold ---\n"); print(thr_tab)
cat("\n--- correlation of U with n_eff ---\n"); print(corr)
cat(sprintf("\nWrote tables and %s\n", combined_pdf))
