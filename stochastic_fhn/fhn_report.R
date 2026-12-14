## Aggregate the ABC density-ratio (LF-GOOED), ABC-KDE and GradBED NWJ results into
## comparison tables and plots: utility curves, across-replicate variability,
## optimal design stability, and computational cost.
##
## Usage: Rscript fhn_report.R [--out=results]

suppressMessages({
  library(ggplot2)
})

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
goal_label <- c(paraminf = "Goal: parameter estimation",
                goal = "Goal: spike rate at d = 0.2")
axis_method_label <- c(dre = "LF-GO-OED", kde = "ABC-KDE", nwj = "GradBED NWJ")

# ------------------------------------------------------------- load results --
long <- list()

for (f in list.files(outdir, pattern = "^res_rep.*\\.rds$", full.names = TRUE)) {
  r <- readRDS(f)
  k <- which(!is.na(r$u_mean))
  if (!length(k)) next
  long[[length(long) + 1]] <- data.frame(
    replicate = r$replicate, goal = r$goal, method = r$method,
    design = k, zeta = r$zetarange[k],
    u = r$u_mean[k], u_pos = r$u_pos[k], n_eff = r$n_eff[k])
}

if (!length(long)) stop("No results found in ", outdir)
res <- do.call(rbind, long)
res$method <- factor(res$method, levels = names(method_label))
res$goal <- factor(res$goal, levels = names(goal_label))
write.csv(res, file.path(outdir, "utility_long.csv"), row.names = FALSE)

# ------------------------------------------------------------ utility curves --
agg <- aggregate(u ~ goal + method + design + zeta, res,
                 function(x) c(mean = mean(x), sd = sd(x), n = length(x)))
agg <- do.call(data.frame, agg)
names(agg)[grep("^u\\.", names(agg))] <- c("mean", "sd", "n")
agg$sd[is.na(agg$sd)] <- 0
write.csv(agg, file.path(outdir, "utility_summary.csv"), row.names = FALSE)

p_raw <- ggplot(agg, aes(zeta, mean, colour = method, fill = method)) +
  geom_ribbon(aes(ymin = mean - sd, ymax = mean + sd), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~goal, scales = "free_y",
             labeller = labeller(goal = goal_label)) +
  scale_colour_discrete(labels = method_label) +
  scale_fill_discrete(labels = method_label) +
  labs(x = expression(paste("Design, ", italic(d))),
       y = expression(paste("Utility, ", italic(U[z](d)))),
       colour = NULL, fill = NULL) +
  theme_minimal(base_size = 12) + theme(legend.position = "top")

# The two estimators differ in absolute scale, so also compare curve shape/argmax.
norm01 <- function(x) if (diff(range(x, na.rm = TRUE)) == 0) x * 0 else
  (x - min(x, na.rm = TRUE)) / diff(range(x, na.rm = TRUE))
agg$mean_n <- ave(agg$mean, agg$goal, agg$method, FUN = norm01)
agg$sd_n <- ave(seq_len(nrow(agg)), agg$goal, agg$method,
                FUN = function(i) agg$sd[i] / max(diff(range(agg$mean[i])), 1e-12))

p_norm <- ggplot(agg, aes(zeta, mean_n, colour = method, fill = method)) +
  geom_ribbon(aes(ymin = mean_n - sd_n, ymax = mean_n + sd_n),
              alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~goal, labeller = labeller(goal = goal_label)) +
  scale_colour_discrete(labels = method_label) +
  scale_fill_discrete(labels = method_label) +
  labs(x = expression(paste("Design, ", italic(d))),
       y = "Utility (min-max normalised)", colour = NULL, fill = NULL) +
  theme_minimal(base_size = 12) + theme(legend.position = "top")

    ggsave(file.path(outdir, "fhn_method_comparison_utility_raw.pdf"),
      p_raw, width = 11, height = 4.5)
    ggsave(file.path(outdir, "fhn_method_comparison_utility_normalised.pdf"),
      p_norm, width = 11, height = 4.5)

    combined_pdf <- file.path(outdir, "fhn_method_comparison.pdf")
    opened_pdf <- try(pdf(combined_pdf, width = 11, height = 4.5), silent = TRUE)
    if (inherits(opened_pdf, "try-error")) {
      combined_pdf <- file.path(outdir, sprintf("fhn_method_comparison_%s.pdf",
                                                format(Sys.time(), "%Y%m%d_%H%M%S")))
      pdf(combined_pdf, width = 11, height = 4.5)
    }
print(p_raw); print(p_norm)

# ------------------------------------------------------------- variability ---
# Optimal design per replicate, then its spread across replicates.
best <- do.call(rbind, lapply(split(res, list(res$goal, res$method, res$replicate),
                                    drop = TRUE), function(d) {
  if (all(is.na(d$u))) return(NULL)
  data.frame(goal = d$goal[1], method = d$method[1], replicate = d$replicate[1],
             d_star = d$zeta[which.max(d$u)], u_max = max(d$u, na.rm = TRUE))
}))

variability <- do.call(rbind, lapply(split(best, list(best$goal, best$method),
                                           drop = TRUE), function(d) {
  s <- agg[agg$goal == d$goal[1] & agg$method == d$method[1], ]
  data.frame(goal = d$goal[1], method = d$method[1],
             replicates = nrow(d),
             d_star_mean = mean(d$d_star), d_star_sd = sd(d$d_star),
             d_star_iqr = IQR(d$d_star),
             u_max_mean = mean(d$u_max), u_max_sd = sd(d$u_max),
             mean_pointwise_sd = mean(s$sd, na.rm = TRUE),
             mean_rel_sd = mean(s$sd, na.rm = TRUE) /
               max(diff(range(s$mean, na.rm = TRUE)), 1e-12))
}))
row.names(variability) <- NULL
write.csv(variability, file.path(outdir, "variability_summary.csv"), row.names = FALSE)

p_best <- ggplot(best, aes(method, d_star, colour = method)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.12, height = 0, alpha = 0.7) +
  facet_wrap(~goal, labeller = labeller(goal = goal_label)) +
  scale_x_discrete(labels = axis_method_label) +
  labs(x = NULL, y = expression(paste("Optimal design ", italic(d^"*"))),
    colour = NULL) +
  theme_minimal(base_size = 12) + theme(legend.position = "none")

ggsave(file.path(outdir, "fhn_method_comparison_optimal_designs.pdf"),
    p_best, width = 11, height = 4.5)
print(p_best)

# ------------------------------------------------------------------ timing ---
tfiles <- c(file.path(outdir, "timings_r.csv"))
tfiles <- tfiles[file.exists(tfiles)]
if (length(tfiles)) {
  tim <- do.call(rbind, lapply(tfiles, read.csv))
  tim <- tim[tim$stage == "utility" | tim$method == "simulation", ]
  cost <- aggregate(seconds ~ goal + method + stage, tim,
                    function(x) c(mean = mean(x), sd = sd(x), total = sum(x)))
  cost <- do.call(data.frame, cost)
  names(cost)[grep("^seconds\\.", names(cost))] <- c("mean_s", "sd_s", "total_s")
  cost$mean_min <- cost$mean_s / 60
  write.csv(cost, file.path(outdir, "timing_summary.csv"), row.names = FALSE)

  tu <- tim[tim$stage == "utility", ]
  if (nrow(tu)) {
    p_timing <- ggplot(tu, aes(method, seconds / 60, fill = method)) +
      stat_summary(fun = mean, geom = "col", alpha = 0.85) +
      geom_jitter(width = 0.1, height = 0, alpha = 0.6, size = 1) +
      facet_wrap(~goal, labeller = labeller(goal = goal_label)) +
      scale_x_discrete(labels = axis_method_label) +
      labs(x = NULL, y = "Utility-estimation time per replicate (min)") +
      theme_minimal(base_size = 12) + theme(legend.position = "none")

    ggsave(file.path(outdir, "fhn_method_comparison_timing.pdf"),
           p_timing, width = 11, height = 4.5)
    print(p_timing)
  }
  cat("\n--- computational cost (seconds per replicate) ---\n"); print(cost)
}
dev.off()

cat("\n--- across-replicate variability ---\n"); print(variability)
cat(sprintf("\nWrote tables and %s\n", combined_pdf))
