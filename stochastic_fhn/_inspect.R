res <- read.csv("results/utility_long.csv")
agg <- aggregate(cbind(u, n_eff) ~ goal + method + design + zeta, res,
                 function(x) c(m = mean(x), s = sd(x)))
agg <- do.call(data.frame, agg)
names(agg) <- c("goal", "method", "design", "zeta", "u_m", "u_s", "n_m", "n_s")
agg <- agg[order(agg$goal, agg$method, agg$design), ]

for (g in unique(agg$goal)) for (m in unique(agg$method)) {
  d <- agg[agg$goal == g & agg$method == m, ]
  cat("\n===", g, "/", m, "===\n")
  sel <- d[d$design %in% c(2, 5, 10, 15, 20, 24, 26, 27, 28, 29), ]
  print(data.frame(design = sel$design, zeta = round(sel$zeta, 3),
                   U = round(sel$u_m, 3), sd = round(sel$u_s, 3),
                   n_eff = round(sel$n_m, 0)), row.names = FALSE)
  cat("argmax zeta:", round(d$zeta[which.max(d$u_m)], 3),
      " | interior argmax (n_eff>=800):",
      round(d$zeta[d$n_m >= 800][which.max(d$u_m[d$n_m >= 800])], 3), "\n")
}

cat("\n\n=== reps reaching each design (paraminf/dre) ===\n")
t <- table(res$design[res$goal == "paraminf" & res$method == "dre"])
print(t[as.character(24:30)])
