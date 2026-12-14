res <- read.csv("results/utility_long.csv")

# Effective sample size falls from ~840 to ~90 across the design grid, which
# confounds the argmax. Recompute d* restricted to designs with adequate n_eff.
for (thr in c(0, 300, 500)) {
  cat("\n=== d* restricted to n_eff >=", thr, "===\n")
  r <- res[is.na(res$n_eff) | res$n_eff >= thr, ]
  b <- do.call(rbind, lapply(split(r, list(r$goal, r$method, r$replicate), drop = TRUE),
                             function(d) data.frame(goal = d$goal[1], method = d$method[1],
                                                    d_star = d$zeta[which.max(d$u)],
                                                    u_max = max(d$u))))
  s <- do.call(rbind, lapply(split(b, list(b$goal, b$method), drop = TRUE), function(d)
    data.frame(goal = d$goal[1], method = d$method[1],
               d_star_mean = round(mean(d$d_star), 3),
               d_star_sd = round(sd(d$d_star), 4),
               d_star_min = round(min(d$d_star), 3),
               d_star_max = round(max(d$d_star), 3),
               u_max_mean = round(mean(d$u_max), 3),
               u_max_cv = round(sd(d$u_max) / abs(mean(d$u_max)), 4))))
  print(s, row.names = FALSE)
}

cat("\n=== correlation of U with n_eff (per goal/method) ===\n")
print(do.call(rbind, lapply(split(res, list(res$goal, res$method), drop = TRUE),
  function(d) data.frame(goal = d$goal[1], method = d$method[1],
                         cor_U_neff = round(cor(d$u, d$n_eff, use = "complete.obs"), 3)))),
  row.names = FALSE)
