res <- read.csv("results/utility_long.csv")

b <- do.call(rbind, lapply(split(res, list(res$goal, res$method, res$replicate), drop = TRUE),
  function(d) data.frame(goal = d$goal[1], method = d$method[1],
                         d_unf = d$zeta[which.max(d$u)],   u_unf = max(d$u),
                         d_fil = d$zeta[which.max(d$u_pos)], u_fil = max(d$u_pos))))

s <- do.call(rbind, lapply(split(b, list(b$goal, b$method), drop = TRUE), function(d)
  data.frame(goal = d$goal[1], method = d$method[1],
             d_unfiltered = paste0(round(mean(d$d_unf), 3), " +/- ", round(sd(d$d_unf), 3)),
             U_unfiltered = round(mean(d$u_unf), 3),
             d_filtered_gt1 = paste0(round(mean(d$d_fil), 3), " +/- ", round(sd(d$d_fil), 3)),
             U_filtered_gt1 = round(mean(d$u_fil), 3))))
cat("=== effect of the original df[df>1] filter on d* ===\n")
print(s, row.names = FALSE)
cat("\npaper reference: paraminf d*=0.69 (U=1.95); goal d*=0.772 (U=0.768)\n")
