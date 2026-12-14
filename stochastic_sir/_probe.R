suppressMessages({library(abc); library(densratio); library(ks)})

simulate_sir <- function(beta, gamma, S_init, I_init, R_init, dt, steps) {
  S <- numeric(steps + 1); I <- numeric(steps + 1); R <- numeric(steps + 1)
  S[1] <- S_init; I[1] <- I_init; R[1] <- R_init
  for (i in 1:steps) {
    set.seed(123)
    delta_I <- rbinom(1, S[i], beta * I[i] / (S[i] + I[i] + R[i]))
    delta_R <- rbinom(1, I[i], gamma)
    S[i + 1] <- S[i] - delta_I
    I[i + 1] <- I[i] + delta_I - delta_R
    R[i + 1] <- R[i] + delta_R
  }
  cbind(S = S, I = I, R = R)
}

set.seed(1)
n <- 1000
prior <- cbind(beta = runif(n, 0, 0.5), gamma = runif(n, 0, 0.5))

t0 <- Sys.time()
sims <- lapply(1:n, function(i) simulate_sir(prior[i, 1], prior[i, 2], 490, 10, 0, 0.1, 30))
cat("simulate_sir x1000:", as.numeric(difftime(Sys.time(), t0, units = "secs")), "s\n")

trans <- t(sapply(sims, function(m) m[11, ]))
cat("summary dim:", dim(trans), " unique rows:", nrow(unique(trans)), "\n")

t0 <- Sys.time()
for (j in 1:5) {
  ch <- abc(trans[j, ], prior, trans, tol = 0.2, method = "neuralnet",
            transf = c("logit", "logit"), logit.bounds = rbind(c(0, 0.5), c(0, 0.5)))
}
cat("abc neuralnet (3d obs, tol .2):", as.numeric(difftime(Sys.time(), t0, units = "secs")) / 5, "s\n")
cat("adj.values rows:", nrow(ch$adj.values), "\n")

t0 <- Sys.time()
for (j in 1:5) {
  chr <- abc(trans[j, ], prior, trans, tol = 0.2, method = "rejection")
}
cat("abc rejection  (3d obs, tol .2):", as.numeric(difftime(Sys.time(), t0, units = "secs")) / 5, "s\n")

v <- ch$adj.values[complete.cases(ch$adj.values), ]
sg <- 10^seq(-5, 10, length.out = 10); lm <- 10^seq(-5, 10, length.out = 10)
t0 <- Sys.time()
o <- densratio::densratio(v, prior[1:nrow(v), ], method = "RuLSIF", alpha = 0.5,
                          sigma = sg, lambda = lm, verbose = FALSE)
cat("densratio CV grid10 (2d):", as.numeric(difftime(Sys.time(), t0, units = "secs")),
    " sigma:", o$kernel_info$sigma, "lambda:", o$lambda, "\n")
t0 <- Sys.time()
for (j in 1:20) o2 <- densratio::densratio(v, prior[1:nrow(v), ], method = "RuLSIF", alpha = 0.5,
                                           sigma = o$kernel_info$sigma, lambda = o$lambda, verbose = FALSE)
cat("densratio fixed (2d):", as.numeric(difftime(Sys.time(), t0, units = "secs")) / 20, "\n")
t0 <- Sys.time()
for (j in 1:20) { k1 <- kde(v, density = TRUE); p <- predict(k1, x = prior[1, , drop = FALSE]) }
cat("kde (2d, n=", nrow(v), "):", as.numeric(difftime(Sys.time(), t0, units = "secs")) / 20, "\n")
t0 <- Sys.time()
for (j in 1:20) { k1 <- kde(v[, 1], density = TRUE); p <- predict(k1, x = prior[1, 1]) }
cat("kde (1d):", as.numeric(difftime(Sys.time(), t0, units = "secs")) / 20, "\n")
