suppressMessages({library(densratio); library(truncnorm)})
set.seed(1)
sg <- 10^seq(-5, 10, length.out = 50); lm <- 10^seq(-5, 10, length.out = 50)

post2 <- cbind(rtruncnorm(50, 0, 1, 0.45, 0.1), rtruncnorm(50, 0, 1, 0.45, 0.1))
ref2  <- cbind(rtruncnorm(50, 0, 1, 0.4, 0.3), rtruncnorm(50, 0, 1, 0.4, 0.4))

t0 <- Sys.time()
cal <- densratio::densratio(post2, ref2, method = "RuLSIF", alpha = 0.5,
                            sigma = sg, lambda = lm, verbose = FALSE)
cat("CV fit 2d:", as.numeric(difftime(Sys.time(), t0, units = "secs")), "\n")
cat("fields:", paste(names(cal), collapse = ", "), "\n")
cat("chosen sigma:", cal$kernel_info$sigma, " lambda:", cal$lambda,
    " kernel_num:", cal$kernel_info$kernel_num, "\n")

t0 <- Sys.time()
for (j in 1:20) {
  fx <- densratio::densratio(post2, ref2, method = "RuLSIF", alpha = 0.5,
                             sigma = cal$kernel_info$sigma, lambda = cal$lambda,
                             verbose = FALSE)
}
cat("fixed fit 2d:", as.numeric(difftime(Sys.time(), t0, units = "secs")) / 20, "\n")
cat("ratio at point, CV vs fixed:",
    cal$compute_density_ratio(post2[1, , drop = FALSE]),
    fx$compute_density_ratio(post2[1, , drop = FALSE]), "\n")

post1 <- rnorm(50, 2, 0.3); ref1 <- rnorm(50, 0, 1)
t0 <- Sys.time()
cal1 <- densratio::densratio(post1, ref1, method = "RuLSIF", alpha = 0.5,
                             sigma = sg, lambda = lm, verbose = FALSE)
cat("CV fit 1d:", as.numeric(difftime(Sys.time(), t0, units = "secs")),
    "sigma:", cal1$kernel_info$sigma, "lambda:", cal1$lambda, "\n")
t0 <- Sys.time()
for (j in 1:20) {
  f1 <- densratio::densratio(post1, ref1, method = "RuLSIF", alpha = 0.5,
                             sigma = cal1$kernel_info$sigma, lambda = cal1$lambda,
                             verbose = FALSE)
}
cat("fixed fit 1d:", as.numeric(difftime(Sys.time(), t0, units = "secs")) / 20, "\n")
