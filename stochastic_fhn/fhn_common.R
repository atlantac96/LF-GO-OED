## Shared model, prior, summary statistics and configuration for the FHN
## method comparison. Sourced by fhn_run_abc_methods.R and fhn_report.R.
##
## Model / summary-statistic code is kept semantically identical to
## stochastic_fhn_goal.R, stochastic_fhn_paraminf.R and fhn_abc_kde.R so that
## the comparison measures the estimators, not differences in the simulator.

suppressMessages({
  library(truncnorm)
})

fhn_config <- function(n_prior = 1000,
                       n_designs = 30,
                       replicates = 10,
                       design_subset = NULL,
                       abc_tol = 0.05,
                       densratio_grid = 50,
                       cur = 0.2,
                       uspike = 0.5) {
  zetarange <- seq(from = 0, to = 0.8, length = n_designs)
  # design 1 (zeta = 0) is skipped in the original scripts: no spikes are
  # produced there, so the ABC reference table is empty.
  keep <- if (is.null(design_subset)) 2:n_designs else design_subset
  list(
    n_prior = n_prior,
    zetarange = zetarange,
    design_idx = keep,
    replicates = replicates,
    abc_tol = abc_tol,
    densratio_sigma = 10^seq(-5, 10, length.out = densratio_grid),
    densratio_lambda = 10^seq(-5, 10, length.out = densratio_grid),
    cur = cur,
    uspike = uspike,
    time = seq(0.1, 200, length = 1000),
    y_initial = c(u = 0, v = 0),
    prior = list(mean = c(0.4, 0.4), sd = c(0.3, 0.4), a = 0, b = 1),
    gamma = 3.0
  )
}

sample_prior <- function(n, cfg) {
  cbind(
    theta0 = rtruncnorm(n, a = cfg$prior$a, b = cfg$prior$b,
                        mean = cfg$prior$mean[1], sd = cfg$prior$sd[1]),
    theta1 = rtruncnorm(n, a = cfg$prior$a, b = cfg$prior$b,
                        mean = cfg$prior$mean[2], sd = cfg$prior$sd[2])
  )
}

fitzhugh_nagumo <- function(time, y0, parms) {
  n <- length(time) - 1
  dt <- diff(time)
  y <- matrix(NA, nrow = 2, ncol = n + 1)
  y[, 1] <- y0
  for (i in 1:n) {
    sigma <- 0.1
    set.seed(123)
    dB <- rnorm(1, mean = 0, sd = sqrt(dt[i]) * sigma)
    du_dt <- parms[1] * (y[1, i] - y[1, i]^3 / 3 + y[2, i] + parms[4])
    dv_dt <- -(1 / parms[1]) * (y[1, i] - parms[2] + parms[3] * y[2, i]) + dB
    y[, i + 1] <- y[, i] + c(du_dt, dv_dt) * dt[i]
  }
  t(y)
}

compute_spikes <- function(parms, uspike, time, y_initial) {
  set.seed(67)
  solution <- fitzhugh_nagumo(time, y_initial, parms)
  u_t <- solution[, 2]

  epsilon <- 1e-6
  t_spike <- NULL
  start_spikes <- NULL
  end_spikes <- NULL
  in_spike <- FALSE

  for (t in 2:length(u_t)) {
    if (!in_spike) {
      if (uspike <= u_t[t] && uspike > u_t[max(1, t - epsilon)]) {
        t_spike <- c(t_spike, t)
        start_spikes <- c(start_spikes, t)
        in_spike <- TRUE
      }
    } else {
      if (u_t[t] < uspike) {
        end_spikes <- c(end_spikes, t - 1)
        in_spike <- FALSE
      }
    }
  }
  if (in_spike) end_spikes <- c(end_spikes, length(u_t))

  list(spike_rate = length(t_spike) / 0.2,
       spike_duration = mean(end_spikes - start_spikes))
}

## Simulate summary statistics y = (spike_rate, spike_duration) for every row
## of `theta` at design `zeta`. Rows that produce no usable spike statistics are
## returned as NA, matching the `complete.cases` filtering in the originals.
simulate_summaries <- function(theta, zeta, cfg) {
  out <- matrix(NA_real_, nrow = nrow(theta), ncol = 2,
                dimnames = list(NULL, c("spike_rate", "spike_duration")))
  for (i in seq_len(nrow(theta))) {
    parms <- c(gamma = cfg$gamma, theta0 = theta[i, 1],
               theta1 = theta[i, 2], zeta = zeta)
    cs <- compute_spikes(parms, cfg$uspike, cfg$time, cfg$y_initial)
    if (!is.na(cs$spike_rate) && !is.na(cs$spike_duration) &&
        cs$spike_duration != 0) {
      out[i, ] <- c(cs$spike_rate, cs$spike_duration)
    }
  }
  out
}

## Quantity of interest for the "goal" target: spike rate at the fixed
## operating design cur (= 0.2), as in stochastic_fhn_goal.R.
simulate_qoi <- function(theta, cfg) {
  vapply(seq_len(nrow(theta)), function(i) {
    parms <- c(gamma = cfg$gamma, theta0 = theta[i, 1],
               theta1 = theta[i, 2], zeta = cfg$cur)
    compute_spikes(parms, cfg$uspike, cfg$time, cfg$y_initial)$spike_rate
  }, numeric(1))
}

fhn_goals <- c("paraminf", "goal")
fhn_methods <- c("dre", "kde", "nwj")
