## Shared model, prior, summary statistics and goal definitions for the
## stochastic SIR method comparison. Mirrors stochastic_sir_paraminf.R,
## stochastic_sir_goal_nonlin.R and stochastic_sir_goal_recovered.R.
##
## Design variable = the observation time index: design k means the summary
## statistic is the (S, I, R) state at row k of the trajectory.

sir_config <- function(n_prior = 1000,
                       abc_tol = 0.2,
                       abc_method = "neuralnet",
                       densratio_grid = 10,
                       obs = "SIR") {
  design <- seq(0, 3, by = 0.1)
  list(
    n_prior = n_prior,
    design = design,
    design_idx = 2:length(design),
    abc_tol = abc_tol,
    abc_method = abc_method,
    densratio_sigma = 10^seq(-5, 10, length.out = densratio_grid),
    densratio_lambda = 10^seq(-5, 10, length.out = densratio_grid),
    obs = obs,                      # "SIR" = observe all compartments, "I" = infected only
    S_init = 490, I_init = 10, R_init = 0, dt = 0.1, steps = 30,
    prior_lo = 0, prior_hi = 0.5,
    nonlin_row = 11,                # beta * S * I evaluated at this trajectory row
    recovered_rows = 3:5            # goal: cumulative R over these rows
  )
}

sample_prior <- function(n, cfg) {
  cbind(beta = runif(n, cfg$prior_lo, cfg$prior_hi),
        gamma = runif(n, cfg$prior_lo, cfg$prior_hi))
}

simulate_sir <- function(beta, gamma, cfg) {
  steps <- cfg$steps
  S <- numeric(steps + 1); I <- numeric(steps + 1); R <- numeric(steps + 1)
  S[1] <- cfg$S_init; I[1] <- cfg$I_init; R[1] <- cfg$R_init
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

obs_cols <- function(cfg) if (cfg$obs == "I") 2L else 1:3

## Trajectory-derived quantities for one theta: the observation at every design
## point plus each goal's quantity of interest.
trajectory_features <- function(theta_row, cfg) {
  m <- simulate_sir(theta_row[1], theta_row[2], cfg)
  list(obs = m[, obs_cols(cfg), drop = FALSE],
       nonlin = theta_row[1] * m[cfg$nonlin_row, 1] * m[cfg$nonlin_row, 2],
       recovered = sum(m[cfg$recovered_rows, 3]))
}

## Quantity of interest for a matrix of thetas, for one goal.
compute_qoi <- function(theta, goal, cfg) {
  if (goal == "paraminf") return(theta)
  vapply(seq_len(nrow(theta)), function(i) {
    f <- trajectory_features(theta[i, ], cfg)
    if (goal == "nonlin") f$nonlin else f$recovered
  }, numeric(1))
}

sir_goals <- c("paraminf", "nonlin", "recovered")
sir_methods <- c("dre", "kde", "nwj")

goal_is_2d <- function(goal) goal == "paraminf"
