## Comparison runner for the stochastic SIR model: LF-GO-OED vs ABC + KDE vs
## GradBED NWJ lower bound, for three targets z:
##   goal = "paraminf"    ->  z = (beta, gamma)
##   goal = "nonlin"      ->  z = beta * S * I at the nonlin row
##   goal = "recovered"   ->  z = sum of R over the recovered rows
##
## Two costs are amortised because they are identical across goals/methods and
## would otherwise be repeated six times per replicate:
##   * the trajectory simulations (shared simulation stage)
##   * the neuralnet ABC fits, which depend only on the summary-statistic value.
##     The SIR summaries are integer-valued and heavily tied (~200 unique values
##     per design out of 1000 draws), so fits are memoised per unique value.
##     This is exact, not an approximation.
##
## RuLSIF sigma/lambda are fixed to avoid repeating density-ratio CV inside the
## comparison. Defaults use the values selected in the previous SIR run log.
##
## Usage:
##   Rscript sir_run_abc_methods.R [--reps=10] [--n=1000] [--tol=0.2]
##                                 [--abc=neuralnet|rejection] [--obs=SIR|I]
##                                 [--grid=10] [--cores=11] [--cal-n=5]
##                                 [--goals=paraminf,nonlin,recovered]
##                                 [--methods=dre,kde,nwj] [--out=results]
##                                 [--max-abc-targets=<m>]
##                                 [--dre-sigma=<s>] [--dre-lambda=<l>]
##                                 [--nwj-epochs=300] [--nwj-batch=128]
##                                 [--nwj-lr=0.0003] [--nwj-hidden=32]

suppressMessages({
  library(doParallel)
  library(foreach)
  library(abc)
  library(densratio)
  library(ks)
})

script_dir <- local({
  a <- commandArgs(FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "sir_common.R"))

# ---------------------------------------------------------------- arguments --
args <- commandArgs(TRUE)
opt <- function(name, default, cast = as.numeric) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) return(default)
  cast(sub(paste0("^--", name, "="), "", hit[1]))
}
flag <- function(name) any(args == paste0("--", name))
split_opt <- function(name, default) {
  v <- opt(name, NA_character_, as.character)
  if (is.na(v)) default else strsplit(v, ",")[[1]]
}

n_reps      <- opt("reps", 10)
n_prior     <- opt("n", 1000)
abc_tol     <- opt("tol", 0.2)
abc_method  <- opt("abc", "neuralnet", as.character)
obs_mode    <- opt("obs", "SIR", as.character)
grid_size   <- opt("grid", 10)
n_cores     <- opt("cores", max(1, parallel::detectCores() - 1))
cal_n       <- opt("cal-n", 5)
cal_design  <- opt("cal-design", NA)
max_abc_targets <- opt("max-abc-targets", Inf)
dre_sigma   <- opt("dre-sigma", NA)
dre_lambda  <- opt("dre-lambda", NA)
nwj_epochs  <- opt("nwj-epochs", 300)
nwj_batch   <- opt("nwj-batch", 128)
nwj_lr      <- opt("nwj-lr", 3e-4)
nwj_hidden  <- opt("nwj-hidden", 32)
goals       <- split_opt("goals", sir_goals)
methods     <- split_opt("methods", sir_methods)
outdir      <- opt("out", file.path(script_dir, "results"), as.character)

cfg <- sir_config(n_prior = n_prior, abc_tol = abc_tol, abc_method = abc_method,
                  densratio_grid = grid_size, obs = obs_mode)

dir.create(file.path(outdir, "sims"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "abc"), showWarnings = FALSE, recursive = TRUE)

cl <- makeCluster(n_cores)
registerDoParallel(cl)
on.exit(stopCluster(cl), add = TRUE)

cat(sprintf("reps=%d  n=%d  designs=%d  tol=%.2f  abc=%s  obs=%s  grid=%d  cores=%d\n",
            n_reps, n_prior, length(cfg$design), abc_tol, abc_method, obs_mode,
            grid_size, n_cores))
cat(sprintf("goals=%s  methods=%s\n", paste(goals, collapse = ","),
            paste(methods, collapse = ",")))
if (is.finite(max_abc_targets)) {
  cat(sprintf("utility target subsample per design: %d\n", max_abc_targets))
}
if ("nwj" %in% methods) {
  cat(sprintf("NWJ: epochs=%d  batch=%d  lr=%.4g  hidden=%d\n",
              nwj_epochs, nwj_batch, nwj_lr, nwj_hidden))
}
cat(sprintf("DRE fixed hyperparameters: sigma=%s  lambda=%s\n",
            ifelse(is.na(dre_sigma), "goal defaults", format(dre_sigma)),
            ifelse(is.na(dre_lambda), "goal defaults", format(dre_lambda))))

fixed_dre_hyper <- function(goal) {
  defaults <- switch(goal,
                     paraminf = c(sigma = 0.021544, lambda = 0.00046416),
                     nonlin = c(sigma = 1e-05, lambda = 1e-05),
                     recovered = c(sigma = 1e-05, lambda = 0.00046416),
                     c(sigma = 0.021544, lambda = 0.00046416))
  list(sigma = if (is.na(dre_sigma)) defaults[["sigma"]] else dre_sigma,
       lambda = if (is.na(dre_lambda)) defaults[["lambda"]] else dre_lambda,
       fixed = TRUE)
}

# -------------------------------------------------------- ratio  estimators --

ratio_dre <- function(z_post, z_ref, z_eval, hyper) {
  tryCatch({
    set.seed(56)
    obj <- densratio::densratio(z_post, z_ref, method = "RuLSIF", alpha = 0.5,
                                sigma = hyper$sigma, lambda = hyper$lambda,
                                verbose = FALSE)
    as.numeric(obj$compute_density_ratio(z_eval))
  }, error = function(e) NA_real_)
}

ratio_kde <- function(z_post, z_ref, z_eval, hyper) {
  tryCatch({
    set.seed(56)
    prior_fit <- if (!is.null(hyper$prior_fit)) hyper$prior_fit else ks::kde(z_ref, density = TRUE)
    num <- predict(ks::kde(z_post, density = TRUE), x = z_eval)
    den <- predict(prior_fit, x = z_eval)
    num <- pmax(num, .Machine$double.xmin)
    den <- pmax(den, .Machine$double.xmin)
    as.numeric(num / den)
  }, error = function(e) NA_real_)
}

relu <- function(x) {
  y <- pmax(0, x)
  dim(y) <- dim(x)
  y
}
relu_grad <- function(x) {
  y <- (x > 0) * 1
  dim(y) <- dim(x)
  y
}

nwj_init <- function(input_dim, hidden_dim, seed) {
  set.seed(seed)
  list(
    W1 = matrix(rnorm(hidden_dim * input_dim, sd = sqrt(2 / input_dim)),
                nrow = hidden_dim, ncol = input_dim),
    b1 = rep(0, hidden_dim),
    W2 = matrix(rnorm(hidden_dim, sd = sqrt(2 / hidden_dim)), nrow = 1),
    b2 = 0
  )
}

nwj_forward <- function(model, X) {
  Hpre <- X %*% t(model$W1) +
    matrix(model$b1, nrow = nrow(X), ncol = length(model$b1), byrow = TRUE)
  H <- relu(Hpre)
  list(Hpre = Hpre, H = H, F = as.numeric(H %*% t(model$W2) + model$b2))
}

standardize_pair <- function(z, y) {
  z <- as.matrix(z); y <- as.matrix(y)
  z_mean <- colMeans(z); z_sd <- apply(z, 2, sd)
  y_mean <- colMeans(y); y_sd <- apply(y, 2, sd)
  z_sd[z_sd == 0 | !is.finite(z_sd)] <- 1
  y_sd[y_sd == 0 | !is.finite(y_sd)] <- 1
  list(z = scale(z, center = z_mean, scale = z_sd),
       y = scale(y, center = y_mean, scale = y_sd))
}

train_nwj_bound <- function(z, y, epochs, batch_size, lr, hidden_dim, seed) {
  zy <- standardize_pair(z, y)
  z_s <- zy$z; y_s <- zy$y
  n <- nrow(z_s)
  if (n < 5) return(NA_real_)

  model <- nwj_init(ncol(z_s) + ncol(y_s), hidden_dim, seed)
  m <- lapply(model, function(x) x * 0)
  v <- lapply(model, function(x) x * 0)
  beta1 <- 0.9; beta2 <- 0.999; eps <- 1e-8; clip_val <- 2
  for (epoch in seq_len(epochs)) {
    idx <- sample.int(n, min(batch_size, n))
    yidx <- sample(idx, length(idx), replace = FALSE)
    Xj <- cbind(z_s[idx, , drop = FALSE], y_s[idx, , drop = FALSE])
    Xm <- cbind(z_s[idx, , drop = FALSE], y_s[yidx, , drop = FALSE])

    fj <- nwj_forward(model, Xj)
    fm <- nwj_forward(model, Xm)
    fm_clip <- pmin(fm$F, 10)
    grad_fj <- rep(1 / length(fj$F), length(fj$F))
    grad_fm <- -exp(fm_clip) / exp(1) / length(fm$F)

    grad_W2 <- matrix(colSums(grad_fj * fj$H) + colSums(grad_fm * fm$H), nrow = 1)
    grad_b2 <- sum(grad_fj) + sum(grad_fm)
    GJ <- grad_fj * matrix(model$W2, nrow = length(grad_fj),
                           ncol = length(model$W2), byrow = TRUE)
    GM <- grad_fm * matrix(model$W2, nrow = length(grad_fm),
                           ncol = length(model$W2), byrow = TRUE)
    GJ <- GJ * relu_grad(fj$Hpre)
    GM <- GM * relu_grad(fm$Hpre)

    grads <- list(W1 = t(GJ) %*% Xj + t(GM) %*% Xm,
                  b1 = colSums(GJ) + colSums(GM),
                  W2 = grad_W2,
                  b2 = grad_b2)
    grad_norm <- sqrt(sum(vapply(grads, function(g) sum(g^2), numeric(1))))
    if (is.finite(grad_norm) && grad_norm > clip_val) {
      grads <- lapply(grads, function(g) g * clip_val / grad_norm)
    }

    for (nm in names(model)) {
      m[[nm]] <- beta1 * m[[nm]] + (1 - beta1) * grads[[nm]]
      v[[nm]] <- beta2 * v[[nm]] + (1 - beta2) * (grads[[nm]]^2)
      m_hat <- m[[nm]] / (1 - beta1^epoch)
      v_hat <- v[[nm]] / (1 - beta2^epoch)
      model[[nm]] <- model[[nm]] + lr * m_hat / (sqrt(v_hat) + eps)
    }
    model$W1[abs(model$W1) > 5] <- sign(model$W1[abs(model$W1) > 5]) * 5
    model$W2[abs(model$W2) > 5] <- sign(model$W2[abs(model$W2) > 5]) * 5
  }

  X_joint <- cbind(z_s, y_s)
  X_marginal <- cbind(z_s, y_s[sample.int(n), , drop = FALSE])
  fj <- nwj_forward(model, X_joint)$F
  fm <- pmin(nwj_forward(model, X_marginal)$F, 10)
  bound <- mean(fj) - mean(exp(fm) / exp(1))
  if (is.finite(bound)) bound else NA_real_
}

# ------------------------------------------------------- simulation  stage ---

simulate_replicate <- function(rep_id, cfg) {
  f <- file.path(outdir, "sims", sprintf("sim_rep%02d_n%d_%s.rds",
                                         rep_id, cfg$n_prior, cfg$obs))
  if (file.exists(f)) { o <- readRDS(f); o$cached <- TRUE; return(o) }

  t0 <- Sys.time()
  set.seed(rep_id)
  theta <- sample_prior(cfg$n_prior, cfg)

  feats <- lapply(seq_len(nrow(theta)), function(i) trajectory_features(theta[i, ], cfg))
  nd <- length(cfg$design)
  d <- length(obs_cols(cfg))
  obs <- vector("list", nd)
  for (k in seq_len(nd)) {
    obs[[k]] <- t(vapply(feats, function(f) f$obs[k, ], numeric(d)))
    if (d == 1) obs[[k]] <- matrix(obs[[k]], ncol = 1)
  }
  qoi <- list(nonlin = vapply(feats, function(f) f$nonlin, numeric(1)),
              recovered = vapply(feats, function(f) f$recovered, numeric(1)))

  o <- list(theta = theta, obs = obs, qoi = qoi,
            n_model_sims = nrow(theta),
            seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")),
            cached = FALSE)
  saveRDS(o, f)
  o
}

# ---------------------------------------------------------------- ABC stage --
# Memoised over unique summary-statistic values; shared by all goals/methods.

abc_stage <- function(sim, cfg, rep_id) {
  f <- file.path(outdir, "abc", sprintf("abc_rep%02d_n%d_%s_%s_tol%g.rds",
                                        rep_id, cfg$n_prior, cfg$obs,
                                        cfg$abc_method, cfg$abc_tol))
  if (file.exists(f)) { o <- readRDS(f); o$cached <- TRUE; return(o) }

  t0 <- Sys.time()
  theta <- sim$theta
  bounds <- rbind(c(cfg$prior_lo, cfg$prior_hi), c(cfg$prior_lo, cfg$prior_hi))
  cache <- list(); n_fits <- 0L

  for (k in cfg$design_idx) {
    y <- sim$obs[[k]]
    key <- apply(y, 1, paste, collapse = "|")
    urep <- which(!duplicated(key))
    map <- match(key, key[urep])

    fits <- foreach(j = seq_along(urep), .packages = "abc") %dopar% {
      tgt <- y[urep[j], ]
      r <- tryCatch({
        ch <- if (cfg$abc_method == "neuralnet") {
          abc(tgt, theta, y, tol = cfg$abc_tol, method = "neuralnet",
              transf = c("logit", "logit"), logit.bounds = bounds)
        } else {
          abc(tgt, theta, y, tol = cfg$abc_tol, method = "rejection")
        }
        av <- if (cfg$abc_method == "neuralnet") ch$adj.values else ch$unadj.values
        av[complete.cases(av), , drop = FALSE]
      }, error = function(e) NULL)
      r
    }
    n_fits <- n_fits + length(urep)
    cache[[as.character(k)]] <- list(fits = fits, map = map, n_unique = length(urep))
    cat(sprintf("  rep %02d | abc | design %2d | %4d unique targets\n",
                rep_id, k, length(urep)))
    flush.console()
  }

  o <- list(cache = cache, n_fits = n_fits,
            seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")),
            cached = FALSE)
  saveRDS(o, f)
  o
}

# ------------------------------------------------------------ utility  loop --

# QoI of each memoised ABC posterior, computed once per unique target.
posterior_qoi <- function(fits, goal, cfg) {
  foreach(j = seq_along(fits), .export = c("compute_qoi", "trajectory_features",
                                           "simulate_sir", "obs_cols")) %dopar% {
    av <- fits[[j]]
    if (is.null(av) || nrow(av) < 5) NULL else compute_qoi(av, goal, cfg)
  }
}

utility_curve <- function(sim, abc_obj, goal, method, cfg, rep_id, hyper) {
  is2d <- goal_is_2d(goal)
  z_all <- if (is2d) sim$theta else sim$qoi[[goal]]
  ratio_fun <- if (method == "dre") ratio_dre else ratio_kde
  nd <- length(cfg$design)

  u_mean <- rep(NA_real_, nd); u_pos <- rep(NA_real_, nd)
  n_eff <- rep(NA_integer_, nd); secs <- rep(NA_real_, nd)

  for (k in cfg$design_idx) {
    tk <- Sys.time()
    ck <- abc_obj$cache[[as.character(k)]]
    zpost_u <- posterior_qoi(ck$fits, goal, cfg)
    map <- ck$map

    if (method == "nwj") {
      y <- sim$obs[[k]]
      ok <- complete.cases(y) & complete.cases(as.matrix(z_all))
      u_mean[k] <- train_nwj_bound(as.matrix(z_all)[ok, , drop = FALSE], y[ok, , drop = FALSE],
                                   nwj_epochs, nwj_batch, nwj_lr, nwj_hidden,
                                   seed = 90000L + 1000L * rep_id + k)
      u_pos[k] <- u_mean[k]
      n_eff[k] <- sum(ok)
      secs[k] <- as.numeric(difftime(Sys.time(), tk, units = "secs"))
      cat(sprintf("  rep %02d | %-9s | %-3s | design %2d (d=%.1f) | U=%8.4f | n=%4d | %6.1fs\n",
                  rep_id, goal, method, k, cfg$design[k], u_mean[k], n_eff[k], secs[k]))
      flush.console()
      next
    }

    target_weights <- tabulate(map, nbins = length(ck$fits))
    target_idx <- seq_along(ck$fits)
    if (is.finite(max_abc_targets) && cfg$n_prior > max_abc_targets) {
      set.seed(70000L + 1000L * rep_id + k)
      sampled <- sort(sample(seq_len(cfg$n_prior), max_abc_targets))
      target_weights <- tabulate(map[sampled], nbins = length(ck$fits))
      target_idx <- which(target_weights > 0)
    }
    if (method == "kde") hyper <- list(prior_fit = ks::kde(as.matrix(z_all), density = TRUE))

    utilities <- foreach(j = target_idx, .combine = rbind,
                      .packages = c("densratio", "ks"),
                      .export = c("ratio_dre", "ratio_kde", "compute_qoi",
                                  "trajectory_features", "simulate_sir",
                                  "obs_cols", "sample_prior")) %dopar% {
      zp <- zpost_u[[j]]
      if (is.null(zp)) return(c(weight = target_weights[j], utility = NA_real_))
      n_acc <- if (is2d) nrow(zp) else length(zp)

      set.seed(j)
      thetai <- sample_prior(n_acc, cfg)
      zr <- compute_qoi(thetai, goal, cfg)

      if (is2d && length(unique(zp[, 1])) < 3) return(c(weight = target_weights[j], utility = NA_real_))
      if (!is2d && length(unique(zp)) < 3) return(c(weight = target_weights[j], utility = NA_real_))
      ratios <- ratio_fun(zp, zr, zp, hyper)
      good <- ratios[is.finite(ratios) & ratios > 0]
      c(weight = target_weights[j], utility = if (length(good)) mean(log(good)) else NA_real_)
    }

    utilities <- as.data.frame(utilities)
    good <- is.finite(utilities$utility) & utilities$weight > 0
    u_mean[k] <- if (any(good)) weighted.mean(utilities$utility[good], utilities$weight[good]) else NA_real_
    u_pos[k] <- if (any(good)) weighted.mean(pmax(utilities$utility[good], 0), utilities$weight[good]) else NA_real_
    n_eff[k] <- if (any(good)) sum(utilities$weight[good]) else 0L
    secs[k] <- as.numeric(difftime(Sys.time(), tk, units = "secs"))
    cat(sprintf("  rep %02d | %-9s | %-3s | design %2d (d=%.1f) | U=%8.4f | n=%4d | %6.1fs\n",
                rep_id, goal, method, k, cfg$design[k], u_mean[k], n_eff[k], secs[k]))
    flush.console()
  }
  list(u_mean = u_mean, u_pos = u_pos, n_eff = n_eff, seconds = secs)
}

# ------------------------------------------------------------------- driver --

timing <- list()
add_timing <- function(...) timing[[length(timing) + 1]] <<- data.frame(...)

for (rep_id in seq_len(n_reps)) {
  cat(sprintf("\n=== replicate %d/%d  (%s) ===\n", rep_id, n_reps, Sys.time()))

  sim <- simulate_replicate(rep_id, cfg)
  cat(sprintf("  simulation stage: %.1fs%s\n", sim$seconds,
              if (isTRUE(sim$cached)) " [cached]" else ""))
  add_timing(replicate = rep_id, goal = "shared", method = "simulation",
             stage = "simulation", seconds = sim$seconds, cached = isTRUE(sim$cached))

  abc_obj <- abc_stage(sim, cfg, rep_id)
  cat(sprintf("  abc stage: %.1fs (%d unique fits)%s\n", abc_obj$seconds,
              abc_obj$n_fits, if (isTRUE(abc_obj$cached)) " [cached]" else ""))
  add_timing(replicate = rep_id, goal = "shared", method = "abc",
             stage = "abc", seconds = abc_obj$seconds, cached = isTRUE(abc_obj$cached))

  for (goal in goals) {
    cat(sprintf("\n--- replicate %02d/%02d | goal: %s | %s ---\n",
                rep_id, n_reps, goal, Sys.time()))
    flush.console()
    hyper <- if ("dre" %in% methods) fixed_dre_hyper(goal) else NULL
    if (!is.null(hyper)) {
      cat(sprintf("  fixed %-9s: sigma=%.5g lambda=%.5g\n",
                  goal, hyper$sigma, hyper$lambda))
      flush.console()
    }
    for (method in methods) {
      cat(sprintf("\n>>> replicate %02d/%02d | goal: %s | method: %s | %s\n",
                  rep_id, n_reps, goal, method, Sys.time()))
      flush.console()
      cap_label <- if (is.finite(max_abc_targets)) sprintf("m%d", max_abc_targets) else "mall"
      ck <- file.path(outdir, sprintf("res_rep%02d_%s_%s_%s.rds", rep_id, goal, method, cap_label))
      if (file.exists(ck)) {
        cat(sprintf("  rep %02d | %-9s | %-3s | checkpoint exists, skipping\n",
                    rep_id, goal, method))
        r <- readRDS(ck)
      } else {
        t0 <- Sys.time()
        r <- utility_curve(sim, abc_obj, goal, method, cfg, rep_id, hyper)
        r$total_seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        r$replicate <- rep_id; r$goal <- goal; r$method <- method
        r$design <- cfg$design
        r$hyper <- if (method == "dre") hyper else NULL
        saveRDS(r, ck)
        cat(sprintf("  rep %02d | %-9s | %-3s | TOTAL %.1fs\n",
                    rep_id, goal, method, r$total_seconds))
      }
      add_timing(replicate = rep_id, goal = goal, method = method,
                 stage = "utility", seconds = r$total_seconds, cached = FALSE)
    }
  }
}

write.csv(do.call(rbind, timing), file.path(outdir, "timings_r.csv"), row.names = FALSE)
cat(sprintf("\nWrote %s\n", file.path(outdir, "timings_r.csv")))
