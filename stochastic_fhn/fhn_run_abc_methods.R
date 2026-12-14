## Comparison runner: ABC + density-ratio (LF-GOOED) vs ABC + KDE vs GradBED
## NWJ lower bound, for two
## targets z:
##   goal = "paraminf"  ->  z = theta            (parameter estimation)
##   goal = "goal"      ->  z = spike rate at zeta = cur   (goal-oriented QoI)
##
## The RuLSIF sigma/lambda grid search is run ONCE per goal on a reference
## design and the selected pair is then held fixed for every subsequent fit.
##
## Produces, per (replicate, goal, method), a utility curve over the design grid
## plus wall-clock timings, written as resumable checkpoints.
##
## Usage:
##   Rscript fhn_run_abc_methods.R [--reps=10] [--n=1000] [--designs=30]
##                                 [--grid=50] [--tol=0.05] [--cores=12]
##                                 [--cal-n=5] [--cal-design=<k>] [--recalibrate]
##                                 [--goals=paraminf,goal] [--methods=dre,kde,nwj]
##                                 [--nwj-epochs=300] [--nwj-batch=128]
##                                 [--nwj-lr=0.0003] [--nwj-hidden=32]
##                                 [--out=results]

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
source(file.path(script_dir, "fhn_common.R"))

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

n_reps    <- opt("reps", 10)
n_prior   <- opt("n", 1000)
n_designs <- opt("designs", 30)
grid_size <- opt("grid", 50)
abc_tol   <- opt("tol", 0.05)
n_cores   <- opt("cores", max(1, parallel::detectCores() - 1))
goals     <- split_opt("goals", fhn_goals)
methods   <- split_opt("methods", fhn_methods)
outdir    <- opt("out", file.path(script_dir, "results"), as.character)
cal_n     <- opt("cal-n", 5)
cal_design <- opt("cal-design", NA)
nwj_epochs <- opt("nwj-epochs", 300)
nwj_batch  <- opt("nwj-batch", 128)
nwj_lr     <- opt("nwj-lr", 3e-4)
nwj_hidden <- opt("nwj-hidden", 32)
recalibrate <- flag("recalibrate")

cfg <- fhn_config(n_prior = n_prior, n_designs = n_designs,
                  replicates = n_reps, abc_tol = abc_tol,
                  densratio_grid = grid_size)

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "sims"), showWarnings = FALSE, recursive = TRUE)

cl <- makeCluster(n_cores)
registerDoParallel(cl)
on.exit(stopCluster(cl), add = TRUE)

cat(sprintf("reps=%d  n=%d  designs=%d  tol=%.3f  densratio grid=%d  cores=%d\n",
            n_reps, n_prior, n_designs, abc_tol, grid_size, n_cores))
cat(sprintf("goals=%s  methods=%s\n", paste(goals, collapse = ","),
            paste(methods, collapse = ",")))
if ("nwj" %in% methods) {
  cat(sprintf("NWJ: epochs=%d  batch=%d  lr=%.4g  hidden=%d\n",
              nwj_epochs, nwj_batch, nwj_lr, nwj_hidden))
}

# ------------------------------------------------------- ratio  estimators ---
# Both return p_post(z_eval) / p_prior(z_eval) at one or more evaluation points.
# `hyper` carries the sigma/lambda fixed by the one-off calibration below.

ratio_dre <- function(z_post, z_ref, z_eval, hyper) {
  tryCatch({
    set.seed(89)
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

# --------------------------------------------------------- GradBED NWJ in R ---
# Direct port of GradBED's NWJ objective:
# mean(f_joint) - mean(exp(f_marginal) / exp(1)).  The critic mirrors the small
# fully-connected ReLU network used in GradBED, implemented with base R updates.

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
  beta1 <- 0.9
  beta2 <- 0.999
  eps <- 1e-8
  clip_val <- 2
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
# Shared by every method and both goals, so it is computed once per replicate
# and cached. Its cost is reported separately in the timing table.

simulate_replicate <- function(rep_id, cfg) {
  f <- file.path(outdir, "sims", sprintf("sim_rep%02d_n%d_d%d.rds",
                                         rep_id, cfg$n_prior,
                                         length(cfg$zetarange)))
  if (file.exists(f)) {
    obj <- readRDS(f)
    obj$cached <- TRUE
    return(obj)
  }

  t0 <- Sys.time()
  set.seed(rep_id)
  theta <- sample_prior(cfg$n_prior, cfg)
  set.seed(rep_id + 10000L)
  theta_ref <- sample_prior(cfg$n_prior, cfg)

  # QoI at the fixed operating design, for the goal-oriented target.
  qoi      <- simulate_qoi(theta, cfg)
  qoi_ref  <- simulate_qoi(theta_ref, cfg)

  ks <- cfg$design_idx
  summ <- foreach(k = ks, .packages = character(0),
                  .export = c("simulate_summaries", "compute_spikes",
                              "fitzhugh_nagumo")) %dopar% {
    simulate_summaries(theta, cfg$zetarange[k], cfg)
  }
  names(summ) <- as.character(ks)

  n_sims <- 2 * cfg$n_prior + length(ks) * cfg$n_prior
  obj <- list(theta = theta, theta_ref = theta_ref,
              qoi = qoi, qoi_ref = qoi_ref, summaries = summ,
              n_model_sims = n_sims,
              seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")),
              cached = FALSE)
  saveRDS(obj, f)
  obj
}

# ---------------------------------------------------------- ABC draw helper --
# Builds the posterior / reference / evaluation triple for ABC iteration i.
# Returns NULL when the accepted set is too small to fit a ratio.

abc_draw <- function(i, cc_y, cc_z, z_ref_all, is_2d, cfg) {
  fit <- abc(cc_y[i, ], cc_z, cc_y, method = "rejection", tol = cfg$abc_tol)
  acc <- which(fit$region)
  if (length(acc) < 5) return(NULL)

  # Reference (prior) sample of the same size, drawn from the cached pool.
  set.seed(i)
  ridx <- sample.int(cfg$n_prior, length(acc), replace = FALSE)

  if (is_2d) {
    if (length(unique(cc_z[acc, 1])) < 3) return(NULL)
    list(z_post = cc_z[acc, , drop = FALSE],
         z_ref  = z_ref_all[ridx, , drop = FALSE],
         z_eval = cc_z[i, , drop = FALSE])
  } else {
    list(z_post = cc_z[acc], z_ref = z_ref_all[ridx], z_eval = cc_z[i])
  }
}

target_views <- function(sim, goal) {
  list(z_all = if (goal == "paraminf") sim$theta else sim$qoi,
       z_ref_all = if (goal == "paraminf") sim$theta_ref else sim$qoi_ref,
       is_2d = goal == "paraminf")
}

# ------------------------------------------------- one-off RuLSIF  tuning ----
# The sigma/lambda grid search costs ~1.6 s per call and dominates the whole
# run. It is executed once per goal on a reference design; the selected pair is
# then reused for every fit, which is ~130x faster and reproduces the CV fit
# exactly when the hyperparameters coincide.

hyper_file <- file.path(outdir, "densratio_hyper.rds")

calibrate_densratio <- function(sim, goal, cfg, rep_id) {
  store <- if (file.exists(hyper_file)) readRDS(hyper_file) else list()
  if (!recalibrate && !is.null(store[[goal]])) return(store[[goal]])

  v <- target_views(sim, goal)
  usable <- Filter(Negate(is.null), lapply(cfg$design_idx, function(k) {
    keep <- which(complete.cases(sim$summaries[[as.character(k)]]))
    if (length(keep) < 50) NULL else k
  }))
  if (!length(usable)) stop("no design with enough complete cases to calibrate")
  k <- if (!is.na(cal_design) && cal_design %in% usable) cal_design else
    usable[[ceiling(length(usable) / 2)]]

  y <- sim$summaries[[as.character(k)]]
  keep <- which(complete.cases(y))
  cc_y <- y[keep, , drop = FALSE]
  cc_z <- if (v$is_2d) v$z_all[keep, , drop = FALSE] else v$z_all[keep]

  t0 <- Sys.time()
  picks <- lapply(seq_len(min(cal_n, nrow(cc_y))), function(i) {
    d <- abc_draw(i, cc_y, cc_z, v$z_ref_all, v$is_2d, cfg)
    if (is.null(d)) return(NULL)
    tryCatch({
      set.seed(89)
      o <- densratio::densratio(d$z_post, d$z_ref, method = "RuLSIF", alpha = 0.5,
                                sigma = cfg$densratio_sigma,
                                lambda = cfg$densratio_lambda, verbose = FALSE)
      c(sigma = o$kernel_info$sigma, lambda = o$lambda)
    }, error = function(e) NULL)
  })
  picks <- do.call(rbind, Filter(Negate(is.null), picks))
  if (is.null(picks)) stop("RuLSIF calibration failed for goal ", goal)

  hyper <- list(sigma = median(picks[, "sigma"]),
                lambda = median(picks[, "lambda"]),
                design = k, n_fits = nrow(picks), replicate = rep_id,
                seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  cat(sprintf("  calibrated %-8s: sigma=%.5g lambda=%.5g (design %d, %d CV fits, %.1fs)\n",
              goal, hyper$sigma, hyper$lambda, k, hyper$n_fits, hyper$seconds))

  store[[goal]] <- hyper
  saveRDS(store, hyper_file)
  hyper
}

# ------------------------------------------------------------ utility loop ---

utility_curve <- function(sim, goal, method, cfg, rep_id, hyper) {
  v <- target_views(sim, goal)
  z_all <- v$z_all; z_ref_all <- v$z_ref_all; is_2d <- v$is_2d
  ratio_fun <- if (method == "dre") ratio_dre else ratio_kde

  ks <- cfg$design_idx
  u_mean <- rep(NA_real_, length(cfg$zetarange))
  u_pos  <- rep(NA_real_, length(cfg$zetarange))
  n_eff  <- rep(NA_integer_, length(cfg$zetarange))
  secs   <- rep(NA_real_, length(cfg$zetarange))

  for (k in ks) {
    tk <- Sys.time()
    y <- sim$summaries[[as.character(k)]]
    keep <- which(complete.cases(y))
    if (length(keep) < 10) { secs[k] <- 0; next }
    cc_y <- y[keep, , drop = FALSE]
    cc_z <- if (is_2d) z_all[keep, , drop = FALSE] else z_all[keep]

    if (method == "nwj") {
      u_mean[k] <- train_nwj_bound(cc_z, cc_y, nwj_epochs, nwj_batch, nwj_lr,
                                   nwj_hidden, seed = 90000L + 1000L * rep_id + k)
      u_pos[k] <- u_mean[k]
      n_eff[k] <- length(keep)
      secs[k] <- as.numeric(difftime(Sys.time(), tk, units = "secs"))
      cat(sprintf("  rep %02d | %-8s | %-3s | design %2d (zeta=%.3f) | U=%8.4f | %6.1fs\n",
                  rep_id, goal, method, k, cfg$zetarange[k], u_mean[k], secs[k]))
      flush.console()
      next
    }

    if (method == "kde") hyper <- list(prior_fit = ks::kde(z_ref_all, density = TRUE))

    utilities <- foreach(i = seq_len(nrow(cc_y)), .combine = c,
                      .packages = c("abc", "densratio", "ks"),
                      .export = c("ratio_dre", "ratio_kde", "abc_draw")) %dopar% {
      d <- abc_draw(i, cc_y, cc_z, z_ref_all, is_2d, cfg)
      if (is.null(d)) return(NA_real_)
      ratios <- ratio_fun(d$z_post, d$z_ref, d$z_post, hyper)
      good <- ratios[is.finite(ratios) & ratios > 0]
      if (length(good)) mean(log(good)) else NA_real_
    }

    good <- utilities[is.finite(utilities)]
    u_mean[k] <- if (length(good)) mean(good) else NA_real_
    u_pos[k] <- if (length(good)) mean(pmax(good, 0)) else NA_real_
    n_eff[k] <- length(good)
    secs[k] <- as.numeric(difftime(Sys.time(), tk, units = "secs"))
    cat(sprintf("  rep %02d | %-8s | %-3s | design %2d (zeta=%.3f) | U=%8.4f | %6.1fs\n",
                rep_id, goal, method, k, cfg$zetarange[k], u_mean[k], secs[k]))
    flush.console()
  }

  list(u_mean = u_mean, u_pos = u_pos, n_eff = n_eff, seconds = secs)
}

# ------------------------------------------------------------------- driver --

timing <- list()

for (rep_id in seq_len(n_reps)) {
  cat(sprintf("\n=== replicate %d/%d  (%s) ===\n", rep_id, n_reps, Sys.time()))
  sim <- simulate_replicate(rep_id, cfg)
  cat(sprintf("  simulation stage: %.1fs (%d model runs)%s\n",
              sim$seconds, sim$n_model_sims,
              if (isTRUE(sim$cached)) " [cached]" else ""))
  timing[[length(timing) + 1]] <- data.frame(
    replicate = rep_id, goal = "shared", method = "simulation",
    stage = "simulation", seconds = sim$seconds,
    model_sims = sim$n_model_sims, cached = isTRUE(sim$cached))


  for (goal in goals) {
    hyper <- if ("dre" %in% methods) calibrate_densratio(sim, goal, cfg, rep_id) else NULL

    for (method in methods) {
      ck <- file.path(outdir, sprintf("res_rep%02d_%s_%s.rds", rep_id, goal, method))
      if (file.exists(ck)) {
        cat(sprintf("  rep %02d | %-8s | %-3s | checkpoint exists, skipping\n",
                    rep_id, goal, method))
        r <- readRDS(ck)
      } else {
        t0 <- Sys.time()
        r <- utility_curve(sim, goal, method, cfg, rep_id, hyper)
        r$total_seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        r$replicate <- rep_id; r$goal <- goal; r$method <- method
        r$zetarange <- cfg$zetarange
        r$hyper <- if (method == "dre") hyper else NULL
        saveRDS(r, ck)
        cat(sprintf("  rep %02d | %-8s | %-3s | TOTAL %.1fs\n",
                    rep_id, goal, method, r$total_seconds))
      }
      timing[[length(timing) + 1]] <- data.frame(
        replicate = rep_id, goal = goal, method = method,
        stage = "utility", seconds = r$total_seconds,
        model_sims = 0, cached = FALSE)
    }
  }
}

timing_df <- do.call(rbind, timing)
write.csv(timing_df, file.path(outdir, "timings_r.csv"), row.names = FALSE)
cat(sprintf("\nWrote %s\n", file.path(outdir, "timings_r.csv")))
