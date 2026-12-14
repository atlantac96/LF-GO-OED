suppressMessages({
  library(rBayesianOptimization)
})

script_dir <- local({
  a <- commandArgs(FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "sir_common.R"))

args <- commandArgs(TRUE)
opt <- function(name, default, cast = as.character) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) return(default)
  cast(sub(paste0("^--", name, "="), "", hit[1]))
}

split_opt <- function(name, default) {
  v <- opt(name, NA_character_)
  if (is.na(v)) default else strsplit(v, ",")[[1]]
}

n_prior <- as.integer(opt("n", 80, as.integer))
outdir <- opt("out", file.path(script_dir, "bo_results"), as.character)
init_points <- as.integer(opt("init", 4, as.integer))
iter_count <- as.integer(opt("iters", 6, as.integer))
goal_set <- split_opt("goals", sir_goals)

cfg <- sir_config(n_prior = n_prior, abc_tol = 0.2, densratio_grid = 10, obs = "SIR")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

utility_for_design <- function(goal, d) {
  d <- max(0.1, min(3.0, as.numeric(d)))
  k <- which.min(abs(cfg$design - d))

  theta <- sample_prior(n_prior, cfg)
  feats <- lapply(seq_len(nrow(theta)), function(i) trajectory_features(theta[i, ], cfg))

  if (goal == "paraminf") {
    X <- t(vapply(feats, function(f) as.numeric(f$obs[k, ]), numeric(3)))
    score <- mean(apply(X, 2, var, na.rm = TRUE))
  } else if (goal == "nonlin") {
    qoi <- vapply(feats, function(f) f$nonlin, numeric(1))
    score <- var(qoi, na.rm = TRUE)
  } else {
    qoi <- vapply(feats, function(f) f$recovered, numeric(1))
    score <- var(qoi, na.rm = TRUE)
  }

  if (!is.finite(score)) score <- 0
  score
}

run_bo <- function(goal) {
  objective <- function(d) {
    list(Score = utility_for_design(goal, d))
  }

  res <- BayesianOptimization(FUN = objective,
                             bounds = list(d = c(0.1, 3.0)),
                             init_points = init_points,
                             n_iter = iter_count,
                             acq = "ucb",
                             kappa = 2.576,
                             verbose = FALSE)

  out <- data.frame(goal = goal,
                    best_design = as.numeric(res$Best_Par[1]),
                    best_utility = as.numeric(res$Best_Val),
                    stringsAsFactors = FALSE)
  write.csv(out, file.path(outdir, sprintf("bayesopt_%s.csv", goal)), row.names = FALSE)
  print(out)
  out
}

for (g in goal_set) {
  cat(sprintf("\n=== BO-only: goal=%s ===\n", g))
  run_bo(g)
}
