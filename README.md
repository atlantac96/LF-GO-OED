# LF-GO-OED: code for the paper

LF-GO-OED (likelihood-free, goal-oriented optimal experimental design) estimates the expected utility of a design
as the expected log density ratio of a goal-oriented posterior to its prior. The posterior comes from ABC,
and the density ratio is estimated with RuLSIF (`densratio`). All code is R.

Every script is standalone: it sets its own seed, runs, and saves a `.RDa` file and/or a PDF into the **current
working directory**. Run each script from the folder where it lives. Many scripts use `doParallel` and take a long
time at full size.

## Where to start

| I want to... | Run |
|---|---|
| Check the method on a toy problem | `toy1d.R` |
| Reproduce the real-world examples (SIR, FHN) | `stochastic_sir/`, `stochastic_fhn/` |
| Reproduce the method-comparison tables and figures (LF-GO-OED vs ABC-KDE vs NWJ) | `*/comparison/`, see [COMPARISON.md](COMPARISON.md) |

R packages used across the repo: `abc`, `densratio`, `ks`, `truncnorm`, `deSolve`, `doParallel`, `foreach`,
`ggplot2`, `dplyr`, `curl`, `glmnet`, `jsonlite`, `odin`, `reticulate`, `rBayesianOptimization`,
`ParBayesianOptimization`.

## Top level: toy examples and the SIR benchmark

| File | What it does |
|---|---|
| `toy1d.R` | **1D toy example.** Observation model `y = theta^3 d^2 + theta exp(-|0.2-d|) + noise`, goal is inferring `theta`, over 21 designs `d in [0,1]`. Computes the utility three ways: LF-GO-OED (ABC + RuLSIF), an analytical nested Monte Carlo reference, and LFIRE (logistic-regression density ratio). Writes `toy1d.pdf`. The full run is expensive (ABC cross-validation inside every one of the 1000 draws for each design). |
| `toy1d.pdf` | Output of `toy1d.R`: LF-GO-OED vs nested MC utility curves. |
| `toyruntimesamplesize.R` | Same 1D toy with 5000 samples, timing LF-GO-OED against the analytical nested Monte Carlo (runtime vs sample size). Note that it also writes `toy1d.pdf`, so running it overwrites the output of `toy1d.R`. |
| `toyhighdimens.R` | The toy generalised to higher-dimensional `theta`, used to time LF-GO-OED against dimension (it also uses `ParBayesianOptimization`). It writes `dimvstime.pdf`. |
| `2d2theta.R` | **2D toy example**: two parameters, a 2D design on a 15x15 grid, and a goal-oriented target that is the Rosenbrock function of `theta`. Saves the utility to `2d2thetarosenbrock.RDa`, then plots it and compares with a nested Monte Carlo reference. Writes `utility2d2theta.pdf` and `utility2d2thetarosenbrockdnmc.pdf`. |
| `2d2thetarosenbrock.RDa` | Saved utility matrix from `2d2theta.R`, so the plots can be remade without rerunning. |
| `KL2D_funcPred_RR_ADBW` | CSV (no extension) of reference nested-Monte-Carlo utility values on the 2D grid (`index, d1, d2, utility`). Read by `2d2theta.R`. |
| `utility2d2theta.pdf`, `utility2d2thetarosenbrockdnmc.pdf` | Output figures of `2d2theta.R`. |
| `sirpaperoriginal.R` | **SIR benchmark from the original GradBED setup.** Reads the prior samples and observation times from `data.json`, runs LF-GO-OED for parameter inference, and saves `utmatrixstochasticsirparaminf.RDa`. |
| `appendix_sir.R` | Variant of the above for the appendix. It produces `appendixsir.pdf` and `sirparaminf.pdf`. |
| `appendixsir.pdf` | Appendix figure. |
| `data.json` | GradBED-format SIR data (prior samples, times `ts`, simulated `ys`), read by `sirpaperoriginal.R` and `appendix_sir.R`. |
| `save_dict.rda` | Saved SIR simulation dictionary written by `stochastic_sir/stochastic_sir_paraminf.R` for GradBED. |

## `stochastic_sir/`: stochastic SIR model (S, I, R compartments)

Original (paper) scripts. Each runs one goal and saves a utility matrix plus a PDF.

| File | What it does |
|---|---|
| `stochastic_sir_paraminf.R` | Goal: **parameter inference** (beta, gamma), LF-GO-OED. Observation is the infected count. Saves `utmatrixstochasticsirparaminf.RDa`. |
| `stochastic_sir_goal_nonlin.R` | Goal: **nonlinear quantity of interest** (beta·S·I at the 2nd time instant). Saves `utmatrixstochasticsir_goal_nonlinbetais2.RDa`, writes `sirgoalnonlinis2.pdf`. |
| `stochastic_sir_goal_recovered.R` | Goal: **recovered count** (sum of R at time instants 3 to 5). Saves `utmatrixstochasticsir_goal_recovered.RDa`, writes `sirgoalrecov.pdf`. |
| `abc_kde_paraminf.R` | The same parameter-inference problem but with **ABC + KDE** instead of RuLSIF, as a baseline. Saves `utmatrixstochasticsirparaminf_infectedonly.RDa`. It then loads `utmatrixstochasticsirparaminf_infectedobservedonly.RDa` (the LF-GO-OED result, included) to plot. |
| `3dstochasticsir.R`, `10dstochasticsir.R` | Multi-point designs: choose 3 (or 10) observation times jointly with **Bayesian optimization** (`rBayesianOptimization`) instead of a grid search. |
| `utmatrixstochasticsir*.RDa` | Saved utility matrices from the scripts above, so the plots can be remade. The two goal scripts also `load("utmatrixstochasticsir.RDa")`, which is not in the repo; it is the saved output of an earlier version, so regenerate it by running `stochastic_sir_paraminf.R` or ignore that plotting block. |
| `sirparaminf.pdf`, `sirgoalnonlinis1.pdf`, `sirgoalnonlinis2.pdf`, `sirgoalrecov.pdf`, `sirparaminfinfectedonly.pdf`, `sirparaminf_infectedonlyabc.pdf` | Output figures of the scripts above. |

## `stochastic_fhn/`: stochastic FitzHugh–Nagumo neuron model

Design variable is the applied current; observations are spike statistics.

| File | What it does |
|---|---|
| `stochastic_fhn_paraminf.R` | Goal: **parameter inference**, LF-GO-OED. Saves `stochasticfhnparaminf.RDa`, writes `fhnparaminf.pdf`. |
| `stochastic_fhn_goal.R` | Goal: **spike rate** as the quantity of interest, LF-GO-OED. Saves `fhnreplicatesgoal.RDa`, writes `fhngoal.pdf`. |
| `fhn_abc_kde.R` | **ABC + KDE** baseline for parameter inference. |
| `3dstochasticfhn.R`, `10dstochasticfhn.R` | Multi-step current designs (3 or 10 pieces) optimised with **Bayesian optimization**. |
| `*.RDa`, `fhn*.pdf` | Saved utilities and figures from the scripts above. |

## `comparison/` folders: LF-GO-OED vs ABC-KDE vs NWJ

Added for the replicate study (10 replicates per method and goal). See [COMPARISON.md](COMPARISON.md) for commands.

| File | What it does |
|---|---|
| `stochastic_fhn/comparison/fhn_common.R` / `stochastic_sir/comparison/sir_common.R` | Shared model, prior, summaries and settings for each model. |
| `fhn_run_abc_methods.R` / `sir_run_abc_methods.R` | Run the three methods (`dre` = LF-GO-OED, `kde`, `nwj`) per replicate and goal, with timings and resumable checkpoints. |
| `fhn_report.R` / `sir_report.R` | Turn the results into CSV tables and comparison PDFs (utility curves, optimal designs, timings). |
