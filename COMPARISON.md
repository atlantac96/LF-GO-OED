# Method comparison: LF-GO-OED vs ABC-KDE vs GradBED NWJ

Replicate studies behind the replicate tables and figures (ten runs per method and goal).

| Model | Goals | Folder |
|---|---|---|
| Stochastic FHN | `paraminf`, `goal` (spike rate) | `stochastic_fhn/comparison` |
| Stochastic SIR | `paraminf`, `nonlin`, `recovered` | `stochastic_sir/comparison` |

Methods: `dre` (LF-GO-OED, ABC + RuLSIF density ratio), `kde` (ABC + KDE), `nwj` (GradBED NWJ lower bound, base-R critic).

## Requirements

R >= 4.2 with `abc`, `densratio`, `ks`, `truncnorm`, `doParallel`, `foreach`, `ggplot2`.
No Python is needed.

## Quick test (a few minutes)

```bash
cd stochastic_fhn/comparison
Rscript fhn_run_abc_methods.R --reps=1 --n=400 --designs=4 --cores=2 --nwj-epochs=2 --out=smoke
Rscript fhn_report.R --out=smoke

cd ../../stochastic_sir/comparison
Rscript sir_run_abc_methods.R --reps=1 --n=300 --abc=rejection --max-abc-targets=10 \
        --cores=2 --nwj-epochs=2 --out=smoke
Rscript sir_report.R --out=smoke
```

Smoke settings only check that the pipeline runs; their utilities are not meaningful.

## Full run

```bash
cd stochastic_fhn/comparison
Rscript fhn_run_abc_methods.R --reps=10 --n=1000 --designs=30 --grid=50 --tol=0.05 \
        --methods=dre,kde,nwj --goals=paraminf,goal --out=results
Rscript fhn_report.R --out=results

cd ../../stochastic_sir/comparison
Rscript sir_run_abc_methods.R --reps=10 --n=1000 --tol=0.2 --max-abc-targets=100 \
        --methods=dre,kde,nwj --goals=paraminf,nonlin,recovered --out=results_3method
Rscript sir_report.R --out=results_3method
```

Runs write one resumable checkpoint per (replicate, goal, method), so an interrupted run
continues where it stopped. Delete the checkpoints to recompute.

Outputs in the results folder: `utility_long.csv`, `utility_summary.csv`,
`variability_summary.csv`, `timing_summary.csv`, `timings_r.csv`, and the comparison PDFs.
Utility-estimation times are per replicate and exclude the shared simulation/ABC stages.
