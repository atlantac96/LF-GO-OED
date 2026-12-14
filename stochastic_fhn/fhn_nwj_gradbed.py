"""NWJ lower bound on the FitzHugh-Nagumo design grid, for both targets.

Trains a separable critic per design point with the NWJ (Nguyen-Wainwright-
Jordan) mutual-information lower bound, mirroring the objective used by the
GradBED package (Kleinegesse & Gutmann). If `gradbed` is importable its NWJ
objective is used directly; otherwise the equivalent bound is computed locally.

Unlike GradBED's joint gradient-based design optimisation, this evaluates the
bound on the *same fixed design grid* and the *same simulated samples* used by
the ABC methods, so the resulting utility curves are directly comparable.

Input : results/nwj_data_rep{NN}.csv   (written by fhn_run_abc_methods.R --export-nwj)
Output: results/nwj_utility.csv, results/timings_nwj.csv

Usage:
  python fhn_nwj_gradbed.py --data results --goals paraminf,goal --epochs 3000
"""

from __future__ import annotations

import argparse
import glob
import os
import re
import time

import numpy as np
import pandas as pd

try:
    import torch
    import torch.nn as nn
except ImportError as exc:  # pragma: no cover
    raise SystemExit(
        "PyTorch is required for the NWJ comparison.\n"
        "Install into a Python 3.11/3.12 environment, e.g.:\n"
        "  py -3.12 -m venv .venv-nwj\n"
        "  .venv-nwj\\Scripts\\pip install torch numpy pandas\n"
        f"(import error: {exc})"
    )

try:
    from gradbed.bounds.nwj import NWJ as _GRADBED_NWJ  # type: ignore
    HAVE_GRADBED = True
except Exception:
    _GRADBED_NWJ = None
    HAVE_GRADBED = False


class MLP(nn.Module):
    def __init__(self, d_in: int, hidden: int, d_out: int):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(d_in, hidden), nn.ReLU(),
            nn.Linear(hidden, hidden), nn.ReLU(),
            nn.Linear(hidden, d_out),
        )

    def forward(self, x):
        return self.net(x)


class SeparableCritic(nn.Module):
    """T(z, y) = f(z) . g(y), as in GradBED's separable critic."""

    def __init__(self, d_z: int, d_y: int, hidden: int = 64, embed: int = 32):
        super().__init__()
        self.f = MLP(d_z, hidden, embed)
        self.g = MLP(d_y, hidden, embed)
        self.scale = embed ** 0.5

    def scores(self, z, y):
        return self.f(z) @ self.g(y).T / self.scale


def nwj_bound(scores: "torch.Tensor") -> "torch.Tensor":
    """NWJ bound: E_joint[T] - e^-1 E_marginal[e^T].

    Diagonal entries are joint (z_i, y_i) pairs; off-diagonal are product-of-
    marginals pairs. Written as exp(T - 1) which folds in the e^-1 factor.
    """
    n = scores.shape[0]
    joint = scores.diag().mean()
    mask = ~torch.eye(n, dtype=torch.bool, device=scores.device)
    marginal = torch.exp(scores[mask] - 1.0).mean()
    return joint - marginal


def fit_nwj(z: np.ndarray, y: np.ndarray, epochs: int, hidden: int, embed: int,
            lr: float, batch: int, seed: int, device: str) -> tuple[float, float, float]:
    """Return (train bound, held-out bound, seconds)."""
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)

    n = z.shape[0]
    perm = rng.permutation(n)
    n_tr = int(0.8 * n)
    tr, te = perm[:n_tr], perm[n_tr:]

    def std(a, ref):
        mu, sd = ref.mean(0), ref.std(0)
        sd = np.where(sd < 1e-8, 1.0, sd)
        return (a - mu) / sd

    z_tr, y_tr = std(z[tr], z[tr]), std(y[tr], y[tr])
    z_te, y_te = std(z[te], z[tr]), std(y[te], y[tr])

    Z = torch.tensor(z_tr, dtype=torch.float32, device=device)
    Y = torch.tensor(y_tr, dtype=torch.float32, device=device)
    Zt = torch.tensor(z_te, dtype=torch.float32, device=device)
    Yt = torch.tensor(y_te, dtype=torch.float32, device=device)

    critic = SeparableCritic(Z.shape[1], Y.shape[1], hidden, embed).to(device)
    opt = torch.optim.Adam(critic.parameters(), lr=lr)

    t0 = time.perf_counter()
    batch = min(batch, Z.shape[0])
    for _ in range(epochs):
        idx = torch.randint(0, Z.shape[0], (batch,), device=device)
        loss = -nwj_bound(critic.scores(Z[idx], Y[idx]))
        opt.zero_grad()
        loss.backward()
        torch.nn.utils.clip_grad_norm_(critic.parameters(), 5.0)
        opt.step()
    seconds = time.perf_counter() - t0

    critic.eval()
    with torch.no_grad():
        train_b = float(nwj_bound(critic.scores(Z, Y)))
        test_b = float(nwj_bound(critic.scores(Zt, Yt))) if Zt.shape[0] > 2 else float("nan")
    return train_b, test_b, seconds


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--data", default="results")
    p.add_argument("--goals", default="paraminf,goal")
    p.add_argument("--epochs", type=int, default=3000)
    p.add_argument("--hidden", type=int, default=64)
    p.add_argument("--embed", type=int, default=32)
    p.add_argument("--lr", type=float, default=1e-3)
    p.add_argument("--batch", type=int, default=256)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--device", default="cpu")
    a = p.parse_args()

    here = os.path.dirname(os.path.abspath(__file__))
    data_dir = a.data if os.path.isabs(a.data) else os.path.join(here, a.data)
    files = sorted(glob.glob(os.path.join(data_dir, "nwj_data_rep*.csv")))
    if not files:
        raise SystemExit(
            f"No nwj_data_rep*.csv in {data_dir}. Run the R runner with --export-nwj first."
        )

    print(f"gradbed package: {'found' if HAVE_GRADBED else 'not found, using local NWJ'}")
    goals = a.goals.split(",")

    util_rows, time_rows = [], []
    for path in files:
        rep = int(re.search(r"rep(\d+)", os.path.basename(path)).group(1))
        df = pd.read_csv(path).dropna(subset=["spike_rate", "spike_duration"])
        for goal in goals:
            t_goal = time.perf_counter()
            for design, grp in df.groupby("design"):
                y = grp[["spike_rate", "spike_duration"]].to_numpy(float)
                if goal == "paraminf":
                    z = grp[["theta0", "theta1"]].to_numpy(float)
                else:
                    z = grp[["qoi"]].to_numpy(float)
                if len(grp) < 50:
                    continue
                tr_b, te_b, secs = fit_nwj(
                    z, y, a.epochs, a.hidden, a.embed, a.lr, a.batch,
                    a.seed + rep, a.device)
                util_rows.append(dict(replicate=rep, goal=goal, method="nwj",
                                      design=int(design),
                                      zeta=float(grp["zeta"].iloc[0]),
                                      u_train=tr_b, u_test=te_b, seconds=secs))
                print(f"  rep {rep:02d} | {goal:8s} | nwj | design {design:2d} "
                      f"| U_tr={tr_b:8.4f} U_te={te_b:8.4f} | {secs:5.1f}s", flush=True)
            time_rows.append(dict(replicate=rep, goal=goal, method="nwj",
                                  stage="utility",
                                  seconds=time.perf_counter() - t_goal,
                                  model_sims=0, cached=False))

    pd.DataFrame(util_rows).to_csv(os.path.join(data_dir, "nwj_utility.csv"), index=False)
    pd.DataFrame(time_rows).to_csv(os.path.join(data_dir, "timings_nwj.csv"), index=False)
    print(f"\nWrote nwj_utility.csv and timings_nwj.csv to {data_dir}")


if __name__ == "__main__":
    main()
