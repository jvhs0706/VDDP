#!/usr/bin/env python3
"""Privacy-utility of VDDLM: exact L1 and L2 errors relative to the ideal DLM at the same eps_hat.

For each target eps (Delta = 1, delta = 1e-10, c = 0.05), the parameters (nu, tau) are
recomputed with select_params at the recorded design epsilon (deterministic), and the realized
eps_hat is taken from the coin grid (Theorem 4.1). The exact noise distribution of one server is
X_+ - X_-, with X_c = sum_i 2^i B_{c,i} and independent B_{c,i} ~ Bernoulli(tau_i / 2^nu_i); the
noise aggregated over n_ser servers is its n_ser-fold convolution. The ideal reference is the sum
of n_ser independent Lap_Z(1 / eps_hat) variables (the DLM with the same realized privacy).
For aggregate noise Z, L1 = E[|Z|] and L2 = sqrt(E[Z^2]).
"""

import argparse
import subprocess
import tomllib
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd

from figure_style import EPSILONS

ROOT = Path(__file__).resolve().parent.parent
N_SERS = (4, 16, 64, 256)


def parameters(design_eps: float, delta: float, c: float, sens: int):
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "p.toml"
        subprocess.run([str(ROOT / "target/release/select_params"), "--epsilon", repr(float(design_eps)),
                        "--delta", repr(float(delta)), "--c", repr(float(c)), "--sensitivity", str(sens),
                        "--d", "1", "--n", "1", "--out", str(out)], check=True, capture_output=True)
        p = tomllib.loads(out.read_text())
    return p["nu_i"], p["tau_i"]


def one_sided_pmf(nu, tau) -> np.ndarray:
    """PMF of X = sum_i 2^i B_i on {0, ..., 2^gamma - 1}."""
    probs = [t / 2 ** n for n, t in zip(nu, tau)]
    x = np.arange(2 ** len(probs))
    pmf = np.ones(len(x))
    for i, p in enumerate(probs):
        pmf *= np.where((x >> i) & 1, p, 1 - p)
    return pmf


def convolve_power(pmf: np.ndarray, n: int) -> np.ndarray:
    length = n * (len(pmf) - 1) + 1
    size = 1 << int(np.ceil(np.log2(length)))
    out = np.fft.irfft(np.fft.rfft(pmf, size) ** n, size)[:length]
    return np.clip(out, 0, None)


def aggregate_errors(pmf: np.ndarray, offset: int, n: int):
    """L1 and L2 of the sum of n independent, identically distributed zero-mean noises."""
    aggregate = convolve_power(pmf, n)
    l1 = np.abs(np.arange(len(aggregate)) - n * offset) @ aggregate
    # Variances add. Using the single-server PMF avoids amplifying FFT roundoff in the tails.
    z = np.arange(len(pmf), dtype=float) - offset
    l2 = np.sqrt(n * ((z ** 2) @ pmf))
    return float(l1), float(l2)


def excess(nu, tau, eps_hat: float, n: int):
    one = one_sided_pmf(nu, tau)
    noise = np.convolve(one, one[::-1])             # X_+ - X_-
    ours = aggregate_errors(noise, len(one) - 1, n)
    k = int(np.ceil(80 / eps_hat)) + len(one)       # DLM tail mass beyond k is < e^-80
    z = np.arange(-k, k + 1)
    dlm = np.exp(-eps_hat * np.abs(z))
    dlm /= dlm.sum()
    ideal = aggregate_errors(dlm, k, n)
    return [100 * (a / b - 1) for a, b in zip(ours, ideal)]


def compute(grid: Path, delta: float, sens: int) -> pd.DataFrame:
    g = pd.read_csv(grid)
    g = g[np.isclose(g["ideal-delta"], delta, rtol=1e-9, atol=0)
          & (g["parameter-generation-sensitivity"] == sens)].sort_values("ideal-epsilon")
    g = g[[any(np.isclose(e, x) for x in EPSILONS) for e in g["ideal-epsilon"]]]
    rows = []
    for _, r in g.iterrows():
        nu, tau = parameters(r["design-epsilon"], delta, r["parameter-generation-c"], sens)
        if 2 * sum(nu) != r["coins-per-dim"]:
            raise ValueError("parameters do not match the coin grid")
        for n in N_SERS:
            l1, l2 = excess(nu, tau, r["real-epsilon"], n)
            rows.append(dict(eps=r["ideal-epsilon"], eps_hat=r["real-epsilon"], n_ser=n, l1=l1, l2=l2))
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--grid", type=Path, default=Path(__file__).parent / "data" / "coins-grid.csv")
    parser.add_argument("--delta", type=float, default=1e-10)
    parser.add_argument("--sensitivity", type=int, default=1)
    parser.add_argument("--csv", type=Path, default=Path(__file__).parent / "data" / "utility-excess.csv")
    args = parser.parse_args()
    df = compute(args.grid, args.delta, args.sensitivity)
    df.to_csv(args.csv, index=False)
    print(df.pivot_table(index=["eps", "eps_hat"], columns="n_ser", values=["l1", "l2"]).round(3))


if __name__ == "__main__":
    main()
