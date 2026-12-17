#!/usr/bin/env python3
"""Re-check the privacy accounting of a coin grid in exact / high-precision arithmetic.

For every row of a CSV from benchmark_pipeline.sh --analysis-only --cap-epsilon, rerun
select_params at the recorded design epsilon (deterministic), then recompute from the exact
p_hat_i = tau_i / 2^nu_i:
  * delta_hat = prod_{i >= ceil(log2 Delta)} p_hat_i, as an exact rational;
  * eps_hat = Delta * max_i a_i with a_i = -logit(p_hat_i) + sum_{j < i} logit(p_hat_j)
    (Theorem 4.1), with 100 significant digits.
Checks eps_hat <= eps and delta_hat <= delta exactly, and reports the largest relative error of
the f64 values printed by evaluate_params.
"""

import argparse
import subprocess
import tempfile
import tomllib
from fractions import Fraction
from pathlib import Path

import mpmath
import pandas as pd

mpmath.mp.dps = 100
ROOT = Path(__file__).resolve().parent.parent


def exact_accounting(nu, tau, sensitivity):
    p = [Fraction(t, 2 ** n) for n, t in zip(nu, tau)]
    start = (sensitivity - 1).bit_length()  # ceil(log2 Delta)
    delta_hat = Fraction(1)
    for q in p[start:]:
        delta_hat *= q
    prefix, a_max = mpmath.mpf(0), None
    for q in p:
        lg = mpmath.log(mpmath.mpf(q.numerator) / mpmath.mpf(q.denominator - q.numerator))
        a = -lg + prefix
        a_max = a if a_max is None else max(a_max, a)
        prefix += lg
    return sensitivity * a_max, delta_hat


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("csv", type=Path)
    args = parser.parse_args()
    df = pd.read_csv(args.csv)
    worst_eps_rel = worst_delta_rel = 0.0
    failures = 0
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "p.toml"
        for _, row in df.iterrows():
            s = int(row["parameter-generation-sensitivity"])
            subprocess.run([str(ROOT / "target/release/select_params"),
                            "--epsilon", repr(float(row["design-epsilon"])),
                            "--delta", repr(float(row["ideal-delta"])), "--c",
                            repr(float(row["parameter-generation-c"])), "--sensitivity", str(s),
                            "--d", "1", "--n", "1", "--out", str(out)],
                           check=True, capture_output=True)
            p = tomllib.loads(out.read_text())
            eps_hat, delta_hat = exact_accounting(p["nu_i"], p["tau_i"], s)
            coins = 2 * sum(p["nu_i"])
            eps, delta = Fraction(float(row["ideal-epsilon"])), Fraction(float(row["ideal-delta"]))
            ok = (coins == row["coins-per-dim"] and eps_hat <= mpmath.mpf(eps.numerator) / eps.denominator
                  and delta_hat <= delta)
            if not ok:
                failures += 1
                print("FAIL", dict(row), coins, eps_hat, float(delta_hat))
            worst_eps_rel = max(worst_eps_rel,
                                float(abs(eps_hat - row["real-epsilon"]) / eps_hat))
            worst_delta_rel = max(worst_delta_rel,
                                  abs(float(delta_hat) - row["real-delta"]) / float(delta_hat))
            margin = float(eps_hat) / float(row["ideal-epsilon"])
            print(f"Delta={s:<3} delta={float(row['ideal-delta']):.3e} eps={row['ideal-epsilon']:<8g} "
                  f"coins={coins:<5} eps_hat/eps={margin:.4f} "
                  f"log2(delta_hat)={float(mpmath.log(delta_hat.numerator, 2) - mpmath.log(delta_hat.denominator, 2)):8.2f}")
    print(f"rows={len(df)} failures={failures} "
          f"max rel. error of f64 eps_hat={worst_eps_rel:.2e}, delta_hat={worst_delta_rel:.2e}")


if __name__ == "__main__":
    main()
