#!/usr/bin/env python3
"""Circuit complexity of discrete Laplace sampling circuits: fair coins per output dimension.

Compares VDDLM (Algorithm 2, with the design epsilon lowered until eps_hat <= eps) against the
statistical-distance-based construction (SDBC) of Wei et al. (CCS 2023), for the same target
Lap_Z(Delta / eps). Grid: rows = sensitivity Delta, columns = kappa with delta = 2^-kappa, x = target epsilon.

Input: a CSV from benchmark_pipeline.sh --analysis-only --cap-epsilon (see --generate). Style
follows the SLDP-interactive line figures.
"""

import argparse
import subprocess
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, MaxNLocator, NullFormatter
import numpy as np
import pandas as pd

from figure_style import EPSILONS, apply_style

ROOT = Path(__file__).resolve().parent.parent
KAPPAS = (64, 128, 192, 256)  # delta = 2^-kappa
SENSITIVITIES = (1, 10, 100)
SERIES = (  # column, label, linestyle, marker, color
    ("coins-per-dim", "Ours", "-", "o", "C0"),
    ("coins-sdbc", "SDBC", "--", "s", "C1"),
)


def sdbc_coins(epsilon, delta, sensitivity):
    """Coins per dimension of Wei et al.'s statistical-distance-based dLap construction."""
    R = np.ceil(-sensitivity / epsilon
                * np.log((delta / 2) * ((1 + np.exp(-epsilon / sensitivity)) / 2)) - 1)
    ell = np.maximum(np.ceil(np.log2(np.maximum(R, 1))), 1)
    return 3 + ell * np.ceil(-np.log2(delta / ell))


def generate(csv: Path, epsilons, deltas, sensitivities) -> None:
    cmd = [str(ROOT / "benchmark_pipeline.sh"),
           "--epsilon", *map(str, epsilons), "--delta", *map(str, deltas),
           "--sensitivity", *map(str, sensitivities),
           "--c", "0.05", "--d", "256", "--n", "4",
           "--analysis-only", "--cap-epsilon", "--release", "--csv", str(csv)]
    subprocess.run(cmd, check=True)


def load(csv: Path) -> pd.DataFrame:
    df = pd.read_csv(csv).rename(columns={
        "parameter-generation-sensitivity": "sensitivity",
        "ideal-epsilon": "epsilon", "ideal-delta": "delta",
        "real-epsilon": "epsilon-hat", "real-delta": "delta-hat",
    })
    if (df["epsilon-hat"] > df["epsilon"] * (1 + 1e-12)).any():
        raise ValueError("Some rows have eps_hat > eps; generate with --cap-epsilon.")
    if (df["delta-hat"] > df["delta"] * (1 + 1e-12)).any():
        raise ValueError("Some rows have delta_hat > delta.")
    df["coins-sdbc"] = sdbc_coins(df["epsilon"], df["delta"], df["sensitivity"])
    return df


def pick(df, column, value):
    return df[np.isclose(df[column], value, rtol=1e-9, atol=0)]


def exponent_label(value: float) -> str:
    return rf"$2^{{{int(round(np.log2(value)))}}}$"


def create_plot(df, epsilons, deltas, sensitivities, output: Path) -> None:
    apply_style()
    fig, axes = plt.subplots(len(sensitivities), len(deltas),
                             figsize=(6.3 * len(deltas), 4.6 * len(sensitivities) + 1.9),
                             sharex=True, sharey="row", squeeze=False)
    for r, sensitivity in enumerate(sensitivities):
        for c, delta in enumerate(deltas):
            ax = axes[r, c]
            block = pick(pick(df, "sensitivity", sensitivity), "delta", delta)
            for column, label, linestyle, marker, color in SERIES:
                values = [pick(block, "epsilon", e)[column].mean() for e in epsilons]
                if np.isnan(values).any():
                    missing = [e for e, v in zip(epsilons, values) if np.isnan(v)]
                    raise ValueError(f"Missing {column} at Delta={sensitivity}, delta={delta:g}, "
                                     f"eps={missing}")
                ax.plot(epsilons, values, label=label, linestyle=linestyle, marker=marker,
                        color=color, linewidth=6, markersize=16, clip_on=False, zorder=3)
            ax.set_xscale("log")
            ax.xaxis.set_major_locator(FixedLocator(epsilons[1::3]))
            ax.xaxis.set_minor_locator(FixedLocator([e for e in epsilons if e not in epsilons[1::3]]))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: exponent_label(v)))
            ax.xaxis.set_minor_formatter(NullFormatter())
            ax.set_ylim(bottom=0, auto=True)
            ax.yaxis.set_major_locator(MaxNLocator(nbins=3, integer=True))
            ax.tick_params(axis="both", labelsize=56)
            ax.tick_params(axis="x", pad=16)
            ax.grid(True, which="both")
            if r == 0:
                ax.set_title(rf"$\kappa={int(round(-np.log2(delta)))}$", fontsize=64)
            if r == len(sensitivities) - 1:
                ax.set_xlabel(r"$\epsilon$", fontsize=64)
            if c == 0:
                ax.set_ylabel(rf"$\Delta={sensitivity}$", fontsize=64)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=len(SERIES), fontsize=60,
               bbox_to_anchor=(0.5, 0.05 / fig.get_figheight()))
    fig.tight_layout(rect=(0.02, 1.7 / fig.get_figheight(), 1, 1), pad=0.4, h_pad=0.4, w_pad=0.4)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, bbox_inches="tight")
    plt.close(fig)


def summarize(df, epsilons, deltas, sensitivities) -> None:
    print("Delta  delta    eps     ours   SDBC   SDBC/ours")
    for s in sensitivities:
        for d in deltas:
            for e in epsilons:
                row = pick(pick(pick(df, "sensitivity", s), "delta", d), "epsilon", e)
                ours, sdbc = row["coins-per-dim"].mean(), row["coins-sdbc"].mean()
                print(f"{s:5g}  {d:7.1e}  {e:6.4g}  {ours:5.0f}  {sdbc:5.0f}  {sdbc / ours:6.2f}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input", type=Path, default=Path(__file__).parent / "data" / "coins-grid-pow2.csv")
    parser.add_argument("--generate", action="store_true",
                        help="(Re)compute --input with benchmark_pipeline.sh first")
    parser.add_argument("--epsilons", type=float, nargs="+", default=list(EPSILONS))
    parser.add_argument("--kappas", type=int, nargs="+", default=list(KAPPAS),
                        help="columns: delta = 2^-kappa")
    parser.add_argument("--sensitivities", type=int, nargs="+", default=list(SENSITIVITIES))
    parser.add_argument("--output", "-o", type=Path,
                        default=Path(__file__).parent / "plots" / "complexity_comparison.pdf")
    args = parser.parse_args()
    args.deltas = [2.0 ** -k for k in args.kappas]
    if args.generate:
        generate(args.input, args.epsilons, args.deltas, args.sensitivities)
    df = load(args.input)
    create_plot(df, args.epsilons, args.deltas, args.sensitivities, args.output)
    summarize(df, args.epsilons, args.deltas, args.sensitivities)
    print(f"Plot saved to: {args.output}")


if __name__ == "__main__":
    main()
