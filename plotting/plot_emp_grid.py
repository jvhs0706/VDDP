#!/usr/bin/env python3
"""Prover time of our sampling circuit vs Noisette on the emp-zk (QuickSilver) backend.

Grid: rows = sensitivity Delta, columns = number of samples d, x = epsilon, y = median prover time
(setup and online, wall clock) over the repeats. Both samplers target Lap_Z(Delta / eps) at
delta = 1e-10, and ours is calibrated so that eps_hat <= eps. Total time is used because emp-zk
generates correlations in batches, so online time alone depends on which sampler first exhausts
the batch generated during setup. Style follows complexity-anal.py (Figure 2).
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, MaxNLocator, NullFormatter
import numpy as np

from emp_results import DEFAULT_INPUTS, load
from figure_style import EPSILONS, apply_style

DIMS = (2 ** 6, 2 ** 10, 2 ** 14, 2 ** 18)
SERIES = (  # key, label, linestyle, marker, color
    ("ours", "Ours", "-", "o", "C0"),
    ("noisette", "Noisette", "--", "s", "C1"),
)


def exponent_label(value: float) -> str:
    return rf"$2^{{{int(round(np.log2(value)))}}}$"


def create_plot(dims, output: Path) -> None:
    apply_style()
    sens = sorted(DEFAULT_INPUTS)
    data = {(s, key): load(path).groupby(["d", "eps"])["total"].median()
            for s in sens for key, path in zip(("ours", "noisette"), DEFAULT_INPUTS[s])}
    fig, axes = plt.subplots(len(sens), len(dims),
                             figsize=(6.3 * len(dims), 4.6 * len(sens) + 1.9),
                             sharex=True, sharey="col", squeeze=False)
    for r, s in enumerate(sens):
        for c, d in enumerate(dims):
            ax = axes[r, c]
            for key, label, linestyle, marker, color in SERIES:
                series = data[(s, key)].loc[d]
                values = [series[[k for k in series.index if np.isclose(k, e)][0]] for e in EPSILONS]
                ax.plot(EPSILONS, values, label=label, linestyle=linestyle, marker=marker,
                        color=color, linewidth=6, markersize=16, clip_on=False, zorder=3)
            ax.set_xscale("log")
            ax.xaxis.set_major_locator(FixedLocator(EPSILONS[1::3]))
            ax.xaxis.set_minor_locator(FixedLocator([e for e in EPSILONS if e not in EPSILONS[1::3]]))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: exponent_label(v)))
            ax.xaxis.set_minor_formatter(NullFormatter())
            ax.set_ylim(bottom=0, auto=True)
            ax.yaxis.set_major_locator(MaxNLocator(nbins=3, integer=True))
            ax.tick_params(axis="both", labelsize=56)
            ax.tick_params(axis="x", pad=16)
            ax.grid(True, which="both")
            if r == 0:
                ax.set_title(rf"$d={exponent_label(d)[1:-1]}$", fontsize=64)
            if r == len(sens) - 1:
                ax.set_xlabel(r"$\epsilon$", fontsize=64)
            if c == 0:
                ax.set_ylabel(rf"$\Delta={s}$", fontsize=64)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=len(SERIES), fontsize=60,
               bbox_to_anchor=(0.5, 0.05 / fig.get_figheight()))
    fig.tight_layout(rect=(0.02, 1.7 / fig.get_figheight(), 1, 1), pad=0.4, h_pad=0.4, w_pad=0.4)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dims", type=int, nargs="+", default=list(DIMS))
    parser.add_argument("--output", "-o", type=Path,
                        default=Path(__file__).parent / "plots" / "emp-grid.pdf")
    args = parser.parse_args()
    create_plot(args.dims, args.output)
    print(f"Plot saved to: {args.output}")


if __name__ == "__main__":
    main()
