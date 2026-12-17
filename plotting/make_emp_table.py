#!/usr/bin/env python3
"""LaTeX table: prover time of our sampler vs Noisette on the emp-zk (QuickSilver) backend.

Rows are epsilon, column groups are the sensitivity Delta, with ours and Noisette side by side
(the better value in bold). Values are the median prover total time (setup + online) over the
repeats at one dimension d, for the same target distribution Lap_Z(Delta / eps), delta = 1e-10.
Total time is used because emp-zk generates correlations in batches: online time alone depends on
which sampler first exhausts the batch generated during setup.
"""

import argparse
from pathlib import Path

import numpy as np

from emp_results import DEFAULT_INPUTS, load
from figure_style import EPSILONS, epsilon_label


def fmt(s: float) -> str:
    return f"{s:.2f}" if s < 10 else f"{s:.1f}"


def build(d: int, label: str, metric: str = "total") -> str:
    sens = sorted(DEFAULT_INPUTS)
    med = {}
    for s in sens:
        for name, path in zip(("ours", "noisette"), DEFAULT_INPUTS[s]):
            df = load(path)
            df = df[df["d"] == d]
            if df.empty:
                raise ValueError(f"no d={d} in {path}")
            med[(s, name)] = df.groupby("eps")[metric].median()
    lines = []
    for e in EPSILONS:
        cells = []
        for s in sens:
            pick = lambda series: series[[k for k in series.index if np.isclose(k, e)][0]]
            o, n = pick(med[(s, "ours")]), pick(med[(s, "noisette")])
            a, b = fmt(o), fmt(n)
            if o < n:
                a = rf"\textbf{{{a}}}"
            elif n < o:
                b = rf"\textbf{{{b}}}"
            cells.append(f"{a} & {b}")
        lines.append(f"${epsilon_label(e)}$ & " + " & ".join(cells) + r" \\")
    heads = " & ".join(rf"\multicolumn{{2}}{{c}}{{$\Delta = {s}$}}" for s in sens)
    rules = " ".join(rf"\cmidrule(lr){{{2 + 2 * k}-{3 + 2 * k}}}" for k in range(len(sens)))
    sub = " & ".join(["Ours & Noisette"] * len(sens))
    body = (chr(10) + "        ").join(lines)
    return rf"""\begin{{table}}[!htbp]
    \caption{{Prover time (s, setup and online) of our sampling circuit and Noisette~\cite{{DBLP:journals/iacr/PangGLXSZW26}} on the \texttt{{emp-zk}} (QuickSilver) backend used in~\cite{{DBLP:journals/iacr/PangGLXSZW26}}, for $d = {d}$ samples from $\sf{{Lap}}_\Z\left(\frac{{\Delta}}{{\epsilon}}\right)$ with $\delta = 10^{{-10}}$. Medians over 5 runs; the better value in each pair is in bold.}}
    \label{{{label}}}
    \centering
    \small
    \begin{{tabular}}{{@{{}}l{"rr" * len(sens)}@{{}}}}
        \toprule
        & {heads} \\
        {rules}
        $\epsilon$ & {sub} \\
        \midrule
        {body}
        \bottomrule
    \end{{tabular}}
\end{{table}}
"""


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--d", type=int, default=4096)
    parser.add_argument("--label", default="tab:emp_vs_noisette")
    parser.add_argument("--output", "-o", type=Path,
                        default=Path(__file__).resolve().parent.parent / "paper" / "tables"
                        / "emp_vs_noisette.tex")
    args = parser.parse_args()
    tex = build(args.d, args.label)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(tex)
    print(tex)


if __name__ == "__main__":
    main()
