#!/usr/bin/env python3
"""LaTeX table: privacy-utility of VDDLM (Delta = 1), for Appendix E (Additional Experiments).

Rows: target epsilon. Columns: realized eps_hat (Theorem 4.1), then one column per number of servers
n_ser, each cell listing the excess L1/L2 errors (%) of VDDLM over the ideal DLM with
privacy budget eps_hat.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from figure_style import EPSILONS, epsilon_label


def build(df: pd.DataFrame, label: str) -> str:
    """Rows: target epsilon; columns: eps_hat and one column per n_ser, each cell L1/L2 excess."""
    n_sers = sorted(df["n_ser"].unique())
    rows = []
    for e in EPSILONS:
        r = df[np.isclose(df["eps"], e)]
        if r.empty:
            raise ValueError(f"missing epsilon {e}")
        cells = []
        for n in n_sers:
            c = r[r["n_ser"] == n].iloc[0]
            cells.append(f"{c['l1']:.1f}/{c['l2']:.1f}")
        rows.append(rf"${epsilon_label(e, latex=True)}$ & {r['eps_hat'].iloc[0]:.4f} & " + " & ".join(cells) + r" \\" + ("[2pt]" if e < 1 else ""))
    body = "\n        ".join(rows)
    heads = " & ".join(rf"$n_\ser = {int(n)}$" for n in n_sers)
    return rf"""\begin{{table}}[H]
    \caption{{Privacy--utility trade-off of VDDLM for the counting query ($\Delta = 1$, $\delta = 10^{{-10}}$): target privacy budget $\epsilon$, realized privacy budget $\hat{{\epsilon}}$ (Theorem~\ref{{thm:vddlm-dp}}), and the excess $L_1$/$L_2$ errors (\%) of the noise aggregated from $n_\ser$ servers relative to the ideal DLM with the same privacy budget $\hat{{\epsilon}}$, computed exactly from the implemented noise distribution.}}
    \label{{{label}}}
    \centering
    \autofit{{\begin{{tabular}}{{@{{}}lr{"r" * len(n_sers)}@{{}}}}
        \toprule
        $\epsilon$ & $\hat{{\epsilon}}$ & {heads} \\
        \midrule
        {body}
        \bottomrule
    \end{{tabular}}}}
\end{{table}}
"""


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    here = Path(__file__).resolve().parent
    parser.add_argument("--input", "-i", type=Path, default=here / "data" / "utility-excess.csv")
    parser.add_argument("--label", default="tab:utility")
    parser.add_argument("--output", "-o", type=Path,
                        default=here.parent / "paper" / "tables" / "utility.tex")
    args = parser.parse_args()
    tex = build(pd.read_csv(args.input), args.label)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(tex)
    print(tex)


if __name__ == "__main__":
    main()
