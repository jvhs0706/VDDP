#!/usr/bin/env python3
"""LaTeX table: end-to-end latency of the client protocol Pi_cli of VDDLM (appendix).

Rows: number of servers n_ser (blocks) and dimension d. Columns: client compute (secret sharing
with commitments; proof), each server's share check, the verifier, the client's upload, and the
end-to-end latency under each network profile:
    latency = client compute + share check + verifier + one message flight (RTT / 2)
              + 8 * upload / bandwidth
(the client's single submission travels over its uplink). Medians over the repeats.
"""

import argparse
from pathlib import Path

import pandas as pd

from figure_style import PROFILES, transmission_ms

PROFILE_ORDER = ("lan", "wan", "mobile", "constrained-mobile")


def fmt_ms(v: float) -> str:
    return f"{v:.1f}" if v < 100 else f"{v:,.0f}".replace(",", "{,}")


def build(raw: pd.DataFrame, label: str) -> str:
    """Rows: d; columns: n_ser. Each cell lists the latency under every network profile."""
    med = raw.groupby(["n-ser", "dimension"]).median(numeric_only=True)
    n_sers = sorted(med.index.get_level_values(0).unique())
    dims = sorted(med.index.get_level_values(1).unique())
    rows = []
    for d in dims:
        cells = []
        for n in n_sers:
            r = med.loc[(n, d)]
            upload = 1024 * r["upload-size-kb"]
            compute = (r["share-commit-time-ms"] + r["proving-time-ms"]
                       + r["server-share-check-time-ms"] + r["verifying-time-ms"])
            cells.append("/".join(fmt_ms(compute + transmission_ms(upload, 1, p))
                                  for p in PROFILE_ORDER))
        rows.append(f"{int(d)} & " + " & ".join(cells) + r" \\")
    names = "/".join(PROFILES[p][0] for p in PROFILE_ORDER)
    desc = "; ".join(
        f"{PROFILES[p][0]}: {PROFILES[p][1]}\\,ms RTT, "
        + (f"{PROFILES[p][2] / 1e9:g}\\,Gbit/s" if PROFILES[p][2] >= 1e9
           else f"{PROFILES[p][2] / 1e6:g}\\,Mbit/s")
        for p in PROFILE_ORDER)
    heads = " & ".join(rf"\multicolumn{{1}}{{c}}{{$n_\ser = {int(n)}$}}" for n in n_sers)
    body = "\n        ".join(rows)
    return rf"""\begin{{table}}[H]
    \caption{{End-to-end latency (ms) of the client protocol $\Pi_\cli$ of VDDLM for a one-hot input of dimension $d$ shared among $n_\ser$ servers. Each cell lists the latency as {names} ({desc}). Latency is the median over 5 runs of the client's computation (secret-sharing with Pedersen commitments, and proving), each server's share check, and the verifier's check, plus one message flight and the upload time over the client's uplink. The client uploads the commitments and the proof to the verifier, a seed to all servers but one, and the explicit share to the remaining server.}}
    \label{{{label}}}
    \centering
    \autofit{{\begin{{tabular}}{{@{{}}r{"r" * len(n_sers)}@{{}}}}
        \toprule
        $d$ & {heads} \\
        \midrule
        {body}
        \bottomrule
    \end{{tabular}}}}
\end{{table}}
"""


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    root = Path(__file__).resolve().parent.parent
    parser.add_argument("--input", "-i", type=Path, nargs="+",
                        default=[root / "logs" / "client-protocol-benchmark-438197.csv"])
    parser.add_argument("--label", default="tab:client")
    parser.add_argument("--output", "-o", type=Path,
                        default=root / "paper" / "tables" / "client.tex")
    args = parser.parse_args()
    raw = pd.concat([pd.read_csv(p) for p in args.input], ignore_index=True)
    tex = build(raw, args.label)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(tex)
    print(tex)


if __name__ == "__main__":
    main()
