#!/usr/bin/env python3
"""LaTeX table: per-server end-to-end latency of the server protocol, VDDLM (ours) vs VDBM.

One block per network profile; rows are epsilon, columns are the dimension d, with ours and VDBM
side by side and the better value in bold.
Inputs are the unified cost CSVs from to_protocol_costs.py (medians over repeats). Latency uses
the same network model as every other comparison (figure_style.transmission_ms). VDBM values
extrapolated from calibrated per-coin costs are marked with a dagger.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from figure_style import EPSILONS, PROFILES, epsilon_label, transmission_ms



def fmt_seconds(ms: float) -> str:
    s = ms / 1000
    if s < 10:
        return f"{s:.2f}"
    if s < 100:
        return f"{s:.1f}"
    return f"{s:,.0f}".replace(",", "{,}")


def fmt_bytes(b: float) -> str:
    for unit, scale in (("GB", 2 ** 30), ("MB", 2 ** 20), ("KB", 2 ** 10)):
        if b >= scale:
            v = b / scale
            return (f"{v:.0f}" if v >= 100 else f"{v:.1f}") + r"\," + unit
    return f"{b:.0f}\\,B"


def pair(ours: float, vdbm: float, fmt, dagger: bool) -> str:
    a, b = fmt(ours), fmt(vdbm) + (r"$^\dagger$" if dagger else "")
    if ours < vdbm:
        a = rf"\textbf{{{a}}}"
    elif vdbm < ours:
        b = rf"\textbf{{{b}}}"
    return f"{a} & {b}"


DIMS = (16, 64, 256, 1024, 4096)


def profile_desc(p: str) -> str:
    bw = PROFILES[p][2]
    bw = f"{bw / 1e9:g}\\,Gbit/s" if bw >= 1e9 else f"{bw / 1e6:g}\\,Mbit/s"
    return f"{PROFILES[p][0]}: {PROFILES[p][1]}\\,ms RTT, {bw}"


def build(data: pd.DataFrame, dims, profiles, label: str) -> str:
    """Rows: epsilon; columns: d, with ours and VDBM. Each cell lists the latency under every
    network profile, separated by '/'; within each profile, the better value is bold."""
    med = data.groupby(["epsilon", "protocol", "d"]).median(numeric_only=True)
    est = data.groupby(["epsilon", "protocol", "d"])["estimated"].any()
    eps_keys = {e: [k for k in med.index.get_level_values(0).unique() if np.isclose(k, e)]
                for e in EPSILONS}
    if any(not v for v in eps_keys.values()):
        raise ValueError("missing epsilon")
    rows = []
    for e in EPSILONS:
        k = eps_keys[e][0]
        cells = []
        for d in dims:
            o, v = med.loc[(k, "vddlm", d)], med.loc[(k, "vdbm", d)]
            ours, vdbm = [], []
            for p in profiles:
                lat = lambda r: (r["prover-time-ms"] + r["verifier-time-ms"]
                                 + transmission_ms(r["upload-bytes"], r["messages"], p))
                a, b = fmt_seconds(lat(o)), fmt_seconds(lat(v))
                if lat(o) < lat(v):
                    a = rf"\textbf{{{a}}}"
                elif lat(v) < lat(o):
                    b = rf"\textbf{{{b}}}"
                ours.append(a)
                vdbm.append(b)
            dag = r"$^\dagger$" if bool(est.loc[(k, "vdbm", d)]) else ""
            cells.append("/".join(ours) + " & " + "/".join(vdbm) + dag)
        rows.append(f"${epsilon_label(e, latex=True)}$ & " + " & ".join(cells) + r" \\" + ("[2pt]" if e < 1 else ""))
    heads = " & ".join(rf"\multicolumn{{2}}{{c}}{{$d = {d}$}}" for d in dims)
    rules = " ".join(rf"\cmidrule(lr){{{2 + 2 * k}-{3 + 2 * k}}}" for k in range(len(dims)))
    sub = " & ".join(["Ours & VDBM"] * len(dims))
    names = "/".join(PROFILES[p][0] for p in profiles)
    descs = "; ".join(profile_desc(p) for p in profiles)
    body = "\n        ".join(rows)
    return rf"""\begin{{table*}}[!htbp]
    \caption{{End-to-end latency (s) of the server protocol $\Pi_\ser$ per server for the counting query with $\delta = 10^{{-10}}$: VDDLM (ours) versus VDBM~\cite{{DBLP:conf/ccs/BiswasC23}}. Each cell lists the latency as {names} ({descs}). Latency is the median prover and verifier time over 5 runs plus the transmission time of the server's messages (three message flights and the data sent by the server). For each network profile, the better value of each pair is in bold. $^\dagger$Extrapolated from calibrated per-coin costs.}}
    \label{{{label}}}
    \centering
    \autofit{{\begin{{tabular}}{{@{{}}l{"rr" * len(dims)}@{{}}}}
        \toprule
        & {heads} \\
        {rules}
        $\epsilon$ & {sub} \\
        \midrule
        {body}
        \bottomrule
    \end{{tabular}}}}
\end{{table*}}
"""


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    here = Path(__file__).parent
    parser.add_argument("--input", "-i", type=Path, nargs="+",
                        default=[here / "data/server-vddlm.csv", here / "data/server-vdbm.csv"])
    parser.add_argument("--dims", type=int, nargs="+", default=list(DIMS))
    parser.add_argument("--profiles", nargs="+", default=["lan", "wan"], choices=list(PROFILES))
    parser.add_argument("--label", default="tab:server_vs_vdbm")
    parser.add_argument("--output", "-o", type=Path,
                        default=here.parent / "paper" / "tables" / "server_vs_vdbm.tex")
    args = parser.parse_args()
    data = pd.concat([pd.read_csv(p) for p in args.input], ignore_index=True)
    if "estimated" not in data:
        data["estimated"] = False
    data["estimated"] = data["estimated"].fillna(False).astype(bool)
    tex = build(data, args.dims, args.profiles, args.label)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(tex)
    print(tex)


if __name__ == "__main__":
    main()
