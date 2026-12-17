#!/usr/bin/env python3
"""Convert raw benchmark CSVs into the unified protocol-cost schema (figure_style.COST_COLUMNS).

Each system's raw output is mapped to per-party compute times, total bytes on the wire, and the
number of one-way message flights, so that every protocol is charged with the same network model
in make_server_table.py.

Supported --format values:
  vddlm-server  benchmark_pipeline.sh CSV (ours, server protocol)
  vddlm-client  benchmark-client-protocol.sh CSV (ours, client protocol)
  vdbm-server   baseline/results/vdbm/vdbm-<job>-rep<k>.csv (VDBM harness, server protocol); pass
                one --input per repeat file

Server protocols are charged three one-way message flights for both systems:
  ours: server commits to its coins -> verifier sends fresh randomness -> server sends y + proof;
  VDBM: server commits to its coins -> coin toss -> server sends outputs + sigma-proof responses.
"""

import argparse
from pathlib import Path

import pandas as pd

from figure_style import COST_COLUMNS


SERVER_MESSAGES = 3


def vddlm_server(raw: pd.DataFrame, n_ser: int, n_clients=None) -> pd.DataFrame:
    if n_clients is not None:
        raw = raw[raw["number-of-clients-n"] == n_clients]
    out = pd.DataFrame({
        "role": "server",
        "protocol": "vddlm",
        "d": raw["number-of-bins-d"],
        "epsilon": raw["ideal-epsilon"],
        "delta": raw["ideal-delta"],
        "n-ser": n_ser,
        "repeat": raw.groupby(["number-of-bins-d", "ideal-epsilon", "ideal-delta",
                               "number-of-clients-n"]).cumcount() + 1,
        "client-time-ms": 0.0,
        "prover-time-ms": raw["proving-time-ms"],
        "share-check-time-ms": 0.0,
        "verifier-time-ms": raw["verifying-time-ms"],
        "upload-bytes": 1024 * (raw["output-size-kb"] + raw["proof-size-kb"]),
        "messages": SERVER_MESSAGES,
        "estimated": False,
    })
    return out


def vdbm_server(raws) -> pd.DataFrame:
    frames = []
    for repeat, raw in enumerate(raws, start=1):
        frames.append(pd.DataFrame({
            "role": "server",
            "protocol": "vdbm",
            "d": raw["dim"],
            "epsilon": raw["eps"],
            "delta": raw["delta"],
            "n-ser": raw["nser"],
            "repeat": repeat,
            "client-time-ms": 0.0,
            "prover-time-ms": 1000 * raw["prover_s"],
            "share-check-time-ms": 0.0,
            "verifier-time-ms": 1000 * raw["verifier_per_server_s"],
            "upload-bytes": 1024 * raw["comm_server_kb"],
            "messages": SERVER_MESSAGES,
            "estimated": raw["mode"] != "measured",
        }))
    return pd.concat(frames, ignore_index=True)


def vddlm_client(raw: pd.DataFrame) -> pd.DataFrame:
    # One non-interactive submission: commitments + proof to the verifier, seeds/share to the
    # servers, all over the client's uplink. Client cost does not depend on epsilon/delta.
    return pd.DataFrame({
        "role": "client",
        "protocol": "vddlm",
        "d": raw["dimension"],
        "epsilon": float("nan"),
        "delta": float("nan"),
        "n-ser": raw["n-ser"],
        "repeat": raw["repeat"],
        "client-time-ms": raw["share-commit-time-ms"],
        "prover-time-ms": raw["proving-time-ms"],
        "share-check-time-ms": raw["server-share-check-time-ms"],
        "verifier-time-ms": raw["verifying-time-ms"],
        "upload-bytes": 1024 * raw["upload-size-kb"],
        "messages": 1,
    })


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--format", required=True,
                        choices=["vddlm-server", "vddlm-client", "vdbm-server"])
    parser.add_argument("--input", "-i", required=True, type=Path, nargs="+")
    parser.add_argument("--output", "-o", required=True, type=Path)
    parser.add_argument("--n-ser", type=int, default=2,
                        help="number of servers (server-format inputs do not record it)")
    parser.add_argument("--n-clients", type=int,
                        help="vddlm-server: keep only rows with this number-of-clients-n")
    args = parser.parse_args()

    raws = [pd.read_csv(path) for path in args.input]
    if args.format == "vdbm-server":
        out = vdbm_server(raws)
    else:
        raw = pd.concat(raws, ignore_index=True)
        if args.format == "vddlm-server":
            out = vddlm_server(raw, args.n_ser, args.n_clients)
        else:
            out = vddlm_client(raw)
    extra = ["estimated"] if "estimated" in out else []
    out = out[list(COST_COLUMNS) + extra]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, index=False)
    print(f"Wrote {len(out)} rows to {args.output}")


if __name__ == "__main__":
    main()
