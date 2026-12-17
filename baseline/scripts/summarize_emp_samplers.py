#!/usr/bin/env python3
"""Flatten bench_emp_samplers.py JSONL into a CSV (one row per run) and add
analytic gate/lookup counts and modeled LAN / WAN latencies:

    latency = T_compute + rounds * RTT + bytes * 8 / bandwidth
"""
import argparse
import csv
import json
import sys

PROFILES = {"lan": (1e-3, 1e9), "wan": (20e-3, 20e6)}
ROUNDS = {"setup": 12, "online": 2}


def counts(N, R, n, v, w):
    commit_bits = N * (n + 1) + N * (2 * (n + 1) + v + 1) + (N + R) * (2 * (n + 1) + v + 1) + N * w
    ands = N * (2 * n + 2 * v + 5) - 1 + N * (w - 1)
    f2k = 2 * N + R - 3
    return commit_bits, ands, f2k


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("jsonl", nargs="+")
    ap.add_argument("--out", default="-")
    a = ap.parse_args()
    rows = []
    for path in a.jsonl:
        for line in open(path):
            r = json.loads(line)
            if "prover" not in r or "total" not in r["prover"]:
                continue
            p, v = r["prover"], r["verifier"]
            cb, ands, f2k = counts(r["d"], r["rows"], r["n_bits"], p["val_sz"], p["width"])
            row = dict(d=r["d"], eps=r["eps"], delta=r["delta"], M=r["M"], rows=r["rows"],
                       n_bits=r["n_bits"], val_sz=p["val_sz"], threads=r["threads"],
                       rtt_ms=r.get("rtt_ms", 0), mbps=r.get("mbps", 0),
                       proxy=r.get("proxy", False), warm=r.get("warm", False),
                       ok=int(r["rc_prover"] == 0 and r["rc_verifier"] == 0 and not v["cheated"]),
                       and_gates=p["and_gates_sample"] + p["and_gates_add_reveal"],
                       and_gates_model=ands, f2k_muls=p["f2k_lookup_muls"], f2k_model=f2k,
                       commit_bits_model=cb, pi_rand_rounds=p["pi_rand_rounds"])
            for ph in ("setup", "online", "finalize", "total"):
                for who, x in (("P", p), ("V", v)):
                    row[f"{who}_{ph}_wall_s"] = x[ph]["wall_s"]
                    row[f"{who}_{ph}_cpu_s"] = x[ph]["cpu_s"]
                row[f"{ph}_P2V_B"] = p[ph]["sent_B"]
                row[f"{ph}_V2P_B"] = v[ph]["sent_B"]
                row[f"{ph}_turns_V"] = v[ph]["turns_ch0"]
            row["P_proc_wall_s"] = p["proc"].get("wall")
            row["P_proc_cpu_s"] = p["proc"].get("user", 0) + p["proc"].get("sys", 0)
            row["V_proc_wall_s"] = v["proc"].get("wall")
            row["V_proc_cpu_s"] = v["proc"].get("user", 0) + v["proc"].get("sys", 0)
            if not row["proxy"]:
                for prof, (rtt, bw) in PROFILES.items():
                    for ph in ("setup", "online"):
                        comp = (max(row["P_setup_wall_s"], row["V_setup_wall_s"]) if ph == "setup"
                                else row["V_online_wall_s"] + row["V_finalize_wall_s"])
                        byt = row[f"{ph}_P2V_B"] + row[f"{ph}_V2P_B"] + (
                            row["finalize_P2V_B"] + row["finalize_V2P_B"] if ph == "online" else 0)
                        row[f"model_{prof}_{ph}_s"] = comp + ROUNDS[ph] * rtt + byt * 8 / bw
            rows.append(row)
    if not rows:
        sys.exit("no rows")
    keys = list(dict.fromkeys(k for r in rows for k in r))
    f = sys.stdout if a.out == "-" else open(a.out, "w", newline="")
    wr = csv.DictWriter(f, fieldnames=keys)
    wr.writeheader()
    wr.writerows(rows)


if __name__ == "__main__":
    main()
