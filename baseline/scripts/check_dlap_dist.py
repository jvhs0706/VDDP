#!/usr/bin/env python3
"""Distribution checks for the discrete Laplace lookup table and emp-zk protocol outputs.

  check_dlap_dist.py --eps E --table T [--samples K]      # non-ZK sampler check
  check_dlap_dist.py --eps E --table T --dumps F1 F2 ...  # protocol outputs

Non-ZK: replays the exact inverse-CDF rule used in the circuit (uniform n-bit u,
row i iff pmax_{i-1} < u <= pmax_i, fair sign) and compares the empirical
histogram with the exact Lap_Z(1/eps) pmf by a chi-square test (cells with
expected count < 5 pooled; p-value by Wilson-Hilferty). Dumps: files
"<x> <noise> <y>" written by the prover (y = x + noise is also checked) and
"<y>" by the verifier (must equal the prover's y).
"""
import argparse
import bisect
import math
import random
import sys


def lap_pmf(eps, k):
    q = math.exp(-eps)
    return (1 - q) / (1 + q) * q ** abs(k)


def chi2(counts, eps, total):
    lo, hi = min(counts), max(counts)
    cells, cur_o, cur_e = [], 0, 0.0
    ks = list(range(lo, hi + 1))
    # pool tails beyond observed range into the extreme cells
    left_tail = sum(lap_pmf(eps, k) for k in range(lo - 2000, lo))
    right_tail = sum(lap_pmf(eps, k) for k in range(hi + 1, hi + 2001))
    for idx, k in enumerate(ks):
        e = lap_pmf(eps, k) * total
        if idx == 0:
            e += left_tail * total
        if idx == len(ks) - 1:
            e += right_tail * total
        cur_o += counts.get(k, 0)
        cur_e += e
        if cur_e >= 5:
            cells.append((cur_o, cur_e))
            cur_o, cur_e = 0, 0.0
    if cur_e > 0:
        if cells:
            o, e = cells.pop()
            cells.append((o + cur_o, e + cur_e))
        else:
            cells.append((cur_o, cur_e))
    stat = sum((o - e) ** 2 / e for o, e in cells)
    df = max(len(cells) - 1, 1)
    z = ((stat / df) ** (1 / 3) - (1 - 2 / (9 * df))) / math.sqrt(2 / (9 * df))
    p = 0.5 * math.erfc(z / math.sqrt(2))
    tv = 0.5 * sum(abs(counts.get(k, 0) / total - lap_pmf(eps, k))
                   for k in range(lo - 50, hi + 51))
    return stat, df, p, tv


def load_table(path):
    with open(path) as f:
        n, rows, vsz = map(int, f.readline().split())
        pm, vals = [], []
        for _ in range(rows):
            a, b = f.readline().split()
            pm.append(int(a)); vals.append(int(b))
    return n, pm, vals


def report(name, counts, eps, total):
    stat, df, p, tv = chi2(counts, eps, total)
    mean = sum(k * c for k, c in counts.items()) / total
    var = sum(k * k * c for k, c in counts.items()) / total - mean ** 2
    q = math.exp(-eps)
    print(f"{name}: samples={total} P(0) emp={counts.get(0,0)/total:.5f} "
          f"exact={lap_pmf(eps,0):.5f}  var emp={var:.4f} exact={2*q/(1-q)**2:.4f}  "
          f"chi2={stat:.1f} df={df} p={p:.3f}  TV(emp,exact)={tv:.4f}")
    return p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eps", type=float, required=True)
    ap.add_argument("--table")
    ap.add_argument("--samples", type=int, default=0)
    ap.add_argument("--dumps", nargs="*", default=[])
    ap.add_argument("--seed", type=int, default=12345)
    a = ap.parse_args()
    ok = True
    if a.table and a.samples:
        n, pm, vals = load_table(a.table)
        rng = random.Random(a.seed)
        counts = {}
        for _ in range(a.samples):
            u = rng.getrandbits(n)
            v = vals[bisect.bisect_left(pm, u)]
            if rng.getrandbits(1):
                v = -v
            counts[v] = counts.get(v, 0) + 1
        ok &= report("non-ZK table sampler", counts, a.eps, a.samples) > 1e-3
    if a.dumps:
        counts, total, bad = {}, 0, 0
        for pf in a.dumps:
            prover = [list(map(int, l.split())) for l in open(pf + ".prover")]
            ver = [int(l) for l in open(pf + ".verifier")]
            for (x, e, y), yv in zip(prover, ver):
                bad += (x + e != y) or (y != yv)
                counts[e] = counts.get(e, 0) + 1
                total += 1
        print(f"protocol dumps: {len(a.dumps)} runs, y==x+e and V's y==P's y violations: {bad}")
        ok &= bad == 0
        ok &= report("ZK protocol noise", counts, a.eps, total) > 1e-3
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
