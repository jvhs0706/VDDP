#!/usr/bin/env python3
"""Cumulative-distribution lookup table for discrete Laplace Lap_Z(t), t = Delta/eps.

Follows Pang et al., "Noisette: Certifying Differential Privacy Mechanisms Efficiently"
(IACR ePrint 2026/074, Table 1, Lemmas 1--2, and Fig. 17):

    delta = delta_main + delta_trunc + delta_cdf + delta_cert
    delta_main = 0            (Lap_Z(Delta/eps) is pure eps-DP)
    TV error eta costs (1 + e^eps) * eta of delta  -> eta_x = delta_x / (1+e^eps)
    delta_cert <= (2 M N + |C|) / 2^128            (QuickSilver over F_2^128)

Budget split (`even`, default):
    reserve delta_cert = delta / 100 (actual bound is ~1e-25),
    delta_trunc = delta_cdf = (delta - delta_cert) / 2.

Truncation (Lemma 1 + Table 1): smallest M with N * P(|X| > M) <= eta_trunc,
  P(|X| > M) = 2 e^{-M/t} / (e^{1/t} + 1)  =>  M = ceil(t ln(2N / ((e^{1/t}+1) eta)))
Fixed point (Lemma 2): n = ceil(log2(N * rows / eta_cdf)), rows = M + 1.
Half-table over |X| in {0..M}, p_0 = w_0, p_k = 2 w_k (k>=1), normalized;
pmax_i = round(CDF_i * 2^n) - 1, pmax_M = 2^n - 1; row i covers the inclusive
u-range [pmax_{i-1}+1, pmax_i], followed by a fair sign bit.

Computed with 120-digit Decimal arithmetic so n > 53-bit CDFs are represented
without floating-point precision loss.
"""
import argparse
import json
import math
from decimal import Decimal, getcontext

getcontext().prec = 120


def params(eps, delta, N, sens=1, split="even", circuit_size=10**9):
    t = Decimal(sens) / Decimal(eps)
    one = Decimal(1)
    e_eps = Decimal(eps).exp()
    if split == "even":
        d_cert = Decimal(delta) / 100
        d_trunc = d_cdf = (Decimal(delta) - d_cert) / 2
    else:
        raise ValueError(split)
    eta_trunc = d_trunc / (one + e_eps)
    eta_cdf = d_cdf / (one + e_eps)
    # Table 1 closed form
    M = int(math.ceil(float((t * ((2 * Decimal(N)) / (((one / t).exp() + one) * eta_trunc)).ln()))))
    M = max(M, 1)
    # verify exactly: N * 2 e^{-M/t}/(e^{1/t}+1) <= eta_trunc
    tail = 2 * (-(Decimal(M) / t)).exp() / ((one / t).exp() + one)
    while N * tail > eta_trunc:
        M += 1
        tail = 2 * (-(Decimal(M) / t)).exp() / ((one / t).exp() + one)
    rows = M + 1
    n = int(math.ceil(math.log2(N * rows / float(eta_cdf))))
    cert = (2 * rows * N + circuit_size) / 2.0**128
    if cert > float(d_cert):
        raise RuntimeError("delta_cert budget too small")
    return dict(eps=float(eps), delta=float(delta), N=N, t=float(t), split=split,
                delta_trunc=float(d_trunc), delta_cdf=float(d_cdf),
                delta_cert_reserved=float(d_cert), delta_cert_bound=cert,
                eta_trunc=float(eta_trunc), eta_cdf=float(eta_cdf),
                M=M, rows=rows, n_bits=n,
                val_sz=max(1, int(math.ceil(math.log2(M + 1)))),
                trunc_tv_N=float(N * tail))


def build_table(eps, M, n, sens=1):
    t = Decimal(sens) / Decimal(eps)
    q = (-(Decimal(1) / t)).exp()
    w = [Decimal(1)] + [2 * q ** k for k in range(1, M + 1)]
    Z = sum(w)
    p = [x / Z for x in w]
    two_n = 1 << n
    cdf = Decimal(0)
    pmax = []
    for k in range(M + 1):
        cdf += p[k]
        v = int((cdf * two_n).to_integral_value()) - 1
        pmax.append(v)
    pmax[-1] = two_n - 1
    for i in range(1, len(pmax)):
        if pmax[i] < pmax[i - 1]:
            pmax[i] = pmax[i - 1]
    # exact per-sample TV between quantized and real-valued truncated table
    prev = -1
    tv = Decimal(0)
    for k in range(M + 1):
        width = pmax[k] - prev
        prev = pmax[k]
        tv += abs(Decimal(width) / two_n - p[k])
    return pmax, list(range(M + 1)), float(tv / 2), p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eps", type=float, required=True)
    ap.add_argument("--delta", type=float, default=1e-10)
    ap.add_argument("--N", type=int, required=True)
    ap.add_argument("--sens", type=int, default=1)
    ap.add_argument("--split", default="even", choices=["even"])
    ap.add_argument("--out", help="table file for bench_dlap")
    ap.add_argument("--meta", help="json metadata output")
    a = ap.parse_args()
    P = params(a.eps, a.delta, a.N, a.sens, a.split)
    if a.out:
        pmax, vals, tv, _ = build_table(a.eps, P["M"], P["n_bits"], a.sens)
        P["quant_tv_per_sample"] = tv
        P["quant_tv_N"] = tv * a.N
        assert tv * a.N <= P["eta_cdf"], (tv * a.N, P["eta_cdf"])
        with open(a.out, "w") as f:
            f.write(f"{P['n_bits']} {P['rows']} {P['val_sz']}\n")
            for pm, v in zip(pmax, vals):
                f.write(f"{pm} {v}\n")
    js = json.dumps(P)
    if a.meta:
        open(a.meta, "w").write(js)
    print(js)


if __name__ == "__main__":
    main()
