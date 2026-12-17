#!/usr/bin/env python3
"""Exact minimal number of fair coins for the binomial mechanism (VDBM's noise).

Noise Z ~ Binomial(n, 1/2) is added to a counting query with sensitivity 1. For neighbouring
outputs shifted by one, the tight approximate-DP curve is

    delta(eps; n) = sum_k max(0, P(k) - e^eps P(k-1)),        P = Binomial(n, 1/2) pmf,

and by symmetry of P both shift directions give the same value. Because
P(k) / P(k-1) = (n - k + 1) / k is decreasing in k, the positive terms are exactly
k < (n + 1) / (1 + e^eps), so with a = ceil((n + 1) / (1 + e^eps)) - 1 and F the binomial CDF,

    delta(eps; n) = F(a) - e^eps F(a - 1).

delta is nonincreasing in n, so the minimal n with delta(eps; n) <= target is found by binary
search. For sensitivity Delta > 1 the same computation applies with the shift Delta; this module
only implements Delta = 1 (the counting/histogram setting of our experiments).

`delta_bruteforce` evaluates the defining sum directly and is used as a cross-check.
"""

import argparse
import math
from functools import lru_cache

import numpy as np
from scipy.special import gammaln, logsumexp
from scipy.stats import binom


def delta_exact(n: int, eps: float) -> float:
    a = math.ceil((n + 1) / (1 + math.exp(eps))) - 1
    if a < 0:
        return 0.0
    log_fa = binom.logcdf(a, n, 0.5)
    if a == 0:
        return math.exp(log_fa)
    log_fa1 = binom.logcdf(a - 1, n, 0.5) + eps
    return max(0.0, math.exp(log_fa) * -math.expm1(log_fa1 - log_fa))


def delta_bruteforce(n: int, eps: float) -> float:
    k = np.arange(0, n + 1)
    logp = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1) - n * math.log(2)
    logp = np.append(logp, -np.inf)                      # P(n + 1) = 0
    logq = np.concatenate(([-np.inf], logp[:-1])) + eps  # e^eps P(k - 1)
    mask = logp > logq
    if not mask.any():
        return 0.0
    a = logsumexp(logp[mask])
    finite = np.isfinite(logq[mask])
    if not finite.any():
        return math.exp(a)
    b = logsumexp(logq[mask][finite])
    return math.exp(a) * -math.expm1(b - a)


@lru_cache(maxsize=None)
def min_coins(eps: float, delta: float) -> int:
    """Minimal n such that Binomial(n, 1/2) noise is (eps, delta)-DP for sensitivity 1."""
    hi = 1
    while delta_exact(hi, eps) > delta:
        hi *= 2
    lo = hi // 2 + 1 if hi > 1 else 1
    while lo < hi:
        mid = (lo + hi) // 2
        if delta_exact(mid, eps) <= delta:
            hi = mid
        else:
            lo = mid + 1
    return lo


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--delta", type=float, default=1e-10)
    parser.add_argument("--eps", type=float, nargs="+", default=[2.0 ** i for i in range(-10, 4)])
    parser.add_argument("--check", action="store_true",
                        help="cross-check the closed form against the brute-force sum")
    args = parser.parse_args()
    print("epsilon,delta,coins")
    for eps in args.eps:
        n = min_coins(eps, args.delta)
        print(f"{eps:.10g},{args.delta:g},{n}")
        if args.check:
            for m in (n - 1, n):
                exact, brute = delta_exact(m, eps), delta_bruteforce(m, eps)
                assert math.isclose(exact, brute, rel_tol=1e-6, abs_tol=1e-300), (eps, m, exact, brute)
            assert delta_exact(n, eps) <= args.delta < delta_exact(n - 1, eps)


if __name__ == "__main__":
    main()
