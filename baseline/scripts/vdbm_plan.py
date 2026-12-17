#!/usr/bin/env python3
"""VDBM fair-baseline benchmark driver.

Coin count (per server, per dimension). Default rule "exact": the minimal n_b for which
Binomial(n_b, 1/2) noise is (eps, delta)-DP for sensitivity 1, computed exactly from the tight
privacy curve (binomial_exact.py). This is the most favourable sound coin count for VDBM.
Alternatives from Biswas & Cormode Lemma 2.1 / App. B, for reference:
  paper   : n_b = ceil(100 * ln(2/delta') / eps'^2)               (stated; proof assumes eps' <= 1)
  alpha   : n_b = ceil(max(20 * ln(2/delta') / tanh(eps'/2)^2, 4/tanh(eps'/2)))  (their proof, no eps<=1 relaxation)
  where eps' = eps/Delta, delta' = delta/Delta (Lemma B.1 composition over the L1 sensitivity Delta).
  Rule "auto" uses "paper" for eps' <= 1 and "alpha" for eps' > 1 (paper formula is unproven
  there), and enforces n_b > 30 (Lemma 2.1 hypothesis).

Public coins (default --morra seed): one coin toss after the server's coin commitments, expanded
with a PRG, instead of one Morra instance per coin as in the paper (--morra percoin). This is the
cheapest secure variant of VDBM.

Modes:
  calibrate : run the Rust harness on a calibration config, store per-coin costs (JSON)
  plan      : print the full grid with n_b, run-vs-extrapolate decision and estimates (CSV)
  run       : run the directly-runnable configs (total coins per server <= --max-coins), extrapolate the rest

Extrapolation (single-threaded, per server; T = threads speedup applies linearly):
  prover_s   = d*n_b*(t_prove + t_morra_srv + t_out) + n_clients*d*t_open
  verifier_s = d*n_b*(t_verify + t_morra_ver + t_check)     [per server; x n_ser for all servers]
             + n_clients*(d*t_or_verify_client + t_onehot)
  comm_kb    = (d*n_b*(160 + 96*[percoin morra]) + 64*d) / 1024     (compact proofs)
"""
import argparse, csv, json, math, subprocess, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from binomial_exact import min_coins  # noqa: E402

BASELINE_DIR = Path(__file__).resolve().parent.parent
BIN = str(BASELINE_DIR / "vdbm" / "target" / "release" / "examples" / "vdbm_vddp_bench")
DIMS = [16, 64, 256, 1024, 4096]
EPS = [2.0 ** i for i in range(-5, 3)]  # 1/32 .. 4
DELTAS = [1e-10]


def nb_paper(eps, delta):
    return math.ceil(100.0 * math.log(2.0 / delta) / eps ** 2)


def nb_alpha(eps, delta):
    a = math.tanh(eps / 2.0)
    return math.ceil(max(20.0 * math.log(2.0 / delta) / a ** 2, 4.0 / a))


def nb(eps, delta, sens=1.0, rule="exact"):
    if rule == "exact":
        if sens != 1.0:
            raise ValueError("the exact coin count is implemented for sensitivity 1 only")
        return min_coins(eps, delta)
    e, dl = eps / sens, delta / sens
    if rule == "paper" or (rule == "auto" and e <= 1.0):
        n = nb_paper(e, dl)
    else:
        n = nb_alpha(e, dl)
    return max(n, 31)


def run_bin(d, n_b, nser, clients, morra, threads, skip_clients=False):
    cmd = [BIN, "--header", "--d", str(d), "--nb", str(n_b), "--nser", str(nser),
           "--clients", str(clients), "--morra", morra, "--threads", str(threads)]
    if skip_clients:
        cmd.append("--skip-clients")
    out = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout.strip().splitlines()
    return dict(zip(out[0].split(","), out[1].split(",")))


def calibrate(args):
    r = run_bin(args.cal_d, args.cal_nb, args.nser, args.cal_clients, args.morra, args.threads)
    nc = int(r["ncoins_per_server"])
    cl = int(r["clients"])
    cal = {
        "t_prove": float(r["prover_orproof_s"]) / nc,
        "t_morra_srv": float(r["prover_morra_s"]) / nc,
        "t_out": float(r["prover_output_s"]) / nc,
        "t_verify": float(r["verifier_orverify_s"]) / nc,
        "t_morra_ver": float(r["verifier_morra_s"]) / nc,
        "t_check": float(r["verifier_check_s"]) / nc,
        "t_open_per_client_dim": float(r["server_client_opencheck_s"]) / (cl * args.cal_d),
        "t_ver_client_per_client_dim": float(r["verifier_client_s"]) / (cl * args.cal_d),
        "t_client_prove_per_dim": float(r["client_prove_s"]) / args.cal_d,
        "morra": args.morra, "threads": args.threads,
        "cal_d": args.cal_d, "cal_nb": args.cal_nb, "raw": r,
    }
    Path(args.cal).write_text(json.dumps(cal, indent=2))
    print(json.dumps(cal, indent=2))


def estimate(cal, d, n_b, nser, clients, morra):
    c = d * n_b
    p = c * (cal["t_prove"] + cal["t_morra_srv"] + cal["t_out"]) + clients * d * cal["t_open_per_client_dim"]
    v = c * (cal["t_verify"] + cal["t_morra_ver"] + cal["t_check"])
    vc = clients * d * cal["t_ver_client_per_client_dim"]
    comm = (c * (160 + (96 if morra == "percoin" else 0)) + (96 if morra == "seed" else 0) + 64 * d) / 1024
    client_s = d * cal["t_client_prove_per_dim"]
    client_kb = (nser * d * 64 + nser * d * 32 + d * 160 + 32) / 1024
    return p, v, vc, comm, client_s, client_kb


def grid(args):
    cal = json.loads(Path(args.cal).read_text())
    if cal.get("threads", 1) != args.threads or cal.get("morra") != args.morra:
        sys.exit(f"calibration {args.cal} used threads={cal.get('threads', 1)}, "
                 f"morra={cal.get('morra')}; recalibrate with --threads {args.threads} "
                 f"--morra {args.morra}")
    w = csv.writer(sys.stdout)
    w.writerow(["nser", "dim", "eps", "delta", "sens", "nb_per_dim", "coins_per_server", "mode",
                "prover_s", "verifier_per_server_s", "verifier_clients_s", "comm_server_kb",
                "client_prove_s", "client_comm_kb"])
    for delta in args.deltas:
        for d in args.dims:
            for eps in args.eps:
                n_b = nb(eps, delta, args.sens, args.rule)
                coins = d * n_b
                mode = "extrapolated"
                p, v, vc, comm, cs, ck = estimate(cal, d, n_b, args.nser, args.clients, args.morra)
                if args.cmd == "run" and coins <= args.max_coins:
                    r = run_bin(d, n_b, args.nser, args.clients, args.morra, args.threads)
                    p = float(r["prover_total_s"]) + float(r["server_client_opencheck_s"])
                    v = float(r["verifier_total_per_server_s"])
                    vc = float(r["verifier_client_s"])
                    cs = float(r["client_prove_s"])
                    mode = "measured"
                w.writerow([args.nser, d, eps, delta, args.sens, n_b, coins, mode,
                            f"{p:.4g}", f"{v:.4g}", f"{vc:.4g}", f"{comm:.4g}", f"{cs:.4g}", f"{ck:.4g}"])
                sys.stdout.flush()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["calibrate", "plan", "run"])
    ap.add_argument("--cal", default=str(BASELINE_DIR / "results" / "vdbm" / "vdbm_calibration.json"))
    ap.add_argument("--nser", type=int, default=2)
    ap.add_argument("--clients", type=int, default=0, help="clients included in server/verifier time (0 = noise-only)")
    ap.add_argument("--morra", choices=["percoin", "seed"], default="seed")
    ap.add_argument("--sens", type=float, default=1.0)
    ap.add_argument("--rule", choices=["exact", "auto", "paper", "alpha"], default="exact")
    ap.add_argument("--max-coins", type=int, default=200_000)
    ap.add_argument("--threads", type=int, default=1,
                    help="worker threads for VDBM's per-coin work (match the cores given to VDDLM); "
                         "calibrate and run with the same value, since extrapolation uses the "
                         "calibrated per-coin wall time")
    ap.add_argument("--dims", type=int, nargs="+", default=DIMS)
    ap.add_argument("--eps", type=float, nargs="+", default=EPS)
    ap.add_argument("--deltas", type=float, nargs="+", default=DELTAS)
    ap.add_argument("--cal-d", type=int, default=16)
    ap.add_argument("--cal-nb", type=int, default=1024)
    ap.add_argument("--cal-clients", type=int, default=32)
    args = ap.parse_args()
    if args.cmd == "calibrate":
        calibrate(args)
    else:
        grid(args)


if __name__ == "__main__":
    main()
