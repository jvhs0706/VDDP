#!/usr/bin/env python3
"""Benchmark driver: one server's discrete Laplace noise over d = N histogram bins,
certified on the emp-zk (QuickSilver) backend with either:
  --sampler noisette : cumulative-distribution lookup sampler (Pang et al., ePrint 2026/074), or
  --sampler vddlm    : our VDDLM threshold-comparison circuit (Algorithm 1), ported to the same
                       backend and harness (emp-samplers/bench_vddlm.cpp), with parameters from
                       select_params (Algorithm 2).
Both samplers share identical setup, public-coin randomness, data commitment, addition/reveal,
and measurement code.
"""
import argparse
import itertools
import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SAMPLERS_DIR = HERE.parent / "emp-samplers"
REPO = HERE.parent.parent
BIN_NAMES = {"noisette": "bench_dlap", "vddlm": "bench_vddlm"}
SELECT_PARAMS = REPO / "target" / "release" / "select_params"
CAP_FLOOR = 0.9
EVALUATE_PARAMS = REPO / "target" / "release" / "evaluate_params"
TABLE = HERE / "dlap_table.py"
PROXY = HERE / "netem_proxy.py"

DEF_D = [16, 64, 256, 1024, 4096]
DEF_EPS = [2.0 ** k for k in range(-5, 3)]
DEF_DELTA = [1e-10]


def parse_time(path):
    out = {}
    try:
        for line in open(path):
            if line.startswith("TIME "):
                for kv in line.split()[1:]:
                    k, v = kv.split("=")
                    out[k] = float(v)
    except FileNotFoundError:
        pass
    return out


def _select_and_evaluate(eps_design, delta, d, c, toml_path, sens=1):
    """Run Algorithm 2 (select_params) and Theorem 4.1 accounting (evaluate_params)."""
    subprocess.run([str(SELECT_PARAMS), "--epsilon", repr(eps_design), "--delta", repr(delta),
                    "--c", repr(c), "--sensitivity", str(sens), "--d", str(d), "--n", "1",
                    "--out", str(toml_path), "--benchmark-output"],
                   check=True, capture_output=True)
    ev = subprocess.run([str(EVALUATE_PARAMS), "--params", str(toml_path), "--benchmark-output"],
                        check=True, capture_output=True, text=True).stdout
    kv = dict(line.split("=", 1) for line in ev.split() if "=" in line)
    return float(kv["real-epsilon"]), float(kv["real-delta"])


def vddlm_params(eps, delta, d, c, out, calibrate="cap", sens=1):
    """Select VDDLM parameters for Lap_Z(Delta/eps) with realized eps_hat <= eps."""
    import shutil
    import tomllib
    toml_path = out.with_suffix(".toml")
    trial = out.with_suffix(".trial.toml")
    if calibrate == "none":
        eps_design = eps
        eps_hat, delta_hat = _select_and_evaluate(eps_design, delta, d, c, toml_path, sens)
    else:
        best = None
        design = eps
        while design >= CAP_FLOOR * eps:
            try:
                e_hat, d_hat = _select_and_evaluate(design, delta, d, c, trial, sens)
            except subprocess.CalledProcessError:
                design *= 0.995
                continue
            cost = sum(tomllib.loads(trial.read_text())["nu_i"])
            if e_hat <= eps and d_hat <= delta and (best is None or cost < best[0]):
                best = (cost, design, e_hat, d_hat)
                shutil.copyfile(trial, toml_path)
            design *= 0.995
        trial.unlink(missing_ok=True)
        if best is None:
            raise RuntimeError(f"could not calibrate eps_hat <= {eps} with design >= {CAP_FLOOR} eps")
        _, eps_design, eps_hat, delta_hat = best
    if delta_hat > delta:
        raise RuntimeError(f"delta_hat {delta_hat} > target {delta}")
    p = tomllib.loads(toml_path.read_text())
    nu, tau = p["nu_i"], p["tau_i"]
    out.write_text(f"{len(nu)}\n" + "".join(f"{a} {b}\n" for a, b in zip(nu, tau)))
    coins = 2 * sum(nu)
    return dict(sampler="vddlm", sens=sens, c=c, calibrate=calibrate, eps_target=eps,
                eps_design=eps_design, eps_hat=eps_hat, delta_hat=delta_hat,
                gamma=len(nu), nu=nu, tau=tau, coins_per_bin=coins, M=0, rows=0,
                n_bits=coins)


def run_one(d, eps, delta, args, port, workroot):
    tdir = Path(tempfile.mkdtemp(prefix=f"{args.sampler}_d{d}_e{eps:g}_", dir=workroot))
    table = tdir / "table.txt"
    if args.sampler == "vddlm":
        meta = vddlm_params(eps, delta, d, args.vddlm_c, table, args.vddlm_calibrate, args.sens)
    else:
        meta = json.loads(subprocess.check_output(
            [sys.executable, "-I", str(TABLE), "--eps", repr(eps), "--delta", repr(delta),
             "--N", str(d), "--sens", str(args.sens), "--split", args.split,
             "--out", str(table)]))
        meta["sampler"] = "noisette"
    pdir, vdir = tdir / "prover", tdir / "verifier"
    for x in (pdir, vdir):
        (x / "data").mkdir(parents=True)
        if args.warm_from:
            for f in Path(args.warm_from).glob("pre_ot_data_reg_*"):
                (x / "data" / f.name).write_bytes(f.read_bytes())
    vport = port
    proxy = None
    if args.proxy or args.rtt_ms > 0 or args.mbps > 0:
        vport = port + 1000
        proxy = subprocess.Popen(
            [sys.executable, "-I", str(PROXY), "--listen-base", str(vport),
             "--target-base", str(port), "--n", str(args.threads),
             "--rtt-ms", str(args.rtt_ms), "--mbps", str(args.mbps),
             "--stats", str(tdir / "proxy.json")],
            stdout=subprocess.PIPE, text=True)
        proxy.stdout.readline()
    timefmt = "TIME wall=%e user=%U sys=%S maxrss_kb=%M"
    dump = str(tdir / "dump") if args.dump else "-"
    common = [str(table), str(d), str(args.threads), "127.0.0.1", str(args.width), dump]
    BIN = Path(args.bin_dir) / BIN_NAMES[args.sampler]
    pr = subprocess.Popen(["/usr/bin/time", "-f", timefmt, "-o", str(tdir / "p.time"),
                           str(BIN), "1", str(port)] + common,
                          cwd=pdir, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    time.sleep(0.2)
    vr = subprocess.Popen(["/usr/bin/time", "-f", timefmt, "-o", str(tdir / "v.time"),
                           str(BIN), "2", str(vport)] + common,
                          cwd=vdir, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    try:
        vout, _ = vr.communicate(timeout=args.timeout)
        pout, _ = pr.communicate(timeout=args.timeout)
    except subprocess.TimeoutExpired:
        pr.kill(); vr.kill()
        if proxy:
            proxy.kill()
        return dict(d=d, eps=eps, delta=delta, error="timeout", **meta)
    if proxy:
        proxy.wait(timeout=60)
    res = dict(sampler=args.sampler, sens=args.sens, d=d, eps=eps, delta=delta,
               threads=args.threads,
               rtt_ms=args.rtt_ms,
               proxy=bool(proxy),
               mbps=args.mbps, warm=bool(args.warm_from), table=meta,
               M=meta["M"], rows=meta["rows"], n_bits=meta["n_bits"],
               rc_prover=pr.returncode, rc_verifier=vr.returncode, workdir=str(tdir))
    for name, out, tf in (("prover", pout, "p.time"), ("verifier", vout, "v.time")):
        js = [l for l in out.splitlines() if l.startswith("RESULT ")]
        res[name] = json.loads(js[-1][7:]) if js else {"raw": out[-2000:]}
        res[name]["proc"] = parse_time(tdir / tf)
    if proxy and (tdir / "proxy.json").exists():
        res["proxy"] = json.load(open(tdir / "proxy.json"))
    if args.dump:
        res["dump_prefix"] = dump
    if args.keep_warm and res["rc_verifier"] == 0:
        Path(args.keep_warm).mkdir(parents=True, exist_ok=True)
        for x in (pdir, vdir):
            for f in (x / "data").glob("pre_ot_data_reg_*"):
                (Path(args.keep_warm) / f.name).write_bytes(f.read_bytes())
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sampler", choices=sorted(BIN_NAMES), default="noisette")
    ap.add_argument("--vddlm-c", type=float, default=0.05,
                    help="VDDLM error tolerance factor c (xi = c * eps)")
    ap.add_argument("--vddlm-calibrate", choices=["cap", "none"], default="cap",
                    help="cap: largest design eps with realized eps_hat <= eps (default)")
    ap.add_argument("--bin-dir", default=str(SAMPLERS_DIR / "build" / "bin"),
                    help="directory with built bench_dlap and bench_vddlm binaries")
    ap.add_argument("--sens", type=int, default=1,
                    help="L1 sensitivity Delta (both samplers target Lap_Z(Delta/eps))")
    ap.add_argument("--d", type=int, nargs="*", default=DEF_D)
    ap.add_argument("--eps", type=float, nargs="*", default=DEF_EPS)
    ap.add_argument("--delta", type=float, nargs="*", default=DEF_DELTA)
    ap.add_argument("--threads", type=int, default=1,
                    help="emp channels/threads per party")
    ap.add_argument("--width", type=int, default=32, help="bit width of histogram bins")
    ap.add_argument("--split", default="even", choices=["even"])
    ap.add_argument("--reps", type=int, default=1)
    ap.add_argument("--rtt-ms", type=float, default=0.0, help="emulate RTT via proxy")
    ap.add_argument("--mbps", type=float, default=0.0, help="emulate bandwidth via proxy")
    ap.add_argument("--proxy", action="store_true")
    ap.add_argument("--warm-from", default=None)
    ap.add_argument("--keep-warm", default=None)
    ap.add_argument("--dump", action="store_true", help="dump x, noise, y for validation")
    ap.add_argument("--port", type=int, default=31000)
    ap.add_argument("--timeout", type=float, default=3600)
    ap.add_argument("--workdir", default=None)
    ap.add_argument("--out", default=None,
                    help="JSONL output (default results/<sampler>-emp/bench.jsonl)")
    args = ap.parse_args()
    if args.out is None:
        args.out = str(HERE.parent / "results" / f"{args.sampler}-emp" / "bench.jsonl")
    binary = Path(args.bin_dir) / BIN_NAMES[args.sampler]
    if not binary.exists():
        sys.exit(f"missing {binary}; run `bash baseline/scripts/build_emp_samplers.sh` first")
    if args.sampler == "vddlm" and not SELECT_PARAMS.exists():
        sys.exit(f"missing {SELECT_PARAMS}; run `cargo build --release` in the repo root")
    workroot = args.workdir or tempfile.mkdtemp(prefix="emp-samplers-bench-")
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    port = args.port
    for rep, d, eps, delta in itertools.product(range(args.reps), args.d, args.eps, args.delta):
        r = run_one(d, eps, delta, args, port, workroot)
        r["rep"] = rep
        port += 2 * max(args.threads, 1) + 7
        if port > 60000:
            port = args.port
        with open(args.out, "a") as f:
            f.write(json.dumps(r) + "\n")
        p, v = r.get("prover", {}), r.get("verifier", {})
        print(f"[{args.sampler}] d={d} eps={eps:g} delta={delta:g} M={r.get('M')} n={r.get('n_bits')} "
              f"rc=({r.get('rc_prover')},{r.get('rc_verifier')}) "
              f"P.total={p.get('total', {}).get('wall_s')} V.total={v.get('total', {}).get('wall_s')} "
              f"P.online={p.get('online', {}).get('wall_s')} "
              f"P->V={p.get('total', {}).get('sent_B')} V->P={v.get('total', {}).get('sent_B')}",
              flush=True)


if __name__ == "__main__":
    main()
