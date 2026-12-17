#!/usr/bin/env python3
"""Adversarial-prover tests for our emp-zk VDDLM port (emp-samplers/bench_vddlm.cpp).

Run from baseline/:  python3 -I scripts/attack_test_vddlm.py
Expected: honest and fixed_rp ACCEPT with random noise; force_zero and shift_y REJECT.
"""
import os, subprocess, sys, json, tempfile, time, statistics, pathlib, importlib.util
spec = importlib.util.spec_from_file_location("b", "scripts/bench_emp_samplers.py")
b = importlib.util.module_from_spec(spec); spec.loader.exec_module(b)
BIN = "emp-samplers/build/bin/bench_vddlm"
work = pathlib.Path(tempfile.mkdtemp(prefix="attack-"))
params = work / "params.txt"
b.vddlm_params(1.0, 1e-10, 256, 0.05, params, "cap")
port = 55000
def run(attack, d=256):
    global port
    port += 10
    pd, vd = work / f"{attack}-{port}-p", work / f"{attack}-{port}-v"
    for x in (pd, vd): (x / "data").mkdir(parents=True)
    dump = str(work / f"{attack}-{port}-dump")
    envp = dict(os.environ, VDDP_ATTACK=attack); envv = dict(os.environ); envv.pop("VDDP_ATTACK", None)
    args = [str(params), str(d), "1", "127.0.0.1", "32", dump]
    p = subprocess.Popen([os.path.abspath(BIN), "1", str(port)] + args, cwd=pd, env=envp,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    time.sleep(0.2)
    v = subprocess.Popen([os.path.abspath(BIN), "2", str(port)] + args, cwd=vd, env=envv,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    vo, _ = v.communicate(timeout=300); po, _ = p.communicate(timeout=300)
    res = [l for l in vo.splitlines() if l.startswith("RESULT ")]
    cheated = json.loads(res[-1][7:])["cheated"] if res else None
    verdict = "REJECT" if (v.returncode != 0 or cheated) else "ACCEPT"
    noise = None
    if pathlib.Path(dump + ".prover").exists() and pathlib.Path(dump + ".verifier").exists():
        P = [list(map(int, l.split())) for l in open(dump + ".prover")]
        V = [int(l) for l in open(dump + ".verifier")]
        noise = [yv - x for (x, e, y), yv in zip(P, V)]  # noise implied by the verifier's y
    return verdict, v.returncode, cheated, noise, vo
for attack in ["", "fixed_rp", "fixed_rp", "force_zero", "shift_y"]:
    verdict, rc, cheated, noise, vo = run(attack)
    extra = ""
    if noise is not None:
        nz = sum(1 for n in noise if n != 0)
        extra = f"nonzero={nz}/{len(noise)} mean|r|={statistics.mean(abs(n) for n in noise):.3f} first={noise[:6]}"
    tail = [l for l in vo.splitlines() if "cheat" in l.lower() or "fail" in l.lower()][:2]
    print(f"{attack or 'honest':>10}: {verdict} (verifier rc={rc}, cheated={cheated}) {extra}")
