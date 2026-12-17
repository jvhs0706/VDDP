"""Benchmark log paths and reader for the emp-zk sampler comparison."""

import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "baseline" / "results"
DEFAULT_INPUTS = {
    1: (RESULTS / "vddlm-emp/bench-search-sens1.jsonl", RESULTS / "noisette-emp/bench-437220.jsonl"),
    10: (RESULTS / "vddlm-emp/bench-search-sens10.jsonl",
         RESULTS / "noisette-emp/bench-437287-sens10.jsonl"),
    100: (RESULTS / "vddlm-emp/bench-search-sens100.jsonl",
          RESULTS / "noisette-emp/bench-437288-sens100.jsonl"),
}


def load(path: Path) -> pd.DataFrame:
    rows = []
    for line in path.open():
        r = json.loads(line)
        if "prover" not in r or "total" not in r["prover"]:
            continue
        if r.get("rc_prover", 0) != 0 or r.get("rc_verifier", 0) != 0:
            raise ValueError(f"failed run in {path}: d={r['d']} eps={r['eps']}")
        rows.append(dict(d=r["d"], eps=r["eps"], online=r["prover"]["online"]["wall_s"],
                         total=r["prover"]["total"]["wall_s"]))
    return pd.DataFrame(rows)
