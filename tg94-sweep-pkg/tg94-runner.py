#!/usr/bin/env python3
"""Round 94 TGEXT — GitHub Actions shard runner (screen and full modes).

Machinery: tg94-sweep.py bundled in this package (round-76 sweep76.py
with the payload loader replaced; job generation and RESULT parsing
verbatim from round 66/76).

SCREEN mode: screens global pair range [lo, hi) — split contiguously
across --nshards — with round 66's cheap-beam screen (BEAM1=200,
BEAM2=100, MU=-6.0, MU3=-3.9, TRIW=0.7, POLISH=1). Pass rule (round 76
§1/§1.1): polished >= -5.4217, union constructive >= -5.4217.
Outputs in --out:
  passers.tsv   idx, polished, constructive, detA  (passers only)
  hist.tsv      polished-score histogram over ALL pairs (0.05 bins),
                plus infeasible/error counts in summary.json
  summary.json

FULL mode: completes the passers listed in passers.bin (uint32 LE
global idx array); the sub-range [plo, phi) of that array is split
contiguously across --nshards. Gate parameters BEAM1=8000/BEAM2=4000.
Outputs: full-records.json, summary.json.

Usage:
  python3 tg94-runner.py --mode screen --lo 0 --hi 800000 \
      --shard S --nshards 20 --out DIR [--workers 4]
  python3 tg94-runner.py --mode full --passers passers.bin \
      --plo 0 --phi 20000 --shard S --nshards 20 --out DIR
"""
import argparse
import bisect
import importlib.util
import json
import os
import struct
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "s94", os.path.join(HERE, "tg94-sweep.py"))
s94 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s94)
s94.BIN = os.path.join(HERE, "solverxt")
s94.LM = os.path.join(HERE, "lm.bin")

CELLS = s94.CELLS
PRIMERS = s94.PRIMERS
TOTAL = s94.TOTAL
THRESH = s94.THRESH
OFFS = [c["off"] for c in CELLS]


def locate(idx):
    ci = bisect.bisect_right(OFFS, idx) - 1
    return ci, PRIMERS[idx]


def run_one(args):
    name, text = args
    jp = os.path.join(TMP, name + ".job")
    with open(jp, "w") as f:
        f.write(text)
    t0 = time.time()
    try:
        cp = subprocess.run([s94.BIN, jp, s94.LM], capture_output=True,
                            text=True, timeout=1800)
        body = cp.stdout
    except Exception as e:
        body = f"RUNNER-ERROR {e}\n"
    os.remove(jp)
    return name, body, time.time() - t0


TMP = None


def run_batch(jobs, workers):
    results = {}
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for name, body, _dt in ex.map(run_one, jobs):
            results[name] = body
    return results


def main():
    global TMP
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["screen", "full"], required=True)
    ap.add_argument("--lo", type=int, default=0)
    ap.add_argument("--hi", type=int, default=0)
    ap.add_argument("--passers", default=None)
    ap.add_argument("--plo", type=int, default=0)
    ap.add_argument("--phi", type=int, default=0)
    ap.add_argument("--shard", type=int, required=True)
    ap.add_argument("--nshards", type=int, default=20)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    TMP = os.path.join(a.out, "tmp")
    os.makedirs(TMP, exist_ok=True)

    if a.mode == "screen":
        per = (a.hi - a.lo + a.nshards - 1) // a.nshards
        lo = a.lo + a.shard * per
        hi = min(a.hi, lo + per)
        idxs = list(range(lo, hi))
    else:
        raw = open(a.passers, "rb").read()
        parr = struct.unpack(f"<{len(raw) // 4}I", raw)
        per = (a.phi - a.plo + a.nshards - 1) // a.nshards
        lo = a.plo + a.shard * per
        hi = min(a.phi, lo + per)
        idxs = [parr[i] for i in range(lo, hi)]
    print(f"mode={a.mode} shard {a.shard}: {len(idxs)} pairs "
          f"[{lo}..{hi - 1}]", flush=True)

    beam = s94.CHEAP if a.mode == "screen" else s94.GATE
    t0 = time.time()
    jobs = []
    meta = []
    for idx in idxs:
        ci, primer = locate(idx)
        dst, ct_job = s94.cell_jobs_base(ci)
        jobs.append((f"p{idx:09d}",
                     s94.job_text_fast(dst, ct_job, primer, *beam)))
        meta.append((idx, ci, primer))
    bodies = run_batch(jobs, a.workers)
    wall = time.time() - t0

    if a.mode == "screen":
        npass_p = npass_x = ninf = nerr = 0
        hist = {}
        passers = []
        for idx, ci, primer in meta:
            rec = s94.parse_result_text(bodies[f"p{idx:09d}"])
            if rec.get("infeasible"):
                ninf += 1
                continue
            if rec.get("error") or rec.get("polished") is None:
                nerr += 1
                continue
            pol = rec["polished"]
            con = rec["constructive"]
            b = round(pol * 20) / 20
            hist[b] = hist.get(b, 0) + 1
            pp = 1 if pol >= THRESH else 0
            px = 1 if (not pp and con is not None and con >= THRESH) else 0
            if pp:
                npass_p += 1
            if px:
                npass_x += 1
            if pp or px:
                passers.append((idx, pol, con, rec.get("detA") or ""))
        with open(os.path.join(a.out, "passers.tsv"), "w") as f:
            for idx, pol, con, deta in passers:
                f.write(f"{idx}\t{pol:.4f}\t"
                        f"{con:.4f}\t{deta}\n")
        with open(os.path.join(a.out, "hist.tsv"), "w") as f:
            for b in sorted(hist):
                f.write(f"{b:.2f}\t{hist[b]}\n")
        summary = {"mode": "screen", "shard": a.shard, "lo": lo,
                   "hi": hi, "pairs": len(idxs), "pass_pol": npass_p,
                   "pass_union_extra": npass_x, "infeasible": ninf,
                   "errors": nerr, "wall_s": round(wall, 1),
                   "jobs_per_s": round(len(idxs) / wall, 2) if wall else 0}
    else:
        records = []
        ninf = nerr = 0
        for idx, ci, primer in meta:
            rec = s94.parse_result_text(bodies[f"p{idx:09d}"])
            c = CELLS[ci]
            if rec.get("infeasible"):
                ninf += 1
                records.append({"idx": idx, "w": c["w"], "conv": c["c"],
                                "order": c["o"], "primer": primer,
                                "infeasible": True})
            elif rec.get("error") or rec.get("polished") is None:
                nerr += 1
                records.append({"idx": idx, "w": c["w"], "conv": c["c"],
                                "order": c["o"], "primer": primer,
                                "error": rec.get("error", "no-result")})
            else:
                rec.update({"idx": idx, "w": c["w"], "conv": c["c"],
                            "order": c["o"], "primer": primer})
                records.append(rec)
        with open(os.path.join(a.out, "full-records.json"), "w") as f:
            json.dump(records, f)
        summary = {"mode": "full", "shard": a.shard, "lo": lo, "hi": hi,
                   "pairs": len(idxs), "infeasible": ninf, "errors": nerr,
                   "wall_s": round(wall, 1)}
    with open(os.path.join(a.out, "summary.json"), "w") as f:
        json.dump(summary, f)
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    main()
