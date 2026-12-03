#!/usr/bin/env python3
"""Round 76 §2.5 — keyword-width survivor sweep, GitHub Actions shard runner.

Screens this shard's slice of the 157,097 round-53c keyword-width
(w=10..14) stage-2 survivors with round 66's cheap-beam screen
(BEAM1=200/BEAM2=100, threshold polished >= -5.4217, union with
constructive >= -5.4217 — round 76 §1/§1.1 verbatim), then runs full
gate-parameter completions (BEAM1=8000/BEAM2=4000) for every passer.
Machinery: sweep76.py bundled in this package (round-66 port, verbatim).

Usage: python3 kw-runner.py --shard S --nshards 20 --out DIR [--workers 4]
Outputs in DIR:
  screen-part.tsv   round-76 10-column rows for this shard's pairs
  full-records.json parsed full-completion records for passers
  summary.json      counts, timings, measured jobs/s
"""
import argparse
import bisect
import importlib.util
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "s76", os.path.join(HERE, "sweep76.py"))
s76 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s76)
s76.BIN = os.path.join(HERE, "solverxt")
s76.LM = os.path.join(HERE, "lm.bin")

CELLS = s76.CELLS
PRIMERS = s76.PRIMERS
TOTAL = s76.TOTAL


def run_one(args):
    name, text, outdir = args
    jp = os.path.join(outdir, name + ".job")
    with open(jp, "w") as f:
        f.write(text)
    t0 = time.time()
    try:
        cp = subprocess.run([s76.BIN, jp, s76.LM], capture_output=True,
                            text=True, timeout=1800)
        body = cp.stdout
    except Exception as e:
        body = f"RUNNER-ERROR {e}\n"
    os.remove(jp)
    return name, body, time.time() - t0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shard", type=int, required=True)
    ap.add_argument("--nshards", type=int, default=20)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    tmp = os.path.join(a.out, "tmp")
    os.makedirs(tmp, exist_ok=True)

    per = (TOTAL + a.nshards - 1) // a.nshards
    lo, hi = a.shard * per, min(TOTAL, (a.shard + 1) * per)
    pairs = []
    for ci, c in enumerate(CELLS):
        coff, n = c["off"], c["n"]
        x, y = max(lo, coff), min(hi, coff + n)
        for idx in range(x, y):
            pairs.append((idx, ci, PRIMERS[idx]))
    print(f"shard {a.shard}: pairs {lo}..{hi - 1} ({len(pairs)})", flush=True)

    # ---- screen phase ----
    t0 = time.time()
    jobs = []
    for idx, ci, primer in pairs:
        dst, ct_job = s76.cell_jobs_base(ci)
        jobs.append((f"p{idx:07d}",
                     s76.job_text_fast(dst, ct_job, primer, *s76.CHEAP), tmp))
    results = {}
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        for name, body, _w in ex.map(run_one, jobs):
            results[name] = body
    t_screen = time.time() - t0

    rows = []
    passers = []
    ninf = nerr = npass_p = npass_x = 0
    detA_pass = []
    for idx, ci, primer in pairs:
        txt = results[f"p{idx:07d}"]
        rec = s76.parse_result_text(txt)
        c = CELLS[ci]
        if rec.get("infeasible"):
            ninf += 1
            rows.append((idx, c["w"], c["c"], primer, "", "", "", 1, 0, 0))
        elif rec.get("error") or rec.get("polished") is None:
            nerr += 1
            rows.append((idx, c["w"], c["c"], primer, "", "", "", 0, 0, 0))
        else:
            pol, con = rec["polished"], rec["constructive"]
            pp = 1 if pol >= s76.THRESH else 0
            px = 1 if (not pp and con is not None
                       and con >= s76.THRESH) else 0
            npass_p += pp
            npass_x += px
            if pp or px:
                passers.append((idx, ci, primer))
                if rec.get("detA"):
                    detA_pass.append(int(rec["detA"]))
            rows.append((idx, c["w"], c["c"], primer, f"{pol:.4f}",
                         f"{con:.4f}" if con is not None else "",
                         rec.get("detA") or "", 0, pp, px))
    with open(os.path.join(a.out, "screen-part.tsv"), "w") as f:
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    print(f"screen done: {len(pairs)} pairs in {t_screen:.1f}s "
          f"({len(pairs) / t_screen:.2f} jobs/s wall, {a.workers} workers); "
          f"pass_pol={npass_p} union_extra={npass_x} inf={ninf} err={nerr}",
          flush=True)

    # ---- full-completion phase ----
    t1 = time.time()
    fjobs = []
    for idx, ci, primer in passers:
        dst, ct_job = s76.cell_jobs_base(ci)
        fjobs.append((f"p{idx:07d}",
                      s76.job_text_fast(dst, ct_job, primer, *s76.GATE), tmp))
    fresults = {}
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        for name, body, _w in ex.map(run_one, fjobs):
            fresults[name] = body
    t_full = time.time() - t1
    records = []
    for idx, ci, primer in passers:
        rec = s76.parse_result_text(fresults[f"p{idx:07d}"])
        rec.update({"idx": idx, "w": CELLS[ci]["w"],
                    "conv": CELLS[ci]["c"], "kw": CELLS[ci].get("kw"),
                    "primer": primer})
        records.append(rec)
    with open(os.path.join(a.out, "full-records.json"), "w") as f:
        json.dump(records, f)
    summary = {"shard": a.shard, "pairs": len(pairs), "lo": lo, "hi": hi,
               "screen_wall_s": round(t_screen, 2),
               "screen_jobs_per_s": round(len(pairs) / t_screen, 3),
               "workers": a.workers,
               "pass_pol": npass_p, "pass_union_extra": npass_x,
               "infeasible": ninf, "errors": nerr,
               "full_count": len(records),
               "full_wall_s": round(t_full, 2),
               "detA_pass_mean": (round(sum(detA_pass) / len(detA_pass), 2)
                                  if detA_pass else None),
               "total_wall_s": round(time.time() - t0, 2)}
    with open(os.path.join(a.out, "summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
    print(f"full done: {len(records)} completions in {t_full:.1f}s",
          flush=True)
    print("SHARD DONE", flush=True)


if __name__ == "__main__":
    main()
