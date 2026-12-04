#!/usr/bin/env python3
"""
Round 95 GitHub Actions shard runner: SOLVERX completions for the
new-base Gromark survivors (full 24-crib jobs, round 95 section 1.4).
Reads round95-jobs.txt (idx variant base L primer_encoded), takes a
contiguous shard, generates each job in a temp dir, runs ./solverx
(compiled from round55-solverx.c) with 4 workers, appends
{"idx":..., "result": "RESULT ..."} lines to out/results.jsonl.
Primer encoding: digit value v is the single char chr(48+v); the
solver parses PRIMER as char-'0' (exact for v in 0..15).
"""
import argparse
import json
import os
import subprocess
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor

CT = ("OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYP"
      "VTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR")
CRIB_POS = list(range(21, 34)) + list(range(63, 74))
CRIB_PT = "EASTNORTHEAST" + "BERLINCLOCK"
HERE = os.path.dirname(os.path.abspath(__file__))
SOLVER = os.path.join(HERE, "solverx")
LM = os.path.join(HERE, "round55-lm.bin")


def job_text(variant, base, primer):
    lines = [f"CT={CT}",
             "CRIBPOS=" + ",".join(str(p) for p in CRIB_POS),
             f"CRIBPT={CRIB_PT}",
             f"VARIANT={variant}",
             f"BASE={base}",
             f"PRIMER={primer}",
             "BEAM1=8000", "BEAM2=4000", "MU=-6.0", "MU3=-3.9",
             "TRIW=0.7", "POLISH=1"]
    return "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shard", type=int, required=True)
    ap.add_argument("--nshards", type=int, default=20)
    ap.add_argument("--out", default="out")
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()

    rows = []
    with open(os.path.join(HERE, "round95-jobs.txt")) as f:
        for ln in f:
            p = ln.split()
            rows.append((int(p[0]), p[1], int(p[2]), int(p[3]), p[4]))
    n = len(rows)
    per = (n + args.nshards - 1) // args.nshards
    mine = rows[args.shard * per:(args.shard + 1) * per]
    print(f"shard {args.shard}/{args.nshards}: {len(mine)} jobs "
          f"(idx {mine[0][0]}..{mine[-1][0]})", flush=True)
    os.makedirs(args.out, exist_ok=True)
    outp = os.path.join(args.out, "results.jsonl")
    lock = threading.Lock()
    out = open(outp, "a")
    cnt = [0]
    t00 = time.time()

    def one(row):
        idx, variant, base, L, primer = row
        with tempfile.NamedTemporaryFile("w", suffix=".job",
                                         delete=False) as tf:
            tf.write(job_text(variant, base, primer))
            path = tf.name
        try:
            cp = subprocess.run([SOLVER, path, LM], capture_output=True,
                                text=True, timeout=1200)
            line = None
            for ln in cp.stdout.splitlines():
                if ln.startswith("RESULT"):
                    line = ln
            if line is None:
                rec = {"idx": idx, "error": (cp.stdout[-300:] +
                                             cp.stderr[-300:])}
            else:
                rec = {"idx": idx, "result": line}
        except Exception as ex:  # keep the shard alive
            rec = {"idx": idx, "error": f"runner exception: {ex}"}
        finally:
            try:
                os.unlink(path)
            except OSError:
                pass
        with lock:
            out.write(json.dumps(rec) + "\n")
            out.flush()
            cnt[0] += 1
            if cnt[0] % 200 == 0:
                el = time.time() - t00
                print(f"  {cnt[0]}/{len(mine)} ({el:.0f}s, "
                      f"{cnt[0] / el:.2f} jobs/s)", flush=True)
        return rec

    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        list(ex.map(one, mine))
    out.close()
    print(f"shard {args.shard} done: {cnt[0]} jobs in "
          f"{time.time() - t00:.0f}s", flush=True)


if __name__ == "__main__":
    main()
