#!/usr/bin/env python3
"""Round 76 TSWEEP — portable shard runner (Kaggle / Colab / any Linux).

Screens a given list of 40,000-pair chunks of the round-76 universe
with round 66's cheap-beam screen, machinery verbatim from sweep76.py
(bundled), solver compiled from round66-solverxt.c (bundled), LM
lm.bin (bundled). Outputs, in --out dir:
  work/s{ch:04d}/outs/p{idx:07d}.out   per-job results (PC format)
  screen-parts/part-{ch:04d}.tsv       per-chunk rows (PC format)
  progress.json                        rewritten per sync batch
  sync/outs-{ch}-{n}.tgz               tar batches of new .out files
                                       (for Drive staging / harvest)
Resumable: existing .out files are never recomputed; progress.json
tracks screened counts per chunk.

Usage:
  python3 shard-runner.py --chunks 94,95 --out /path/out \
      [--workers N] [--sync-every 5000] [--full] [--stop-file PATH]
--full additionally runs gate-parameter completions for this shard's
screen passers into full-out/ (same sync mechanism, prefix full-).
"""
import argparse
import bisect
import importlib.util
import io
import json
import os
import subprocess
import sys
import tarfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "s76", os.path.join(HERE, "sweep76.py"))
s76 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s76)
s76.BIN = os.path.join(HERE, "solverxt")
s76.LM = os.path.join(HERE, "lm.bin")

CHUNK = 40000
TOTAL = s76.TOTAL
CELLS = s76.CELLS
PRIMERS = s76.PRIMERS


def chunk_pairs(ch):
    lo, hi = ch * CHUNK, min(TOTAL, (ch + 1) * CHUNK)
    out = []
    for ci, c in enumerate(CELLS):
        off, n = c["off"], c["n"]
        a, b = max(lo, off), min(hi, off + n)
        if a < b:
            for idx in range(a, b):
                out.append((idx, ci, PRIMERS[idx]))
    return out


class Runner:
    def __init__(self, outdir, workers, sync_every):
        self.outdir = outdir
        self.workers = workers
        self.sync_every = sync_every
        self.syncdir = os.path.join(outdir, "sync")
        os.makedirs(self.syncdir, exist_ok=True)
        self.prog_p = os.path.join(outdir, "progress.json")
        self.prog = {"chunks": {}, "full_done": 0, "started": time.time()}
        if os.path.exists(self.prog_p):
            self.prog = json.load(open(self.prog_p))
        self.unsynced = []  # relpaths (from outdir) awaiting tar-sync
        self.sync_n = self.prog.get("sync_n", 0)
        self.sync_lock = threading.Lock()

    def save_prog(self):
        self.prog["sync_n"] = self.sync_n
        self.prog["updated"] = time.time()
        tmp = self.prog_p + ".tmp"
        with open(tmp, "w") as f:
            json.dump(self.prog, f)
        os.replace(tmp, self.prog_p)

    def sync(self, force=False):
        # Locked: worker threads can hit the sync threshold simultaneously;
        # the unlocked version raced on progress.json.tmp in save_prog()
        # (FileNotFoundError killed the runner; Kaggle shard B/C, round 76).
        with self.sync_lock:
            if not self.unsynced:
                return
            self.sync_n += 1
            name = f"batch-{self.sync_n:05d}.tgz"
            buf = io.BytesIO()
            with tarfile.open(fileobj=buf, mode="w:gz",
                              compresslevel=6) as tf:
                for rp in self.unsynced:
                    tf.add(os.path.join(self.outdir, rp), arcname=rp)
            with open(os.path.join(self.syncdir, name + ".tmp"), "wb") as f:
                f.write(buf.getvalue())
            os.replace(os.path.join(self.syncdir, name + ".tmp"),
                       os.path.join(self.syncdir, name))
            self.unsynced = []
            self.save_prog()

    def run_jobs(self, jobs, outdir):
        os.makedirs(outdir, exist_ok=True)

        def one(job):
            name, text = job
            outp = os.path.join(outdir, name + ".out")
            if os.path.exists(outp):
                return name
            jp = os.path.join(outdir, name + ".job")
            with open(jp, "w") as f:
                f.write(text)
            t0 = time.time()
            try:
                cp = subprocess.run([s76.BIN, jp, s76.LM],
                                    capture_output=True, text=True,
                                    timeout=1800)
                body = cp.stdout
            except Exception as e:
                body = f"RUNNER-ERROR {e}\n"
            with open(outp + ".tmp", "w") as f:
                f.write(body)
                f.write(f"\nWALL={time.time() - t0:.2f}\n")
            os.replace(outp + ".tmp", outp)
            os.remove(jp)
            self.unsynced.append(os.path.relpath(outp, self.outdir))
            if len(self.unsynced) >= self.sync_every:
                self.sync()
            return name

        with ThreadPoolExecutor(max_workers=self.workers) as ex:
            for _ in ex.map(one, jobs):
                pass

    def screen_chunk(self, ch):
        pairs = chunk_pairs(ch)
        odir = os.path.join(self.outdir, f"work/s{ch:04d}/outs")
        jobs, meta = [], []
        for idx, ci, primer in pairs:
            dst, ct_job = s76.cell_jobs_base(ci)
            jobs.append((f"p{idx:07d}", s76.job_text_fast(
                dst, ct_job, primer, *s76.CHEAP)))
            meta.append((idx, ci, primer))
        self.run_jobs(jobs, odir)
        rows = []
        npass = 0
        for idx, ci, primer in meta:
            outp = os.path.join(odir, f"p{idx:07d}.out")
            txt = open(outp).read() if os.path.exists(outp) else ""
            rec = s76.parse_result_text(txt)
            c = CELLS[ci]
            if rec.get("infeasible"):
                rows.append((idx, c["w"], c["c"], primer, "", "", "",
                             1, 0, 0))
            elif rec.get("error") or rec.get("polished") is None:
                rows.append((idx, c["w"], c["c"], primer, "", "", "",
                             0, 0, 0))
            else:
                pol, con = rec["polished"], rec["constructive"]
                pp = 1 if pol >= s76.THRESH else 0
                px = 1 if (not pp and con is not None
                           and con >= s76.THRESH) else 0
                npass += pp + px
                rows.append((idx, c["w"], c["c"], primer, f"{pol:.4f}",
                             f"{con:.4f}" if con is not None else "",
                             rec.get("detA") or "", 0, pp, px))
        parts = os.path.join(self.outdir, "screen-parts")
        os.makedirs(parts, exist_ok=True)
        with open(os.path.join(parts, f"part-{ch:04d}.tsv"), "w") as f:
            for r in rows:
                f.write("\t".join(str(x) for x in r) + "\n")
        self.unsynced.append(f"screen-parts/part-{ch:04d}.tsv")
        self.prog["chunks"][str(ch)] = {"pairs": len(meta), "pass": npass}
        self.sync(force=True)
        print(f"chunk {ch} screened: {len(meta)} pairs, {npass} passers",
              flush=True)

    def full_phase(self):
        passers = []
        parts = os.path.join(self.outdir, "screen-parts")
        for fn in sorted(os.listdir(parts)):
            if not fn.endswith(".tsv"):
                continue
            for ln in open(os.path.join(parts, fn)):
                f = ln.rstrip("\n").split("\t")
                if len(f) == 10 and (f[8] == "1" or f[9] == "1"):
                    passers.append((int(f[0]), int(f[3])))
        offs = [c["off"] for c in CELLS]
        fdir = os.path.join(self.outdir, "full-out")
        jobs = []
        for idx, primer in passers:
            ci = bisect.bisect_right(offs, idx) - 1
            assert PRIMERS[idx] == primer
            dst, ct_job = s76.cell_jobs_base(ci)
            jobs.append((f"p{idx:07d}", s76.job_text_fast(
                dst, ct_job, primer, *s76.GATE)))
        self.run_jobs(jobs, fdir)
        self.prog["full_done"] = len(passers)
        self.sync(force=True)
        print(f"full phase: {len(passers)} completions", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chunks", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--sync-every", type=int, default=5000)
    ap.add_argument("--full", action="store_true")
    a = ap.parse_args()
    r = Runner(a.out, a.workers, a.sync_every)
    for ch in [int(x) for x in a.chunks.split(",")]:
        if str(ch) not in r.prog["chunks"]:
            r.screen_chunk(ch)
    if a.full:
        r.full_phase()
    r.sync(force=True)
    print("SHARD DONE", flush=True)


if __name__ == "__main__":
    main()
