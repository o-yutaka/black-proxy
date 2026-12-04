#!/usr/bin/env python3
"""Round 94 TGEXT sweep machinery (from round 76 TSWEEP master, payload loader replaced by the chunked round-94 loader; job generation, screen/full logic and RESULT parsing verbatim).

Screens all 4,162,462 enumerated stage-2 survivors of the round-53
order-A map with round 66's cheap-beam screen (BEAM1=200/BEAM2=100,
threshold polished >= -5.4217, union with constructive >= -5.4217),
then full gate-parameter completions (BEAM1=8000/BEAM2=4000) for
every screen survivor. Chunked and resumable: per-job .out files,
per-chunk part files, state.json rewritten after every chunk.

Usage:
  python3 sweep76.py run [--workers N] [--chunk N]
  python3 sweep76.py jobtext W CONV ORDERCSV PRIMER BEAM1 BEAM2
      (print one job file's text; validation only)
Payload files expected in the working dir: round76-header.json,
round76-primers.bin.
"""
import json
import os
import re
import struct
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "solverxt")
LM = "/mnt/c/Users/user/round55/x/lm.bin"
THRESH = -5.4217
GATE = (8000, 4000)
CHEAP = (200, 100)

# ---------- ported machinery (round66-solverxt.py / round55-harness.py) ----
def grid_tables(w):
    q, r = divmod(97, w)
    heights = [q + 1 if j < r else q for j in range(w)]
    colcells = [[row * w + j for row in range(heights[j])] for j in range(w)]
    rowmajor = [row * w + j for row in range(max(heights))
                for j in range(w) if row < heights[j]]
    assert len(rowmajor) == 97
    return heights, colcells, rowmajor


def src_convA(order, colcells):
    src = []
    for j in order:
        src.extend(colcells[j])
    return src


def src_convB(order, colcells, rowmajor):
    cellsrc = [None] * 97
    t = 0
    for j in order:
        for cell in colcells[j]:
            cellsrc[cell] = t
            t += 1
    return [cellsrc[cell] for cell in rowmajor]


def src_for(w, conv, order):
    _, colcells, rowmajor = grid_tables(w)
    if conv == "A":
        return src_convA(order, colcells)
    return src_convB(order, colcells, rowmajor)


def dst_of(src):
    dst = [0] * 97
    for i, s in enumerate(src):
        dst[s] = i
    return dst


def gen_full_stream(digs, variant, base, n=97):
    L = len(digs)
    d = list(digs)
    while len(d) < n:
        i = len(d)
        d.append((d[i - L] + d[i - L + 1]) % base if variant == "V1"
                 else (d[i - L] + d[i - 1]) % base)
    return d[:n]


# ---------- payload ----------
HDR = json.load(open(os.path.join(HERE, "header94.json")))
CT_K4 = HDR["ct"]
CRIB_PT = HDR["cribpt"]
CRIB_POS = HDR["cribpos"]
CELLS = HDR["cells"]
TOTAL = HDR["total"]

# Round 94: primers ship as chunk files primers/pNNN.bin, each
# holding CHUNK_PRIMERS uint32 LE (last one short). Sequential
# access with a one-chunk cache; PRIMERS[idx] interface preserved.
CHUNK_PRIMERS = 5000000


class ChunkedPrimers:
    def __init__(self, total):
        self.total = total
        self._ci = -1
        self._data = ()

    def __getitem__(self, idx):
        if idx < 0 or idx >= self.total:
            raise IndexError(idx)
        ci = idx // CHUNK_PRIMERS
        if ci != self._ci:
            p = os.path.join(HERE, "primers", f"p{ci:03d}.bin")
            with open(p, "rb") as f:
                raw = f.read()
            self._data = struct.unpack(f"<{len(raw) // 4}I", raw)
            self._ci = ci
        return self._data[idx - ci * CHUNK_PRIMERS]


PRIMERS = ChunkedPrimers(TOTAL)

# per-cell cached (dst, ct_job)
_cellcache = {}


def cell_jobs_base(ci):
    if ci in _cellcache:
        return _cellcache[ci]
    c = CELLS[ci]
    dst = dst_of(src_for(c["w"], c["c"], tuple(c["o"])))
    ct_job = "".join(CT_K4[dst[t]] for t in range(97))
    _cellcache[ci] = (dst, ct_job)
    if len(_cellcache) > 64:
        _cellcache.pop(next(iter(_cellcache)))
    return dst, ct_job


def job_text(w, conv, order, primer, beam1, beam2):
    dst = dst_of(src_for(w, conv, tuple(order)))
    ct_job = "".join(CT_K4[dst[t]] for t in range(97))
    return job_text_fast(dst, ct_job, primer, beam1, beam2)


def job_text_fast(dst, ct_job, primer, beam1, beam2):
    digs = [int(ch) for ch in f"{primer:05d}"]
    ks = gen_full_stream(digs, "V1", 10)
    ks_job = "".join(str(ks[dst[t]]) for t in range(97))
    lines = [f"CT={ct_job}",
             "CRIBPOS=" + ",".join(str(p) for p in CRIB_POS),
             f"CRIBPT={CRIB_PT}",
             "VARIANT=V1",
             "BASE=10",
             f"PRIMER={primer:05d}",
             f"KEYSTREAM={ks_job}",
             f"BEAM1={beam1}",
             f"BEAM2={beam2}",
             "MU=-6.0",
             "MU3=-3.9",
             "TRIW=0.7",
             "POLISH=1"]
    return "\n".join(lines) + "\n"


# ---------- RESULT parsing (round66 parse_result_text, verbatim fields) ----
KV_RE = re.compile(r"(\w+)=([^\s]+)")


def parse_result_text(txt):
    line = None
    for ln in txt.splitlines():
        if ln.startswith("RESULT"):
            line = ln
    if line is None:
        return {"error": txt[-400:]}
    if "INFEASIBLE" in line:
        kv = dict(KV_RE.findall(line))
        return {"primer": kv.get("primer"), "infeasible": True}
    kv = dict(KV_RE.findall(line))

    def fl(k):
        return float(kv[k]) if k in kv else None
    return {"primer": kv.get("primer"), "ncomp": kv.get("ncomp"),
            "detA": kv.get("detA"), "constructive": fl("constructive"),
            "polished": fl("polished"), "dec": kv.get("dec"),
            "decp": kv.get("decp"), "PA": kv.get("PA"),
            "CA": kv.get("CA"), "PAp": kv.get("PAp"),
            "CAp": kv.get("CAp"), "acc": fl("acc"),
            "accp": fl("accp"), "solver_time": fl("time")}


# ---------- state ----------
STATE_P = os.path.join(HERE, "state.json")


def load_state():
    if os.path.exists(STATE_P):
        return json.load(open(STATE_P))
    return {"phase": "screen", "next_chunk": 0, "screen_pairs": 0,
            "pass_pol": 0, "pass_union_extra": 0, "infeasible": 0,
            "errors": 0, "full_done": 0, "started": time.time(),
            "updated": time.time()}


def save_state(st):
    st["updated"] = time.time()
    tmp = STATE_P + ".tmp"
    with open(tmp, "w") as f:
        json.dump(st, f)
    os.replace(tmp, STATE_P)


def log(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(os.path.join(HERE, "sweep.log"), "a") as f:
        f.write(line + "\n")


# ---------- job running ----------
def run_jobs(jobs, outdir, workers):
    """jobs: list of (name, text). Writes .out per job (skip existing)."""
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
            cp = subprocess.run([BIN, jp, LM], capture_output=True,
                                text=True, timeout=1800)
            body = cp.stdout
        except Exception as e:  # recorded as error row at parse time
            body = f"RUNNER-ERROR {e}\n"
        with open(outp + ".tmp", "w") as f:
            f.write(body)
            f.write(f"\nWALL={time.time() - t0:.2f}\n")
        os.replace(outp + ".tmp", outp)
        os.remove(jp)
        return name

    with ThreadPoolExecutor(max_workers=workers) as ex:
        for _ in ex.map(one, jobs):
            pass


def iter_pairs():
    for ci, c in enumerate(CELLS):
        off = c["off"]
        for k in range(c["n"]):
            yield off + k, ci, PRIMERS[off + k]


# ---------- screen phase ----------
def screen(workers, chunk):
    st = load_state()
    if st["phase"] != "screen":
        return st
    parts = os.path.join(HERE, "screen-parts")
    kept = os.path.join(HERE, "kept-out")
    os.makedirs(parts, exist_ok=True)
    os.makedirs(kept, exist_ok=True)
    nchunks = (TOTAL + chunk - 1) // chunk
    pairs = None
    for ch in range(st["next_chunk"], nchunks):
        lo, hi = ch * chunk, min(TOTAL, (ch + 1) * chunk)
        if pairs is None:
            pairs = list(iter_pairs())
        cdir = os.path.join(HERE, f"work/s{ch:04d}")
        jdir = os.path.join(cdir, "jobs")
        odir = os.path.join(cdir, "outs")
        os.makedirs(jdir, exist_ok=True)
        jobs = []
        meta = []
        for idx, ci, primer in pairs[lo:hi]:
            dst, ct_job = cell_jobs_base(ci)
            name = f"p{idx:07d}"
            jobs.append((name, job_text_fast(dst, ct_job, primer,
                                             *CHEAP)))
            meta.append((idx, ci, primer))
        run_jobs(jobs, odir, workers)
        rows = []
        npass_p = npass_x = ninf = nerr = 0
        for idx, ci, primer in meta:
            outp = os.path.join(odir, f"p{idx:07d}.out")
            txt = open(outp).read() if os.path.exists(outp) else ""
            rec = parse_result_text(txt)
            c = CELLS[ci]
            if rec.get("infeasible"):
                ninf += 1
                rows.append((idx, c["w"], c["c"], primer, "", "", "",
                             1, 0, 0))
            elif rec.get("error") or rec.get("polished") is None:
                nerr += 1
                rows.append((idx, c["w"], c["c"], primer, "", "", "",
                             0, 0, 0))
            else:
                pol = rec["polished"]
                con = rec["constructive"]
                pp = 1 if pol >= THRESH else 0
                px = 1 if (not pp and con is not None
                           and con >= THRESH) else 0
                if pp:
                    npass_p += 1
                if px:
                    npass_x += 1
                if pp or px:
                    dstk = os.path.join(kept, f"p{idx:07d}.out")
                    if not os.path.exists(dstk):
                        with open(dstk, "w") as f:
                            f.write(txt)
                rows.append((idx, c["w"], c["c"], primer,
                             f"{pol:.4f}",
                             f"{con:.4f}" if con is not None else "",
                             rec.get("detA") or "", 0, pp, px))
        part = os.path.join(parts, f"part-{ch:04d}.tsv")
        with open(part + ".tmp", "w") as f:
            for r in rows:
                f.write("\t".join(str(x) for x in r) + "\n")
        os.replace(part + ".tmp", part)
        st["next_chunk"] = ch + 1
        st["screen_pairs"] += len(meta)
        st["pass_pol"] += npass_p
        st["pass_union_extra"] += npass_x
        st["infeasible"] += ninf
        st["errors"] += nerr
        save_state(st)
        log(f"screen chunk {ch + 1}/{nchunks} pairs {lo}-{hi - 1} "
            f"pass_pol={npass_p} union_extra={npass_x} inf={ninf} "
            f"err={nerr} total_pass={st['pass_pol'] + st['pass_union_extra']}")
        subprocess.run(["rm", "-rf", cdir])
    st["phase"] = "full"
    save_state(st)
    log("SCREEN COMPLETE")
    return st


# ---------- full-completion phase ----------
def collect_passers():
    out = []
    parts = os.path.join(HERE, "screen-parts")
    for fn in sorted(os.listdir(parts)):
        if not fn.endswith(".tsv"):
            continue
        for ln in open(os.path.join(parts, fn)):
            f = ln.rstrip("\n").split("\t")
            if len(f) == 10 and (f[8] == "1" or f[9] == "1"):
                out.append((int(f[0]), int(f[1]), f[2], int(f[3])))
    return out


def full(workers, chunk=2000):
    st = load_state()
    if st["phase"] != "full":
        return st
    passers = collect_passers()
    log(f"full phase: {len(passers)} screen survivors")
    parts = os.path.join(HERE, "full-parts")
    fdir = os.path.join(HERE, "full-out")
    os.makedirs(parts, exist_ok=True)
    os.makedirs(fdir, exist_ok=True)
    # pair idx -> (cell, primer) recomputed from cell offsets:
    import bisect
    offs = [c["off"] for c in CELLS]

    def locate(idx):
        ci = bisect.bisect_right(offs, idx) - 1
        return ci, PRIMERS[idx]

    nchunks = (len(passers) + chunk - 1) // chunk
    done_chunks = st.get("full_next_chunk", 0)
    for ch in range(done_chunks, nchunks):
        sel = passers[ch * chunk:(ch + 1) * chunk]
        jobs = []
        for idx, w, conv, primer in sel:
            ci, pr = locate(idx)
            assert pr == primer
            dst, ct_job = cell_jobs_base(ci)
            jobs.append((f"p{idx:07d}",
                         job_text_fast(dst, ct_job, primer, *GATE)))
        run_jobs(jobs, fdir, workers)
        rows = []
        for idx, w, conv, primer in sel:
            outp = os.path.join(fdir, f"p{idx:07d}.out")
            txt = open(outp).read() if os.path.exists(outp) else ""
            rec = parse_result_text(txt)
            if rec.get("infeasible"):
                rows.append({"idx": idx, "w": w, "conv": conv,
                             "primer": primer, "infeasible": True})
            elif rec.get("error") or rec.get("polished") is None:
                rows.append({"idx": idx, "w": w, "conv": conv,
                             "primer": primer,
                             "error": rec.get("error", "no-result")})
            else:
                rec.update({"idx": idx, "w": w, "conv": conv,
                            "primer": primer})
                rows.append(rec)
        part = os.path.join(parts, f"part-{ch:04d}.json")
        with open(part + ".tmp", "w") as f:
            json.dump(rows, f)
        os.replace(part + ".tmp", part)
        st["full_next_chunk"] = ch + 1
        st["full_done"] = sum(1 for _ in rows) + ch * chunk
        save_state(st)
        log(f"full chunk {ch + 1}/{nchunks} done")
    st["phase"] = "done"
    save_state(st)
    with open(os.path.join(HERE, "DONE"), "w") as f:
        f.write("done\n")
    log("ALL DONE")
    return st


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "jobtext":
        w = int(sys.argv[2]); conv = sys.argv[3]
        order = [int(x) for x in sys.argv[4].split(",")]
        primer = int(sys.argv[5])
        b1 = int(sys.argv[6]); b2 = int(sys.argv[7])
        sys.stdout.write(job_text(w, conv, order, primer, b1, b2))
        return
    workers = 12
    chunk = 40000
    args = sys.argv[1:]
    if "--workers" in args:
        workers = int(args[args.index("--workers") + 1])
    if "--chunk" in args:
        chunk = int(args[args.index("--chunk") + 1])
    log(f"sweep76 start workers={workers} chunk={chunk} total={TOTAL}")
    st = screen(workers, chunk)
    full(workers)
    log("sweep76 exit")


if __name__ == "__main__":
    main()
