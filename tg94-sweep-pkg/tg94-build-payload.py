#!/usr/bin/env python3
"""Round 94 TGEXT — build the screen/full payload from enum artifacts.

Run inside a GitHub Actions job after downloading the 20 enum
artifacts (dirs tg94-enum-<s>/ each holding cells.json + primers.bin)
into --enumdir. Applies the round-94 §1.3 amendment ladder to the
exact enumerated counts, writes the final slice's payload into
--outdir in tg94-sweep.py format:
  header94.json   {ct, cribpt, cribpos, cells:[{w,c,o,off,n}], total}
  primers/pNNN.bin  uint32 LE chunks of 5,000,000
and ladder.json with the exact pair count at every ladder cap.
Cell (w, conv, order) is regenerated from the map index mi (map
order: w4A..w9B blocks, lexicographic orders — VM-verified).
Deterministic: every job that runs this on the same artifacts
derives the same cap and the same payload.
"""
import argparse
import itertools
import json
import os
import struct

CHUNK = 5000000
BOUND = 40000000


def cell_sequence():
    """Yield (mi, w, conv, order) over the map's full cell sequence
    (w4A..w9B blocks, lexicographic orders — VM-verified)."""
    mi = 0
    for w in range(4, 10):
        for conv in ("A", "B"):
            for order in itertools.permutations(range(w)):
                yield mi, w, conv, list(order)
                mi += 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--enumdir", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()

    cells = {}   # mi -> (n1, n2, shard, off_in_shard)
    for s in range(20):
        d = os.path.join(a.enumdir, f"tg94-enum-{s}")
        meta = json.load(open(os.path.join(d, "cells.json")))
        for m in meta:
            cells[m["mi"]] = (m["n1"], m["n2"], s, m["off"])
    mis = sorted(cells)
    print(f"enum cells recovered: {len(mis)}")

    # amendment ladder (round94 §1.3): exact pair counts by cap
    ladder = []
    cap = 5000
    while True:
        p = sum(cells[mi][1] for mi in mis if cells[mi][0] <= cap)
        ladder.append({"cap": cap, "pairs": p})
        if p <= BOUND or cap <= 1:
            break
        cap //= 2
    final_cap = ladder[-1]["cap"]
    print("ladder:", ladder)

    os.makedirs(os.path.join(a.outdir, "primers"), exist_ok=True)
    shard_raw = {}
    hdr_cells = []
    off = 0
    chunk_idx = 0
    chunk_buf = []

    def flush_chunk(final=False):
        nonlocal chunk_idx, chunk_buf
        if chunk_buf or final:
            p = os.path.join(a.outdir, "primers", f"p{chunk_idx:03d}.bin")
            with open(p, "wb") as f:
                f.write(struct.pack(f"<{len(chunk_buf)}I", *chunk_buf))
            chunk_idx += 1
            chunk_buf = []

    want = {mi: cells[mi] for mi in mis
            if cells[mi][0] <= final_cap and cells[mi][1] > 0}
    for mi, w, conv, order in cell_sequence():
        rec = want.get(mi)
        if rec is None:
            continue
        n1, n2, s, soff = rec
        if s not in shard_raw:
            shard_raw[s] = open(os.path.join(
                a.enumdir, f"tg94-enum-{s}", "primers.bin"), "rb").read()
        vals = struct.unpack_from(f"<{n2}I", shard_raw[s], soff * 4)
        hdr_cells.append({"w": w, "c": conv, "o": order, "off": off,
                          "n": n2})
        for v in vals:
            chunk_buf.append(v)
            if len(chunk_buf) == CHUNK:
                flush_chunk()
        off += n2
        if len(hdr_cells) == len(want):
            break
    flush_chunk(final=True)
    assert len(hdr_cells) == len(want), (len(hdr_cells), len(want))
    hdr = {"ct": "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR",
           "cribpt": "EASTNORTHEASTBERLINCLOCK",
           "cribpos": list(range(21, 34)) + list(range(63, 74)),
           "cells": hdr_cells, "total": off}
    with open(os.path.join(a.outdir, "header94.json"), "w") as f:
        json.dump(hdr, f)
    with open(os.path.join(a.outdir, "ladder.json"), "w") as f:
        json.dump({"ladder": ladder, "final_cap": final_cap,
                   "enum_cells": len(mis), "payload_pairs": off,
                   "payload_cells": len(hdr_cells)}, f)
    print(f"payload: {len(hdr_cells)} cells, {off} pairs, "
          f"final cap {final_cap}")


if __name__ == "__main__":
    main()
