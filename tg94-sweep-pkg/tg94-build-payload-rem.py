#!/usr/bin/env python3
"""Round 94 TGEXT — REMAINDER payload builder (GH offensive, 2026-12-04).

Variant of tg94-build-payload.py: instead of the section-1.3 ladder
slice (300 < n1 <= 625, already screened NO LEAD in round 94 section
2), this selects the enumerated-but-unscreened remainder band
625 < n1 <= 5000 from the same enum artifacts and writes the payload
in tg94-sweep.py format:
  header94.json   {ct, cribpt, cribpos, cells:[{w,c,o,off,n}], total}
  primers/pNNN.bin  uint32 LE chunks of 5,000,000
Global pair index = position in this remainder payload (map order).
Expected total: 142,155,197 - 2,841,728 = 139,313,469 pairs.
"""
import argparse
import itertools
import json
import os
import struct

CHUNK = 5000000
LO_N1 = 625        # exclusive: the capped slice already screened
HI_N1 = 5000       # inclusive: S0 boundary


def cell_sequence():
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

    cells = {}
    for s in range(20):
        d = os.path.join(a.enumdir, f"tg94-enum-{s}")
        meta = json.load(open(os.path.join(d, "cells.json")))
        for m in meta:
            cells[m["mi"]] = (m["n1"], m["n2"], s, m["off"])
    mis = sorted(cells)
    print(f"enum cells recovered: {len(mis)}")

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
            if LO_N1 < cells[mi][0] <= HI_N1 and cells[mi][1] > 0}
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
        json.dump({"band": f"{LO_N1} < n1 <= {HI_N1}",
                   "payload_pairs": off,
                   "payload_cells": len(hdr_cells)}, f)
    print(f"remainder payload: {len(hdr_cells)} cells, {off} pairs")
    assert off == 139313469, off


if __name__ == "__main__":
    main()
