#!/usr/bin/env python3
"""Round 94 TGEXT — merge screen passers from downloaded artifacts.

Reads every passers.tsv under --root (any depth; files from all
screen waves), writes passers.bin (uint32 LE, sorted unique global
idx) and passers-meta.json (count + per-file counts).
"""
import argparse
import glob
import json
import os
import struct


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    idxs = set()
    per_file = {}
    for p in sorted(glob.glob(os.path.join(a.root, "**", "passers.tsv"),
                              recursive=True)):
        n0 = len(idxs)
        with open(p) as f:
            for ln in f:
                ln = ln.strip()
                if ln:
                    idxs.add(int(ln.split("\t")[0]))
        per_file[p] = len(idxs) - n0
    arr = sorted(idxs)
    with open(a.out, "wb") as f:
        f.write(struct.pack(f"<{len(arr)}I", *arr))
    meta = {"total_passers": len(arr), "per_file_new": per_file}
    with open(os.path.join(os.path.dirname(a.out),
                           "passers-meta.json"), "w") as f:
        json.dump(meta, f)
    print(json.dumps(meta))


if __name__ == "__main__":
    main()
