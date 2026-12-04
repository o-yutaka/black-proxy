#!/usr/bin/env python3
"""Round 94 TGEXT — stage-2 enumeration shard runner (self-contained).

For each assigned slice cell (round-53 order-A map, 300 < n1 <= 5000):
recompute stage 1 with round 53's packed-bitset filter, ASSERT the
count equals the map's stored n1, then run round 49's exact
`feasible` on every stage-1 survivor. Machinery copied verbatim
from round49-gromask.py (gen_all_digits, derive_filters, feasible)
and round53-map-export.py (bitsets, grid tables, src_convA/B,
pairs_for_perm). No other lane file is imported.

Usage: python3 round94-enum.py --cells cells-S.txt --outdir DIR
cells-S.txt lines: "mi,n1" (map index, expected stage-1 count).
Cell (w, conv, order) is regenerated from mi: the map's cells are
ordered w4A, w4B, ..., w9B with lexicographic column orders
(verified against round53-orderA-map.json on the VM, all 818,208).
Outputs in DIR:
  primers.bin   uint32 LE, this shard's s2 primers in cell order
  cells.json    [{mi, w, c, n1, n2, off}] (off = offset into primers.bin)
Flushed every 500 cells so a killed job still uploads partial work.
"""
import argparse
import itertools
import json
import os
import struct
import sys
import time
from collections import defaultdict

import numpy as np

CT = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR"
CRIB_POS = list(range(21, 34)) + list(range(63, 74))          # 0-based
CRIB_PT = "EASTNORTHEAST" + "BERLINCLOCK"
K4_CRIBS = {p: ord(CRIB_PT[CRIB_POS.index(p)]) - 65 for p in CRIB_POS}


# ==================== round49-gromask.py, verbatim ====================
def gen_all_digits(npos=97):
    N, L = 100000, 5
    n = np.arange(N, dtype=np.int64)
    powers = 10 ** np.arange(L - 1, -1, -1, dtype=np.int64)
    pd = ((n[:, None] // powers[None, :]) % 10).astype(np.uint8)
    W = pd.copy()
    K = np.empty((N, npos), dtype=np.uint8)
    K[:, :L] = pd
    for i in range(L, npos):
        d = ((W[:, 0].astype(np.int16) + W[:, 1]) % 10).astype(np.uint8)
        W = np.concatenate([W[:, 1:], d[:, None]], axis=1)
        K[:, i] = d
    return K


def derive_filters(pairs):
    byP, byC = defaultdict(list), defaultdict(list)
    for j, (p, c) in enumerate(pairs):
        byP[p].append(j)
        byC[c].append(j)
    eq, ineq = set(), set()
    for groups in (byP, byC):
        for letter, js in groups.items():
            for a in range(len(js)):
                for b in range(a + 1, len(js)):
                    x, y = js[a], js[b]
                    if pairs[x] == pairs[y]:
                        eq.add((x, y))
                    else:
                        ineq.add((x, y))
    ineq -= eq
    return sorted(eq), sorted(ineq)


def feasible(pairs, ks):
    """Exact two-alphabet feasibility (round32, unchanged)."""
    adj = defaultdict(list)
    for (p, c), k in zip(pairs, ks):
        u, v = p, 26 + c
        adj[u].append((v, int(k)))
        adj[v].append((u, -int(k)))
    pot, comp, comps = {}, {}, []
    for start in list(adj.keys()):
        if start in pot:
            continue
        cid = len(comps)
        pot[start] = 0
        comp[start] = cid
        stack, nodes = [start], [start]
        while stack:
            u = stack.pop()
            for v, w in adj[u]:
                want = (pot[u] + w) % 26
                if v in pot:
                    if pot[v] != want:
                        return None
                else:
                    pot[v] = want
                    comp[v] = cid
                    stack.append(v)
                    nodes.append(v)
        comps.append(nodes)
    info = []
    for nodes in comps:
        pv = [pot[n] for n in nodes if n < 26]
        cv = [pot[n] for n in nodes if n >= 26]
        if len(set(pv)) != len(pv) or len(set(cv)) != len(cv):
            return None
        info.append((set(pv), set(cv)))
    order = sorted(range(len(comps)), key=lambda c: -len(comps[c]))
    offsets = [None] * len(comps)

    def bt(idx, usedP, usedC):
        if idx == len(order):
            return True
        c = order[idx]
        cand = [0] if idx == 0 else range(26)
        for o in cand:
            sp = {(v + o) % 26 for v in info[c][0]}
            sc = {(v + o) % 26 for v in info[c][1]}
            if sp & usedP or sc & usedC:
                continue
            offsets[c] = o
            if bt(idx + 1, usedP | sp, usedC | sc):
                return True
            offsets[c] = None
        return False

    if not bt(0, set(), set()):
        return None
    return {"pot": pot, "comp": comp, "comps": comps, "offsets": offsets}


# ==================== round53-map-export.py, verbatim =================
def grid_tables(w):
    q, r = divmod(97, w)
    heights = [q + 1 if j < r else q for j in range(w)]
    colcells = [[row * w + j for row in range(heights[j])] for j in range(w)]
    rowmajor = [row * w + j for row in range(max(heights))
                for j in range(w) if row < heights[j]]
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


def pairs_for_perm(src, cribs, ctext):
    pairs, pos = [], []
    for i in range(97):
        if src[i] in cribs:
            pairs.append((cribs[src[i]], ord(ctext[i]) - 65))
            pos.append(i)
    return pairs, pos


# ============================== runner ================================
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    assign = {}
    with open(a.cells) as f:
        for ln in f:
            ln = ln.strip()
            if ln:
                mi_s, n1_s = ln.split(",")
                assign[int(mi_s)] = int(n1_s)
    print(f"cells assigned: {len(assign)}, sum n1 = "
          f"{sum(assign.values())}", flush=True)

    t0 = time.time()
    Kfull = gen_all_digits()
    NB = 12500
    VALID = np.packbits(np.ones(100000, dtype=np.uint8))
    EQIDX = np.full((97, 97), -1, dtype=np.int64)
    _pair_list = [(x, y) for x in range(97) for y in range(x + 1, 97)]
    for n, (x, y) in enumerate(_pair_list):
        EQIDX[x, y] = EQIDX[y, x] = n
    EQB = np.empty((len(_pair_list), NB), dtype=np.uint8)
    for n, (x, y) in enumerate(_pair_list):
        EQB[n] = np.packbits((Kfull[:, x] == Kfull[:, y]).astype(np.uint8))
    POPLUT = np.array([bin(i).count("1") for i in range(256)],
                      dtype=np.int64)
    print(f"setup {time.time() - t0:.1f}s", flush=True)

    def bitset_stage1(positions, eq, ineq):
        acc = VALID.copy()
        for x, y in eq:
            p, q = positions[x], positions[y]
            acc &= EQB[EQIDX[p, q]]
        for x, y in ineq:
            p, q = positions[x], positions[y]
            acc &= ~EQB[EQIDX[p, q]]
        return int(POPLUT[acc].sum()), acc

    tables = {w: grid_tables(w) for w in range(4, 10)}
    binpath = os.path.join(a.outdir, "primers.bin")
    metapath = os.path.join(a.outdir, "cells.json")
    meta = []
    off = 0
    binf = open(binpath, "wb")

    def flush():
        binf.flush()
        tmp = metapath + ".tmp"
        with open(tmp, "w") as f:
            json.dump(meta, f)
        os.replace(tmp, metapath)

    done = 0
    mi = 0
    for w in range(4, 10):
        _h, cc, rm = tables[w]
        for conv in ("A", "B"):
            for order in itertools.permutations(range(w)):
                exp_n1 = assign.get(mi)
                cur_mi = mi
                mi += 1
                if exp_n1 is None:
                    continue
                src = (src_convA(order, cc) if conv == "A"
                       else src_convB(order, cc, rm))
                pairs, pos = pairs_for_perm(src, K4_CRIBS, CT)
                peq, pineq = derive_filters(pairs)
                n1, acc = bitset_stage1(pos, peq, pineq)
                assert n1 == exp_n1, \
                    f"n1 mismatch mi={cur_mi}: {n1} vs {exp_n1}"
                surv = [int(v) for v in
                        np.nonzero(np.unpackbits(acc, count=100000))[0]]
                s2 = [s for s in surv
                      if feasible(pairs, Kfull[s, pos]) is not None]
                if s2:
                    binf.write(struct.pack(f"<{len(s2)}I", *s2))
                meta.append({"mi": cur_mi, "w": w, "c": conv, "n1": n1,
                             "n2": len(s2), "off": off})
                off += len(s2)
                done += 1
                if done % 500 == 0:
                    flush()
                    print(f"  {done}/{len(assign)} cells, pairs so far "
                          f"{off}, {time.time() - t0:.0f}s", flush=True)
    flush()
    binf.close()
    assert done == len(assign), f"processed {done} of {len(assign)}"
    print(f"DONE cells={done} pairs={off} "
          f"wall={time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
