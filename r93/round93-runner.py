#!/usr/bin/env python3
"""
Kryptos K4 - Round 93: TWOSUM 768 NONTEST cells, full completion sweep.
Machinery below the driver is copied VERBATIM from round72-twosum.py
(base data, tetragram model, fingerprints, GF solvers, coset sampler,
pinning, grid, classification). Round 93 adds: per-cell seed pinning
(replay of round 72's rng72 stream), a sparse-counts model export for
the runners, a 3-cell verification mode, and a shard runner mode.
Pre-registration: round93-twosum768.md section 1.
"""
import itertools
import math
import random
import sys
from collections import Counter

import numpy as np

HERE = "/home/hatch/workspace/goals/kryptos-k4-fmsg-hackathon-exploration/hidden_files"

# ============================ base data =====================================
CT = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR"
assert len(CT) == 97
STD = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
KA = "KRYPTOSABCDEFGHIJLMNQUVWXZ"
assert len(KA) == 26 and sorted(KA) == sorted(STD)

CRIB_POS = list(range(22, 35)) + list(range(64, 75))          # 1-based
CRIB_P = "EASTNORTHEAST" + "BERLINCLOCK"
CRIB_C = "FLRVQQPRNGKSS" + "NYPVTTMZFPK"
assert len(CRIB_POS) == len(CRIB_P) == len(CRIB_C) == 24
for pos, pc in zip(CRIB_POS, CRIB_C):
    assert CT[pos - 1] == pc, (pos, pc)
CRIB_SET = set(CRIB_POS)
NONCRIB_IDX0 = [i for i in range(97) if (i + 1) not in CRIB_SET]  # 0-based
assert len(NONCRIB_IDX0) == 73

# ============================ tetragram model ===============================
def build_model_from_corpus(here):
    corpus = ""
    for name in ("budge-1895-papyrus-of-ani_djvu.txt",
                 "carter-mace-vol1_djvu.txt"):
        with open(f"{here}/round2-sources/{name}", encoding="utf-8",
                  errors="ignore") as f:
            corpus += f.read()
    CORPUS = "".join(ch for ch in corpus.upper() if "A" <= ch <= "Z")
    tetra_counts = Counter(CORPUS[i:i + 4] for i in range(len(CORPUS) - 3))
    TOTAL_TETRA = sum(tetra_counts.values())
    FLOOR = math.log10(0.01 / TOTAL_TETRA)
    LOGP_ARR = np.full(26 ** 4, FLOOR, dtype=np.float64)
    for t, c in tetra_counts.items():
        idx = ((ord(t[0]) - 65) * 26 + (ord(t[1]) - 65)) * 26 + (ord(t[2]) - 65)
        LOGP_ARR[idx * 26 + (ord(t[3]) - 65)] = math.log10(c / TOTAL_TETRA)
    return CORPUS, tetra_counts, TOTAL_TETRA, FLOOR, LOGP_ARR


def build_model_from_counts(path):
    d = np.load(path)
    idx, cnt, total = d["idx"], d["cnt"], int(d["total"])
    FLOOR = math.log10(0.01 / total)
    LOGP_ARR = np.full(26 ** 4, FLOOR, dtype=np.float64)
    LOGP_ARR[idx] = np.log10(cnt.astype(np.float64) / total)
    return None, None, total, FLOOR, LOGP_ARR


CORPUS = None
TOTAL_TETRA = None
FLOOR = None
LOGP_ARR = None


def fitness_np(P):
    P = np.asarray(P)
    T = (P[..., :-3] * 17576 + P[..., 1:-2] * 676 +
         P[..., 2:-1] * 26 + P[..., 3:])
    return LOGP_ARR[T].mean(axis=-1)


def fitness_str(text):
    arr = np.array([ord(ch) - 65 for ch in text], dtype=np.int64)
    return float(fitness_np(arr))


# ============================ fingerprints ==================================
def ia_map(alphabet):
    return {ch: i for i, ch in enumerate(alphabet)}


def fingerprint(alphabet, form):
    ia = ia_map(alphabet)
    vals = []
    for pos, p_ch, c_ch in zip(CRIB_POS, CRIB_P, CRIB_C):
        if form == "VIG":
            vals.append((ia[c_ch] - ia[p_ch]) % 26)
        elif form == "BEAU":
            vals.append((ia[c_ch] + ia[p_ch]) % 26)
        else:
            raise ValueError(form)
    return vals


FP = {("STD", "VIG"): fingerprint(STD, "VIG"),
      ("STD", "BEAU"): fingerprint(STD, "BEAU"),
      ("KRPTOS", "VIG"): fingerprint(KA, "VIG"),
      ("KRPTOS", "BEAU"): fingerprint(KA, "BEAU")}

assert FP[("STD", "VIG")] == [1, 11, 25, 2, 3, 2, 24, 24, 6, 2, 10, 0, 25,
                              12, 20, 24, 10, 11, 6, 10, 14, 17, 13, 0]
assert FP[("KRPTOS", "VIG")] == [1, 10, 21, 18, 1, 15, 2, 23, 5, 2, 19, 0, 2,
                                 11, 17, 2, 5, 15, 11, 9, 8, 7, 20, 0]
def letters_of(vals, alphabet):
    return "".join(alphabet[v] for v in vals)
assert letters_of(FP[("STD", "BEAU")][:13], STD) == "JLJODEGKUKKKL"
assert letters_of(FP[("STD", "BEAU")][13:], STD) == "OCGGBGOKTRU"
assert letters_of(FP[("KRPTOS", "BEAU")][:13], KA) == "WXAKGZTOAXAFD"
assert letters_of(FP[("KRPTOS", "BEAU")][13:], KA) == "RGTGNWRJLFK"

# ============================ GF solvers ====================================
def gf2_solve(rows, rhs, n):
    A = []
    for i, row in enumerate(rows):
        bits = 0
        for j, v in enumerate(row):
            if v & 1:
                bits |= (1 << j)
        if rhs[i] & 1:
            bits |= (1 << n)
        A.append(bits)
    m = len(A)
    pivots = []
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if (A[i] >> c) & 1:
                piv = i
                break
        if piv < 0:
            continue
        A[r], A[piv] = A[piv], A[r]
        for i in range(m):
            if i != r and ((A[i] >> c) & 1):
                A[i] ^= A[r]
        pivots.append(c)
        r += 1
        if r == m:
            break
    mask = (1 << n) - 1
    for i in range(m):
        if A[i] & mask == 0 and ((A[i] >> n) & 1):
            return (False, r, None, None)
    particular = [0] * n
    for i, c in enumerate(pivots):
        particular[c] = (A[i] >> n) & 1
    pivset = set(pivots)
    basis = []
    for fc in range(n):
        if fc in pivset:
            continue
        v = [0] * n
        v[fc] = 1
        for i, c in enumerate(pivots):
            v[c] = (A[i] >> fc) & 1
        basis.append(v)
    return (True, r, particular, basis)


def gf13_solve(rows, rhs, n):
    m = len(rows)
    A = np.zeros((m, n + 1), dtype=np.int64)
    for i, row in enumerate(rows):
        A[i, :n] = np.array(row, dtype=np.int64) % 13
        A[i, n] = rhs[i] % 13
    pivots = []
    r = 0
    for c in range(n):
        nz = np.nonzero(A[r:, c] % 13)[0]
        if len(nz) == 0:
            continue
        piv = r + int(nz[0])
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]) % 13, -1, 13)
        A[r] = (A[r] * inv) % 13
        factors = (A[:, c] % 13).copy()
        for i in range(m):
            if i != r and factors[i] != 0:
                A[i] = (A[i] - factors[i] * A[r]) % 13
        pivots.append(c)
        r += 1
        if r == m:
            break
    for i in range(m):
        if np.all(A[i, :n] % 13 == 0) and int(A[i, n]) % 13 != 0:
            return (False, r, None, None)
    particular = [0] * n
    for i, c in enumerate(pivots):
        particular[c] = int(A[i, n]) % 13
    pivset = set(pivots)
    basis = []
    for fc in range(n):
        if fc in pivset:
            continue
        v = [0] * n
        v[fc] = 1
        for i, c in enumerate(pivots):
            v[c] = int((-A[i, fc]) % 13)
        basis.append(v)
    return (True, r, particular, basis)


def solve_mod(rows, rhs, n, prime):
    if prime == 2:
        return gf2_solve(rows, rhs, n)
    return gf13_solve(rows, rhs, n)


def build_rows(p, q, sign):
    rows = []
    for pos in CRIB_POS:
        row = [0] * (p + q)
        row[pos % p] = 1
        row[p + (pos % q)] = sign
        rows.append(row)
    return rows


def solve_system(fp_vals, p, q, sign):
    rows = build_rows(p, q, sign)
    n = p + q
    out = {}
    sols = {}
    for prime in (2, 13):
        rhs = [v % prime for v in fp_vals]
        rows_p = [[v % prime for v in row] for row in rows]
        ok, rank, part, basis = solve_mod(rows_p, rhs, n, prime)
        if not ok:
            return {"consistent": False, "f2": None, "f13": None}
        out[f"f{prime}"] = n - rank
        sols[prime] = (part, basis)
        for i, row in enumerate(rows_p):
            assert sum(row[j] * part[j] for j in range(n)) % prime == rhs[i]
    out["consistent"] = True
    out["part2"], out["basis2"] = sols[2]
    out["part13"], out["basis13"] = sols[13]
    out["S"] = (2 ** out["f2"]) * (13 ** out["f13"])
    return out


def sample_solutions_batch(sol, rng, D):
    n = len(sol["part2"])
    np_rng = np.random.default_rng(rng.randrange(2 ** 31))
    f2, f13 = len(sol["basis2"]), len(sol["basis13"])
    if f2:
        B2 = np.array(sol["basis2"], dtype=np.int64)
        U = np_rng.integers(0, 2, size=(D, f2))
        X2 = (np.array(sol["part2"], dtype=np.int64) + U @ B2) % 2
    else:
        X2 = np.tile(np.array(sol["part2"], dtype=np.int64), (D, 1))
    if f13:
        B13 = np.array(sol["basis13"], dtype=np.int64)
        W = np_rng.integers(0, 13, size=(D, f13))
        X13 = (np.array(sol["part13"], dtype=np.int64) + W @ B13) % 13
    else:
        X13 = np.tile(np.array(sol["part13"], dtype=np.int64), (D, 1))
    return (13 * X2 + 14 * X13) % 26


def pinning(p, q):
    parent = list(range(p + q))

    def find(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v

    for pos in CRIB_POS:
        ra, rb = find(pos % p), find(p + (pos % q))
        if ra != rb:
            parent[ra] = rb
    mask = []
    for t in range(1, 98):
        ra, rb = find(t % p), find(p + (t % q))
        mask.append(ra == rb)
    return sum(mask), mask


CT_IDX = {disc: [ia_map(alp)[ch] for ch in CT]
          for disc, alp in (("STD", STD), ("KRPTOS", KA))}
ALPH = {"STD": STD, "KRPTOS": KA}
FORM_FP = {"F1": "VIG", "F2-BV": "BEAU"}
FORM_SIGN = {"F1": +1, "F2-BV": +1}


def best_of_batch(X, p, q, sign, disc, fp_form):
    X = np.asarray(X, dtype=np.int64)
    slot_a = np.array([t % p for t in range(1, 98)])
    slot_b = np.array([p + (t % q) for t in range(1, 98)])
    K = (X[:, slot_a] + sign * X[:, slot_b]) % 26
    cidx = np.array(CT_IDX[disc], dtype=np.int64)
    P = (cidx[None, :] - K) % 26 if fp_form == "VIG" else (K - cidx[None, :]) % 26
    full = fitness_np(P)
    non = fitness_np(P[:, NONCRIB_IDX0])
    i = int(np.argmax(non))
    text = "".join(ALPH[disc][v] for v in P[i])
    return float(non[i]), float(full[i]), text


class FixedRng:
    """Stub rng whose randrange returns one pinned value (round 93 §1.2)."""
    def __init__(self, value):
        self.value = value

    def randrange(self, *a):
        return self.value


# ============================ grid + classification =========================
FORMS = [("F1", "VIG", +1), ("F2-BV", "BEAU", +1), ("F2-BB", "VIG", -1)]


def build_grid_and_classify():
    grid = {}
    for disc, alphabet in (("STD", STD), ("KRPTOS", KA)):
        for form_name, fp_form, sign in FORMS:
            fpv = FP[(disc, fp_form)]
            for p in range(1, 27):
                for q in range(1, 27):
                    grid[(disc, form_name, p, q)] = solve_system(fpv, p, q, sign)
    cells = []
    for (disc, form_name, p, q), sol in grid.items():
        if not sol["consistent"]:
            continue
        npin, _ = pinning(p, q)
        lcm = p * q // math.gcd(p, q)
        cells.append({"disc": disc, "form": form_name, "p": p, "q": q,
                      "sol": sol, "npin": npin, "lcm": lcm})
    cells = [c for c in cells if c["form"] != "F2-BB"]
    pinned = [c for c in cells if c["npin"] == 97]
    rest = [c for c in cells if c["npin"] != 97]
    elig, nontest = [], []
    for c in rest:
        s = c["sol"]
        if s["S"] <= 20000 or s["f2"] + s["f13"] <= 14:
            elig.append(c)
        else:
            nontest.append(c)
    elig.sort(key=lambda c: (0 if c["lcm"] > 48 else 1, c["sol"]["S"]))
    return pinned, elig, elig[:24], elig[24:], nontest


def replay_seeds(skipped, nontest):
    """Replay round 72's rng72 stream: one randrange(2**31) per SAMPLE
    over-cap cell (ENUM cells consume none), then one per NONTEST cell."""
    rng72 = random.Random(72036)
    for c in skipped:
        if c["sol"]["S"] > 20000:
            rng72.randrange(2 ** 31)
    seeds = []
    for c in nontest:
        seeds.append(rng72.randrange(2 ** 31))
    return seeds


def run_cell(c, seed, D=2000):
    sign = FORM_SIGN[c["form"]]
    fp_form = FORM_FP[c["form"]]
    X = sample_solutions_batch(c["sol"], FixedRng(seed), D)
    bn, bf, bt = best_of_batch(X, c["p"], c["q"], sign, c["disc"], fp_form)
    return bn, bf, bt


# ============================ round 93 runner main ==========================
if __name__ == "__main__":
    import json
    import os
    shard = int(sys.argv[1])
    nshards = int(sys.argv[2])
    workdir = sys.argv[3] if len(sys.argv) > 3 else "."
    _, _, TOTAL_TETRA, FLOOR, LOGP_ARR = build_model_from_counts(
        os.path.join(workdir, "round93-counts.npz"))
    globals()["TOTAL_TETRA"] = TOTAL_TETRA
    globals()["FLOOR"] = FLOOR
    globals()["LOGP_ARR"] = LOGP_ARR
    assert abs(fitness_str(
        "BETWEENSUBTLESHADINGANDTHEABSENCEOFLIGHTLIESTHENUANCEOFIQLUSION")
        - (-4.3595)) < 5e-5
    pinned, elig, done24, skipped, nontest = build_grid_and_classify()
    assert len(pinned) == 8 and len(elig) == 172 and len(skipped) == 148 \
        and len(nontest) == 768, "runner classification mismatch"
    seeds = replay_seeds(skipped, nontest)
    jobs = []
    for c, seed in zip(nontest, seeds):
        jobs.append({"id": f"TWOSUM-{c['disc']}-{c['form']}-p{c['p']}-q{c['q']}",
                     "cell": c, "seed": seed})
    ref = json.load(open(os.path.join(workdir, "round93-jobs.json")))
    assert [j["id"] for j in jobs] == [r["id"] for r in ref], "job order mismatch"
    assert all(j["seed"] == r["seed"] for j, r in zip(jobs, ref)), "seed mismatch"
    mine = jobs[shard::nshards]
    out = []
    for j in mine:
        bn, bf, bt = run_cell(j["cell"], j["seed"])
        out.append({"id": j["id"], "best_noncrib": round(bn, 4),
                    "best_full": round(bf, 4), "best_text": bt,
                    "n_samples": 2000})
        print(j["id"], round(bn, 4), flush=True)
    json.dump(out, open(f"results-shard-{shard}.json", "w"), indent=1)
    print(f"shard {shard}: {len(out)} cells done")
