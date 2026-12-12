# -*- coding: utf-8 -*-
"""p6i_one_enum.py -- implementation (I) of the exact one-probe enumerator (P6I R2; u = 1/q, q integer).

Vertex values (own derivation from (1.3), s = 1_T, k = |T| <= q, c = 1 - k/q, W = w*SC integers):
  Pint(T) := q^2 SC P(1_T) = q SC (q - k) + q Q(T) - (q - k) L(T),  Q(T) = sum_{b<b' in T} W_bb',  L(T) = sum_{b in T} W_b.
Split T = t (low LO bits) + h (high bits), kh = |h|, Lh, Qh, and v_i = sum_{a in h} (W_ia + W_ai) for i < LO:
  Pint = Y(h) + A(t) + sum_{i in t} (q v_i + Lh + kh W_i),
  Y(h) = q SC (q - kh) + q Qh - (q - kh) Lh,   A(t) = -q SC kl + q Ql + kl Ll - q Ll   (kl = |t|, Ll, Ql of t).
(-(q-k)L expands to -(q-kh)Lh - (q-kh)Ll + kl Lh + kl Ll, and kh Ll = sum_{i in t} kh W_i is linear in t.)
Feasibility k <= q: rows with kh > q are skipped; for kh > q - LO the low subsets with kl > q - kh are skipped.
All int64 with bounds proved in Python ints.

Edges (Lemma C, 1/u = q integer, Lemma P): a_j = W_j (in the scale q^2 SC); for every vertex with
Pint <= V + floor(amax/4) and every j: if j in T, edge (T - j, T); else, if k + 1 <= q, edge (T, T + j).
Interior minimum below V decided exactly with 128-bit products (p6i_s4_enum.edge_below); no float.
"""
import os, sys, time
from fractions import Fraction as Fr
import numpy as np
from numba import njit, prange

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from p6i_s4_enum import edge_below

try:
    import ctypes
    ctypes.windll.kernel32.SetThreadExecutionState(0x80000000 | 0x00000001)
except Exception:
    pass

BIG = np.int64(1) << np.int64(61)


def tables(W, q, SC, LO):
    """low tables (exact, built in numpy int64 from Python-checked bounds)."""
    B = W.shape[0]
    Wrow = W.sum(1)
    n = 1 << LO
    A = np.zeros(n, np.int64); kl = np.zeros(n, np.int64); Ll = np.zeros(n, np.int64); Ql = np.zeros(n, np.int64)
    for i in range(LO):
        h = 1 << i
        d = np.zeros(h, np.int64)
        for b in range(i):
            d += ((np.arange(h) >> b) & 1) * (W[b, i] + W[i, b])
        kl[h:2 * h] = kl[:h] + 1; Ll[h:2 * h] = Ll[:h] + Wrow[i]; Ql[h:2 * h] = Ql[:h] + d
    A = -q * SC * kl + q * Ql + kl * Ll - q * Ll
    return A, kl


@njit(cache=True)
def _row(Th, B, LO, q, SC, Ws, Wrow, v):
    kh = 0; Lh = 0; Qh = 0
    for i in range(LO):
        v[i] = 0
    for a in range(B - LO):
        if (Th >> a) & 1:
            b = LO + a
            kh += 1; Lh += Wrow[b]
            for i in range(LO):
                v[i] += Ws[i, b]
            for c in range(a):
                if (Th >> c) & 1:
                    Qh += Ws[b, LO + c]
    Y = q * SC * (q - kh) + q * Qh - (q - kh) * Lh
    return kh, Lh, Y


@njit(parallel=True, cache=True)
def pass_rows(B, LO, q, SC, Ws, Wrow, Acap, nchunk):
    """per high row: minimum of Pint over feasible low subsets (BIG if none).  Acap[c, t] = A[t] if kl[t] <= c
    else BIG (c = 0..LO), so the inner loop is a plain vectorisable min."""
    nrow = np.int64(1) << (B - LO); nlo = np.int64(1) << LO
    rmin = np.empty(nrow, np.int64)
    per = (nrow + nchunk - 1) // nchunk
    for c in prange(nchunk):
        dd = np.empty(nlo, np.int64); v = np.empty(LO, np.int64)
        for Th in range(c * per, min(nrow, (c + 1) * per)):
            kh, Lh, Y = _row(Th, B, LO, q, SC, Ws, Wrow, v)
            if kh > q:
                rmin[Th] = BIG
                continue
            dd[0] = 0
            for i in range(LO):
                h = np.int64(1) << i
                inc = q * v[i] + Lh + kh * Wrow[i]
                for t in range(h):
                    dd[h + t] = dd[t] + inc
            cap = min(LO, q - kh)
            Ac = Acap[cap]
            mn = BIG
            for t in range(nlo):
                x = Ac[t] + dd[t]
                mn = min(mn, x)
            rmin[Th] = BIG if mn >= BIG // 2 else mn + Y
    return rmin


@njit(cache=True)
def row_argmin(Th, B, LO, q, SC, Ws, Wrow, Acap):
    nlo = np.int64(1) << LO
    dd = np.empty(nlo, np.int64); v = np.empty(LO, np.int64)
    kh, Lh, Y = _row(Th, B, LO, q, SC, Ws, Wrow, v)
    dd[0] = 0
    for i in range(LO):
        h = np.int64(1) << i
        inc = q * v[i] + Lh + kh * Wrow[i]
        for t in range(h):
            dd[h + t] = dd[t] + inc
    Ac = Acap[min(LO, q - kh)]
    mn = BIG; am = -1
    for t in range(nlo):
        x = Ac[t] + dd[t]
        if x < mn:
            mn = x; am = t
    return (Th << LO) | am, mn + Y


@njit(cache=True)
def pint_direct(T, B, q, SC, W, Wrow):
    k = 0; Q = 0; L = 0
    for b in range(B):
        if (T >> b) & 1:
            k += 1; L += Wrow[b]
            for c in range(b + 1, B):
                if (T >> c) & 1:
                    Q += W[b, c]
    return k, q * SC * (q - k) + q * Q - (q - k) * L


@njit(parallel=True, cache=True)
def pass_near(B, LO, q, SC, W, Ws, Wrow, A, kl, rows, thr, V, ecap):
    """rows: high rows with rmin <= thr.  Counts near vertices, records edges below V (exact)."""
    nlo = np.int64(1) << LO; nr = len(rows)
    cnt = np.zeros(nr, np.int64); ne = np.zeros(nr, np.int64); eover = np.zeros(nr, np.int64)
    ebuf = np.zeros((nr, ecap, 5), np.int64); bad = np.zeros(nr, np.int64)
    for r in prange(nr):
        Th = rows[r]
        dd = np.empty(nlo, np.int64); v = np.empty(LO, np.int64)
        kh, Lh, Y = _row(Th, B, LO, q, SC, Ws, Wrow, v)
        dd[0] = 0
        for i in range(LO):
            h = np.int64(1) << i
            inc = q * v[i] + Lh + kh * Wrow[i]
            for t in range(h):
                dd[h + t] = dd[t] + inc
        for t in range(nlo):
            if kl[t] + kh > q:
                continue
            P = A[t] + dd[t] + Y
            if P > thr:
                continue
            T = (Th << LO) | t
            k, Pd = pint_direct(T, B, q, SC, W, Wrow)
            if Pd != P:
                bad[r] += 1
            cnt[r] += 1
            for j in range(B):
                a = Wrow[j]
                if a <= 0:
                    continue
                if (T >> j) & 1:
                    T0 = T ^ (np.int64(1) << j)
                    k0, P0 = pint_direct(T0, B, q, SC, W, Wrow); P1 = P
                else:
                    if k + 1 > q:
                        continue
                    T0 = T
                    k1, P1 = pint_direct(T | (np.int64(1) << j), B, q, SC, W, Wrow); P0 = P
                if edge_below(P0, P1, a, V):
                    if ne[r] < ecap:
                        ebuf[r, ne[r], 0] = T0; ebuf[r, ne[r], 1] = j; ebuf[r, ne[r], 2] = P0
                        ebuf[r, ne[r], 3] = P1; ebuf[r, ne[r], 4] = a; ne[r] += 1
                    else:
                        eover[r] += 1
    return cnt, ne, ebuf, eover, bad


def P1_def(W, SC, q, s):
    """(1.3) from the definition, Fractions (u = 1/q)."""
    B = len(W); u = Fr(1, q)
    c = 1 - u * sum(s)
    P = c
    for b in range(B):
        if s[b]:
            for b2 in range(b + 1, B):
                if W[b][b2]:
                    P += u * Fr(int(W[b][b2]), SC) * s[b] * (s[b2] - c)
    return P


class OneEnum:
    def __init__(self, W, q, SC, LO=None):
        W = np.array(W, dtype=object)
        B = W.shape[0]
        Wl = [[int(W[i][j]) for j in range(B)] for i in range(B)]
        assert all(Wl[i][j] >= 0 for i in range(B) for j in range(B)) and all(Wl[i][j] == 0 for i in range(B) for j in range(i + 1))
        sw = sum(map(sum, Wl)); amax = max(sum(r) for r in Wl)
        PB = q * SC * max(q, B) + 2 * q * sw + 2 * max(q, B) * sw + B * q * sw
        assert PB < 2 ** 60 and 4 * amax < 2 ** 61, PB      # every partial sum used is below PB
        self.B, self.q, self.SC, self.Wl, self.amax = B, q, SC, Wl, amax
        self.W = np.array(Wl, np.int64); self.Ws = self.W + self.W.T; self.Wrow = self.W.sum(1)
        self.LO = LO or min(14, B // 2)
        self.A, self.kl = tables(self.W, q, SC, self.LO)
        self.Acap = np.empty((self.LO + 1, 1 << self.LO), np.int64)
        for c in range(self.LO + 1):
            self.Acap[c] = np.where(self.kl <= c, self.A, BIG)
        assert int(np.abs(self.A).max()) < 2 ** 59
        self.scale = q * q * SC

    def vertex_pass(self):
        return pass_rows(self.B, self.LO, self.q, self.SC, self.Ws, self.Wrow, self.Acap, 4096)

    def argmin_of_row(self, Th):
        T, P = row_argmin(np.int64(Th), self.B, self.LO, self.q, self.SC, self.Ws, self.Wrow, self.Acap)
        return int(T), int(P)

    def certify(self, log=print):
        B, q, SC = self.B, self.q, self.SC
        t0 = time.time()
        rmin = self.vertex_pass()
        self.rmin = rmin
        V = int(rmin.min())
        Targ, Pt = self.argmin_of_row(int(np.argmin(rmin)))
        assert Pt == V
        t1 = time.time()
        thr = V + self.amax // 4
        rows = np.nonzero(rmin <= thr)[0].astype(np.int64)
        ecap = 64
        while True:
            cnt, ne, ebuf, eover, bad = pass_near(B, self.LO, q, SC, self.W, self.Ws, self.Wrow, self.A, self.kl,
                                                  rows, np.int64(thr), np.int64(V), ecap)
            assert int(bad.sum()) == 0, "table vs direct mismatch"
            if (eover == 0).all():
                break
            ecap *= 8
        t2 = time.time()
        s = [Fr((Targ >> b) & 1) for b in range(B)]
        assert sum(s) <= q and P1_def(self.Wl, SC, q, s) * self.scale == V, "vertex witness"
        best = Fr(V); arg = {"type": "vertex", "T": Targ}
        edges = set()
        for r in np.nonzero(ne)[0]:
            for e in range(int(ne[r])):
                edges.add(tuple(int(x) for x in ebuf[r, e]))
        for (T0, j, P0, P1, a) in edges:
            dm = a - (P1 - P0)
            assert a == sum(self.Wl[j]) and 0 < dm < 2 * a and dm * dm > 4 * a * (P0 - V)
            val = Fr(P0) - Fr(dm * dm, 4 * a)
            if val < best or (val == best and arg["type"] == "edge" and (T0, j) < (arg["T0"], arg["j"])):
                best = val; arg = {"type": "edge", "T0": T0, "j": j, "theta": Fr(dm, 2 * a), "P0": P0, "P1": P1, "a": a}
        if arg["type"] == "edge":
            T0, j = arg["T0"], arg["j"]
            s = [Fr((T0 >> b) & 1) for b in range(B)]
            assert s[j] == 0 and sum(s) + 1 <= q and P1_def(self.Wl, SC, q, s) * self.scale == arg["P0"]
            s[j] = arg["theta"]; assert P1_def(self.Wl, SC, q, s) * self.scale == best, "edge witness"
        out = {"B": B, "q": q, "SC": SC, "vmin": V, "argmin_vertex": Targ, "amax": self.amax, "near_thr": thr,
               "n_near": int(cnt.sum()), "n_edges_below_vmin": len(edges), "Pmin_scaled": str(best),
               "argmin": {kk: (str(v) if isinstance(v, Fr) else v) for kk, v in arg.items()},
               "secs_vertex": round(t1 - t0, 1), "secs_near": round(t2 - t1, 1), "rows_near": len(rows)}
        log("p6i one-probe B=%d q=%d: vmin=%d near=%d edges<V=%d Pmin=%s (%.0fs+%.0fs)" % (
            B, q, V, out["n_near"], len(edges), best, t1 - t0, t2 - t1))
        return best, out


def selfcheck(trials=30, seed=11):
    import random
    rng = random.Random(seed)
    for tr in range(trials):
        B = rng.choice([4, 6, 7, 8, 9, 10]); q = rng.choice([B, max(2, B - rng.randint(1, 4))]); SC = 1000
        W = [[(rng.randint(0, 300) if j > i and rng.random() < 0.8 else 0) for j in range(B)] for i in range(B)]
        en = OneEnum(W, q, SC, LO=rng.choice([1, 2, B // 2]))
        sc = en.scale
        # brute force over D: vertices with |T| <= q and edges with theta in [0, theta_max]
        vals = {}
        for T in range(1 << B):
            if bin(T).count("1") <= q:
                vals[T] = P1_def(W, SC, q, [Fr((T >> b) & 1) for b in range(B)]) * sc
        bf = min(vals.values())
        for T, p0 in vals.items():
            for j in range(B):
                if (T >> j) & 1 or (T | (1 << j)) not in vals:
                    continue
                p1 = vals[T | (1 << j)]; a = sum(W[j])
                if a > 0:
                    th = Fr(a + p0 - p1, 2 * a)
                    if 0 < th < 1:
                        bf = min(bf, p0 + (p1 - p0 - a) * th + a * th * th)
        best, _ = en.certify(log=lambda s: None)
        assert best == bf, (tr, B, q, best, bf)
    print("one-probe selfcheck PASS (%d instances)" % trials)


if __name__ == "__main__":
    if sys.argv[1] == "selfcheck":
        selfcheck()
