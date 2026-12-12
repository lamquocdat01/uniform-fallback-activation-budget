# -*- coding: utf-8 -*-
"""p6i_s4_enum.py -- implementation (I) of the exact two-probe (K) enumerator (P6I, x = 2, beta = 1/2, mu = 1).

Vertex values.  On a vertex 1_T, Pint(T) := K^2 SC P_2(1_T) is a set function; from (8.2) (mu = 1, nu_b = k_b/K,
w = W/SC, z = Z/SC, kT = sum_{b in T} k_b):

  Pint(T) = SC K (K - kT) + sum_{i<j} k_j W_ij x_i (K x_j - K + kT) + sum_{a<b<d} k_d Z_abd (1 - x_a) x_b (K x_d - K + kT)

with x_b = [b in T].  `expand` multiplies this out with x^2 = x (Python ints, exact) into
  Pint = c0 + sum_i l_i x_i + sum_{i<j} q_ij x_i x_j + sum_{i<j<l} t_ijl x_i x_j x_l.
It is checked against the definition (8.2) with Fractions (`selfcheck`).

Walk.  Chunks of 2^LC vertices (low LC bits free).  The full state (P, D_i = marginal of i, E_ij = pair marginal) is
kept for the chunk; the low LO bits are walked in Gray order on a local copy restricted to the LO low indices (O(LO^2)
per step), and after each LO-sub-walk the master state takes the single net flip of bit LO-1 (Gray property).
Mid bits flip the master state (O(B^2)).  Every vertex is visited exactly once.

Edges (Lemma C_K).  Along 1_{T0} + theta e_j: phi = (1-theta) P0 + theta P1 - a theta (1-theta) with
a = k_j Hg_j(T0),  Hg_j(T0) = sum_d k_d W_jd + sum_{a<j, a notin T0} R_aj - sum_{b>j, b in T0} R_jb,
R_ab = sum_{d>b} k_d Z_abd (own derivation: the theta^2 term comes from kT * (Sw2 + Z2) only).
Interior minimum P0 - dm^2/(4a), dm = a - (P1 - P0), when a > 0 and 0 < dm < 2a.  Test "below V":
dm^2 > 4a (P0 - V), decided EXACTLY with 128-bit unsigned products (two uint64 words); no float anywhere.
Every edge incident to a vertex with P <= V + floor(abar/4) is tested (Lemma P); each edge found below V is returned
and finished in Python with Fractions.  Overflow of the per-chunk edge buffer aborts (never truncates).
"""
import itertools, math, os, sys, time
from fractions import Fraction as Fr
import numpy as np
from numba import njit, prange, uint64, int64

try:
    import ctypes
    ctypes.windll.kernel32.SetThreadExecutionState(0x80000000 | 0x00000001)
except Exception:
    pass


# ------------------------------------------------------------------------------------------------ exact expansion
def _mul(p, q):
    out = {}
    for m1, c1 in p.items():
        for m2, c2 in q.items():
            m = m1 | m2
            out[m] = out.get(m, 0) + c1 * c2
    return out


def _add(acc, p, c=1):
    for m, v in p.items():
        acc[m] = acc.get(m, 0) + c * v


def expand(B, K, SC, k, W, Z):
    """returns c0, l[B], q[B][B] (symmetric), t[B][B][B] (symmetric) as Python ints."""
    one = frozenset()
    X = [{frozenset([b]): 1} for b in range(B)]
    kT = {frozenset([b]): k[b] for b in range(B)}
    acc = {one: SC * K * K}
    _add(acc, kT, -SC * K)

    def lin_d(d):            # K x_d - K + kT
        p = {frozenset([d]): K, one: -K}
        _add(p, kT)
        return p
    for i in range(B):
        for j in range(i + 1, B):
            w = int(W[i][j])
            if w:
                _add(acc, _mul(X[i], lin_d(j)), k[j] * w)
    for (a, b, d), z in Z.items():
        if z:
            na = {one: 1, frozenset([a]): -1}
            _add(acc, _mul(_mul(na, X[b]), lin_d(d)), k[d] * z)
    c0 = acc.get(one, 0)
    l = [0] * B; q = [[0] * B for _ in range(B)]; t = [[[0] * B for _ in range(B)] for _ in range(B)]
    for m, v in acc.items():
        if v == 0 or len(m) == 0:
            continue
        s = sorted(m)
        if len(s) == 1:
            l[s[0]] += v
        elif len(s) == 2:
            q[s[0]][s[1]] += v; q[s[1]][s[0]] += v
        elif len(s) == 3:
            for p_ in itertools.permutations(s):
                t[p_[0]][p_[1]][p_[2]] += v
        else:
            raise AssertionError("degree > 3")
    return c0, l, q, t


def Hg_coefs(B, k, W, Z):
    c = [sum(k[d] * int(W[j][d]) for d in range(B)) for j in range(B)]
    R = [[0] * B for _ in range(B)]
    for (a, b, d), z in Z.items():
        R[a][b] += k[d] * z
    abar = 0
    for j in range(B):
        aj = k[j] * (c[j] + sum(R[a][j] for a in range(j)))
        abar = max(abar, aj)
    return c, R, abar


def P2_def(s, B, K, SC, k, W, Z):
    """(8.2), mu = 1, Fractions, straight from the definition."""
    nu = [Fr(v, K) for v in k]
    c = 1 - sum(nu[b] * s[b] for b in range(B))
    P = c
    for i in range(B):
        for j in range(i + 1, B):
            if W[i][j]:
                P += nu[j] * Fr(int(W[i][j]), SC) * s[i] * (s[j] - c)
    for (a, b, d), z in Z.items():
        if z:
            P += nu[d] * Fr(z, SC) * (1 - s[a]) * s[b] * (s[d] - c)
    return P


# ------------------------------------------------------------------------------------------------ 128-bit helpers
M32 = np.uint64(0xFFFFFFFF)
S32 = np.uint64(32)


@njit(cache=True, inline="always")
def _umul(a, b):
    """a, b uint64 -> (hi, lo) of the 128-bit product."""
    al = a & M32; ah = a >> S32; bl = b & M32; bh = b >> S32
    p0 = al * bl; p1 = al * bh; p2 = ah * bl; p3 = ah * bh
    mid = (p0 >> S32) + (p1 & M32) + (p2 & M32)
    lo = (p0 & M32) | (mid << S32)
    hi = p3 + (p1 >> S32) + (p2 >> S32) + (mid >> S32)
    return hi, lo


@njit(cache=True)
def edge_below(P0, P1, a, V):
    """exact: interior minimum of the edge < V ?  (a > 0, 0 < dm < 2a, P0 >= V required; int64 inputs)."""
    if a <= 0:
        return False
    dm = a - (P1 - P0)
    if dm <= 0 or dm >= 2 * a:
        return False
    if P0 < V:
        return True                       # cannot happen when V is the vertex minimum; kept for safety
    h1, l1 = _umul(np.uint64(dm), np.uint64(dm))
    h2, l2 = _umul(np.uint64(4 * a), np.uint64(P0 - V))
    return (h1 > h2) or (h1 == h2 and l1 > l2)


# ------------------------------------------------------------------------------------------------ walk
@njit(cache=True)
def _init(T, B, c0, l, q, t, D, E):
    P = c0
    for i in range(B):
        if (T >> i) & 1:
            P += l[i]
            for j in range(i + 1, B):
                if (T >> j) & 1:
                    P += q[i, j]
                    for m in range(j + 1, B):
                        if (T >> m) & 1:
                            P += t[i, j, m]
    for i in range(B):
        d = l[i]
        for j in range(B):
            if j != i and (T >> j) & 1:
                d += q[i, j]
                for m in range(j + 1, B):
                    if m != i and (T >> m) & 1:
                        d += t[i, j, m]
        D[i] = d
        for j in range(B):
            if j == i:
                E[i, j] = 0
                continue
            e = q[i, j]
            for m in range(B):
                if m != i and m != j and (T >> m) & 1:
                    e += t[i, j, m]
            E[i, j] = e
    return P


@njit(cache=True)
def _flip(T, j, B, P, t, D, E):
    s = -1 if (T >> j) & 1 else 1
    P += s * D[j]
    for i in range(B):
        D[i] += s * E[i, j]
    for i in range(B):
        for m in range(B):
            E[i, m] += s * t[i, m, j]
    return T ^ (np.int64(1) << j), P


@njit(cache=True)
def _Hg(T0, j, B, k, cW, R):
    h = cW[j]
    for a in range(j):
        if not (T0 >> a) & 1:
            h += R[a, j]
    for b in range(j + 1, B):
        if (T0 >> b) & 1:
            h -= R[j, b]
    return h


@njit(cache=True)
def _vert_full(T, B, c0, l, q, t):
    P = c0
    for i in range(B):
        if (T >> i) & 1:
            P += l[i]
            for j in range(i + 1, B):
                if (T >> j) & 1:
                    P += q[i, j]
                    for m in range(j + 1, B):
                        if (T >> m) & 1:
                            P += t[i, j, m]
    return P


@njit(parallel=True, cache=True)
def scan(B, LC, LO, c0, l, q, t, k, cW, R, mode, thr, V, M, ecap):
    """mode 0: per-chunk min/argmin.  mode 1: also near pass (P <= thr) with exact edges below V.
    mode 2: also the M lowest vertices with P < thr per chunk (search oracle).
    returns cmin, carg, cnt (near count or kept count), keep (nch x M), enum (nch), ebuf (nch x ecap x 5), eover."""
    nch = np.int64(1) << (B - LC)
    cmin = np.empty(nch, np.int64); carg = np.empty(nch, np.int64); cnt = np.zeros(nch, np.int64)
    keep = np.full((nch, M), -1, np.int64); keepv = np.full((nch, M), np.int64(9223372036854775807), np.int64)
    ne = np.zeros(nch, np.int64); ebuf = np.zeros((nch, ecap, 5), np.int64); eover = np.zeros(nch, np.int64)
    amax = np.zeros(nch, np.int64)
    nsub = np.int64(1) << (LC - LO); nlo = np.int64(1) << LO
    for h in prange(nch):
        D = np.empty(B, np.int64); E = np.empty((B, B), np.int64)
        Dl = np.empty(LO, np.int64); El = np.empty((LO, LO), np.int64)
        Dn = np.empty(B, np.int64); En = np.empty((B, B), np.int64)
        T = np.int64(h) << LC
        P = _init(T, B, c0, l, q, t, D, E)
        best = np.int64(9223372036854775807); barg = np.int64(-1)
        for m in range(nsub):
            if m > 0:
                jm = LO
                x = m
                while (x & 1) == 0:
                    x >>= 1; jm += 1
                T, P = _flip(T, jm, B, P, t, D, E)
            # local LO-walk
            Tl = T; Pl = P
            for i in range(LO):
                Dl[i] = D[i]
                for i2 in range(LO):
                    El[i, i2] = E[i, i2]
            for r in range(nlo):
                if r > 0:
                    j = 0; x = r
                    while (x & 1) == 0:
                        x >>= 1; j += 1
                    s = -1 if (Tl >> j) & 1 else 1
                    Pl += s * Dl[j]
                    for i in range(LO):
                        Dl[i] += s * El[i, j]
                    for i in range(LO):
                        for i2 in range(LO):
                            El[i, i2] += s * t[i, i2, j]
                    Tl ^= np.int64(1) << j
                # visit (Tl, Pl)
                if Pl < best:
                    best = Pl; barg = Tl
                if mode == 2:
                    if Pl < thr and Pl < keepv[h, M - 1]:
                        p_ = M - 1
                        while p_ > 0 and keepv[h, p_ - 1] > Pl:
                            keepv[h, p_] = keepv[h, p_ - 1]; keep[h, p_] = keep[h, p_ - 1]; p_ -= 1
                        keepv[h, p_] = Pl; keep[h, p_] = Tl
                        cnt[h] += 1
                elif mode == 1 and Pl <= thr:
                    cnt[h] += 1
                    # full marginals at Tl (from scratch; near vertices are rare)
                    _init(Tl, B, c0, l, q, t, Dn, En)
                    for j in range(B):
                        on = (Tl >> j) & 1
                        if on:
                            P1 = Pl; P0 = Pl - Dn[j]; T0 = Tl ^ (np.int64(1) << j)
                        else:
                            P0 = Pl; P1 = Pl + Dn[j]; T0 = Tl
                        a = k[j] * _Hg(T0, j, B, k, cW, R)
                        if a > amax[h]:
                            amax[h] = a
                        if edge_below(P0, P1, a, V):
                            if ne[h] < ecap:
                                ebuf[h, ne[h], 0] = T0; ebuf[h, ne[h], 1] = j; ebuf[h, ne[h], 2] = P0
                                ebuf[h, ne[h], 3] = P1; ebuf[h, ne[h], 4] = a
                                ne[h] += 1
                            else:
                                eover[h] += 1
            # master takes the net change of the LO-walk: bit LO-1 flipped once
            if LO > 0:
                T, P = _flip(T, LO - 1, B, P, t, D, E)
                if T != Tl or P != Pl:
                    eover[h] = -1000000          # consistency failure marker
        cmin[h] = best; carg[h] = barg
    return cmin, carg, cnt, keep, keepv, ne, ebuf, eover, amax


# ------------------------------------------------------------------------------------------------ driver
class Enum:
    def __init__(self, B, K, SC, k, W, Z):
        self.B, self.K, self.SC = B, K, SC
        self.k = [int(v) for v in k]; self.W = W; self.Z = {kk: int(v) for kk, v in Z.items() if int(v)}
        c0, l, q, t = expand(B, K, SC, self.k, W, self.Z)
        cW, R, abar = Hg_coefs(B, self.k, W, self.Z)
        # int64 bounds (Python ints): every maintained quantity is a partial sum of the coefficients
        tot = abs(c0) + sum(map(abs, l)) + sum(abs(v) for r in q for v in r) + sum(abs(v) for a in t for r in a for v in r)
        assert tot < 2 ** 61, tot
        assert self._hb(cW, R) * max(self.k) < 2 ** 61
        assert 4 * abar < 2 ** 62 and 2 * abar + tot < 2 ** 62
        self.c0 = c0; self.abar = abar
        self.l = np.array(l, np.int64); self.q = np.array(q, np.int64); self.t = np.array(t, np.int64)
        self.kk = np.array(self.k, np.int64); self.cW = np.array(cW, np.int64); self.R = np.array(R, np.int64)
        self.scale = K * K * SC

    @staticmethod
    def _hb(cW, R):
        return max(abs(v) for v in cW) + sum(abs(v) for r in R for v in r)

    def run(self, mode, thr=0, V=0, M=1, ecap=64, LC=None, LO=7):
        B = self.B
        LC = min(B, 20) if LC is None else LC
        LO = min(LO, LC)
        return scan(B, LC, LO, np.int64(self.c0), self.l, self.q, self.t, self.kk, self.cW, self.R,
                    mode, np.int64(thr), np.int64(V), M, ecap)

    def vmin(self):
        cmin, carg, *_ , eover, _a = self.run(0)
        assert (eover == 0).all(), "walk consistency"
        h = int(np.argmin(cmin))
        return int(cmin[h]), int(carg[h])

    def certify(self, log=print):
        """exact minimum over D (vertices + Lemma P edges).  Returns dict with Fractions as strings."""
        t0 = time.time()
        V, Targ = self.vmin()
        t1 = time.time()
        thr = V + self.abar // 4
        ecap = 64
        while True:
            cmin, carg, cnt, keep, keepv, ne, ebuf, eover, amax = self.run(1, thr=thr, V=V, ecap=ecap)
            if (eover < 0).any():
                raise AssertionError("walk consistency")
            if (eover == 0).all():
                break
            ecap *= 8
        t2 = time.time()
        assert int(cmin.min()) == V
        assert int(amax.max()) <= self.abar, "a > abar: Lemma P bound violated"
        B, K, SC, k, W, Z = self.B, self.K, self.SC, self.k, self.W, self.Z
        sc = self.scale
        Pv = P2_def([Fr((Targ >> b) & 1) for b in range(B)], B, K, SC, k, W, Z)
        assert Pv * sc == V, "vertex witness (definition)"
        best = Fr(V); arg = {"type": "vertex", "T": Targ}
        edges = set()
        for h in np.nonzero(ne)[0]:
            for e in range(int(ne[h])):
                T0, j, P0, P1, a = (int(x) for x in ebuf[h, e])
                edges.add((T0, j, P0, P1, a))
        for (T0, j, P0, P1, a) in edges:
            dm = a - (P1 - P0)
            assert a > 0 and 0 < dm < 2 * a and dm * dm > 4 * a * (P0 - V)      # re-decided in Python ints
            val = Fr(P0) - Fr(dm * dm, 4 * a)
            if val < best or (val == best and arg["type"] == "edge" and (T0, j) < (arg["T0"], arg["j"])):
                best = val; arg = {"type": "edge", "T0": T0, "j": j, "theta": Fr(dm, 2 * a), "P0": P0, "P1": P1, "a": a}
        if arg["type"] == "edge":
            T0, j = arg["T0"], arg["j"]
            s = [Fr((T0 >> b) & 1) for b in range(B)]
            assert s[j] == 0 and P2_def(s, B, K, SC, k, W, Z) * sc == arg["P0"]
            s[j] = Fr(1); assert P2_def(s, B, K, SC, k, W, Z) * sc == arg["P1"]
            s[j] = arg["theta"]; assert P2_def(s, B, K, SC, k, W, Z) * sc == best, "edge witness (definition)"
        U = Fr(1, 2) - best / sc
        out = {"B": B, "K": K, "SC": SC, "vmin": V, "argmin_vertex": Targ, "abar": self.abar, "near_thr": thr,
               "n_near": int(cnt.sum()), "n_edges_below_vmin": len(edges), "amax_seen": int(amax.max()),
               "Pmin_scaled": str(best), "U2_exact": str(U), "U2": float(U), "U2_lt_1/54": bool(U < Fr(1, 54)),
               "argmin": {kk: (str(v) if isinstance(v, Fr) else v) for kk, v in arg.items()},
               "secs_vertex": round(t1 - t0, 1), "secs_near": round(t2 - t1, 1)}
        log("p6i enum B=%d: vmin=%d near=%d edges<V=%d U2=%s=%.10f <1/54 %s (%.0fs+%.0fs)" % (
            B, V, out["n_near"], len(edges), U, float(U), out["U2_lt_1/54"], t1 - t0, t2 - t1))
        return out


def feasible(B, K, SC, k, W, Z, Y, F):
    """(8.1) and (K) in Python ints (own code).  Returns list of violations."""
    bad = []
    if sum(k) != K or min(k) <= 0: bad.append("widths")
    if sum(F) > SC: bad.append("sumF")
    for a in range(B):
        if F[a] < 0 or any(W[a][j] < 0 or Y[a][j] < 0 for j in range(B)): bad.append(("neg", a))
        if any(W[a][j] or Y[a][j] for j in range(a + 1)): bad.append(("support", a))
        if max(W[a]) > F[a] or sum(k[j] * W[a][j] for j in range(B)) > K * F[a] or sum(Y[a]) > F[a]:
            bad.append(("row", a))
    for (a, b, d), z in Z.items():
        if z < 0 or not (a < b < d < B): bad.append(("z", a, b, d))
    for a in range(B):
        for b in range(a + 1, B):
            zs = [Z.get((a, b, d), 0) for d in range(b + 1, B)]
            if zs and max(zs) > Y[a][b]: bad.append(("z<=y", a, b))
            sz = sum(k[d] * Z.get((a, b, d), 0) for d in range(b + 1, B))
            if sz > K * Y[a][b]: bad.append(("nu z<=y", a, b))
            if k[b] * W[a][b] < sz + k[b] * sum(Z.get((a, m, b), 0) for m in range(a + 1, b)): bad.append(("(K)", a, b))
    return bad


def selfcheck(trials=40, seed=7):
    """expansion = definition on every vertex; enumerator = brute force (vertices + all edges, Fractions)."""
    import random
    rng = random.Random(seed)
    for tr in range(trials):
        B = rng.choice([4, 5, 6, 7, 8, 9]); SC = rng.choice([1000, 100000]); k = [rng.randint(1, 5) for _ in range(B)]
        K = sum(k)
        W = [[(rng.randint(0, 300) if j > i and rng.random() < 0.7 else 0) for j in range(B)] for i in range(B)]
        Z = {(a, b, d): rng.randint(0, 400) for a in range(B) for b in range(a + 1, B) for d in range(b + 1, B)
             if rng.random() < 0.5}
        en = Enum(B, K, SC, k, W, Z)
        sc = en.scale
        vals = {}
        for T in range(1 << B):
            s = [Fr((T >> b) & 1) for b in range(B)]
            v = P2_def(s, B, K, SC, k, W, Z) * sc
            assert v == _vert_full(np.int64(T), B, np.int64(en.c0), en.l, en.q, en.t), ("expansion", tr, T)
            vals[T] = v
        bf = min(vals.values())
        for T in range(1 << B):
            for j in range(B):
                if (T >> j) & 1:
                    continue
                s = [Fr((T >> b) & 1) for b in range(B)]; s[j] = Fr(1, 2)
                p0, p1 = vals[T], vals[T | (1 << j)]
                a = 4 * ((p0 + p1) / 2 - P2_def(s, B, K, SC, k, W, Z) * sc)
                assert a == k[j] * _Hg(np.int64(T), j, B, en.kk, en.cW, en.R), ("a", tr)
                if a > 0:
                    th = (a + p0 - p1) / (2 * a)
                    if 0 < th < 1:
                        bf = min(bf, p0 + (p1 - p0 - a) * th + a * th * th)
        for LC, LO in ((B, min(3, B)), (max(2, B - 2), 2), (B, 0)):
            # full edge pass (thr = +inf) and the pruned pass must both give bf; no Lemma-P pruning in the first
            V, _ = en.vmin()
            cmin, carg, cnt, keep, keepv, ne, ebuf, eover, amax = en.run(1, thr=2 ** 62, V=V, ecap=4096, LC=LC, LO=LO)
            assert (eover == 0).all() and int(cmin.min()) == min(vals.values())
            best = Fr(V)
            for h in np.nonzero(ne)[0]:
                for e in range(int(ne[h])):
                    T0, j, P0, P1, a = (int(x) for x in ebuf[h, e])
                    dm = a - (P1 - P0); best = min(best, Fr(P0) - Fr(dm * dm, 4 * a))
            assert best == bf, ("enum", tr, LC, LO, best, bf)
        r = en.certify(log=lambda s: None)
        assert Fr(r["Pmin_scaled"]) == bf
    # 128-bit compare against Python ints
    rs = np.random.default_rng(seed)
    for _ in range(20000):
        a = int(rs.integers(1, 2 ** 40)); dm = int(rs.integers(1, 2 * a)); P0 = int(rs.integers(0, 2 ** 50))
        V = P0 - int(rs.integers(0, 2 ** 46)); P1 = P0 + a - dm
        assert edge_below(np.int64(P0), np.int64(P1), np.int64(a), np.int64(V)) == (dm * dm > 4 * a * (P0 - V))
    print("selfcheck PASS (%d instances, 20000 128-bit compares)" % trials)


if __name__ == "__main__":
    if sys.argv[1] == "selfcheck":
        selfcheck()
