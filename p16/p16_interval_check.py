# -*- coding: utf-8 -*-
"""p16_interval_check.py -- P16 task 3, implementation (II) of the subinterval certificate (paper, Lemma 'Bounds uniform on an interval of beta' and Proposition 'Certificate on a subinterval'); imports neither
p16_interval nor p16_uf_lower.  For each stored subinterval record of p16_interval.json it re-derives Delta:
 NA side: feasibility of w at u_max with Fractions; vertex values evaluated in float from the DEFINITION
   P(s) = c + u sum_{b<b'} w_bb' s_b (s_b' - c) on a u-grid of the range as a screen, then
   every vertex whose float screen is within 1e-7 of the screened minimum, and every edge (T, j) whose screened
   end values minus a_j^max/4 come within 1e-7, is evaluated EXACTLY (Fractions; exact minimum of the quadratic in u);
   screens: float lower envelope = min over the grid points minus the curvature bound c2*(h/2)^2 ... replaced here by the
   exact identity  p(u) >= p(u0) + p'(u0)(u-u0)  (convexity) taken at the two end points -> rigorous float lower bound
   up to rounding (margin 1e-7).
 UF side: G^up re-derived (Lemma 4), condition (C) for G^up and lam_up checked EXACTLY by a big-integer recursion over
   subsets with direct sums (no rounding), E_nu|s| exact.
 Delta = 1 + lam_up - P*_e  must equal the stored value of (I) or be <= it; the verdict is Delta < 0.
Usage: python p16_interval_check.py [key ...]   (default: all records)     Output: p16_interval_check.json
"""
import json, os, sys, time
from fractions import Fraction as Fr
from math import lcm
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "p16_interval_check.json")


def na_part(W, SC, B, umin, umax, ext, open_hi=False):
    Wf = W / SC
    F = sum(max(Fr(int(W[b].max()), SC), umax * Fr(int(W[b].sum()), SC)) for b in range(B))
    n = 1 << B
    masks = np.arange(n, dtype=np.int64)
    S = ((masks[:, None] >> np.arange(B)[None, :]) & 1).astype(np.float64)
    k = S.sum(1)
    up = np.triu(Wf, 1)
    SW = S @ up                                 # (n, B): sum_{b<b'} w_bb' s_b  for each b'
    A2 = np.einsum('ib,ib->i', SW, S)           # sum w s_b s_b'
    A1 = S @ up.sum(1)                          # sum w s_b
    def Pdef(u, kk, a2, a1):                    # definition with c = 1 - u kk, plus ext*u
        c = 1 - u * kk
        return c + u * (a2 - c * a1) + float(ext) * u
    umf, uMf = float(umin), float(umax)
    hi = np.where(k > 0, np.minimum(uMf, 1.0 / np.maximum(k, 1)), uMf)
    ok = hi >= umf - 1e-15
    if open_hi:                                 # right end excluded: |T| = 1/umin never feasible
        ok &= ~((k > 0) & (np.abs(k * umf - 1) < 1e-12))
    # convex in u: lower bound on [umf, hi] by the max of the two tangent lines at the ends (rigorous for convex p)
    def lower(kk, a2, a1, h):
        p0 = Pdef(umf, kk, a2, a1); p1 = Pdef(h, kk, a2, a1)
        d0 = (-kk + a2 - a1 + 2 * umf * kk * a1 + float(ext))     # p'(u) = -k + a2 - a1 + 2u k a1 + ext
        d1 = (-kk + a2 - a1 + 2 * h * kk * a1 + float(ext))
        # min of max(tangent0, tangent1) over [umf, h] >= value at their crossing, clipped to the interval
        denom = d1 - d0
        with np.errstate(divide="ignore", invalid="ignore"):
            x = np.where(denom > 0, (p0 - p1 + d1 * h - d0 * umf) / np.where(denom > 0, denom, 1), umf)
        x = np.clip(x, umf, np.maximum(h, umf))
        return np.minimum(np.minimum(p0, p1), p0 + d0 * (x - umf))
    lv = np.where(ok, lower(k, A2, A1, np.maximum(hi, umf)), np.inf)
    V0 = float(lv.min())
    amax = float(umax) ** 2 * Wf.sum(1)
    cand_v = [int(t) for t in np.nonzero(lv <= V0 + 1e-7)[0]]
    # threshold = exact best vertex value of the first pass (lv <= exact value for every T, so the second pass
    # catches every vertex / edge that could lie below it)
    V = None
    Wq = [[Fr(int(W[b, c]), SC) for c in range(B)] for b in range(B)]
    Wr = [sum(Wq[b][b + 1:]) for b in range(B)]

    def exact_min(T, hi_):
        bits = [b for b in range(B) if (T >> b) & 1]
        kk = len(bits)
        a2 = sum(Wq[b][c] for b in bits for c in bits if c > b)
        a1 = sum(Wr[b] for b in bits)
        # p(u) = 1 - u kk + u a2 - u a1 + u^2 kk a1 + ext u
        c1 = -kk + a2 - a1 + ext; c2 = kk * a1
        val = lambda u: 1 + c1 * u + c2 * u * u
        vs = [val(umin), val(hi_)]
        if c2 > 0 and umin < -c1 / (2 * c2) < hi_:
            vs.append(val(-c1 / (2 * c2)))
        return min(vs)

    def hiT(T):
        kk = bin(T).count("1")
        return min(umax, Fr(1, kk)) if kk else umax

    if open_hi:
        cand_v = [T for T in cand_v if bin(T).count('1') * umin != 1]
    best = min(exact_min(T, hiT(T)) for T in cand_v)
    V = float(best)
    cand_v = [int(t) for t in np.nonzero(lv <= V + 1e-7)[0]]
    best = min(exact_min(T, hiT(T)) for T in cand_v)
    cand_e = []
    for j in range(B):
        T = masks[(((masks >> j) & 1) == 0) & ok]
        T2 = T | (1 << j)
        l2 = lower(k[T] + 1, A2[T2], A1[T2], np.maximum(hi[T], umf))
        cap = np.clip(1.0 / umf - k[T], 0.0, 1.0)
        sel = np.minimum(lv[T], l2) - amax[j] * np.where(cap < 0.5, cap * (1 - cap), 0.25) <= V + 1e-7
        cand_e += [(int(t), j) for t in T[sel]]
    for T, j in cand_e:
        h = hiT(T)
        a = umax * umax * Wr[j]
        A = exact_min(T, h); C = exact_min(T | (1 << j), h)
        cap = min(Fr(1), max(Fr(0), 1 / umin - bin(T).count("1")))   # c >= 0 on the edge: theta <= 1/u - |T|
        if a == 0:
            e = A if C >= A else (1 - cap) * A + cap * C
        else:
            th = min(cap, max(Fr(0), (a + A - C) / (2 * a)))
            e = (1 - th) * A + th * C - a * th * (1 - th)
        best = min(best, e)
    return best, F <= 1, len(cand_v), len(cand_e)


def uf_part(rec, b_lo, b_hi):
    B = rec["B"]; nu = [(int(mk), Fr(w)) for mk, w in rec["nu"]]
    mlo, mhi = (1 - b_hi) / b_hi, (1 - b_lo) / b_lo
    uM = mhi / B
    terms = {}; Es = Fr(0); feas = True
    for mk, w in nu:
        bits = [(mk >> b) & 1 for b in range(B)]
        s = sum(bits); Es += w * s; feas &= uM * s <= 1
        c = 1 - uM * s
        d = {}
        for b in range(B):
            if bits[b]:
                R = (sum(bits[b:]) - c * (B - b)) / B
                if R > 0:
                    d[b] = w * mhi * (b_hi / (1 - (1 - b_hi) * Fr(b + 1, B))) * R
                else:
                    d[b] = w * mlo * (b_lo / (1 - (1 - b_lo) * Fr(b, B))) * R
        terms[mk] = d
    return terms, Es, feas, B


def check_C(terms, lam, B):
    D = lam.denominator
    for d in terms.values():
        for v in d.values():
            D = lcm(D, v.denominator)
    T = [(mk, {b: int(v * D) for b, v in d.items()}) for mk, d in terms.items()]
    L = int(lam * D)
    V = {}
    for Q in sorted(range(1 << B), key=lambda q: -q.bit_length()):
        best = 0
        for b in range(Q.bit_length(), B):
            t = sum(d.get(b, 0) for mk, d in T if mk & Q == 0)
            v = t - L + V[Q | (1 << b)]
            best = max(best, v)
        V[Q] = best
    return V[0] == 0


def check(key, r):
    t0 = time.time()
    b_lo, b_hi = Fr(r["b_lo"]), Fr(r["b_hi"])
    na = json.load(open(os.path.join(HERE, "p16_na_upper.json")))[r["na"]]
    BNA = na["B"]; SC = na["scale"]
    W = np.zeros((BNA, BNA), dtype=np.int64); it = iter(na["W_int_upper_rowmajor"])
    for b in range(BNA):
        for c in range(b + 1, BNA):
            W[b, c] = int(next(it))
    uf = json.load(open(os.path.join(HERE, "p16_uf_cert.json")))[r["uf"]]
    terms, Es, feasUF, BUF = uf_part(uf, b_lo, b_hi)
    lam = Fr(r["lam_up"])
    Cok = check_C(terms, lam, BUF)
    umin = ((1 - b_hi) / b_hi) / BNA; umax = ((1 - b_lo) / b_lo) / BNA
    kap = Fr(r.get("kappa", "1"))
    P, feasNA, nv, ne = na_part(W, SC, BNA, umin, umax, Es * Fr(BNA, BUF) / kap, r.get("open_hi", False))
    Delta = b_hi * (1 - 1 / kap) + (1 + lam) / kap - P
    return dict(key=key, feas_NA=feasNA, feas_UF=feasUF, C_exact=Cok, Pjoint=str(P), Delta=str(Delta),
                Delta_f=float(Delta), same_as_I=(str(P) == r["Pjoint_lb"]), ok=bool(feasNA and feasUF and Cok and Delta < 0),
                n_vertices_exact=nv, n_edges_exact=ne, secs=round(time.time() - t0, 1))


if __name__ == "__main__":
    data = json.load(open(os.path.join(HERE, "p16_interval.json")))
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    keys = sys.argv[1:] or [k for k in data if k not in out]
    for k in keys:
        res = check(k, data[k]); out[k] = res
        print(json.dumps(res), flush=True)
        with open(OUT + ".tmp", "w") as fh:
            json.dump(out, fh, indent=1)
        os.replace(OUT + ".tmp", OUT)
