# -*- coding: utf-8 -*-
"""p17_na_int.py -- P17: the NA side P*_e of the monotonicity lemma (NA side) with an INTEGER screen.

Same quantity as na_lower() of p16_interval.py (implementation (I)), but no floating-point number enters any decision:
  * Q_T, L_T are exact int64 subset sums (units 1/SC);
  * for every vertex T (and every edge end T+j on the u-range of T) a rigorous lower bound LB of
        min_{u in [u_min, hi_T]} p(u),   p(u) = 1 + c1 u + c2 u^2,  c1 = -k + (Q-L)/SC + ext,  c2 = k L / SC,
    is computed in int64 fixed point (unit 2^-48) with every rounding taken in the safe direction:
        LB = min( LB(u_min), LB(hi_T), LBvertex )   (LBvertex = 1 - c1^2_up / (4 c2_lo), dropped only when the
        vertex -c1/(2c2) is certainly outside [u_min, hi_T]);
  * threshold thr = the EXACT value (Fraction) of the vertex with the smallest LB;
  * candidates: vertices with LB <= thr and edges with min(LB_T, LB'_{T+j}) - a_j^max g(theta^c_T) <= thr (upper
    bound on a_j^max g rounded UP); every candidate is evaluated exactly (Fractions, same formulas as (I)).
Every vertex/edge outside the candidate set has value > thr >= the returned minimum, so the returned value equals
P*_e exactly.  Overflow guards assert every int64 intermediate stays below 2^62.
"""
import json, os, sys, time
from fractions import Fraction as Fr
import numpy as np

K = 24                       # fixed-point exponent: coefficients and u in units 2^-K, values in units 2^-2K
ONE = 1 << K
LIM = 1 << 62


def _floor(x):
    return x.numerator // x.denominator


def _ceil(x):
    return -((-x.numerator) // x.denominator)


def _mx(a):
    return int(np.abs(a).max()) if np.size(a) else 0


def _guard_prod(*factors):
    """raise unless the product of the maxima (Python ints, exact) stays below 2^62 -- checked BEFORE multiplying."""
    p = 1
    for f in factors:
        p *= (_mx(f) if not isinstance(f, int) else abs(f)) + 2
    if p >= LIM:
        raise OverflowError("int64 guard")


def subset_tables(B, W):
    """exact int64 Q_T = sum_{b<b' in T} W[b,b'] and L_T = sum_{b in T} rowsum_b (upper-triangular W)."""
    n = 1 << B
    Wrow = [int(W[b].sum()) for b in range(B)]
    Q = np.zeros(n, dtype=np.int64); L = np.zeros(n, dtype=np.int64)
    for b in range(B):
        lo = 1 << b
        col = np.zeros(lo, dtype=np.int64)          # sum_{b' in T'} W[b', b] over T' subset of [0, b)
        for i in range(b):
            col[1 << i:1 << (i + 1)] = col[:1 << i] + int(W[i, b])
        Q[lo:2 * lo] = Q[:lo] + col
        L[lo:2 * lo] = L[:lo] + Wrow[b]
    k = np.zeros(n, dtype=np.int64)
    for b in range(B):
        k[1 << b:2 << b] = k[:1 << b] + 1
    return Q, L, k, Wrow


def lb_poly(kk, Q, L, SC, Eint, pts):
    """rigorous lower bound (units 2^-2K) of min over [ua, hb] of p(u); pts = per-element int arrays
    (uaL, uaU, ua2L, hbL, hbU, hb2L) with uL <= 2^K u <= uU and u2L <= 2^K u^2."""
    uaL, uaU, ua2L, hbL, hbU, hb2L = pts
    _guard_prod(kk, SC); _guard_prod(Q, 1); _guard_prod(L, 1)
    X = Q - L - kk * SC
    _guard_prod(X, ONE); _guard_prod(kk, L, ONE)
    c1 = (X * ONE + Eint) // SC                     # c1 <= 2^K c1_true < c1 + 2
    c2 = (kk * L * ONE) // SC                       # c2 <= 2^K c2_true < c2 + 1
    _guard_prod(c2, np.maximum(ua2L, hb2L)); _guard_prod(c1, np.maximum(uaU, hbU)); _guard_prod(c1, c1)
    _guard_prod(c1, ONE); _guard_prod(2 * c2 + 2, hbU)
    base = 1 << (2 * K)
    la = base + c1 * np.where(c1 >= 0, uaL, uaU) + c2 * ua2L
    lb = base + c1 * np.where(c1 >= 0, hbL, hbU) + c2 * hb2L
    out = np.minimum(la, lb)
    quad = (kk > 0) & (L > 0)                       # c2_true > 0
    c1sq = np.maximum(c1 * c1, (c1 + 2) * (c1 + 2))  # >= (2^K c1_true)^2
    with np.errstate(divide="ignore"):
        pos = c2 > 0
        q = np.where(pos, -((-c1sq) // np.where(pos, 4 * c2, 1)), 0)      # ceil(c1sq / (4 c2)), units 2^-K
    _guard_prod(np.where(pos, q, 0) + ONE, ONE)
    lv = np.where(pos, (ONE - q) * ONE, -LIM)        # c2_lo = 0 although c2_true > 0: no finite bound
    out_left = (-c1 * ONE) <= 2 * c2 * uaL                       # vertex certainly <= u_min
    out_right = (-(c1 + 2) * ONE) >= 2 * (c2 + 1) * hbU          # vertex certainly >= hi
    use_v = quad & ~(out_left | out_right)
    return np.where(use_v, np.minimum(out, lv), out)


def na_lower_int(B, SC, W, umin, umax, ext=Fr(0), open_hi=False):
    """returns (P*_e exact Fraction, feasible_at_umax, info) -- same contract as p16_interval.na_lower."""
    Wrow0 = W.sum(1)
    F = sum(max(Fr(int(W[b].max()), SC), umax * Fr(int(Wrow0[b]), SC)) for b in range(B))
    feas = F <= 1
    Q, L, k, Wrow = subset_tables(B, W)
    # per-|T| data, exact
    ok_k = np.zeros(B + 2, dtype=bool); hi_k = []
    for kk in range(B + 2):
        hi = min(umax, Fr(1, kk)) if kk > 0 else umax
        ok = (kk == 0) or (kk * umin <= 1)
        if open_hi and kk > 0 and kk * umin == 1:
            ok = False
        ok_k[kk] = ok; hi_k.append(hi)
    fl = lambda x: _floor(x * ONE); ce = lambda x: _ceil(x * ONE)
    hbL_k = np.array([fl(h) for h in hi_k], dtype=np.int64)
    hbU_k = np.array([ce(h) for h in hi_k], dtype=np.int64)
    hb2L_k = np.array([fl(h * h) for h in hi_k], dtype=np.int64)
    uaL, uaU, ua2L = fl(umin), ce(umin), fl(umin * umin)
    Eint = _floor(ext * SC * ONE)

    def pts(kT):
        return (uaL, uaU, ua2L, hbL_k[kT], hbU_k[kT], hb2L_k[kT])

    okT = ok_k[k]
    BIG = np.int64(LIM)
    LBv = np.where(okT, lb_poly(k, Q, L, SC, Eint, pts(k)), BIG)
    # exact evaluation helpers (same formulas as implementation (I))
    Wq = [[Fr(int(W[b, b2]), SC) for b2 in range(B)] for b in range(B)]
    Wr = [sum(Wq[b]) for b in range(B)]

    def poly(T):
        bits = [b for b in range(B) if (T >> b) & 1]
        QQ = sum(Wq[b][b2] for i, b in enumerate(bits) for b2 in bits[i + 1:])
        return len(bits), QQ, sum(Wr[b] for b in bits)

    def exact_min(T, hi):
        kk, QQ, LL = poly(T)
        c1 = -kk + QQ - LL + ext; c2 = kk * LL
        vals = [1 + c1 * umin + c2 * umin ** 2, 1 + c1 * hi + c2 * hi ** 2]
        if c2 > 0:
            us = -c1 / (2 * c2)
            if umin < us < hi:
                vals.append(1 + c1 * us + c2 * us ** 2)
        return min(vals)

    T0 = int(np.argmin(LBv))
    k0 = bin(T0).count("1")
    thr = exact_min(T0, hi_k[k0])
    thr_i = _ceil(thr * (1 << (2 * K)))
    cands = [int(t) for t in np.nonzero(LBv <= thr_i)[0]]
    # edge slack a_j^max * max_{theta in [0, theta^c_k]} theta(1-theta), rounded UP, units 2^-2K
    thc_k = [min(Fr(1), max(Fr(0), 1 / umin - kk)) for kk in range(B + 1)]
    g_k = [t * (1 - t) if t < Fr(1, 2) else Fr(1, 4) for t in thc_k]
    amax = [umax ** 2 * Wr[j] for j in range(B)]
    idx = np.arange(1 << B, dtype=np.int64)
    edges = []
    for j in range(B):
        Ts = idx[(((idx >> j) & 1) == 0) & okT]
        if Ts.size == 0:
            continue
        T2 = Ts | (1 << j)
        kT = k[Ts]
        lb2 = lb_poly(kT + 1, Q[T2], L[T2], SC, Eint, pts(kT))
        slack = np.array([_ceil(amax[j] * g * (1 << (2 * K))) for g in g_k], dtype=np.int64)[kT]
        sel = np.minimum(LBv[Ts], lb2) - slack <= thr_i
        edges += [(int(T), j) for T in Ts[sel]]
    best = None
    for T in cands:
        v = exact_min(T, hi_k[bin(T).count("1")])
        best = v if best is None or v < best else best
    for T, j in edges:
        kT = bin(T).count("1"); hi = hi_k[kT]
        A = exact_min(T, hi); C = exact_min(T | (1 << j), hi)
        a = amax[j]; thc = thc_k[kT]
        if a > 0:
            th = min(thc, max(Fr(0), (a + A - C) / (2 * a)))
        else:
            th = thc if C < A else Fr(0)
        e = (1 - th) * A + th * C - a * th * (1 - th)
        best = e if e < best else best
    return best, feas, dict(n_cands=len(cands), n_edges=len(edges), sum_f=str(F), K=K)


def load_na(path, key):
    r = json.load(open(path))[key]
    B = r["B"]; SC = r["scale"]
    W = np.zeros((B, B), dtype=np.int64); it = iter(r["W_int_upper_rowmajor"])
    for b in range(B):
        for b2 in range(b + 1, B):
            W[b, b2] = int(next(it))
    return B, SC, W


def recheck(rec, here):
    """recompute P*_e of a stored p16_interval.json record with the integer screen; Delta from the stored lam_up
    (lam_up is an integer-DP quantity with outward rounding, independently re-verified exactly by (II))."""
    t0 = time.time()
    b_lo, b_hi = Fr(rec["b_lo"]), Fr(rec["b_hi"])
    B, SC, W = load_na(os.path.join(here, "p16_na_upper.json"), rec["na"])
    uf = json.load(open(os.path.join(here, "p16_uf_cert.json")))[rec["uf"]]
    kap = Fr(rec.get("kappa", "1"))
    umin = ((1 - b_hi) / b_hi) / B; umax = ((1 - b_lo) / b_lo) / B
    ext = Fr(rec["E_s"]) * Fr(B, uf["B"]) / kap
    P, feas, info = na_lower_int(B, SC, W, umin, umax, ext, bool(rec.get("open_hi", False)))
    lam = Fr(rec["lam_up"])
    Delta = b_hi * (1 - 1 / kap) + (1 + lam) / kap - P
    return dict(Pjoint=str(P), same_P_as_I=(str(P) == rec["Pjoint_lb"]), Delta=str(Delta), Delta_f=float(Delta),
                same_Delta_as_I=(str(Delta) == rec["Delta"]), feas_NA=bool(feas),
                ok=bool(feas and rec["feas_UF"] and rec["C_ok"] and Delta < 0), secs=round(time.time() - t0, 1), **info)


CHAINS = ["1/3..3/5|B18", "3/5..7/10|B18", "7/10..3/4|B18", "2/5..1/2|B24|k2", "1/4..1/3|B18"]

if __name__ == "__main__":
    HERE = os.path.dirname(os.path.abspath(__file__))
    OUT = os.path.join(HERE, "p17_na_int.json")
    iv = json.load(open(os.path.join(HERE, "p16_interval.json")))
    sc = json.load(open(os.path.join(HERE, "p16_v3_scan.json")))
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    only = sys.argv[1:]
    for ch in CHAINS:
        if only and ch not in only:
            continue
        for c in sc[ch]["chain"]:
            if c.get("fail"):
                continue
            pre = "%s..%s|%s|%s" % (c["b_lo"], c["b_hi"], c["na"], c["uf"])
            ks = [x for x in iv if (x == pre or x == pre + "|k2") and "legacy" not in x]
            assert len(ks) == 1, (pre, ks)
            key = ks[0]
            if key in out:
                continue
            r = recheck(iv[key], HERE); r["chain"] = ch
            out[key] = r
            print(key, r["same_P_as_I"], r["ok"], r["Delta_f"], r["n_cands"], r["n_edges"], r["secs"], flush=True)
            with open(OUT + ".tmp", "w") as fh:
                json.dump(out, fh, indent=1)
            for _ in range(5):
                try:
                    os.replace(OUT + ".tmp", OUT); break
                except OSError:
                    time.sleep(2)
