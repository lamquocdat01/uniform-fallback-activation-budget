# -*- coding: utf-8 -*-
"""p16_interval.py -- P16 task 3, implementation (I): U_NA(beta) < L_UF(beta) for EVERY beta in [b_lo, b_hi].

Fixed NA cell policy w (integers W / SC, from p16_na_upper.json or p6h_upper.json) and fixed UF mixture nu
(from p16_uf_cert.json).  With u(beta) = mu/B decreasing in beta, u in [u_min, u_max] = [u(b_hi), u(b_lo)].
 NA side (paper, Lemma 'Bounds uniform on an interval of beta' and Proposition 'Certificate on a subinterval'):  w feasible at u_max  =>  feasible on the interval;  for beta in the interval
   min_D P_beta >= Pmin_lb := min( min_T m_T , min over near edges e_{T,j} ),
   m_T = min over u in [u_min, min(u_max, 1/|T|)] of P_T(u)  (convex quadratic in u, exact),
   edges (T feasible, j not in T):  e_{T,j} = min_theta (1-th) m_T + th m'_{T+j} - amax_j th (1-th),
   m'_{T+j} = min of the polynomial P_{T+j}(u) over the same u-range as T, amax_j = u_max^2 W_j;
   only edges with min(m_T, m'_{T+j}) <= V + amax/4 can lie below V (Lemma P argument), screened in float with a
   margin 1e-9 and decided in Fractions.
 UF side:  patterns feasible at u_max; G_b(s) bounded ABOVE on the interval by monotonicity (mu dec., a inc., R dec. in
   beta); condition (C) checked by the integer DP of p16_uf_lower with these upper bounds -> lam_up.
 Conclusion if  Delta := 1 - Pmin_lb - u_min E_nu|s| + lam_up < 0  :  U(w;beta) - L(nu;beta) <= Delta < 0 for all beta.
Usage: python p16_interval.py <b_lo> <b_hi> <na_json> <na_key> <uf_key>
"""
import json, os, sys, time, math
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from p16_uf_lower import dp_check, SCALE

OUT = os.path.join(HERE, "p16_interval.json")


def load_na(path, key):
    r = json.load(open(path))[key]
    B = r["B"]; SC = r["scale"]
    W = np.zeros((B, B), dtype=np.int64); it = iter(r["W_int_upper_rowmajor"])
    for b in range(B):
        for b2 in range(b + 1, B):
            W[b, b2] = int(next(it))
    return B, SC, W, r


def na_lower(B, SC, W, umin, umax, ext=Fr(0), open_hi=False):
    """exact lower bound on min_{u in [umin,umax]} [ min_{D_u} P + ext*u ]; plus feasibility at umax.
    ext = 0: the NA bound alone; ext = E_nu|s| * B_NA/B_UF: joint with the UF term (same beta on both sides)."""
    Wrow = W.sum(1)
    F = sum(max(Fr(int(W[b].max()), SC), umax * Fr(int(Wrow[b]), SC)) for b in range(B))
    feas = F <= 1
    n = 1 << B
    idx = np.arange(n, dtype=np.int64)
    S = ((idx[:, None] >> np.arange(B)[None, :]) & 1).astype(np.float64)
    k = S.sum(1)
    Wf = W.astype(np.float64) / SC
    Q = 0.5 * np.einsum('ib,ib->i', S @ (Wf + Wf.T), S)
    L = S @ Wf.sum(1)
    del S
    umf, uMf = float(umin), float(umax)
    extf = float(ext)

    def minP(kk, QQ, LL, hi):
        # convex quadratic p(u) = 1 - u kk + u (QQ - LL) + u^2 kk LL on [umf, hi]
        c1 = -kk + QQ - LL + extf; c2 = kk * LL
        v1 = 1 + c1 * umf + c2 * umf ** 2
        v2 = 1 + c1 * hi + c2 * hi ** 2
        us = np.where(c2 > 0, -c1 / np.where(c2 > 0, 2 * c2, 1), umf)
        inside = (c2 > 0) & (us > umf) & (us < hi)
        v3 = np.where(inside, 1 + c1 * us + c2 * us ** 2, np.inf)
        return np.minimum(np.minimum(v1, v2), v3)

    hiT = np.minimum(uMf, np.where(k > 0, 1.0 / np.maximum(k, 1), uMf))
    okT = hiT >= umf - 1e-15
    if open_hi:                     # beta < b_hi strictly: u > umin, so |T| = 1/umin is never feasible
        okT &= (k * umf < 1 - 1e-12) | (k == 0)
    mT = np.where(okT, minP(k, Q, L, np.maximum(hiT, umf)), np.inf)
    V = float(mT.min())
    amax = float(umax) ** 2 * Wf.sum(1)            # a_j at u_max
    A4 = float(amax.max()) / 4
    cands = set(int(t) for t in np.nonzero(mT <= V + 1e-9)[0])
    edges = []
    for j in range(B):
        Ts = idx[(((idx >> j) & 1) == 0) & okT]
        T2 = Ts | (1 << j)
        m2 = minP(k[Ts] + 1, Q[T2], L[T2], np.maximum(hiT[Ts], umf))
        thc = np.clip(1.0 / umf - k[Ts], 0.0, 1.0)          # theta <= 1/u - |T| <= 1/u_min - |T|  (c >= 0)
        sel = np.minimum(mT[Ts], m2) - amax[j] * np.where(thc < 0.5, thc * (1 - thc), 0.25) <= V + 1e-9
        edges += [(int(T), j) for T in Ts[sel]]
    near = edges
    # ---- exact evaluation of the candidates
    Wq = [[Fr(int(W[b, b2]), SC) for b2 in range(B)] for b in range(B)]
    Wr = [sum(Wq[b]) for b in range(B)]

    def poly(T):
        bits = [b for b in range(B) if (T >> b) & 1]
        kk = len(bits)
        QQ = sum(Wq[b][b2] for i, b in enumerate(bits) for b2 in bits[i + 1:])
        LL = sum(Wr[b] for b in bits)
        return kk, QQ, LL

    def exact_min(T, hi):
        kk, QQ, LL = poly(T)
        c1 = -kk + QQ - LL + ext; c2 = kk * LL
        vals = [1 + c1 * umin + c2 * umin ** 2, 1 + c1 * hi + c2 * hi ** 2]
        if c2 > 0:
            us = -c1 / (2 * c2)
            if umin < us < hi:
                vals.append(1 + c1 * us + c2 * us ** 2)
        return min(vals)

    def hi_of(T):
        kk = bin(T).count("1")
        return min(umax, Fr(1, kk)) if kk > 0 else umax

    if open_hi:
        cands = {T for T in cands if bin(T).count('1') * umin != 1}
        edges = [(T, j) for T, j in edges if bin(T).count('1') * umin != 1]
    best = None
    for T in cands:
        v = exact_min(T, hi_of(T))
        best = v if best is None or v < best else best
    for T, j in edges:
        hi = hi_of(T)
        A = exact_min(T, hi); C = exact_min(T | (1 << j), hi)
        a = umax ** 2 * Wr[j]
        thc = min(Fr(1), max(Fr(0), 1 / umin - bin(T).count("1")))   # edge point theta <= 1/u - |T| <= thc
        if a > 0:
            th = (a + A - C) / (2 * a)
            th = min(thc, max(Fr(0), th))
        else:
            th = thc if C < A else Fr(0)
        e = (1 - th) * A + th * C - a * th * (1 - th)      # ext*u is added to both ends (affine in theta)
        best = e if e < best else best
    return best, feas, dict(V_float=V, n_near=int(len(near)), n_edges=len(edges), n_cands=len(cands), sum_f=str(F))


def uf_upper(B, nu, b_lo, b_hi):
    mu_lo, mu_hi = (1 - b_hi) / b_hi, (1 - b_lo) / b_lo          # mu decreasing in beta
    umax = mu_hi / B
    rows = {}; Es = Fr(0); feas = True
    for mk, w in nu:
        bits = [(mk >> b) & 1 for b in range(B)]
        ks = sum(bits); Es += w * ks
        feas &= umax * ks <= 1
        G = {}
        for b in range(B):
            if not bits[b]:
                continue
            n1 = sum(bits[b:])
            R_lo = (n1 - (1 - umax * ks) * (B - b)) / B             # R at beta = b_lo (largest R)
            if R_lo > 0:
                t = Fr(b + 1, B)
                a_hi = b_hi / (1 - (1 - b_hi) * t)
                G[b] = mu_hi * a_hi * R_lo
            else:
                t = Fr(b, B)
                a_lo = b_lo / (1 - (1 - b_lo) * t)
                G[b] = mu_lo * a_lo * R_lo
        rows[mk] = (w, G)
    per_b = [sum(w * G.get(b, 0) for w, G in rows.values()) for b in range(B)]
    lam = max([Fr(0)] + per_b) + Fr(1, 1 << 32)
    for it in range(30):
        H = {mk: np.array([math.ceil(w * G.get(b, 0) * SCALE) for b in range(B)], dtype=np.int64)
             for mk, (w, G) in rows.items()}
        V, plan = dp_check(B, H, math.floor(lam * SCALE))
        if V <= 0:
            break
        alive = set(rows); tot = Fr(0)
        for b in plan:
            tot += sum(rows[mk][0] * rows[mk][1].get(b, 0) for mk in alive)
            alive = {mk for mk in alive if not (mk >> b) & 1}
        lam = max(lam, tot / len(plan)) + Fr(1, 1 << 32)
    return lam, Es, feas, V <= 0


def run(b_lo, b_hi, na_path, na_key, uf_key, quiet=False, open_hi=False, kappa=Fr(1)):
    """kappa > 1: certify U(w;beta) < L(nu;beta)/kappa on the interval (Theorem 3 with factor, THEORY sec. 3)."""
    t0 = time.time()
    B, SC, W, rec = load_na(na_path, na_key)
    muB = Fr(rec["mu"]); BNA = B
    umin = ((1 - b_hi) / b_hi) / BNA; umax = ((1 - b_lo) / b_lo) / BNA
    uf = json.load(open(os.path.join(HERE, "p16_uf_cert.json")))[uf_key]
    BUF = uf["B"]; nu = [(int(mk), Fr(w)) for mk, w in uf["nu"]]
    lam, Es, feasUF, Cok = uf_upper(BUF, nu, b_lo, b_hi)
    kappa = Fr(kappa)
    ext = Es * Fr(BNA, BUF) / kappa              # u_UF E|s| / kappa = u_NA * ext
    Pjoint, feasNA, info = na_lower(BNA, SC, W, umin, umax, ext, open_hi)
    Delta = b_hi * (1 - 1 / kappa) + (1 + lam) / kappa - Pjoint   # >= sup_beta [U - L/kappa]
    Pmin, _, _ = na_lower(BNA, SC, W, umin, umax, Fr(0), open_hi) if not quiet else (Fr(0), None, None)
    uminUF = ((1 - b_hi) / b_hi) / BUF
    U_up = b_hi - Pmin
    L_lo = b_lo - 1 + uminUF * Es - lam
    res = dict(b_lo=str(b_lo), b_hi=str(b_hi), open_hi=open_hi, kappa=str(kappa), na=na_key, uf=uf_key, feas_NA=feasNA, feas_UF=feasUF, C_ok=Cok,
               Pjoint_lb=str(Pjoint), Pmin_lb=str(Pmin), lam_up=str(lam), E_s=str(Es), Delta=str(Delta), Delta_f=float(Delta),
               U_up=float(U_up), L_lo=float(L_lo), ok=bool(feasNA and feasUF and Cok and Delta < 0),
               info=info, secs=round(time.time() - t0, 1))
    if not quiet:
        print(json.dumps(res), flush=True)
    return res


if __name__ == "__main__":
    b_lo, b_hi = Fr(sys.argv[1]), Fr(sys.argv[2])
    r = run(b_lo, b_hi, os.path.join(HERE, sys.argv[3]), sys.argv[4], sys.argv[5])
    data = json.load(open(OUT)) if os.path.exists(OUT) else {}
    data["%s..%s|%s|%s" % (b_lo, b_hi, sys.argv[4], sys.argv[5])] = r
    with open(OUT + ".tmp", "w") as fh:
        json.dump(data, fh, indent=1)
    os.replace(OUT + ".tmp", OUT)
