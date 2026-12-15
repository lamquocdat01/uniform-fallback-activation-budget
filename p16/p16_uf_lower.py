# -*- coding: utf-8 -*-
"""p16_uf_lower.py -- P16 task 1, implementation (I).  Certified lower bound for the UF class at x = 1 (advice last,
limit m -> infinity) by a mixed adversary on {0,1} cell patterns, valid for EVERY probing plan (any number k of probes),
continuous probe times, with the finite-m error of the paper, Theorem 'Uniform fallback against a mixed adversary'.

Objects (paper, Definition 'Cell adversary'):  B cells, u = mu/B, patterns s in {0,1}^B with u|s| <= 1, c(s) = 1 - u|s|,
  a(t) = beta/(1-(1-beta)t),  R_s(t) = int_t^1 (s - c),   for s_b = 1:
  G_b(s) = mu * a(right_b) * R_s(left_b)  if R_s(left_b) >= 0,   mu * a(left_b) * R_s(left_b)  otherwise   (Lemma 2).
Certificate (nu, lam):  (C)  for every increasing sequence of distinct cells b_1<...<b_K,
     sum_i sum_s nu_s 1[s_{b_1}=...=s_{b_{i-1}}=0] s_{b_i} G_{b_i}(s)  <=  lam K.
Then  gm_UF(1) >= E_nu[beta - c] - lam   (Theorem 1).
Pipeline:  float LP (single probe) -> nu  ->  rational nu (denominator 10^9, sum exactly 1)
           -> exact lam1 = max_b E_nu[s_b G_b] (Fractions)  ->  lam = lam1 (or Dinkelbach if (C) fails)
           -> (C) checked by an integer DP over subsets of cells (zeta transform), terms rounded UP, lam rounded DOWN.
Usage: python p16_uf_lower.py <p/q beta> <B> [--tag name]
Output: p16_uf_cert.json (key "<beta>|B<B>")
"""
import json, os, sys, time, math
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "p16_uf_cert.json")
DEN = 10 ** 9            # denominator of the rational mixture
SCALE = 1 << 40          # integer scale of the DP (terms rounded up, lam rounded down)


def log(s):
    print(time.strftime("%H:%M:%S"), s, flush=True)


def patterns(B, Kmax):
    idx = np.arange(1 << B, dtype=np.int64)
    pc = np.zeros(1 << B, dtype=np.int64)
    for b in range(B):
        pc += (idx >> b) & 1
    return idx[pc <= Kmax]


def patterns_runs(B, Kmax, R=2):
    """restricted LP columns: masks with at most R runs of zeros (the LP optimum at beta = 1/2 has this shape).
    Any nu is admissible in Theorem 1: (C) is still checked exactly over ALL 2^B cell subsets."""
    out = []
    for mk in range(1 << B):
        if bin(mk).count("1") > Kmax:
            continue
        z = (~mk) & ((1 << B) - 1)
        runs = bin(z & ~(z << 1) & ((1 << B) - 1)).count("1")
        if runs <= R:
            out.append(mk)
    return np.array(out, dtype=np.int64)


def float_tables(beta, B, masks):
    mu = (1 - beta) / beta; u = mu / B
    S = ((masks[:, None] >> np.arange(B)[None, :]) & 1).astype(np.float64)
    k = S.sum(1); c = 1 - u * k
    d = (S - c[:, None]) / B
    Rl = np.cumsum(d[:, ::-1], axis=1)[:, ::-1]                 # R(left_b)
    left = np.arange(B) / B; right = (np.arange(B) + 1) / B
    aL = beta / (1 - (1 - beta) * left); aR = beta / (1 - (1 - beta) * right)
    G = mu * np.where(Rl >= 0, aR[None, :] * Rl, aL[None, :] * Rl) * S
    return S, c, G


def lp_mixture(beta, B, masks):
    S, c, G = float_tables(beta, B, masks)
    nS = len(masks)
    base = beta - c
    # maximise z :  base.nu - G[:,b].nu >= z (all b),  base.nu >= z,  sum nu = 1
    A = np.vstack([np.hstack([-(base[:, None] - G).T, np.ones((B, 1))]), np.r_[-base, 1.0][None, :]])
    res = linprog(np.r_[np.zeros(nS), -1.0], A_ub=A, b_ub=np.zeros(B + 1), A_eq=np.r_[np.ones(nS), 0.0][None, :],
                  b_eq=[1.0], bounds=[(0, None)] * nS + [(None, None)], method="highs")
    if res.status != 0:
        raise RuntimeError(res.message)
    return float(res.x[-1]), res.x[:nS]


def rationalise(nu, masks, thr=1e-10):
    sup = np.nonzero(nu > thr)[0]
    ints = [int(round(nu[i] * DEN)) for i in sup]
    keep = [(int(masks[i]), v) for i, v in zip(sup, ints) if v > 0]
    tot = sum(v for _, v in keep)
    j = max(range(len(keep)), key=lambda i: keep[i][1])
    keep[j] = (keep[j][0], keep[j][1] + DEN - tot)
    assert keep[j][1] > 0 and sum(v for _, v in keep) == DEN
    return [(mk, Fr(v, DEN)) for mk, v in keep]


def exact_G(beta, B, mask):
    """G_b(s) for every b with s_b = 1 (Fractions)."""
    mu = (1 - beta) / beta; u = mu / B
    s = [(mask >> b) & 1 for b in range(B)]
    c = 1 - u * sum(s)
    out = {}
    for b in range(B):
        if not s[b]:
            continue
        Rl = sum(Fr(s[j]) - c for j in range(b, B)) / B
        t = Fr(b, B) if Rl < 0 else Fr(b + 1, B)
        out[b] = mu * (beta / (1 - (1 - beta) * t)) * Rl
    return c, out


def dp_check(B, H_up, lam_dn):
    """max over increasing cell sequences of sum_i T(Q_{i-1}, b_i) - lam K, T(Q,b) = sum_{s: s&Q=0} H_up[s,b].
    H_up: dict mask -> int array (B,).  Returns (V(empty), best plan)."""
    n = 1 << B
    full = n - 1
    # zeta transform: Z_b[X] = sum_{s subset X} H[s,b];  T(Q,b) = Z_b[full ^ Q]
    Z = np.zeros((n, B), dtype=np.int64)
    for mk, h in H_up.items():
        Z[mk] += h
    for i in range(B):                      # in place on views (no n-sized temporaries; B = 24 fits in RAM)
        Zv = Z.reshape(n >> (i + 1), 2, 1 << i, B)
        Zv[:, 1] += Zv[:, 0]
    V = np.zeros(n, dtype=np.int64)
    arg = np.full(n, -1, dtype=np.int64)
    idx = np.arange(n, dtype=np.int64)
    for h in range(B - 1, -2, -1):
        if h >= 0:
            Qs = idx[(1 << h):(1 << (h + 1))]
        else:
            Qs = np.array([0], dtype=np.int64)
        best = np.zeros(len(Qs), dtype=np.int64); ba = np.full(len(Qs), -1, dtype=np.int64)
        comp = full ^ Qs
        for b in range(h + 1, B):
            val = Z[comp, b] - lam_dn + V[Qs | (1 << b)]
            better = val > best
            best = np.where(better, val, best); ba = np.where(better, b, ba)
        V[Qs] = best; arg[Qs] = ba
    plan = []; Q = 0
    while arg[Q] >= 0:
        plan.append(int(arg[Q])); Q |= 1 << int(arg[Q])
    return int(V[0]), plan


def certify(beta, B, nu_rat):
    t0 = time.time()
    mu = (1 - beta) / beta
    EB = Fr(0); rows = {}
    lam_terms = [Fr(0)] * B
    for mk, w in nu_rat:
        c, G = exact_G(beta, B, mk)
        EB += w * (beta - c)
        rows[mk] = (w, G)
        for b, g in G.items():
            lam_terms[b] += w * g
    lam1 = max([Fr(0)] + lam_terms)
    nneg = sum(1 for mk, (w, G) in rows.items() for g in G.values() if g < 0)
    lam = lam1 + Fr(1, 1 << 32)          # slack absorbs the integer rounding of the DP
    history = []
    for it in range(20):
        lam_dn = math.floor(lam * SCALE)
        H_up = {}
        for mk, (w, G) in rows.items():
            h = np.zeros(B, dtype=np.int64)
            for b, g in G.items():
                h[b] = math.ceil(w * g * SCALE)
            H_up[mk] = h
        V, plan = dp_check(B, H_up, lam_dn)
        history.append({"lam": str(lam), "V_int": V, "plan": plan})
        if V <= 0:
            break
        # Dinkelbach: exact ratio of the violating plan, then retry
        alive = {mk for mk in rows}; tot = Fr(0)
        for b in plan:
            tot += sum(rows[mk][0] * rows[mk][1].get(b, 0) for mk in alive)
            alive = {mk for mk in alive if not (mk >> b) & 1}
        lam = max(lam, tot / len(plan)) + Fr(1, 10 ** 12)
    L = EB - lam
    return dict(beta=str(beta), B=B, support=len(nu_rat), E_beta_minus_c=str(EB), lam1=str(lam1), lam=str(lam),
                L_exact=str(L), L=float(L), L_floor_6=math.floor(L * 10 ** 6) / 10 ** 6, C_holds=history[-1]["V_int"] <= 0,
                neg_terms=nneg, dp_history=history, secs=round(time.time() - t0, 1),
                nu=[[int(mk), str(w)] for mk, w in nu_rat])


def main():
    beta = Fr(sys.argv[1]); B = int(sys.argv[2])
    mu = (1 - beta) / beta
    Kmax = int(math.floor(B / mu))
    R = int(os.environ.get("P16_RUNS", "0"))      # 0: all patterns; R > 0: at most R zero-runs (restricted LP)
    masks = patterns(B, min(B, Kmax)) if R == 0 else patterns_runs(B, min(B, Kmax), R)
    log("beta=%s B=%d patterns=%d" % (beta, B, len(masks)))
    t0 = time.time()
    z, nu = lp_mixture(float(beta), B, masks)
    log("LP value %.8f (%.1fs)" % (z, time.time() - t0))
    nu_rat = rationalise(nu, masks)
    r = certify(beta, B, nu_rat)
    r["LP_float"] = z; r["secs_LP"] = round(time.time() - t0, 1); r["lp_columns"] = "all" if R == 0 else "zero-runs<=%d" % R
    log("CERT beta=%s B=%d  L_UF=%.8f  (C) %s  support=%d  neg=%d  lam1=%.8f lam=%.8f" % (
        beta, B, r["L"], r["C_holds"], r["support"], r["neg_terms"], float(Fr(r["lam1"])), float(Fr(r["lam"]))))
    key = "%s|B%d" % (beta, B) + ("" if R == 0 else "r%d" % R)
    data = json.load(open(OUT)) if os.path.exists(OUT) else {}
    data[key] = r
    with open(OUT + ".tmp", "w") as fh:
        json.dump(data, fh, indent=1)
    os.replace(OUT + ".tmp", OUT)


if __name__ == "__main__":
    main()
