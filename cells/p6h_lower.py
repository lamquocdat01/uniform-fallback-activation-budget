# -*- coding: utf-8 -*-
"""p6h_lower.py -- certified lower bound on the optimal gap at fixed x (P6H, S2a/S3a; 08-12-2026).

Grid Lemma (paper, Lemma 'Window certificates'): for a grid of G cells and every window w = (i, j), 0 <= i, 1 <= j, i + j <= G,
j/G <= 1/mu, every adaptive policy with consistency >= 1 - x/m satisfies, when G | n,
    g * A_w + sum_{k=i}^{i+j-1} a_k kappa_{w,k} >= C_w,   a_k >= 0, sum_k a_k <= x,
  A_w = (1/mu)(1/(1-beta) - (i+j)/G),  C_w = beta (j/G - i/(G mu)),  kappa_{w,k} = (1 - i/G)(i+j-k)/G,
and Rounding Lemma R gives, for EVERY n >= G, with multipliers lambda >= 0, Lam = sum lambda, Xi_k = sum lambda kappa:
    g >= [ sum lam C - x max_k Xi_k - (Lam/n)(beta + x(2 + 1/n)) ] / ( sum lam A + Lam/(mu n) )  =: L(n),
L(n) -> L_G := (sum lam C - x max Xi)/sum lam A.
LP (float, HiGHS) only proposes lambda; lambda is rounded to rationals and everything is evaluated exactly.
Imports: stdlib, numpy, scipy (LP only, not in the decision path).

Usage: python p6h_lower.py <beta> <x> <G> [<G> ...]
"""
import json, os, sys, time
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "p6h_lower.json")


def windows(G, mu):
    I, J = [], []
    jmax = int(Fr(G) / mu)                 # j/G <= 1/mu
    for i in range(G):
        jj = np.arange(1, min(G - i, jmax) + 1)
        I.append(np.full(len(jj), i)); J.append(jj)
    return np.concatenate(I), np.concatenate(J)


def solve(beta, x, G, log):
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    mu = (1 - beta) / beta; bf, muf = float(beta), float(mu)
    I, J = windows(G, mu)
    Af = (1 / muf) * (1 / (1 - bf) - (I + J) / G)
    Cf = bf * (J / G - I / (G * muf))
    nW = len(I)
    log("beta=%s x=%s G=%d windows=%d" % (beta, x, G, nW))
    # start: windows with small j, every i, plus a coarse set
    act = set(np.nonzero((J <= 8) | (J % max(1, G // 40) == 0))[0].tolist())
    t0 = time.time()
    for it in range(200):
        aw = np.array(sorted(act))
        R, Cc, V = [], [], []
        for r, w in enumerate(aw):
            i, j = int(I[w]), int(J[w])
            ks = np.arange(i, i + j)
            R.append(np.full(j + 1, r)); Cc.append(np.append(ks, G))
            V.append(np.append(-(1 - i / G) * (i + j - ks) / G, -Af[w]))
        R.append(np.full(G, len(aw))); Cc.append(np.arange(G)); V.append(np.ones(G))
        M = coo_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(Cc))), shape=(len(aw) + 1, G + 1)).tocsr()
        rhs = np.append(-Cf[aw], x)
        obj = np.zeros(G + 1); obj[G] = 1
        res = linprog(obj, A_ub=M, b_ub=rhs, bounds=[(0, None)] * (G + 1), method="highs")
        a = res.x[:G]; g = res.x[G]
        # violation over ALL windows via prefix sums: K(i,j) = sum_{k=i}^{e-1} a_k (e-k)/G, e = i + j
        S0 = np.concatenate([[0], np.cumsum(a)]); S1 = np.concatenate([[0], np.cumsum(a * np.arange(G))])
        E = I + J
        K = (E * (S0[E] - S0[I]) - (S1[E] - S1[I])) / G
        viol = Cf - g * Af - (1 - I / G) * K
        top = np.argsort(-viol)[:400]
        new = [int(w) for w in top if viol[w] > 1e-10 and int(w) not in act]
        if it % 5 == 0 or not new:
            log("  it=%d active=%d LP=%.8f maxviol=%.2e (%.0fs)" % (it, len(aw), g, viol.max(), time.time() - t0))
        if not new:
            break
        act.update(new)
    lam = -res.ineqlin.marginals[:len(aw)]
    return mu, aw, I, J, lam, float(g), time.time() - t0


def certify(beta, x, G, mu, aw, I, J, lam, D=10 ** 12):
    """exact: lambda_w = round(lam * D)/D on the support; returns exact L_G and the finite-n formula pieces."""
    sup = [(int(I[w]), int(J[w]), int(round(float(l) * D))) for w, l in zip(aw, lam) if l * D >= 0.5]
    sup = [s for s in sup if s[2] > 0]
    # integers: sum l A, sum l C with A, C rationals
    sA = Fr(0); sC = Fr(0); Lam = Fr(0)
    for i, j, l in sup:
        A = (1 / mu) * (1 / (1 - beta) - Fr(i + j, G))
        C = beta * (Fr(j, G) - Fr(i, G) / mu)
        sA += l * A; sC += l * C; Lam += l
    # Xi_k * G^2 = sum l (G - i)(i + j - k)   (integers), for k in [i, i+j)
    XiG = [0] * G
    for i, j, l in sup:
        c = l * (G - i)
        for k in range(i, i + j):
            XiG[k] += c * (i + j - k)
    kmax = max(range(G), key=lambda k: XiG[k])
    maxXi = Fr(XiG[kmax], G * G)
    sA, sC, Lam, maxXi = sA / D, sC / D, Lam / D, maxXi / D
    LG = (sC - x * maxXi) / sA
    return {"beta": str(beta), "x": str(x), "G": G, "n_support": len(sup), "denominator_D": D,
            "sum_lam_A": str(sA), "sum_lam_C": str(sC), "Lambda": str(Lam), "max_Xi": str(maxXi), "argmax_k": kmax,
            "L_G_exact": str(LG), "L_G": float(LG),
            "finite_n_formula": "L(n) = (sum_lam_C - x max_Xi - (Lambda/n)(beta + x(2+1/n))) / (sum_lam_A + Lambda/(mu n)), n >= G",
            "support": [[i, j, l] for i, j, l in sup]}


def L_n(r, n):
    beta = Fr(r["beta"]); x = Fr(r["x"]); mu = (1 - beta) / beta
    sA, sC, Lam, mX = Fr(r["sum_lam_A"]), Fr(r["sum_lam_C"]), Fr(r["Lambda"]), Fr(r["max_Xi"])
    return (sC - x * mX - (Lam / n) * (beta + x * (2 + Fr(1, n)))) / (sA + Lam / (mu * n))


def main():
    beta = Fr(sys.argv[1]); x = Fr(sys.argv[2]); Gs = [int(v) for v in sys.argv[3:]]
    log = lambda s: print(time.strftime("%H:%M:%S"), s, flush=True)
    data = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for G in Gs:
        mu, aw, I, J, lam, lpv, secs = solve(beta, x, G, log)
        t1 = time.time()
        r = certify(beta, x, G, mu, aw, I, J, lam)
        r["LP_value_float"] = lpv; r["secs_lp"] = round(secs, 1); r["secs_exact"] = round(time.time() - t1, 1)
        for n in (G, 10 * G, 100 * G, 10 ** 6):
            r["L(n=%d)" % n] = float(L_n(r, n))
        log("beta=%s x=%s G=%d: L_G = %.8f (LP %.8f), support %d, L(G)=%.6f L(100G)=%.6f" % (
            beta, x, G, r["L_G"], lpv, r["n_support"], r["L(n=%d)" % G], r["L(n=%d)" % (100 * G)]))
        data["beta=%s,x=%s,G=%d" % (beta, x, G)] = r
        json.dump(data, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()
