# -*- coding: utf-8 -*-
"""p16_uf_finite_check.py -- sanity check of the theorem of the paper on the mixed adversary at FINITE m, exact rational arithmetic.
For a stored certificate (beta, B, nu, lam) and n = B*L (so B | n), realise the mixed adversary as in the proof and
compute EXACTLY, for every single-probe UF plan "probe block tau, then uniform fallback" and for the empty plan, the
expected normalised coverage against the mixture (finite formula, no limit, fallback budget m - 1).  Since the
mixture bound is linear in the plan law and E K <= 1, the best single-probe value bounds the policies with K = 1;
Theorem 1 claims   E_nu[beta - c] - max(0, best gain)  >=  L - 1/m.   This is a check of the algebra, not a proof.
Usage: python p16_uf_finite_check.py <key> <L1,L2,...>
"""
import json, os, sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))


def run(key, L):
    r = json.load(open(os.path.join(HERE, "p16_uf_cert.json")))[key]
    beta = Fr(r["beta"]); B = r["B"]; Lc = Fr(r["L_exact"])
    mu = (1 - beta) / beta
    n = B * L; m = n / mu
    if m.denominator != 1:
        return None
    m = int(m); N = n + m
    nu = [(int(mk), Fr(w)) for mk, w in r["nu"]]
    base = Fr(0); gains = [Fr(0)] * (n + 1)
    for mk, w in nu:
        bits = [(mk >> b) & 1 for b in range(B)]
        k = L * sum(bits); cm = Fr(m - k, m)
        base += w * (beta - cm)
        # suffix counts of events in non-advised blocks
        ev = [bits[(i - 1) // L] for i in range(1, n + 1)]
        after = [0] * (n + 2)
        for i in range(n, 0, -1):
            after[i] = after[i + 1] + ev[i - 1]
        for tau in range(1, n + 1):
            if ev[tau - 1]:
                cov = 1 + Fr(m - 1, N - tau) * (after[tau + 1] + m - k)
                g = (cov - (m - k)) / m
            else:
                g = -Fr(m - k, m) / m            # miss: one advised activation lost
            gains[tau] += w * g
    best = max([Fr(0)] + gains[1:])
    val = base - best
    return dict(key=key, L_cell=L, n=n, m=m, finite_value=float(val), L_limit=float(Lc), bound=float(Lc - Fr(1, m)),
                ok=val >= Lc - Fr(1, m))


if __name__ == "__main__":
    for L in [int(z) for z in sys.argv[2].split(",")]:
        print(run(sys.argv[1], L), flush=True)
