# -*- coding: utf-8 -*-
"""verify_lower.py -- re-evaluate the dual (window) certificates of the lower bounds for x = 1 in exact arithmetic.

For every entry of p6h_lower.json with grid G = 1200 (beta = 1/2 and beta = 2/5) this script
  * reads the support: windows w = (i, j) with integer multipliers lambda_w = num / D,
  * checks that each window is admissible (i >= 0, j >= 1, i + j <= G, j/G <= 1/mu),
  * recomputes from the definitions of the window lemma
        A_w = (1/(1-beta) - (i+j)/G) / mu,   C_w = beta (j/G - i/(mu G)),
        kappa_{w,k} = (1 - i/G) (i+j-k)/G  for i <= k < i+j,
    the sums  sum lambda A,  sum lambda C,  Lambda = sum lambda,  Xi* = max_k sum_w lambda_w kappa_{w,k}
    (integer arithmetic), and compares them with the stored exact values,
  * evaluates L_G = (sum lambda C - x Xi*) / sum lambda A and the finite-n bound
        L(n) = (sum lambda C - x Xi* - (Lambda/n)(beta + x(2 + 1/n))) / (sum lambda A + Lambda/(mu n)),
    at n = G, and checks L(G) > 0 and L(n) increasing (one step, and the sign of its numerator/denominator).
It imports nothing from the scripts that produced the multipliers.  Output: verify_lower.json (same folder).
Usage: python cells/verify_lower.py
"""
import json
import os
import time
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))


def check(r):
    beta, x, G, D = Fr(r["beta"]), Fr(r["x"]), int(r["G"]), int(r["denominator_D"])
    mu = (1 - beta) / beta
    sup = json.loads(r["support"]) if isinstance(r["support"], str) else r["support"]
    sA = sC = Fr(0)
    lam_tot = 0
    xi_num = [0] * G                       # Xi_k * D * G^2
    for i, j, num in sup:
        i, j, num = int(i), int(j), int(num)
        assert i >= 0 and j >= 1 and i + j <= G and Fr(j, G) <= 1 / mu and num > 0, (i, j, num)
        lam = Fr(num, D)
        sA += lam * (1 / (1 - beta) - Fr(i + j, G)) / mu
        sC += lam * beta * (Fr(j, G) - Fr(i, G) / mu)
        lam_tot += num
        for k in range(i, i + j):
            xi_num[k] += num * (G - i) * (i + j - k)
    Lam = Fr(lam_tot, D)
    kmax = max(range(G), key=lambda k: xi_num[k])
    Xi = Fr(xi_num[kmax], D * G * G)
    same = dict(sum_lam_A=sA == Fr(r["sum_lam_A"]), sum_lam_C=sC == Fr(r["sum_lam_C"]),
                Lambda=Lam == Fr(r["Lambda"]), max_Xi=Xi == Fr(r["max_Xi"]))
    LG = (sC - x * Xi) / sA

    def L(n):
        return (sC - x * Xi - (Lam / n) * (beta + x * (2 + Fr(1, n)))) / (sA + Lam / (mu * n))
    LGn = L(G)
    ok = all(same.values()) and LG == Fr(r["L_G_exact"]) and LGn > 0 and L(G + 1) > LGn and sA > 0
    return dict(beta=r["beta"], x=r["x"], G=G, windows=len(sup), recomputed_equal_stored=same, argmax_k=kmax,
                L_G_exact=str(LG), L_G=float(LG), L_G_equals_stored=LG == Fr(r["L_G_exact"]),
                L_at_n_eq_G_exact=str(LGn), L_at_n_eq_G=float(LGn), ok=ok)


def main():
    t0 = time.time()
    data = json.load(open(os.path.join(HERE, "p6h_lower.json")))
    res = {k: check(v) for k, v in data.items() if int(v["G"]) == 1200}
    for k, v in res.items():
        print(k, "ok" if v["ok"] else "FAIL", "L_G=%.10f" % v["L_G"], "L(G)=%.10f" % v["L_at_n_eq_G"], v["recomputed_equal_stored"])
    out = dict(all_ok=all(v["ok"] for v in res.values()), secs=round(time.time() - t0, 1), results=res)
    json.dump(out, open(os.path.join(HERE, "verify_lower.json"), "w"), indent=1)
    print("all_ok", out["all_ok"], "secs", out["secs"])
    raise SystemExit(0 if out["all_ok"] else 1)


if __name__ == "__main__":
    main()
