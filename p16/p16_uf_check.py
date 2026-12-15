# -*- coding: utf-8 -*-
"""p16_uf_check.py -- P16 task 1, implementation (II), written separately from p16_uf_lower.py (no import of it).
Reads only the stored certificate (beta, B, nu as rationals, lam) from p16_uf_cert.json and re-derives:
  (1) feasibility of every pattern (u|s| <= 1) and sum nu = 1, nu >= 0;
  (2) c(s), R_s(left_b) by direct summation over cells, a(t) = beta/(1-(1-beta)t), G_b(s) (Lemma 'First hit inside a cell' of the paper);
  (3) E_nu[beta - c] and lam1 = max_b sum_s nu_s s_b G_b(s);
  (4) condition (C) EXACTLY (no rounding): all terms put over one common integer denominator, then a recursion over
      subsets Q of probed cells in increasing order of max(Q) from the top, with T(Q,b) summed directly over the support
      (no transform), Python integers;
  (5) L = E_nu[beta - c] - lam, compared with the value stored by (I).
Usage: python p16_uf_check.py <key> [<key> ...]      Output: p16_uf_check.json
"""
import json, os, sys, time
from fractions import Fraction
from math import lcm

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "p16_uf_cert.json")
OUT = os.path.join(HERE, "p16_uf_check.json")


def g_table(beta, B, bits):
    mu = (1 - beta) / beta
    ones = sum(bits)
    c = 1 - mu * ones / B
    res = {}
    suffix = 0
    R = [None] * B
    for b in reversed(range(B)):             # R(left_b) = (1/B) * sum_{j >= b} (s_j - c)
        suffix += bits[b] - c
        R[b] = suffix / B
    for b in range(B):
        if bits[b] == 1:
            lo, hi = Fraction(b, B), Fraction(b + 1, B)
            a_lo = beta / (1 - (1 - beta) * lo); a_hi = beta / (1 - (1 - beta) * hi)
            res[b] = mu * (a_hi if R[b] >= 0 else a_lo) * R[b]
    return c, res


def check(key, rec):
    t0 = time.time()
    beta = Fraction(rec["beta"]); B = rec["B"]; lam = Fraction(rec["lam"])
    mu = (1 - beta) / beta
    nu = [(int(mk), Fraction(w)) for mk, w in rec["nu"]]
    ok_feas = all(w > 0 for _, w in nu) and sum(w for _, w in nu) == 1
    ok_feas &= all(mu * bin(mk).count("1") <= B for mk, _ in nu)
    EB = Fraction(0); terms = {}; per_b = [Fraction(0)] * B
    for mk, w in nu:
        bits = [(mk >> b) & 1 for b in range(B)]
        c, G = g_table(beta, B, bits)
        EB += w * (beta - c)
        terms[mk] = {b: w * g for b, g in G.items()}
        for b, g in G.items():
            per_b[b] += w * g
    lam1 = max([Fraction(0)] + per_b)
    D = lam.denominator
    for t in terms.values():
        for v in t.values():
            D = lcm(D, v.denominator)
    Ti = {mk: {b: int(v * D) for b, v in t.items()} for mk, t in terms.items()}
    lamI = int(lam * D)
    sup = list(Ti.items())
    full = (1 << B) - 1
    V = {}
    # process Q by decreasing max element; V(Q) = max(0, max_{b > max Q} T(Q,b) - lam + V(Q + b))
    order = sorted(range(1 << B), key=lambda q: -(q.bit_length()))
    worst = 0
    for Q in order:
        top = Q.bit_length()                 # cells b >= top are > max(Q)
        best = 0
        for b in range(top, B):
            t = 0
            for mk, d in sup:
                if mk & Q == 0 and b in d:
                    t += d[b]
            v = t - lamI + V[Q | (1 << b)]
            if v > best:
                best = v
        V[Q] = best
    L = EB - lam
    res = dict(key=key, feasible=ok_feas, E_beta_minus_c=str(EB), lam1=str(lam1), lam=str(lam),
               lam_ge_lam1=lam >= lam1, C_holds_exact=V[0] == 0, V0=str(Fraction(V[0], D)), L_exact=str(L),
               agrees_with_I=(str(L) == rec["L_exact"] and str(EB) == rec["E_beta_minus_c"] and str(lam1) == rec["lam1"]),
               secs=round(time.time() - t0, 1))
    return res


if __name__ == "__main__":
    data = json.load(open(SRC))
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for key in sys.argv[1:]:
        r = check(key, data[key])
        out[key] = r
        print(json.dumps(r), flush=True)
        with open(OUT + ".tmp", "w") as fh:
            json.dump(out, fh, indent=1)
        os.replace(OUT + ".tmp", OUT)
