# -*- coding: utf-8 -*-
"""p6b_cert.py -- P6B, step 2: certificate for Theorem P6B.1 (SS(r), true weights); paper: Theorem 'Certified rate of
stratified probing at ten values, advice last' and Appendix B.

End region (strata i = 1..I counted from the end, normalised n = 1, stratum i = [r^-i, r^-i+1)):
  B_0(D) = D,
  B_i(D) = sup_{c in [0, l_i]} (1/l_i) int_0^c pay_i(D + (1-beta) s) ds + (1 - c/l_i) B_{i-1}(D + c - beta l_i),
  pay_i(z) = wbar_i z^+ - wlo_i z^-,  wlo_i <= w(r^-i), wbar_i >= w(r^-i+1),  w(u) = beta / (1 - (1-beta) u).
B_i is convex and continuous; knot values U_i(k) >= B_i(D_k) on K equally spaced knots of [-beta a_i, (1-beta) a_i]
give B_i <= linear interpolation of U_i. Each U_i(k) is the EXACT max over c of a piecewise quadratic (breakpoints:
sign change of z, knots of the next stratum), rounded UP to a multiple of 2^-PREC (exact mode: Fraction arithmetic).
Deep-tail test (section 4, Lemma P6B.4): kappa_I := max_k (U_I(k) - beta D_k)/l_I <= kappahat = beta(1+beta)/r^2 and
pert_{I+1} := (1-beta)^2 r^-I r/(r-1) < mu = (beta/2)((1+beta)/r^2 - (1-beta)).
Modes: 'search' (float; largest r that closes), 'search-beta b ...' (P7: one row, r > 1 enforced, I_max = 400)
and 'exact' (Fraction certificate for a rational r).
Output: results/v4/p6b_cert.json
"""
from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

TOPIC = Path(__file__).resolve().parents[1]
OUT = TOPIC / "results" / "v4" / "p6b_cert.json"
PREC = 64


def ru(x, exact):
    return Fr(math.ceil(x * (1 << PREC)), 1 << PREC) if exact else x


def rd(x, exact):
    return Fr(math.floor(x * (1 << PREC)), 1 << PREC) if exact else x


def certify(beta, r, K=33, I_max=90, exact=False):
    one = Fr(1) if exact else 1.0
    if exact:
        beta, r = Fr(beta), Fr(r)
    cb = one - beta
    A = cb * (r - 1)                       # z(g) = delta + A g
    kh = beta * (1 + beta) / (r * r)       # kappahat
    mu = beta / 2 * ((1 + beta) / (r * r) - cb)
    if mu <= 0:
        return dict(closed=False, reason="r >= r_A")
    knots = [-beta + one * k / (K - 1) for k in range(K)]
    v = list(knots)                        # B_0(D) = D at a_0 = 1 (normalised by a_0)
    p_off = (-(r - 1) * beta) / r          # delta'(g) = (delta + (r-1)(g - beta))/r = delta/r + p_off + q g
    q = (r - 1) / r
    hist = []
    for i in range(1, I_max + 1):
        a = (one / r) ** i
        wlo = rd(beta / (1 - cb * a), exact)
        wb = ru(beta / (1 - cb * a * r), exact)
        new = []
        for dk in knots:
            Qd = (wb if dk >= 0 else wlo) * dk * dk / 2
            pts = {0 * one, one}
            if dk < 0:
                g0 = -dk / A
                if 0 < g0 < 1:
                    pts.add(g0)
            for dm in knots:
                g = beta + (r * dm - dk) / (r - 1)
                if 0 < g < 1:
                    pts.add(g)
            pts = sorted(pts)
            best = None
            p = dk / r + p_off
            for g0_, g1_ in zip(pts[:-1], pts[1:]):
                gm = (g0_ + g1_) / 2
                w = wb if dk + A * gm >= 0 else wlo
                dp = p + q * gm
                m = min(K - 2, max(0, int(math.floor((dp + beta) * (K - 1)))))
                s = (v[m + 1] - v[m]) * (K - 1)
                al = v[m] - s * knots[m]
                C2 = w * A / 2 - r * s * q
                C1 = w * dk + r * (s * q - al - s * p)
                C0 = w * dk * dk / (2 * A) - Qd / A + r * (al + s * p)
                cands = [g0_, g1_]
                if C2 < 0:
                    gv = -C1 / (2 * C2)
                    if g0_ < gv < g1_:
                        cands.append(gv)
                for g in cands:
                    val = (C2 * g + C1) * g + C0
                    if best is None or val > best:
                        best = val
            new.append(best)
        # normalise by a_i: values above are in units of a_{i-1}/r ... see derivation: f is already per a_i
        v = [ru(x, exact) for x in new]
        kap = max((v[k] - beta * knots[k]) / (r - 1) for k in range(K))
        pert = cb * cb * (one / r) ** i * r / (r - 1)
        hist.append((i, float(kap)))
        if kap <= kh and pert < mu:
            C = beta * cb + kh * (r - 1)
            return dict(closed=True, I=i, kappa_I=float(kap), kappahat=float(kh), mu=float(mu), pert=float(pert),
                        C_bound=float(C), kappa_hist=hist)
    return dict(closed=False, reason=f"not closed by I={I_max}", kappa_hist=hist[-5:], kappahat=float(kh), mu=float(mu))


def search(beta, K=33, I_max=90, lo=0.6):
    rA = math.sqrt((1 + beta) / (1 - beta))
    hi = 0.99999
    if not certify(beta, lo * rA, K, I_max=I_max)["closed"]:
        return None
    for _ in range(22):
        mid = (lo + hi) / 2
        if certify(beta, mid * rA, K, I_max=I_max)["closed"]:
            lo = mid
        else:
            hi = mid
    return lo


def main():
    t0 = time.time()
    mode = sys.argv[1] if len(sys.argv) > 1 else "search"
    R = json.loads(OUT.read_text(encoding="utf-8")) if OUT.exists() else dict(script="code/p6b_cert.py", PREC=PREC)
    if mode == "search":
        R["search"] = []
        for beta in [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.75, 0.8, 0.9]:
            rA = math.sqrt((1 + beta) / (1 - beta))
            row = dict(beta=beta, r_A=rA, artanh=math.atanh(beta))
            for K in (17, 33, 65):
                fr = search(beta, K)
                row[f"K{K}_r_over_rA"] = fr
                row[f"K{K}_exponent"] = math.log(fr * rA) if fr else None
            R["search"].append(row)
            print(beta, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
            OUT.write_text(json.dumps(R, indent=1), encoding="utf-8")
    elif mode == "search-beta":            # P7 (02-12-2026): redo single rows with r > 1 enforced and I_max = 400
        for spec in sys.argv[2:]:          # 'b' or 'b:lo' (lo = r/r_A at which a certificate is known to close)
            b, _, lo_s = spec.partition(":")
            beta = float(b)
            rA = math.sqrt((1 + beta) / (1 - beta))
            lo = float(lo_s) if lo_s else max(0.6, 1.000001 / rA)
            row = dict(beta=beta, r_A=rA, artanh=math.atanh(beta), I_max=400, lower_end_r_over_rA=lo,
                       note="P7 rerun: bisection from a closing lower end with r > 1, I_max = 400; the earlier row (I_max = 90, "
                            "lower end 0.6 r_A < 1) reported r < 1, a meaningless value")
            for K in (17, 33, 65):
                fr = search(beta, K, I_max=400, lo=lo)
                row[f"K{K}_r_over_rA"] = fr
                row[f"K{K}_exponent"] = math.log(fr * rA) if fr else None
            R["search"] = [e for e in R.get("search", []) if abs(e["beta"] - beta) > 1e-12] + [row]
            R["search"].sort(key=lambda e: e["beta"])
            print(beta, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
            OUT.write_text(json.dumps(R, indent=1), encoding="utf-8")
    else:                                  # exact certificates: list of (beta, r) as fractions on the command line
        R.setdefault("exact", [])
        K = int(sys.argv[2])
        for spec in sys.argv[3:]:
            b, rr = spec.split(":")
            t1 = time.time()
            res = certify(Fr(b), Fr(rr), K=K, I_max=1000, exact=True)
            res.update(beta=b, r=rr, K=K, exponent=math.log(float(Fr(rr))), sec=round(time.time() - t1, 1))
            res.pop("kappa_hist", None)
            R["exact"] = [e for e in R["exact"] if not (e["beta"] == b and e["r"] == rr and e["K"] == K)] + [res]
            print(res, flush=True)
            OUT.write_text(json.dumps(R, indent=1), encoding="utf-8")
    R["elapsed_last_sec"] = round(time.time() - t0, 1)
    OUT.write_text(json.dumps(R, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
