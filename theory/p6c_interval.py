# -*- coding: utf-8 -*-
"""p6c_interval.py -- P6C Viec 2: interval-in-beta version of the P6B certificate (SS(r), uniform probe), see
P6/THEORY_P6C_03.md section 5 and P6/PREREG_P6C_03.md section 3.

For a rational interval beta in [b0, b1] and a fixed rational r < r_A(b0), compute knot values U_i(k) that are upper
bounds of b_i^beta(delta_k) for EVERY beta in [b0, b1] (b_i^beta = relaxed Bellman value of P6B Lemma P6B.3 at the
exact geometric boundaries, normalised by a_i = r^-i). Knots are FIXED (independent of beta) on [-b1, 1-b0]; b_i^beta
is defined and convex on all of R (Lemma P6B.3), so b_i^beta <= linear interpolation of U_i for every beta.
One stratum (normalised, g = occupied fraction of the stratum, A+ = (1-b0)(r-1)):
  b_i^beta(d) <= max_g { int_0^g pay+(d + A+ s) ds + (1-g) r max_{v in [d'_{b1}(g), d'_{b0}(g)]} Ubar_{i-1}(v) },
  pay+(z) = wbar z^+ - wlo z^-, wbar >= w(b1, r^{1-i}), wlo <= w(b0, r^{-i}),  d'_beta(g) = (d + (r-1)(g-beta))/r,
(pay increasing in z and in wbar, decreasing in wlo; (1-beta) <= (1-b0); the continuation argument lies in the window).
The window max of the piecewise linear Ubar is the max of its values at the window ends and at the knots inside; on
each g-subinterval between breakpoints (z = 0, window ends crossing knots) this is a max of affine pieces, so the max
over g is computed exactly (Fractions) and rounded UP to a multiple of 2^-64.
Closing test (P6B.4 for each beta, monotone constants): kappa_I := max_k max_{beta in {b0,b1}} (U_I(k) - beta d_k)/(r-1)
<= kappahat(b0) = b0(1+b0)/r^2 and pi_{I+1}(b0) = (1-b0)^2 r^-I r/(r-1) < mu(b0) = (b0/2)((1+b0)/r^2 - (1-b0)).
(kappahat, mu increasing in beta on mu >= 0; pi decreasing in beta.)
Modes: 'check' (degenerate intervals reproduce P6B certificates), 'cover b_lo b_hi width theta' (cover a band).
Output: results/v4/p6c_interval.json
P8 (03-12-2026): every closed cover2 row also records ln r / ln r_A(b1) and ln r / ln(1/(1-b1)) (the bound valid on
the whole interval sits at b1, PROOF_CHECK_P6C M1); every run appends (mode, argv, script sha256, start time) to "runs".
The file is regenerated from scratch by code/p8_regen_interval.py (no hand edits).
"""
from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

TOPIC = Path(__file__).resolve().parents[1]
OUT = TOPIC / "results" / "v4" / "p6c_interval.json"
PREC = 64


def ru(x, exact):
    return Fr(math.ceil(x * (1 << PREC)), 1 << PREC) if exact else x


def rd(x, exact):
    return Fr(math.floor(x * (1 << PREC)), 1 << PREC) if exact else x


def certify_interval(b0, b1, r, K=17, I_max=1000, exact=True, stop_factor=None):
    one = Fr(1) if exact else 1.0
    if exact:
        b0, b1, r = Fr(b0), Fr(b1), Fr(r)
    else:
        b0, b1, r = float(b0), float(b1), float(r)
    if r <= 1:                                          # guard (P7 lesson: r < 1 makes the test meaningless)
        return dict(closed=False, reason="r <= 1")
    mu = b0 / 2 * ((1 + b0) / (r * r) - (1 - b0))
    if mu <= 0:
        return dict(closed=False, reason="r >= r_A(b0)")
    kh = b0 * (1 + b0) / (r * r)
    Ap = (1 - b0) * (r - 1)
    lo_k, hi_k = -b1, 1 - b0
    knots = [lo_k + (hi_k - lo_k) * k / (K - 1) for k in range(K)]
    step = (hi_k - lo_k) / (K - 1)
    v = list(knots)                                     # B_0(d) = d
    q = (r - 1) / r
    for i in range(1, I_max + 1):
        a = (one / r) ** i
        wlo = rd(b0 / (1 - (1 - b0) * a), exact)
        wb = ru(b1 / (1 - (1 - b1) * a * r), exact)
        slopes = [(v[m + 1] - v[m]) / step for m in range(K - 1)]
        inter = [v[m] - slopes[m] * knots[m] for m in range(K - 1)]

        def seg(x):
            m = int(math.floor((x - lo_k) / step)) if not exact else int((x - lo_k) // step)
            return min(K - 2, max(0, m))

        new = []
        for dk in knots:
            Qd = (wb if dk >= 0 else wlo) * dk * dk / 2
            pts = {0 * one, one}
            if dk < 0:
                g0 = -dk / Ap
                if 0 < g0 < 1:
                    pts.add(g0)
            for bb in (b0, b1):                         # window ends d'_bb(g) = dk/r + q (g - bb) cross a knot
                for dm in knots:
                    g = bb + (r * dm - dk) / (r - 1)
                    if 0 < g < 1:
                        pts.add(g)
            pts = sorted(pts)
            best = None
            for g0_, g1_ in zip(pts[:-1], pts[1:]):
                gm = (g0_ + g1_) / 2
                w = wb if dk + Ap * gm >= 0 else wlo
                Q2 = w * Ap / 2
                Q1 = w * dk
                Q0 = w * dk * dk / (2 * Ap) - Qd / Ap
                # continuation pieces: affine in g, value of Ubar at window ends, constants at interior knots
                pieces = []
                for bb in (b0, b1):
                    p0 = dk / r - q * bb                # d'(g) = p0 + q g
                    m = seg(p0 + q * gm)
                    s_, al = slopes[m], inter[m]
                    pieces.append((s_ * q, al + s_ * p0))       # U(g) = e1 g + e0
                xlo, xhi = dk / r + q * (gm - b1), dk / r + q * (gm - b0)
                for k in range(K):
                    if xlo < knots[k] < xhi:
                        pieces.append((0 * one, v[k]))
                for e1, e0 in pieces:
                    # objective = Q2 g^2 + Q1 g + Q0 + (1-g) r (e1 g + e0)
                    C2 = Q2 - r * e1
                    C1 = Q1 + r * (e1 - e0)
                    C0 = Q0 + r * e0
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
        v = [ru(x, exact) for x in new]
        kap = max(max((v[k] - b0 * knots[k]), (v[k] - b1 * knots[k])) for k in range(K)) / (r - 1)
        pert = (1 - b0) ** 2 * (one / r) ** i * r / (r - 1)
        if kap <= kh and pert < mu:
            return dict(closed=True, I=i, kappa_I=float(kap), kappahat=float(kh), mu=float(mu), pert=float(pert),
                        C_bound=float(b0 * (1 - b0) + kh * (r - 1)) if b0 >= 0 else None)
        if stop_factor is not None and kap > stop_factor * kh:
            return dict(closed=False, reason=f"kappa diverged at i={i}", kappa=float(kap))
    return dict(closed=False, reason=f"not closed by I={I_max}")


def deep_interval(b0, b1, r, f, kappa):
    """Theorem P6C.1 deep part on beta in [b0, b1] (exact): Phi(theta; beta) is concave in beta for every theta
    (d^2 Phi / d beta^2 = -(1/L^2) sum f_i theta_i^2 + (2/L) sum f_i (1-(i-1)/L) theta_i - 2 <= 0 since sum f_i = L),
    so Phi(theta; beta) <= Phi(theta; b0) + (beta - b0) dPhi/dbeta(theta; b0), affine in beta -> max at b0 or b1.
    Returns T_int = max(max_theta Phi(.; b0), max_theta [Phi(.; b0) + w dPhi(.; b0)]) (both exact box QPs)."""
    import p6c_cert as PC
    b0, b1, r, kappa = Fr(b0), Fr(b1), Fr(r), Fr(kappa)
    f = [Fr(v) for v in f]
    L = len(f)
    assert sum(f) == L
    w = b1 - b0
    H, g, c = PC.quad_exact(b0, r, kappa, f)
    # derivative in beta of the coefficients (Phi = 1/2 th'H th + g'th + c, H = -(beta/L^2) M(beta))
    M = [[(1 + b0) * f[i] if i == k else f[min(i, k)] for k in range(L)] for i in range(L)]
    dH = [[-(M[i][k] + (b0 * f[i] if i == k else 0)) / (L * L) for k in range(L)] for i in range(L)]
    dg = [(1 + 2 * b0 * f[i] * (1 - Fr(i, L))) / L for i in range(L)]
    dc = -2 * b0
    T0 = PC.box_max_exact(H, g, c)[0]
    H1 = [[H[i][k] + w * dH[i][k] for k in range(L)] for i in range(L)]
    g1 = [g[i] + w * dg[i] for i in range(L)]
    T1 = PC.box_max_exact(H1, g1, c + w * dc)[0]
    return max(T0, T1), T0, T1


def certify_hybrid_interval(b0, b1, r, f, kappa, r_e, shallow=None):
    b0, b1, r, kappa, Re = Fr(b0), Fr(b1), Fr(r), Fr(kappa), Fr(r_e)
    out = dict(b0=str(b0), b1=str(b1), r=str(r), L=len(f), f=[str(v) for v in f], kappa=str(kappa), r_e=str(Re))
    if shallow is None:
        shallow = certify_interval(b0, b1, Re)
    out["shallow_closed"], out["I_e"] = bool(shallow.get("closed")), shallow.get("I")
    T, T0, T1 = deep_interval(b0, b1, r, f, kappa)
    mu = kappa - T
    out.update(T0=float(T0), T1=float(T1), mu_int=float(mu))
    jl = b1 * (1 + b1) / (Re * Re) * (Re - 1)          # kappahat_e(beta)(r_e - 1) increasing in beta -> b1
    out["junction_ok"] = jl <= kappa * (r - 1)
    ok = out["shallow_closed"] and mu > 0 and out["junction_ok"]
    if ok:
        need = mu * (r - 1) / ((1 - b0) ** 2 * r)
        i = max(out["I_e"], 1)
        while Re ** (-i) > need:
            i += 1
        out.update(i_J=i, exponent=math.log(float(r)), r_over_rB_b1=float(r * (1 - b1)),
                   frac_of_barrier_b1=math.log(float(r)) / -math.log(float(1 - b1)))
    out["closed"] = bool(ok)
    return out


def rat_below(x, den=2000):
    return Fr(math.floor(x * den), den)


def cover(b_lo, b_hi, width, theta, K=17, min_width=Fr(1, 2000), log=None):
    """cover [b_lo, b_hi] by intervals of the given width; r = rational just below theta * r_A(b0); split on failure."""
    todo = []
    b = Fr(b_lo)
    while b < Fr(b_hi):
        e = min(b + Fr(width), Fr(b_hi))
        todo.append((b, e))
        b = e
    rows = []
    while todo:
        b0, b1 = todo.pop(0)
        rA0 = math.sqrt((1 + float(b0)) / (1 - float(b0)))
        r = rat_below(theta * rA0)
        t1 = time.time()
        res = certify_interval(b0, b1, r, K=K)
        row = dict(b0=str(b0), b1=str(b1), r=str(r), r_over_rA_b0=float(r) / rA0, exponent=math.log(float(r)),
                   closed=res["closed"], I=res.get("I"), info={k: v for k, v in res.items() if k not in ("closed", "I")},
                   sec=round(time.time() - t1, 1))
        if not res["closed"] and (b1 - b0) / 2 >= min_width:
            mid = (b0 + b1) / 2
            todo[:0] = [(b0, mid), (mid, b1)]
            row["split"] = True
        rows.append(row)
        if log:
            print(row, flush=True)
    return rows


THETAS = (0.995, 0.99, 0.98, 0.97, 0.96, 0.95, 0.93, 0.9)


def cover2(b_lo, b_hi, width, K=17, min_width=Fr(1, 2000), log=None, thetas=THETAS, base="rA", stop_factor=50,
           I_max=1000):
    """cover [b_lo, b_hi]; per interval r = rational just below theta * r_A(b0) (base "rA"; run of 03-12 on
    [0.3, 0.75] and [0.75, 0.9]) or 1 + theta (r_A(b0) - 1) (base "rA-1"; small-beta extension), first theta that
    closes; split in two if none closes, down to min_width. stop_factor: early stop of a failing attempt when
    kappa > stop_factor * kappahat (affects only which theta is chosen, never soundness)."""
    todo, b = [], Fr(b_lo)
    while b < Fr(b_hi):
        e = min(b + Fr(width), Fr(b_hi))
        todo.append((b, e))
        b = e
    rows = []
    while todo:
        b0, b1 = todo.pop(0)
        rA0 = math.sqrt((1 + float(b0)) / (1 - float(b0)))
        t1 = time.time()
        row = dict(b0=str(b0), b1=str(b1), closed=False, tried=[])
        for th in thetas:
            r = rat_below(th * rA0) if base == "rA" else rat_below(1 + th * (rA0 - 1))
            res = certify_interval(b0, b1, r, K=K, I_max=I_max, stop_factor=stop_factor)
            row["tried"].append(th)
            if res["closed"]:
                rA1 = math.sqrt((1 + float(b1)) / (1 - float(b1)))
                row.update(r=str(r), theta=th, r_over_rA_b0=float(r) / rA0, exponent=math.log(float(r)),
                           exp_over_artanh_b0=math.log(float(r)) / math.atanh(float(b0)),
                           # P8 (PROOF_CHECK_P6C M1): the bound valid on the WHOLE interval is at the end b1
                           exp_over_lnrA_b1=math.log(float(r)) / math.log(rA1),
                           exp_over_lnrB_b1=math.log(float(r)) / -math.log(1 - float(b1)),
                           closed=True, I=res["I"], kappa_I=res["kappa_I"], kappahat=res["kappahat"])
                break
        if not row["closed"] and (b1 - b0) / 2 >= min_width:
            mid = (b0 + b1) / 2
            todo[:0] = [(b0, mid), (mid, b1)]
            row["split"] = True
        row["sec"] = round(time.time() - t1, 1)
        rows.append(row)
        if log:
            print({k: v for k, v in row.items() if k != "tried"}, flush=True)
    return rows


def main():
    t0 = time.time()
    mode = sys.argv[1] if len(sys.argv) > 1 else "check"
    R = json.loads(OUT.read_text(encoding="utf-8")) if OUT.exists() else dict(script="code/p6c_interval.py")
    if mode == "check":
        # degenerate intervals must close at the P6B table values (same r, K = 17)
        R["check"] = []
        for b, rr, I in [("3/10", "53/40", 26), ("1/2", "69/40", 17), ("3/4", "529/200", 8)]:
            t1 = time.time()
            res = certify_interval(Fr(b), Fr(b), Fr(rr), K=17)
            res.update(beta=b, r=rr, I_P6B=I, sec=round(time.time() - t1, 1))
            R["check"].append(res)
            print(res, flush=True)
    elif mode == "cover":
        b_lo, b_hi, width, theta = Fr(sys.argv[2]), Fr(sys.argv[3]), Fr(sys.argv[4]), float(sys.argv[5])
        rows = cover(b_lo, b_hi, width, theta, log=True)
        R.setdefault("cover", [])
        R["cover"].append(dict(b_lo=str(b_lo), b_hi=str(b_hi), width=str(width), theta=theta, rows=rows,
                               closed_all=all(r["closed"] for r in rows if not r.get("split")),
                               n_intervals=sum(1 for r in rows if not r.get("split")),
                               n_failed=sum(1 for r in rows if not r["closed"] and not r.get("split"))))
    elif mode == "cover2":
        b_lo, b_hi, width = Fr(sys.argv[2]), Fr(sys.argv[3]), Fr(sys.argv[4])
        small = len(sys.argv) > 5 and sys.argv[5] == "small"
        kw = dict(thetas=(0.95, 0.9, 0.8), base="rA-1", stop_factor=None, I_max=400, min_width=Fr(1, 1000))             if small else {}
        rows = cover2(b_lo, b_hi, width, log=True, **kw)
        leaves = [r for r in rows if not r.get("split")]
        R.setdefault("cover2", [])
        R["cover2"] = [c for c in R["cover2"] if not (c["b_lo"] == str(b_lo) and c["b_hi"] == str(b_hi))]
        R["cover2"].append(dict(b_lo=str(b_lo), b_hi=str(b_hi), width=str(width),
                                settings=({k: str(v) for k, v in kw.items()} if small else dict(
                                    thetas=list(THETAS), base="rA", stop_factor=50, I_max=1000, min_width="1/2000")),
                                rows=rows,
                                closed_all=all(r["closed"] for r in leaves), n_intervals=len(leaves),
                                n_failed=sum(1 for r in leaves if not r["closed"]),
                                min_exp_over_artanh=min((r["exp_over_artanh_b0"] for r in leaves if r["closed"]),
                                                        default=None),
                                min_exp_over_lnrA_b1=min((r["exp_over_lnrA_b1"] for r in leaves if r["closed"]),
                                                         default=None),
                                min_exp_over_lnrB_b1=min((r["exp_over_lnrB_b1"] for r in leaves if r["closed"]),
                                                         default=None)))
    elif mode == "hybrid":
        # Theorem P6C.1 on beta-intervals: parameters (r, f, kappa) chosen (float, untrusted) at b0, checked exactly
        b_lo, b_hi, width, L = Fr(sys.argv[2]), Fr(sys.argv[3]), Fr(sys.argv[4]), int(sys.argv[5])
        import numpy as np
        import p6c_explore as PE
        import p6c_e2 as E2
        rows, todo, b = [], [], b_lo
        while b < b_hi:
            todo.append((b, min(b + width, b_hi)))
            b = min(b + width, b_hi)
        min_w = Fr(1, 200)
        cache = {}
        while todo:
            b0, b1 = todo.pop(0)
            t1 = time.time()
            bf = float(b0)
            rA, rB = math.sqrt((1 + bf) / (1 - bf)), 1 / (1 - bf)
            if b0 not in cache:
                cache[b0] = PE.r_max(bf, L, lo=rA, hi=rB)
            ro, info = cache[b0]
            row = dict(b0=str(b0), b1=str(b1), L=L, rmax_float_b0=ro, closed=False)
            deep = None
            if ro:
                PE.WARM[(bf, L)] = (info["kappa"], np.array(info["f"]))
                for back in (0.005, 0.008, 0.016, 0.03):
                    deep = E2.pick_deep(bf, L, ro * (1 - back))
                    if deep:
                        break
            if deep:
                for th in (0.98, 0.96, 0.94, 0.92, 0.9, 0.87, 0.84, 0.8, 0.76, 0.72, 0.68, 0.64, 0.6, 0.55, 0.5):
                    Re = Fr(1 + th * (rA - 1)).limit_denominator(200)
                    if b1 * (1 + b1) / (Re * Re) * (Re - 1) > deep["kappa"] * (deep["r"] - 1):
                        continue
                    sh = certify_interval(b0, b1, Re, I_max=300, stop_factor=50)
                    if not sh.get("closed"):
                        continue
                    res = certify_hybrid_interval(b0, b1, deep["r"], deep["f"], deep["kappa"], Re, shallow=sh)
                    if res["closed"]:
                        row.update(res)
                        break
            if not row["closed"] and (b1 - b0) / 2 >= min_w:
                mid = (b0 + b1) / 2
                todo[:0] = [(b0, mid), (mid, b1)]
                row["split"] = True
            row["sec"] = round(time.time() - t1, 1)
            rows.append(row)
            print({k: v for k, v in row.items() if k != "f"}, flush=True)
        leaves = [r for r in rows if not r.get("split")]
        R["hybrid"] = dict(b_lo=str(b_lo), b_hi=str(b_hi), width=str(width), min_width="1/200", L=L, rows=rows,
                           closed_all=all(r["closed"] for r in leaves), n_intervals=len(leaves),
                           n_failed=sum(1 for r in leaves if not r["closed"]))
    R["elapsed_last_sec"] = round(time.time() - t0, 1)
    import hashlib
    R.setdefault("runs", []).append(dict(mode=mode, argv=sys.argv[1:], sec=R["elapsed_last_sec"],
                                         script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                                         started=time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(t0))))
    OUT.write_text(json.dumps(R, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
