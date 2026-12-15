# -*- coding: utf-8 -*-
"""p6c_checks.py -- P6C: machine checks of the key inequalities (exact rationals where it matters), with negative
controls (parameters just outside a threshold must NOT close). See p6/THEORY_P6C_03.md.

Q1  Lemma P6C.2 (exact box max): enumeration max >= value at every point of a fine rational grid and at random points
    (random indefinite quadratics, L <= 4). (Only the ">=" direction is checked; the enumerated value is attained at a
    feasible point by construction.)
Q2  Lemma P6C.1 formula, uniform f: exact max_theta Phi_kappa = T_r(kappa) of Prop P6B.2 for every L (exact).
Q3  Lemma P6C.1 formula, any f: Phi_kappa(theta) equals a direct evaluation of the stratum payoff of the front-loaded
    cell configuration (exact rational integration, cell by cell).
Q4  Lemma P6C.0 stratum step with TRUE weights: brute force over ALL subsets S of a small stratum (n_s <= 14 blocks,
    L cells, any probe law per cell, increasing weights w_y, convex piecewise linear continuation) gives a value
    <= the relaxed b at the same integer cell masses (the relaxation's sup is larger still).
Q5  Lemma P6C.1 inequality: relaxed stratum value with true weights (wlo = w(u/r), wbar = w(u)) and affine continuation
    <= beta*delta + l*(Phi_kappa(theta) + pi(u)) for random (beta, r, f, kappa, u, theta, delta) -- exact.
Q6  Prop P6C.2 at r_B: for the exponential f (fine piecewise-constant approximation) the two-bump perturbation gives
    Phi - kappa > 0 (direct integration) and matches the closed form of Q(eta).
Q7  certificates of Theorem P6C.1 re-run exactly (results/v4/p6c_cert.json rows) -- reproduction with the author's code.
Q8  negative controls (must NOT close):
    (a) tightness measure (float): r raised step by step with the same f until no kappa on a grid closes (always ends in
        failure by construction; it measures the distance of the parameters to the threshold, 0.5-0.6 %);
    (b) f = 1, r > r_A -> no kappa closes (float scan);
    (c) kappa/4 -> not closed (mu_f and the junction both fail);
    (d0) interval with r >= r_A(b0): rejected by the guard mu <= 0 before the recursion (guard only, no content);
    P8 (after the independent proof check; exact controls with content):
    (d1)-(d3) interval recursion (Lemma P6C.4) with r < r_A(b0) that must fail: next theta on [3/10, 31/100];
        r = 1731/1000 on [1/2, 51/100]; the certified r of [3/10, 31/100] on the triple-width interval [3/10, 33/100];
    (e) Theorem P6C.1, exact: i_J - 1 gives pi(u) > mu_f wherever i_J > I_e; r raised by 1 % with the same (f, kappa)
        gives mu_f < 0;
    (f) Corollary P6C.8, exact: on the hybrid row [9/20, 19/40]: widened to [9/20, 39/80]; r raised by 1 %; kappa*9/10.
Output: results/v4/p6c_checks.json
"""
from __future__ import annotations

import itertools
import json
import math
import random
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

TOPIC = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
OUT = TOPIC / "results" / "v4" / "p6c_checks.json"
import p6c_cert as PC                     # noqa: E402
import p6c_interval as PI                 # noqa: E402

RNG = random.Random(20261203)
checks = []


def record(name, ok, **info):
    checks.append(dict(name=name, ok=bool(ok), info=info))
    print(("PASS" if ok else "FAIL"), name, info, flush=True)


def q1():
    t0 = time.time()
    viol, tests = 0, 0
    for _ in range(60):
        L = RNG.randint(1, 4)
        A = [[Fr(RNG.randint(-9, 9), 7) for _ in range(L)] for _ in range(L)]
        H = [[A[i][k] + A[k][i] for k in range(L)] for i in range(L)]           # symmetric, indefinite in general
        g = [Fr(RNG.randint(-9, 9), 5) for _ in range(L)]
        T, arg, _ = PC.box_max_exact(H, g, Fr(0))
        grid = [Fr(j, 6) for j in range(7)]
        for th in itertools.product(grid, repeat=L):
            tests += 1
            if PC.phi_val(H, g, Fr(0), list(th)) > T:
                viol += 1
        for _ in range(50):
            th = [Fr(RNG.randint(0, 1000), 1000) for _ in range(L)]
            tests += 1
            if PC.phi_val(H, g, Fr(0), th) > T:
                viol += 1
    record("Q1 Lemma P6C.2: enumeration max >= every grid/random point (60 random indefinite quadratics, L<=4)",
           viol == 0, tests=tests, violations=viol, sec=round(time.time() - t0, 1))


def T_closed(beta, r, kappa):
    e = min(Fr(1), r * kappa / (beta * (1 + beta)))
    return beta * (1 - beta) / 2 - beta * (1 + beta) * e * e / 2 + r * e * kappa


def q2():
    t0 = time.time()
    viol, tests = 0, 0
    for _ in range(40):
        beta = Fr(RNG.randint(1, 9), 10)
        r = 1 + Fr(RNG.randint(1, 30), 10)
        kappa = Fr(RNG.randint(0, 60), 100) * beta
        L = RNG.randint(1, 4)
        H, g, c = PC.quad_exact(beta, r, kappa, [Fr(1)] * L)
        T = PC.box_max_exact(H, g, c)[0]
        tests += 1
        if T != T_closed(beta, r, kappa):
            viol += 1
    record("Q2 Lemma P6C.1 with f = 1: exact max over cells = T_r(kappa) of Prop P6B.2", viol == 0, tests=tests,
           violations=viol, sec=round(time.time() - t0, 1))


def direct_phi(beta, r, kappa, f, theta):
    """stratum payoff (constant weight, units of the stratum length) of the front-loaded configuration, cell by cell."""
    L = len(f)
    lam = Fr(1, L)
    D = Fr(0)
    det = Fr(0)
    surv = Fr(1)
    for i in range(L):
        c = theta[i] * lam
        s = Fr(i, L)
        Di = D - beta * s                           # deficit (minus delta) at the cell start, D = mass so far
        # probe in cell i with prob f_i * lam, uniform in the cell; hits iff in [s, s + c): deficit Di + (1-beta) y
        det += f[i] * (beta * (c * Di + (1 - beta) * c * c / 2))
        surv -= f[i] * c
        D += c
    return det + surv * (beta * (D - beta) + r * kappa)


def q3():
    t0 = time.time()
    viol, tests = 0, 0
    for _ in range(200):
        beta = Fr(RNG.randint(1, 9), 10)
        r = 1 + Fr(RNG.randint(1, 30), 10)
        kappa = Fr(RNG.randint(0, 60), 100) * beta
        L = RNG.randint(1, 6)
        raw = [Fr(RNG.randint(1, 20)) for _ in range(L)]
        f = [x * L / sum(raw) for x in raw]
        th = [Fr(RNG.randint(0, 12), 12) for _ in range(L)]
        H, g, c = PC.quad_exact(beta, r, kappa, f)
        tests += 1
        if PC.phi_val(H, g, c, th) != direct_phi(beta, r, kappa, f, th):
            viol += 1
    record("Q3 Lemma P6C.1 quadratic form = direct cell-by-cell payoff (exact)", viol == 0, tests=tests,
           violations=viol, sec=round(time.time() - t0, 1))


def q4():
    """brute force over all subsets of a small stratum with true increasing weights."""
    t0 = time.time()
    viol, tests, ratios = 0, 0, []
    for _ in range(60):
        ns = RNG.randint(4, 12)
        L = RNG.randint(1, min(4, ns))
        bounds = [0] + sorted(RNG.sample(range(1, ns), L - 1)) + [ns] if L > 1 else [0, ns]
        cells = [list(range(bounds[i], bounds[i + 1])) for i in range(L)]
        raw = [Fr(RNG.randint(1, 9)) for _ in range(L)]
        q = [x / sum(raw) for x in raw]
        beta = Fr(RNG.randint(1, 9), 10)
        wv = sorted(Fr(RNG.randint(int(beta * 100), 100), 100) for _ in range(ns))   # increasing weights in [beta,1]
        wlo, wbar = wv[0], wv[-1]
        D0 = Fr(RNG.randint(-20, 20), 4)
        # convex piecewise linear continuation V(D') = max of 3 affine functions
        aff = [(Fr(RNG.randint(0, 10), 10), Fr(RNG.randint(-10, 10), 4)) for _ in range(3)]

        def V(d):
            return max(a * d + b for a, b in aff)

        def pay(z):
            return wbar * z if z >= 0 else wlo * z

        best_exact = {}
        for mask in range(1 << ns):
            S = [y for y in range(ns) if mask >> y & 1]
            Sset = set(S)
            val = Fr(0)
            P = Fr(0)
            for i, cell in enumerate(cells):
                for y in cell:
                    if y in Sset:
                        rank = sum(1 for z in S if z < y)
                        Dy = D0 + rank - beta * y
                        val += q[i] / len(cell) * wv[y] * Dy
                        P += q[i] / len(cell)
            val += (1 - P) * V(D0 + len(S) - beta * ns)
            masses = tuple(sum(1 for y in cell if y in Sset) for cell in cells)
            if masses not in best_exact or val > best_exact[masses]:
                best_exact[masses] = val
        for masses, ex in best_exact.items():
            # relaxed value at the same integer cell masses (sum of integrals of pay, front-loaded rank bound)
            rel = Fr(0)
            M = 0
            P = Fr(0)
            for i, cell in enumerate(cells):
                c = masses[i]
                Di = D0 + M - beta * cell[0]
                # int_0^c pay(Di + (1-beta) s) ds, exactly (pay piecewise linear)
                integ = Fr(0)
                zero = -Di / (1 - beta) if (1 - beta) != 0 else None
                pts = sorted({Fr(0), Fr(c)} | ({zero} if zero is not None and 0 < zero < c else set()))
                for a, b in zip(pts[:-1], pts[1:]):
                    za, zb = Di + (1 - beta) * a, Di + (1 - beta) * b
                    integ += (pay(za) + pay(zb)) / 2 * (b - a)
                rel += q[i] / len(cell) * integ
                P += q[i] * Fr(c, len(cell))
                M += c
            rel += (1 - P) * V(D0 + M - beta * ns)
            tests += 1
            if ex > rel:
                viol += 1
            elif rel != 0:
                ratios.append(float(ex / rel) if rel > 0 else None)
    rr = sorted(x for x in ratios if x is not None)
    record("Q4 Lemma P6C.0 stratum step: brute force over all subsets (true increasing weights, cells, convex PL "
           "continuation) <= relaxation at the same cell masses", viol == 0, tests=tests, violations=viol,
           exact_over_relaxed_median=(rr[len(rr) // 2] if rr else None), exact_over_relaxed_max=(rr[-1] if rr else None),
           sec=round(time.time() - t0, 1))


def q5():
    t0 = time.time()
    viol, tests, worst = 0, 0, None
    for _ in range(400):
        beta = Fr(RNG.randint(1, 9), 10)
        rA = math.sqrt((1 + beta) / (1 - beta))
        r = 1 + Fr(RNG.randint(1, 100), 100) * Fr(int(rA * 1000) - 1000, 1000) * 2
        L = RNG.randint(1, 5)
        raw = [Fr(RNG.randint(1, 20)) for _ in range(L)]
        f = [x * L / sum(raw) for x in raw]
        kappa = Fr(RNG.randint(0, 60), 100) * beta
        u = Fr(RNG.randint(1, 1000), 1000)
        ell = (r - 1) * u / r
        wf = lambda v: beta / (1 - (1 - beta) * v)
        wlo, wbar = wf(u / r), wf(u)
        th = [Fr(RNG.randint(0, 10), 10) for _ in range(L)]
        delta = (u / r) * (-beta + Fr(RNG.randint(0, 100), 100))      # feasible deficit at u/r
        # relaxed stratum value with true-weight bounds and affine continuation beta d' + kappa r l
        lam = ell / L
        M = Fr(0)
        P = Fr(0)
        det = Fr(0)
        for i in range(L):
            c = th[i] * lam
            Di = delta + M - beta * i * lam
            zero = -Di / (1 - beta)
            pts = sorted({Fr(0), c} | ({zero} if 0 < zero < c else set()))
            integ = Fr(0)
            for a, b in zip(pts[:-1], pts[1:]):
                za, zb = Di + (1 - beta) * a, Di + (1 - beta) * b
                pa = wbar * za if za >= 0 else wlo * za
                pb = wbar * zb if zb >= 0 else wlo * zb
                if (za >= 0) == (zb >= 0) or za == 0 or zb == 0:
                    integ += (pa + pb) / 2 * (b - a)
                else:
                    raise AssertionError("breakpoint missed")
            det += (f[i] / L) / lam * integ
            P += (f[i] / L) * th[i]
            M += c
        val = det + (1 - P) * (beta * (delta + M - beta * ell) + kappa * r * ell)
        H, g, cst = PC.quad_exact(beta, r, kappa, f)
        bound = beta * delta + ell * (PC.phi_val(H, g, cst, th) + (1 - beta) ** 2 * r * u / (r - 1))
        tests += 1
        slack = bound - val
        if slack < 0:
            viol += 1
        worst = slack / ell if worst is None or slack / ell < worst else worst
    record("Q5 Lemma P6C.1: relaxed stratum value (true-weight bounds) <= beta*delta + l*(Phi + pi(u)) (exact)",
           viol == 0, tests=tests, violations=viol, min_slack_over_l=float(worst), sec=round(time.time() - t0, 1))


def q6():
    t0 = time.time()
    rows = []
    ok = True
    for beta in (Fr(3, 10), Fr(1, 2), Fr(3, 4)):
        b = float(beta)
        lnrB = -math.log(1 - b)
        kap = b * b * (1 - b) / lnrB                    # r_B kappa = beta^2 / ln r_B
        rB = 1 / (1 - b)
        G = 4000                                         # fine grid for the integrals
        ys = [(j + 0.5) / G for j in range(G)]
        f = [lnrB / b * (1 - b) ** y for y in ys]
        for h in (0.05, 0.2):
            eps = min(b, 1 - b) / 2
            eta = [eps if y < h else (-eps if y >= 1 - h else 0.0) for y in ys]
            s = [b + e for e in eta]
            # direct Phi with fractional density s (constant weight model)
            Sy, acc = [], 0.0
            for v in s:
                Sy.append(acc + v / (2 * G))
                acc += v / G
            det = b * sum(fv * sv * (Sv - b * y) for fv, sv, Sv, y in zip(f, s, Sy, ys)) / G
            Pf = sum(fv * sv for fv, sv in zip(f, s)) / G
            phi = det + (1 - Pf) * (b * (acc - b) + rB * kap)
            Qc = b * eps * eps * (sum(fv * y for fv, y in zip(f, ys) if y < h) / G
                                  - sum(fv * (1 - y) for fv, y in zip(f, ys) if y >= 1 - h) / G)
            rows.append(dict(beta=b, h=h, phi_minus_kappa=phi - kap, Q_closed_form=Qc))
            ok &= (phi - kap > 0) and abs((phi - kap) - Qc) < 1e-3 * abs(Qc) + 1e-9
    record("Q6 Prop P6C.2: exponential f at r_B, two-bump perturbation: Phi - kappa > 0 and = closed-form Q (float)",
           ok, rows=rows, sec=round(time.time() - t0, 1))


def q7():
    t0 = time.time()
    R = json.loads((TOPIC / "results" / "v4" / "p6c_cert.json").read_text(encoding="utf-8"))
    rows = [r for r in R["rows"] if r.get("closed")]
    ok = True
    out = []
    for r in rows:
        res = PC.certify_hybrid(Fr(r["beta"]), Fr(r["r"]), [Fr(v) for v in r["f"]], Fr(r["kappa"]), Fr(r["r_e"]))
        ok &= res["closed"] and abs(res["mu_f"] - r["mu_f"]) < 1e-15 and res["i_J"] == r["i_J"]
        out.append(dict(label=r.get("label"), closed=res["closed"], mu_f=res["mu_f"], i_J=res["i_J"]))
    record("Q7 Theorem P6C.1 certificates re-run exactly (reproduction with the author's code)", ok and len(out) > 0,
           rows=out, sec=round(time.time() - t0, 1))
    return rows


def q8(rows):
    t0 = time.time()
    res = []
    ok = True
    for r in rows:
        beta, rr, f, kap = Fr(r["beta"]), Fr(r["r"]), [Fr(v) for v in r["f"]], Fr(r["kappa"])
        # (a) same f, r raised: float scan of kappa (fine grid + golden section); first r where nothing closes
        import numpy as np
        import p6c_explore as PE
        ff = np.array([float(v) for v in f])
        r_up, closed_any = rr, True
        for step in range(1, 60):
            r_up = rr * (1 + Fr(step, 1000))
            vmin = min(PE.viol_f(float(beta), float(r_up), k, ff) for k in np.linspace(1e-4, 1.2 * float(beta), 41))
            k2, v2 = PE.kappa_line(float(beta), float(r_up), ff, 1e-4, 1.2 * float(beta))
            closed_any = min(vmin, v2) <= 0
            if not closed_any:
                break
        res.append(dict(label=r.get("label"), control="a: tightness measure, r raised, same f (float kappa scan)", r=float(rr),
                        r_first_open=float(r_up), rel_gap=float(r_up / rr - 1), closes=closed_any))
        ok &= not closed_any
    # (b) f = 1, r > r_A: no kappa closes (beta = 1/2, L = 3), float scan
    import numpy as np
    import p6c_explore as PE
    vmin = min(PE.viol_f(0.5, 1.735, k, np.ones(3)) for k in np.linspace(1e-4, 0.6, 601))
    closes = vmin <= 0
    res.append(dict(control="b: f = 1, r = 1.735 > r_A(1/2) (float kappa scan)", closes=closes, min_violation=vmin))
    ok &= not closes
    # (c) junction violated: r_e large
    if rows:
        r0 = rows[0]
        rr = PC.certify_hybrid(Fr(r0["beta"]), Fr(r0["r"]), [Fr(v) for v in r0["f"]], Fr(r0["kappa"]) / 4,
                               Fr(r0["r_e"]))
        res.append(dict(control="c: kappa/4 (mu_f and junction fail)", closed=rr["closed"],
                        junction_ok=rr["junction_ok"], mu_f=rr["mu_f"]))
        ok &= not rr["closed"]
    # (d0) interval certificate with r >= r_A(b0): guard only
    rd = PI.certify_interval(Fr(1, 2), Fr(51, 100), Fr(1733, 1000))
    res.append(dict(control="d0 (guard only): interval [1/2, 51/100], r = 1.733 >= r_A(1/2)", closed=rd["closed"],
                    reason=rd.get("reason")))
    ok &= not rd["closed"]
    # (d1)-(d3) exact interval recursion that runs and fails (r < r_A(b0))
    for lab, b0, b1, rr_, imax in [("d1: next theta on [3/10, 31/100]", Fr(3, 10), Fr(31, 100), Fr(2671, 2000), 300),
                                   ("d2: r = 1731/1000 < r_A(1/2) on [1/2, 51/100]", Fr(1, 2), Fr(51, 100), Fr(1731, 1000), 300),
                                   ("d3: r = 2643/2000 on the triple-width [3/10, 33/100]", Fr(3, 10), Fr(33, 100), Fr(2643, 2000), 150)]:
        rA0 = math.sqrt((1 + float(b0)) / (1 - float(b0)))
        assert float(rr_) < rA0
        rd = PI.certify_interval(b0, b1, rr_, I_max=imax, stop_factor=50)
        ran = rd.get("reason", "").startswith(("kappa diverged", "not closed"))
        res.append(dict(control=lab, closed=rd["closed"], reason=rd.get("reason"), recursion_ran=ran))
        ok &= (not rd["closed"]) and ran
    # (e) Theorem P6C.1, exact
    for r in rows:
        beta, rr_, f, kap, Re = Fr(r["beta"]), Fr(r["r"]), [Fr(v) for v in r["f"]], Fr(r["kappa"]), Fr(r["r_e"])
        dc = PC.deep_check(beta, rr_, f, kap)
        mu = dc["mu"]
        if r["i_J"] > r["I_e"]:
            i = r["i_J"] - 1
            pi = (1 - beta) ** 2 * rr_ * Re ** (-i) / (rr_ - 1)
            res.append(dict(control=f"e1: i_J - 1 = {i} ({r.get('label')})", pi_gt_mu=pi > mu, pi=float(pi), mu=float(mu)))
            ok &= pi > mu
        dc2 = PC.deep_check(beta, rr_ * Fr(101, 100), f, kap)
        res.append(dict(control=f"e2: r * 1.01, same f, kappa ({r.get('label')})", mu=float(dc2["mu"]),
                        closes=dc2["mu"] > 0))
        ok &= not dc2["mu"] > 0
    # (f) Corollary P6C.8, exact
    IJ = json.loads((TOPIC / "results" / "v4" / "p6c_interval.json").read_text(encoding="utf-8"))
    hrow = next(h for h in IJ["hybrid"]["rows"] if h["b0"] == "9/20" and h["b1"] == "19/40" and h.get("closed"))
    hf = [Fr(v) for v in hrow["f"]]
    Re = Fr(hrow["r_e"])
    sh_orig = PI.certify_interval(Fr(9, 20), Fr(19, 40), Re, I_max=300, stop_factor=50)
    sh_wide = PI.certify_interval(Fr(9, 20), Fr(39, 80), Re, I_max=300, stop_factor=50)
    for lab, b1, rr_, kap, sh in [("f1: widened to [9/20, 39/80]", Fr(39, 80), Fr(hrow["r"]), Fr(hrow["kappa"]), sh_wide),
                                  ("f2: r * 1.01", Fr(19, 40), Fr(hrow["r"]) * Fr(101, 100), Fr(hrow["kappa"]), sh_orig),
                                  ("f3: kappa * 9/10", Fr(19, 40), Fr(hrow["r"]), Fr(hrow["kappa"]) * Fr(9, 10), sh_orig)]:
        hr = PI.certify_hybrid_interval(Fr(9, 20), b1, rr_, hf, kap, Re, shallow=sh)
        res.append(dict(control=lab, closed=hr["closed"], shallow_closed=hr["shallow_closed"], mu_int=hr["mu_int"],
                        junction_ok=hr["junction_ok"]))
        ok &= not hr["closed"]
    record("Q8 negative controls (must NOT close)", ok, rows=res, sec=round(time.time() - t0, 1))


def c_beta(b):
    rA = math.sqrt((1 + b) / (1 - b))
    e0 = min(b, 1 - b)
    rhoA = rA * b * b / (rA - 1)
    c0 = b ** 3 * (1 - b) / (128 * rhoA)
    c = min(b * e0 * e0 * c0 / (2 * rhoA), e0 * c0 / 2, c0 * c0 / (4 * b))
    rbar = (1 - c * (rA - 1) / (b * b)) / (1 - b)
    return c, rbar, rA


def q9():
    """Prop P6C.3: constants, rbar > r_A, and a float sanity check of G >= c(beta) on random step densities."""
    t0 = time.time()
    rows, ok, worst = [], True, math.inf
    G = 2000
    ys = [(j + 0.5) / G for j in range(G)]
    for b in (0.3, 0.4, 0.5, 0.6, 0.75):
        c, rbar, rA = c_beta(b)
        rB = 1 / (1 - b)
        rows.append(dict(beta=b, c=c, rbar_over_rB=rbar / rB, one_minus=1 - rbar / rB, rbar_gt_rA=rbar > rA))
        ok &= rbar > rA
        e0 = min(b, 1 - b)
        for _ in range(40):
            L = RNG.randint(1, 12)
            raw = [RNG.random() + 1e-3 for _ in range(L)]
            fc = [x * L / sum(raw) for x in raw]
            f = [fc[min(L - 1, int(y * L))] for y in ys]
            r = rA + RNG.random() * (rB - rA)
            kap = RNG.random() * b * b / (r - 1)
            Fb, acc = [0.0] * G, 0.0
            for j in range(G - 1, -1, -1):
                Fb[j] = acc + f[j] / (2 * G)
                acc += f[j] / G
            h = [b * b * Fb[j] + b * (1 - b) - r * kap * f[j] for j in range(G)]
            a = sum(abs(v) for v in h) / G

            def gain(eta):
                lin = sum(e * hv for e, hv in zip(eta, h)) / G
                tail, Q = 0.0, 0.0
                for j in range(G - 1, -1, -1):
                    Q += -b * f[j] * eta[j] * (tail + eta[j] / (2 * G)) / G
                    tail += eta[j] / G
                return lin + Q
            eps = min(e0, a / (2 * b))
            gA = gain([eps * (1 if v > 0 else -1) for v in h])
            tb = [e0 if y < 0.5 else -e0 for y in ys]
            gB = max(gain(tb), gain([-v for v in tb]))
            g = max(gA, gB)
            worst = min(worst, g / c)
            ok &= g >= c
    record("Q9 Prop P6C.3: c(beta), rbar(beta) > r_A; float check G >= c(beta) on 200 random step densities",
           ok, rows=rows, min_G_over_c=worst, sec=round(time.time() - t0, 1))


def main():
    t0 = time.time()
    q1(); q2(); q3(); q4(); q5(); q6(); q9()
    rows = q7()
    q8(rows)
    R = dict(script="code/p6c_checks.py", checks=checks, all_pass=all(c["ok"] for c in checks),
             elapsed_sec=round(time.time() - t0, 1))
    OUT.write_text(json.dumps(R, indent=1, default=str), encoding="utf-8")
    print("all_pass", R["all_pass"], R["elapsed_sec"], "s")


if __name__ == "__main__":
    main()
