# -*- coding: utf-8 -*-
"""p6_checks.py -- P6A (02-12-2026), revised in P6B (02-12-2026) after the independent proof check:
machine checks of the phase-P6 statements (exact rationals unless stated).

C1  Collapse Lemma P6.1: (a) collapsed LP (p6_core.CollapsedLP) = full history-tree LP (p5_checks.AdaptiveLP),
        RECOMPUTED on every run: all 3 <= N <= 7, 1 <= m < N, x in {0, 0.5, 1, 1.5, 2} (100 cells, HiGHS float);
    (b) rational certificates lo = hi; (c) random adaptive policies on the FULL tree (N <= 6, Fraction): for every S,
        average over uniform F of the coverage <= Pi(G_n;S); min_E coverage <= min_S Pi; consistency
        coverage(A) <= Pi(G_n; {}); and the randomised-advised extension attains Pi exactly.
C2  Theorem P6.2 (SPV barrier with uniform fallback): (a) f_{n,k} decreasing and convex; (b) E[M | T, tau] identity
    by enumeration; (c) checks WITH CONTENT (replace the vacuous P6A checks C2c / C2c', whose right-hand side was
    negative in every cell). Ported from the independent checker P6/pc_independent_P6A.py (functions spv_cov,
    edk_formula, the "sharp"/"cond" parts of b1(), and b2()):
      (c1) sharp intermediate step without the "-x-2" slack, brute force over all (S,F), all deterministic T, all
           1 <= m < N <= 10 plus four N = 12 cells (Fraction):
           E_{D_k} Y <= beta m - f(|T|)(k - beta n) + 2(1 - f(|T|)) + E[s 1_detect];
           also: the uniform fallback formula = explicit subset enumeration (N <= 7), and the polynomial evaluator
           edk_formula = brute force (used by c3);
      (c2) conditional inequality E[Y | T, tau] <= beta m + 2 + s for admissible k (Fraction, brute force);
      (c3) final inequality along the proof route (adversary D_k, exact evaluator) for n up to 4000, where the
           bound of P6.2 is positive: structured / random / hill-climbed T and two-point mixtures (Jensen step).
           P6.2 has content only from m ~ 49 (beta = 1/2, x = 1).
    (d) ln(1/(1-beta)) < C*_beta on beta = 0.01..0.99 (an analytic proof is in the paper).
Usage: python theory/p6_checks.py -> results/v4/p6_checks.json (field all_pass)
"""
from __future__ import annotations

import itertools
import json
import math
import random
import sys
import time
from fractions import Fraction as Fr
from math import comb
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parent))

TOPIC = Path(__file__).resolve().parents[1]
OUT = TOPIC / "results" / "v4" / "p6_checks.json"
R: dict = {}
FAILS: list = []


def check(name, ok, detail=None):
    R.setdefault("checks", {})[name] = dict(ok=bool(ok), detail=detail)
    if not ok:
        FAILS.append(name)
    print(("PASS " if ok else "FAIL ") + name, detail if detail is not None else "", flush=True)


# ------------------------------------------------------------------------------------------------ C1
def full_cov(N, m, beh, E):
    """Exact expected coverage of a behavioural adaptive policy on the full tree. beh: (t, hist) -> P(activate)."""
    E = set(E)
    layer = {(): (Fr(1), 0)}
    cov = Fr(0)
    for t in range(1, N + 1):
        nxt = {}
        for h, (pr, na) in layer.items():
            pa = beh(t, h) if na < m else Fr(0)
            if pa > 0:
                o = 2 if t in E else 1
                if o == 2:
                    cov += pr * pa
                key = h + (o,)
                nxt[key] = (nxt.get(key, (Fr(0), na + 1))[0] + pr * pa, na + 1)
            if pa < 1:
                key = h + (0,)
                nxt[key] = (nxt.get(key, (Fr(0), na))[0] + pr * (1 - pa), na)
        layer = nxt
    return cov


def restricted_pi(N, m, beh, S):
    """Pi(G_n; S) for the restriction of beh to blocks 1..n (n = N-m), exact."""
    n = N - m
    k = len(S)
    layer = {(): (Fr(1), 0)}
    hits = Fr(0)
    for t in range(1, n + 1):
        nxt = {}
        for h, (pr, na) in layer.items():
            pa = beh(t, h) if na < m else Fr(0)
            if pa > 0:
                o = 2 if t in S else 1
                if o == 2:
                    hits += pr * pa
                key = h + (o,)
                nxt[key] = (nxt.get(key, (Fr(0), na + 1))[0] + pr * pa, na + 1)
            if pa < 1:
                key = h + (0,)
                nxt[key] = (nxt.get(key, (Fr(0), na))[0] + pr * (1 - pa), na)
        layer = nxt
    ea = sum(pr * na for pr, na in layer.values())
    return hits + (m - ea) * Fr(m - k, m)


def c1a():
    """C1a recomputed on every run (independent proof check): collapsed LP = full history-tree LP, N <= 7."""
    from p5_checks import AdaptiveLP
    from p6_core import CollapsedLP
    t0 = time.time()
    worst, cells = 0.0, 0
    for N in range(3, 8):
        for m in range(1, N):
            full, col = AdaptiveLP(N, m), CollapsedLP(N - m, m)
            last = tuple(range(N - m + 1, N + 1))
            for x in (0.0, 0.5, 1.0, 1.5, 2.0):
                a, b = full.solve(last, x)[0], col.solve(x)[0]
                worst = max(worst, abs(a - b)); cells += 1
    check("C1a collapsed LP = full LP (N<=7, recomputed)", worst <= 1e-9,
          dict(cells=cells, max_abs_diff=worst, sec=round(time.time() - t0, 1)))


def c1(seed=20261202):
    rng = random.Random(seed)
    viol = dict(avgF=0, minE=0, consist=0, attain=0)
    cells = 0
    for N in range(3, 7):
        for m in range(1, N):
            n = N - m
            for rep in range(6):
                table = {}

                def beh(t, h, table=table):
                    if (t, h) not in table:
                        table[(t, h)] = Fr(rng.choice([0, 1, 1, 2, 3, 4]), 4)
                    return table[(t, h)]
                A = set(range(n + 1, N + 1))
                covE = {E: full_cov(N, m, beh, E) for E in itertools.combinations(range(1, N + 1), m)}
                pis = {}
                for k in range(0, min(m, n) + 1):
                    for S in itertools.combinations(range(1, n + 1), k):
                        pi = restricted_pi(N, m, beh, set(S))
                        pis[S] = pi
                        Fs = [F for F in itertools.combinations(range(n + 1, N + 1), m - k)]
                        avg = sum(covE[tuple(sorted(set(S) | set(F)))] for F in Fs) / len(Fs)
                        viol["avgF"] += avg > pi
                viol["minE"] += min(covE.values()) > min(pis.values())
                viol["consist"] += covE[tuple(sorted(A))] > pis[()]

                # extension: restricted policy + uniform random (m - a)-subset of A attains Pi exactly
                def beh_ext(t, h):
                    if t <= n:
                        return beh(t, h)
                    used = sum(1 for z in h if z)
                    rem_blocks = N - t + 1
                    need = m - used
                    return Fr(min(need, rem_blocks), rem_blocks)   # sequential uniform subset of size need
                for S, pi in pis.items():
                    k = len(S)
                    for F in itertools.combinations(range(n + 1, N + 1), m - k):
                        viol["attain"] += full_cov(N, m, beh_ext, set(S) | set(F)) != pi
                cells += 1
    for kname, v in viol.items():
        check(f"C1c {kname}", v == 0, dict(violations=v, policies=cells))


# ------------------------------------------------------------------------------------------------ C2
def f_nk(n, k, t):
    return Fr(comb(n - t, k), comb(n, k)) if n - t >= k else Fr(0)


def c2a():
    bad = 0
    for n in range(2, 41):
        for k in range(1, n + 1):
            f = [f_nk(n, k, t) for t in range(n + 1)]
            for t in range(n):
                bad += f[t + 1] > f[t]
            for t in range(n - 1):
                bad += (f[t + 2] - f[t + 1]) < (f[t + 1] - f[t])
    check("C2a f decreasing+convex", bad == 0, dict(violations=bad))


def c2b(seed=7):
    rng = random.Random(seed)
    bad = tests = 0
    for n in range(3, 10):
        for k in range(1, n):
            T = sorted(rng.sample(range(1, n + 1), rng.randint(1, n)))
            num, den = {}, {}
            for S in itertools.combinations(range(1, n + 1), k):
                hit = [t for t in T if t in S]
                if not hit:
                    continue
                tau = hit[0]
                M = sum(1 for e in S if e < tau)
                num[tau] = num.get(tau, 0) + M
                den[tau] = den.get(tau, 0) + 1
            for tau in den:
                s = sum(1 for t in T if t < tau)
                pred = Fr((k - 1) * (tau - 1 - s), n - 1 - s) if n - 1 - s > 0 else Fr(0)
                bad += Fr(num[tau], den[tau]) != pred
                tests += 1
    check("C2b E[M|T,tau] identity", bad == 0, dict(violations=bad, tests=tests))


# ---- C2c: checks with content, ported from P6/pc_independent_P6A.py (independent checker, P6A proof check).
# Source functions: spv_cov, edk_formula, admissible, thm_bound_num, b1() parts "sharp"/"cond"/"evaluator"/
# "explicit", b2(). Only the "uniform" advised-phase behaviour is needed for these statements.
def spv_cov(n, m, T, E, explicit=False):
    """exact expected #hits of the SPV policy (uniform fallback) with deterministic trust-mode probe set T on E."""
    N = n + m
    s = 0
    for t in T:                      # T sorted
        if s >= m:
            break
        if t in E:
            M = sum(1 for e in E if e < t)
            b, Q0, Rm = m - s - 1, N - t, m - M - 1
            if explicit:             # enumerate the uniform fallback subset
                rem = list(range(t + 1, N + 1))
                subs = list(itertools.combinations(rem, min(b, Q0)))
                return 1 + Fr(sum(len(E.intersection(z)) for z in subs), len(subs))
            return 1 + Fr(min(b, Q0) * Rm, Q0) if Q0 > 0 else Fr(1)
        s += 1
    nF = sum(1 for e in E if e > n)
    return Fr((m - s) * nF, m)


def thm_bound_num(n, m, x, k):
    """numerator f_{n,k}(ceil x)(k - beta n) - x - 2 (claim of P6.2: m(beta - r) >= this)."""
    beta = Fr(m, n + m)
    return f_nk(n, k, math.ceil(x)) * (k - beta * n) - x - 2


def admissible(n, m):
    beta = Fr(m, n + m)
    return [k for k in range(1, min(m, n) + 1) if k >= 1 + beta * (n - 1)]


def edk_formula(n, m, T, k):
    """E_{D_k} Y for deterministic T (advised phase uniform): exact polynomial-time evaluator; also E[s 1_detect]."""
    N = n + m
    T = sorted(T)[:m]
    j = len(T)
    tot = f_nk(n, k, j) * Fr((m - j) * (m - k), m)
    Es1 = Fr(0)
    for i, t in enumerate(T, start=1):
        if n - i < k - 1:
            break
        p = Fr(comb(n - i, k - 1), comb(n, k))
        EM = Fr((k - 1) * (t - i), n - i) if n - i > 0 else Fr(0)
        b, Q0 = m - i, N - t
        tot += p * (1 + Fr(min(b, Q0), Q0) * (m - 1 - EM))
        Es1 += p * (i - 1)
    return tot, Es1


def c2c12():
    """(c1) sharp step, evaluator, explicit fallback; (c2) conditional inequality. Brute force, Fraction."""
    t0 = time.time()
    cells = [(N - m, m) for N in range(2, 11) for m in range(1, N)] + [(6, 6), (5, 7), (4, 8), (7, 5)]
    v = dict(sharp=0, cond=0, evaluator=0, explicit=0)
    cnt = dict(sharp=0, cond=0, cond_inadmissible=0, cond_fail_inadmissible=0, evaluator=0, explicit=0)
    sharp_max = None
    for (n, m) in cells:
        N = n + m
        beta = Fr(m, N)
        Ts = [T for j in range(0, min(m, n) + 1) for T in itertools.combinations(range(1, n + 1), j)]
        Es = [frozenset(E) for E in itertools.combinations(range(1, N + 1), m)]
        cov = {T: [spv_cov(n, m, T, E) for E in Es] for T in Ts}
        if N <= 7:
            for T in Ts:
                for i, E in enumerate(Es):
                    if any(t in E for t in T):
                        cnt["explicit"] += 1
                        v["explicit"] += spv_cov(n, m, T, E, explicit=True) != cov[T][i]
        ks = admissible(n, m)
        for k in range(1, min(m, n) + 1):
            idx = [i for i, E in enumerate(Es) if sum(1 for e in E if e <= n) == k]   # D_k = uniform over these E
            for T in Ts:
                edk = Fr(sum(cov[T][i] for i in idx), len(idx))
                ef, Es1 = edk_formula(n, m, T, k)
                cnt["evaluator"] += 1
                v["evaluator"] += edk != ef
                by_tau = {}
                for i in idx:
                    E = Es[i]
                    hit = [t for t in T if t in E]
                    if hit:
                        by_tau.setdefault(hit[0], []).append(cov[T][i])
                for tau, lst in by_tau.items():
                    s = sum(1 for t in T if t < tau)
                    ok = Fr(sum(lst), len(lst)) <= beta * m + 2 + s
                    if k in ks:
                        cnt["cond"] += 1; v["cond"] += not ok
                    else:
                        cnt["cond_inadmissible"] += 1; cnt["cond_fail_inadmissible"] += not ok
                if k in ks:
                    fT = f_nk(n, k, len(T))
                    sharp = beta * m - fT * (k - beta * n) + 2 * (1 - fT) + Es1
                    cnt["sharp"] += 1; v["sharp"] += edk > sharp
                    d = float(edk - sharp)
                    sharp_max = d if sharp_max is None or d > sharp_max else sharp_max
    sec = round(time.time() - t0, 1)
    check("C2c1 fallback formula = explicit uniform-subset enumeration (N<=7)", v["explicit"] == 0,
          dict(violations=v["explicit"], tests=cnt["explicit"]))
    check("C2c1 evaluator edk_formula = brute force over (S,F)", v["evaluator"] == 0,
          dict(violations=v["evaluator"], tests=cnt["evaluator"]))
    check("C2c1 sharp step E_Dk Y <= beta m - f(|T|)(k-beta n) + 2(1-f) + E[s 1_det] (N<=10 + four N=12)",
          v["sharp"] == 0, dict(violations=v["sharp"], tests=cnt["sharp"], max_lhs_minus_rhs=sharp_max,
                                source="P6/pc_independent_P6A.py b1() 'sharp'"))
    check("C2c2 conditional E[Y|T,tau] <= beta m + 2 + s, admissible k (brute force)", v["cond"] == 0,
          dict(violations=v["cond"], tests=cnt["cond"], tests_k_below_range=cnt["cond_inadmissible"],
               fails_when_k_below_range=cnt["cond_fail_inadmissible"], sec=sec,
               source="P6/pc_independent_P6A.py b1() 'cond'"))


def c2c3(seed=11):
    """(c3) final inequality of P6.2 along the proof route on large n where the bound is positive.
    Claim: E_{D_k} Y <= beta m - f(ceil x)(k - beta n) + x + 2 for the probe law, x = E|T| (exact rationals)."""
    t0 = time.time()
    rng = random.Random(seed)
    viol = tests = nonvac = 0
    minslack = None
    rows = []
    grid = [(60, 60), (120, 120), (90, 60), (140, 60), (40, 120), (60, 180), (200, 200), (4000, 4000), (3000, 9000)]
    for (n, m) in grid:
        beta = Fr(m, n + m)
        ks = admissible(n, m)
        for j in range(0, 7):
            fam = []
            if j == 0:
                fam = [()]
            else:
                fam.append(tuple(range(1, j + 1)))
                fam.append(tuple(range(n - j + 1, n + 1)))
                fam.append(tuple(sorted({max(1, round(n * (i + 1) / (j + 1))) for i in range(j)})))
                for r in (1.5, 2, 3, 4):
                    fam.append(tuple(sorted({max(1, min(n, round(n / r ** i))) for i in range(j)})))
                for _ in range(6):
                    fam.append(tuple(sorted(rng.sample(range(1, n + 1), j))))
            kbest = max(ks, key=lambda k: thm_bound_num(n, m, j, k))
            for k in sorted({kbest, ks[0], ks[-1], ks[len(ks) // 2]}):
                rhs = lambda xx, k=k: beta * m - thm_bound_num(n, m, xx, k)
                best = None
                for T in fam:
                    slack = rhs(len(T)) - edk_formula(n, m, T, k)[0]
                    tests += 1; viol += slack < 0
                    nonvac += thm_bound_num(n, m, len(T), k) > 0
                    if best is None or slack < best[0]:
                        best = (slack, T)
                slack, T = best
                improved, it = True, 0
                while improved and j > 0 and it < (40 if n < 1000 else 4):
                    improved = False; it += 1
                    for pos in range(len(T)):
                        for cand in rng.sample(range(1, n + 1), min(n, 25 if n < 1000 else 6)):
                            if cand in T:
                                continue
                            T2 = tuple(sorted(T[:pos] + T[pos + 1:] + (cand,)))
                            s2 = rhs(len(T2)) - edk_formula(n, m, T2, k)[0]
                            tests += 1; viol += s2 < 0
                            if s2 < slack:
                                slack, T, improved = s2, T2, True
                minslack = slack if minslack is None or slack < minslack else minslack
                rows.append(dict(n=n, m=m, x=j, k=k, bound_gap=float(thm_bound_num(n, m, j, k) / m),
                                 min_slack_over_m=float(slack / m)))
                for q in (Fr(1, 4), Fr(1, 2), Fr(9, 10)):
                    xx = q * j
                    val = (1 - q) * edk_formula(n, m, (), k)[0] + q * edk_formula(n, m, T, k)[0]
                    tests += 1; viol += rhs(xx) - val < 0
                    nonvac += thm_bound_num(n, m, xx, k) > 0
    R["C2c3_rows"] = rows
    check("C2c3 P6.2 final inequality along the proof route (D_k), n up to 4000, bound positive",
          viol == 0 and nonvac > 0,
          dict(violations=viol, tests=tests, tests_with_positive_bound=nonvac, min_slack=float(minslack),
               sec=round(time.time() - t0, 1), source="P6/pc_independent_P6A.py b2()"))


def cstar(beta):
    s = brentq(lambda v: (1 - beta) * v - math.log1p(v), beta / (1 - beta), 1e9)   # root > beta/(1-beta)
    return math.log(1 + s) / beta


def c2d():
    bad = 0
    tab = []
    for i in range(1, 100):
        b = i / 100
        cs, lb = cstar(b), math.log(1 / (1 - b))
        bad += not (lb < cs)
        if i in (10, 20, 30, 40, 50, 60, 75, 80, 90):
            tab.append(dict(beta=b, ln_1_over_1mb=round(lb, 4), Cstar=round(cs, 4), inv_gamma=round(b * b / (b * b + 1 - b), 4)))
    check("C2d ln(1/(1-beta)) < C*_beta", bad == 0, dict(violations=bad))
    R["C2d_table"] = tab


def main():
    t0 = time.time()
    rl = json.loads((TOPIC / "results" / "v4" / "p6_rate_lp.json").read_text(encoding="utf-8"))
    c1a()
    from p6_core import certify
    cert, exact, width = [], 0, Fr(0)
    for c in rl["cells"]:
        if c["n"] <= 6 and "by" not in c:
            cc = certify(c["n"], c["m"], c["x"])
            exact += cc["lo"] == cc["hi"]
            width = max(width, cc["hi"] - cc["lo"])
            cert.append(dict(beta=c["beta_frac"], m=c["m"], n=c["n"], x=c["x"], rho_exact=str(cc["lo"]) if cc["lo"] == cc["hi"] else None,
                             lo=str(cc["lo"]), hi=str(cc["hi"]), gap_float=float(Fr(c["beta_frac"]) - cc["lo"])))
    R["C1b_certificates"] = cert
    check("C1b rational certificates (simplex vertex)", width <= Fr(1, 10 ** 9),
          dict(cells=len(cert), exact_lo_eq_hi=exact, max_width=float(width)))
    c1()
    c2a(); c2b(); c2c12(); c2c3(); c2d()
    R["all_pass"] = not FAILS
    R["fails"] = FAILS
    R["sec"] = round(time.time() - t0, 1)
    OUT.write_text(json.dumps(R, indent=1), encoding="utf-8")
    print("ALL_PASS", R["all_pass"], R["sec"], "s")


if __name__ == "__main__":
    main()
