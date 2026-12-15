# -*- coding: utf-8 -*-
"""pc_independent.py -- independent proof-check of Lemma P6.1, Theorem P6.2 and Cor. P6.3 (paper: Lemma 'Collapse onto the non-advised
blocks', Theorem 'Barrier for uniform fallback, finite form', Corollary 'Exponent of the uniform-fallback class').

Written by the independent checker. Does NOT import p6_core / p5_checks builders for the objects under test
(only, optionally and clearly marked, p6_core.SPVLP for a cross-comparison of the authors' SPV optimum).

Parts
 A1  Lemma P6.1: own full-game sequence-form LP  vs  own collapsed-game LP, all N <= 7, 1 <= m < N, x grid.
 A2  Lemma P6.1 (<=): random adaptive randomized policies on the FULL game (exact Fractions, N <= 7):
       avg_F cov(S u F) <= Pi(G_n;S),  m r(G;A) <= min_S Pi,  E a(empty) <= m(1 - c).
 A3  Lemma P6.1 (>=): lift a collapsed-optimal policy (rationalised) with an explicitly enumerated uniform
       (m-a)-subset of A; exact identity cov(E) = Pi(G_n; E n [n]) for every E.
 B1  Theorem P6.2, brute force over all E on small instances: deterministic probe sets T and random mixtures,
       two no-detection behaviours in the advised phase; final inequality + the non-vacuous intermediate steps.
 B2  Theorem P6.2 on larger n (bound has content): exact polynomial evaluator of E_{D_k} Y (validated in B1),
       structured / random / hill-climbed T and two-point mixtures (Jensen step).
 B3  Exact SPV optimum as a matrix game (own code) vs P6.2 bound, vs own collapsed optimum, vs authors' SPVLP.
 C   (supplementary) class "non-adaptive fallback" (any outcome-oblivious continuation after the first hit).
 D   ln(1/(1-beta)) < C*_beta on a fine grid + the analytic sufficient inequality.
Usage: python3 pc_independent.py [fast]  -> pc_independent.json next to this file.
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
from scipy.optimize import linprog, brentq
from scipy.sparse import coo_matrix

HERE = Path(__file__).resolve().parent
OUT = HERE / "pc_independent.json"
RES: dict = {"checks": {}}
FAILS: list = []
FAST = len(sys.argv) > 1 and sys.argv[1] == "fast"


def check(name, ok, detail=None):
    RES["checks"][name] = dict(ok=bool(ok), detail=detail)
    if not ok:
        FAILS.append(name)
    print(("PASS " if ok else "FAIL ") + name, "" if detail is None else detail, flush=True)


# =============================================================================================== trees
class Tree:
    """History tree of an adaptive policy on nb blocks with hard budget. History = tuple of outcomes
    (0 skip, 1 miss, 2 hit). Variables: realisation weights of (history, skip) and (history, activate)."""

    def __init__(self, nb, budget):
        self.nb, self.budget = nb, budget
        self.sv, self.av = {}, {}
        nv = 0
        level = [()]
        self.levels = []
        for t in range(1, nb + 1):
            self.levels.append(level)
            nxt = []
            for h in level:
                na = sum(1 for o in h if o)
                self.sv[h] = nv; nv += 1
                nxt.append(h + (0,))
                if na < budget:
                    self.av[h] = nv; nv += 1
                    nxt.append(h + (1,)); nxt.append(h + (2,))
            level = nxt
        self.nv = nv
        rows, cols, vals, rhs = [], [], [], []
        r = 0
        for level in self.levels:
            for h in level:
                rows.append(r); cols.append(self.sv[h]); vals.append(1.0)
                if h in self.av:
                    rows.append(r); cols.append(self.av[h]); vals.append(1.0)
                if not h:
                    rhs.append(1.0)
                else:
                    p = h[:-1]
                    rows.append(r); cols.append(self.sv[p] if h[-1] == 0 else self.av[p]); vals.append(-1.0)
                    rhs.append(0.0)
                r += 1
        self.Aeq = coo_matrix((vals, (rows, cols)), shape=(r, nv + 1)).tocsr()
        self.beq = np.array(rhs)

    def consistent(self, E):
        """yield (t, h) for every information set consistent with event set E (t = block to decide)."""
        level = [()]
        for t in range(1, self.nb + 1):
            nxt = []
            for h in level:
                yield t, h
                nxt.append(h + (0,))
                if h in self.av:
                    nxt.append(h + ((2 if t in E else 1),))
            level = nxt


def lp_max(tree, rows, x_row, x_rhs, scale):
    """max z  s.t.  scale*z - row.r <= const  for (row, const) in rows;  x_row.r <= x_rhs;  flow."""
    nv = tree.nv
    R, C, V, b = [], [], [], []
    for i, (coefs, const) in enumerate(rows):
        for j, v in coefs.items():
            R.append(i); C.append(j); V.append(-v)
        R.append(i); C.append(nv); V.append(scale)
        b.append(const)
    i = len(rows)
    for j, v in x_row.items():
        R.append(i); C.append(j); V.append(v)
    b.append(x_rhs)
    Aub = coo_matrix((V, (R, C)), shape=(i + 1, nv + 1)).tocsr()
    c = np.zeros(nv + 1); c[-1] = -1.0
    res = linprog(c, A_ub=Aub, b_ub=np.array(b), A_eq=tree.Aeq, b_eq=tree.beq,
                  bounds=[(0, None)] * nv + [(None, None)], method="highs")
    if res.status != 0:
        raise RuntimeError(res.message)
    return -res.fun, res.x


def full_lp(N, m, x):
    """rho_last(N,m,x) by the full game: all N blocks, all E with |E| = m, A = last m blocks."""
    n = N - m
    tr = Tree(N, m)
    rows = []
    A = frozenset(range(n + 1, N + 1))
    covA = None
    for E in itertools.combinations(range(1, N + 1), m):
        Es = frozenset(E)
        coefs = {}
        for t, h in tr.consistent(Es):
            if t in Es and h in tr.av:
                coefs[tr.av[h]] = coefs.get(tr.av[h], 0.0) + 1.0
        rows.append((coefs, 0.0))
        if Es == A:
            covA = coefs
    # consistency: cov(A) >= m - x   <=>   -cov(A) <= x - m
    val, sol = lp_max(tr, rows, {j: -v for j, v in covA.items()}, x - m, float(m))
    return val, sol, tr


def collapsed_lp(n, m, x):
    """value of the collapsed game of Lemma P6.1 (divided by m)."""
    tr = Tree(n, m)
    rows = []
    x_row = None
    for k in range(0, min(m, n) + 1):
        ck = (m - k) / m
        for S in itertools.combinations(range(1, n + 1), k):
            Ss = frozenset(S)
            coefs = {}
            for t, h in tr.consistent(Ss):
                if h in tr.av:
                    coefs[tr.av[h]] = coefs.get(tr.av[h], 0.0) + ((1.0 if t in Ss else 0.0) - ck)
            rows.append((coefs, float(m - k)))
            if k == 0:
                x_row = {j: 1.0 for j in coefs}
    val, sol = lp_max(tr, rows, x_row, x, float(m))
    return val, sol, tr


# =============================================================================================== exact runs
def run_exact(nb, budget, beh, E):
    """Exact run of a behavioural policy beh(t, h) -> P(activate) on blocks 1..nb with event set E.
    Returns (expected hits, list of terminal (prob, n_act, n_hit))."""
    layer = {(): Fr(1)}
    for t in range(1, nb + 1):
        nxt = {}
        for h, pr in layer.items():
            na = sum(1 for o in h if o)
            pa = beh(t, h) if na < budget else Fr(0)
            if pa > 0:
                key = h + ((2 if t in E else 1),)
                nxt[key] = nxt.get(key, Fr(0)) + pr * pa
            if pa < 1:
                key = h + (0,)
                nxt[key] = nxt.get(key, Fr(0)) + pr * (1 - pa)
        layer = nxt
    term = [(pr, sum(1 for o in h if o), sum(1 for o in h if o == 2)) for h, pr in layer.items()]
    return sum(pr * nh for pr, na, nh in term), term


def Pi_exact(n, m, beh, S):
    hits, term = run_exact(n, m, beh, S)
    ea = sum(pr * na for pr, na, nh in term)
    return hits + (m - ea) * Fr(m - len(S), m), ea


def a1():
    t0 = time.time()
    worst, cells = 0.0, 0
    xs = (0, 0.3, 0.5, 1, 1.5, 2, 3)
    for N in range(2, 8):
        for m in range(1, N):
            for x in xs:
                vf = full_lp(N, m, x)[0]
                vc = collapsed_lp(N - m, m, x)[0]
                worst = max(worst, abs(vf - vc)); cells += 1
    check("A1 own full LP = own collapsed LP (N<=7, all m, 7 x-values)", worst <= 1e-7,
          dict(cells=cells, max_abs_diff=worst, sec=round(time.time() - t0, 1)))


def a2(seed=991, reps=None):
    t0 = time.time()
    rng = random.Random(seed)
    viol = dict(avgF=0, minE=0, feas=0)
    npol = 0
    tight = 0
    reps = reps or (4 if FAST else 12)
    for N in range(2, 8):
        for m in range(1, N):
            n = N - m
            for style in ("iid", "det", "probe", "lazyA"):
                for rep in range(reps if N < 7 else max(2, reps // 3)):
                    table = {}

                    def beh(t, h, table=table, style=style, n=n):
                        if (t, h) not in table:
                            if style == "iid":
                                v = Fr(rng.randint(0, 6), 6)
                            elif style == "det":
                                v = Fr(rng.randint(0, 1))
                            elif style == "probe":      # rare probes early, eager but history-dependent on A
                                v = Fr(rng.choice([0, 0, 0, 1, 2]), 5) if t <= n else Fr(rng.choice([3, 5, 5, 5]), 5)
                            else:                       # advised-phase rule keyed on the exact past (correlated)
                                v = Fr(rng.choice([0, 1, 3]), 3) if t <= n else Fr(1 if (hash((t, h)) % 3) else 0)
                            table[(t, h)] = v
                        return table[(t, h)]
                    A = frozenset(range(n + 1, N + 1))
                    cov = {E: run_exact(N, m, beh, frozenset(E))[0] for E in itertools.combinations(range(1, N + 1), m)}
                    pis = {}
                    for k in range(0, min(m, n) + 1):
                        for S in itertools.combinations(range(1, n + 1), k):
                            pi, ea = Pi_exact(n, m, beh, frozenset(S))
                            pis[S] = pi
                            Fs = list(itertools.combinations(range(n + 1, N + 1), m - k))
                            avg = sum(cov[tuple(sorted(S + F))] for F in Fs) / len(Fs)
                            viol["avgF"] += avg > pi
                            if k == 0:
                                ea0 = ea
                    r_m = min(cov.values())
                    viol["minE"] += r_m > min(pis.values())
                    tight += r_m == min(pis.values())
                    # feasibility: E a(empty) <= m (1 - c)
                    viol["feas"] += ea0 > m - cov[tuple(sorted(A))]
                    npol += 1
    for k, v in viol.items():
        check(f"A2 (<=) random full policies: {k}", v == 0, dict(violations=v, policies=npol, sec=round(time.time() - t0, 1)))
    RES["A2_tight_cases"] = tight


def a3():
    """lift of the collapsed optimum; exact identity + value."""
    t0 = time.time()
    bad_id = bad_val = cells = 0
    worst = 0.0
    for N in range(2, 8):
        for m in range(1, N):
            n = N - m
            for x in (0, 0.5, 1, 2):
                val, sol, tr = collapsed_lp(n, m, x)
                behd = {}
                for h, j in tr.sv.items():
                    s = max(sol[j], 0.0)
                    a = max(sol[tr.av[h]], 0.0) if h in tr.av else 0.0
                    behd[h] = Fr(0) if s + a < 1e-12 else Fr(a / (s + a)).limit_denominator(10 ** 5)
                beh = lambda t, h: behd[h]
                A = list(range(n + 1, N + 1))
                covmin, pis = None, {}
                for E in itertools.combinations(range(1, N + 1), m):
                    S = frozenset(e for e in E if e <= n)
                    F = frozenset(e for e in E if e > n)
                    hits, term = run_exact(n, m, beh, S)
                    tot = hits
                    for pr, na, nh in term:           # explicit enumeration of the uniform (m - a)-subset R of A
                        Rs = list(itertools.combinations(A, m - na))
                        tot += pr * Fr(sum(len(F.intersection(Rr)) for Rr in Rs), len(Rs))
                    if S not in pis:
                        pis[S] = Pi_exact(n, m, beh, S)
                    bad_id += tot != pis[S][0]
                    covmin = tot if covmin is None or tot < covmin else covmin
                r_lift = covmin / m
                x_used = pis[frozenset()][1]
                # rounding may break feasibility by <= 1e-4; compare with the LP at the x actually used
                val2 = collapsed_lp(n, m, float(x_used))[0]
                d = abs(float(r_lift) - val2)
                d0 = float(r_lift) - val2          # must be <= 0 (cannot beat the optimum at its own x)
                worst = max(worst, d)
                bad_val += d0 > 1e-7 or d > 2e-3
                cells += 1
    check("A3 (>=) lift: cov(E) == Pi(G_n; E∩[n]) exactly, explicit R enumeration", bad_id == 0, dict(violations=bad_id, cells=cells))
    check("A3 (>=) lifted full policy attains collapsed value (rounding <= 2e-3), never exceeds", bad_val == 0,
          dict(violations=bad_val, max_abs_diff=worst, sec=round(time.time() - t0, 1)))


# =============================================================================================== SPV
def f_nk(n, k, t):
    return Fr(comb(n - t, k), comb(n, k)) if 0 <= t and n - t >= k else Fr(0)


def spv_cov(n, m, T, E, phaseA="uniform", explicit=False):
    """exact expected #hits of the SPV policy with deterministic trust-mode probe set T on event set E (advice last)."""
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
    if phaseA == "uniform":
        return Fr((m - s) * nF, m)
    return Fr(sum(1 for e in E if n < e <= n + (m - s)))      # "first": activate the first m - s advised blocks


def thm_bound_num(n, m, x, k):
    """numerator f_{n,k}(ceil x)(k - beta n) - x - 2 (so that the claim is m(beta - r) >= this)."""
    beta = Fr(m, n + m)
    return f_nk(n, k, math.ceil(x)) * (k - beta * n) - x - 2


def admissible(n, m):
    beta = Fr(m, n + m)
    return [k for k in range(1, min(m, n) + 1) if k >= 1 + beta * (n - 1)]


def edk_formula(n, m, T, k):
    """E_{D_k} Y for deterministic T (phase A uniform): polynomial-time exact evaluator (validated in B1)."""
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


def b1(seed=5):
    t0 = time.time()
    rng = random.Random(seed)
    cellsNM = [(n, m) for N in range(2, 11) for m in range(1, N) for n in [N - m]]
    if not FAST:
        cellsNM += [(6, 6), (5, 7), (4, 8), (7, 5)]
    v = dict(final=0, final_first=0, sharp=0, cond=0, evaluator=0, explicit=0, EM=0)
    cnt = dict(final=0, nonvac=0, sharp=0, cond=0, cond_fail_inadmissible=0, cond_inadmissible=0)
    for (n, m) in cellsNM:
        N = n + m
        beta = Fr(m, N)
        Ts = [T for j in range(0, min(m, n) + 1) for T in itertools.combinations(range(1, n + 1), j)]
        Es = [frozenset(E) for E in itertools.combinations(range(1, N + 1), m)]
        cov = {ph: {T: [spv_cov(n, m, T, E, ph) for E in Es] for T in Ts} for ph in ("uniform", "first")}
        if N <= 7:                                   # explicit fallback enumeration
            for T in Ts:
                for i, E in enumerate(Es):
                    v["explicit"] += spv_cov(n, m, T, E, "uniform", explicit=True) != cov["uniform"][T][i] and any(t in E for t in T)
        ks = admissible(n, m)
        # -- per T: brute-force E_{D_k} over all (S, F) and conditional statements
        for k in range(1, min(m, n) + 1):
            idx = [i for i, E in enumerate(Es) if sum(1 for e in E if e <= n) == k]   # D_k = uniform over these E
            for T in Ts:
                edk = Fr(sum(cov["uniform"][T][i] for i in idx), len(idx))
                ef, Es1 = edk_formula(n, m, T, k)
                v["evaluator"] += edk != ef
                # conditional on tau = t: E[Y | T, tau] <= beta m + 2 + s
                by_tau = {}
                for i in idx:
                    E = Es[i]
                    hit = [t for t in T if t in E]
                    if hit:
                        by_tau.setdefault(hit[0], []).append((cov["uniform"][T][i], sum(1 for e in E if e < hit[0])))
                for tau, lst in by_tau.items():
                    s = sum(1 for t in T if t < tau)
                    cy = Fr(sum(y for y, _ in lst), len(lst))
                    EMb = Fr(sum(M for _, M in lst), len(lst))
                    pred = Fr((k - 1) * (tau - 1 - s), n - 1 - s) if n - 1 - s > 0 else Fr(0)
                    v["EM"] += EMb != pred
                    okc = cy <= beta * m + 2 + s
                    if k in ks:
                        cnt["cond"] += 1; v["cond"] += not okc
                    else:
                        cnt["cond_inadmissible"] += 1; cnt["cond_fail_inadmissible"] += not okc
                if k in ks:
                    fT = f_nk(n, k, len(T))
                    sharp = beta * m - fT * (k - beta * n) + 2 * (1 - fT) + Es1
                    cnt["sharp"] += 1; v["sharp"] += edk > sharp
        # -- final inequality for deterministic T and random mixtures, true r = min over ALL E
        pols = [({T: Fr(1)}) for T in Ts]
        for _ in range(60 if FAST else 250):
            sup = rng.sample(Ts, min(len(Ts), rng.randint(2, 4)))
            w = [rng.randint(1, 9) for _ in sup]
            pols.append({T: Fr(a, sum(w)) for T, a in zip(sup, w)})
        if Ts:                                        # mixtures "nothing vs many probes" (stress the Jensen step)
            big = [T for T in Ts if len(T) == min(m, n)]
            for T in big[:20]:
                for q in (Fr(1, 10), Fr(1, 3), Fr(2, 3)):
                    pols.append({(): 1 - q, T: q})
        for lam in pols:
            xs = sum(w * len(T) for T, w in lam.items())
            for ph in ("uniform", "first"):
                r_m = min(sum(w * cov[ph][T][i] for T, w in lam.items()) for i in range(len(Es)))
                cA = sum(w * cov[ph][T][Es.index(frozenset(range(n + 1, N + 1)))] for T, w in lam.items())
                assert cA == m - xs
                for k in ks:
                    bn = thm_bound_num(n, m, xs, k)
                    key = "final" if ph == "uniform" else "final_first"
                    v[key] += (beta * m - r_m) < bn
                    cnt["final"] += 1; cnt["nonvac"] += bn > 0
    sec = round(time.time() - t0, 1)
    check("B1 SPV fallback expectation = explicit subset enumeration (N<=7)", v["explicit"] == 0, dict(violations=v["explicit"]))
    check("B1 E[M|T,tau] identity (brute force over S)", v["EM"] == 0, dict(violations=v["EM"]))
    check("B1 E[Y|T,tau] <= beta m + 2 + s for admissible k (brute force)", v["cond"] == 0,
          dict(violations=v["cond"], tests=cnt["cond"], fails_when_k_below_range=cnt["cond_fail_inadmissible"],
               tests_k_below_range=cnt["cond_inadmissible"]))
    check("B1 sharp step E_Dk Y <= beta m - f(|T|)(k-beta n) + 2(1-f) + E[s 1_det]", v["sharp"] == 0,
          dict(violations=v["sharp"], tests=cnt["sharp"]))
    check("B1 polynomial evaluator of E_Dk Y == brute force", v["evaluator"] == 0, dict(violations=v["evaluator"]))
    check("B1 Theorem P6.2 final inequality, true r over all E (phase A uniform / first)",
          v["final"] == 0 and v["final_first"] == 0,
          dict(violations=v["final"] + v["final_first"], tests=cnt["final"], tests_with_positive_bound=cnt["nonvac"], sec=sec))


def b2(seed=11):
    """larger n where the bound of P6.2 is positive. Claim checked (proof route, sufficient for the theorem):
       E_{D_k} Y <= beta m - f(ceil x)(k - beta n) + x + 2 for the mixture, x = E|T|."""
    t0 = time.time()
    rng = random.Random(seed)
    viol = tests = nonvac = 0
    minslack = None
    rows = []
    grid = [(60, 60), (120, 120), (90, 60), (140, 60), (40, 120), (60, 180), (200, 200)]
    if FAST:
        grid = grid[:4]
    else:
        grid += [(4000, 4000), (3000, 9000)]
    for (n, m) in grid:
        N = n + m
        beta = Fr(m, N)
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
            # best k for the bound at x = j
            kbest = max(ks, key=lambda k: thm_bound_num(n, m, j, k))
            kcands = sorted({kbest, ks[0], ks[-1], ks[len(ks) // 2]})
            for k in kcands:
                rhs = lambda xx: beta * m - thm_bound_num(n, m, xx, k)       # = beta m - f(k - beta n) + x + 2
                best = None
                for T in fam:
                    val = edk_formula(n, m, T, k)[0]
                    slack = rhs(len(T)) - val
                    tests += 1; viol += slack < 0
                    nonvac += thm_bound_num(n, m, len(T), k) > 0
                    if best is None or slack < best[0]:
                        best = (slack, T)
                # hill-climb: move one probe to reduce the slack
                slack, T = best
                improved = True
                it = 0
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
                                 min_slack_over_m=float(slack / m), argT=list(T)[:8]))
                # two-point mixtures (0 probes w.p. 1-q, T w.p. q): x = q j non-integer -> Jensen / ceiling step
                for q in (Fr(1, 4), Fr(1, 2), Fr(9, 10)):
                    xx = q * j
                    val = (1 - q) * edk_formula(n, m, (), k)[0] + q * edk_formula(n, m, T, k)[0]
                    tests += 1; viol += rhs(xx) - val < 0
                    nonvac += thm_bound_num(n, m, xx, k) > 0
    RES["B2_rows"] = rows
    check("B2 P6.2 on large n (proof-route inequality vs D_k), structured+random+hill-climbed T, mixtures", viol == 0,
          dict(violations=viol, tests=tests, tests_with_positive_bound=nonvac, min_slack=float(minslack), sec=round(time.time() - t0, 1)))


def spv_game(n, m, x):
    """exact SPV optimum (collapsed, phase A uniform): matrix game over deterministic T with E|T| <= x."""
    N = n + m
    Ts = [T for j in range(0, min(m, n) + 1) for T in itertools.combinations(range(1, n + 1), j)]
    Ss = [frozenset(S) for k in range(0, min(m, n) + 1) for S in itertools.combinations(range(1, n + 1), k)]
    P = np.zeros((len(Ss), len(Ts)))
    for a, S in enumerate(Ss):
        k = len(S)
        for b_, T in enumerate(Ts):
            s = 0; val = None
            for t in T:
                if t in S:
                    M = sum(1 for e in S if e < t)
                    val = 1 + min(m - s - 1, N - t) * (m - M - 1) / (N - t)
                    break
                s += 1
            P[a, b_] = (m - s) * (m - k) / m if val is None else val
    nT = len(Ts)
    Aub = np.hstack([-P, np.full((len(Ss), 1), float(m))])
    Aub = np.vstack([Aub, np.r_[[len(T) for T in Ts], 0.0]])
    bub = np.r_[np.zeros(len(Ss)), x]
    res = linprog(np.r_[np.zeros(nT), -1.0], A_ub=Aub, b_ub=bub, A_eq=np.r_[np.ones(nT), 0.0].reshape(1, -1), b_eq=[1.0],
                  bounds=[(0, None)] * nT + [(None, None)], method="highs")
    return -res.fun


def na_lp(n, m, x, force_uniform=False):
    """supplementary: best policy whose behaviour after the first (non-advised) hit is NON-ADAPTIVE
    (any distribution over continuation sets, oblivious to later outcomes); trust mode arbitrary. Collapsed form."""
    var = {}
    nv = 0
    nodes = []
    for t in range(1, n + 1):
        for A in itertools.chain.from_iterable(itertools.combinations(range(1, t), j) for j in range(0, min(m, t - 1) + 1)):
            var[(t, A, 0)] = nv; nv += 1
            if len(A) < m:
                var[(t, A, 1)] = nv; nv += 1
                for j in range(t + 1, n + 1):
                    var[(t, A, "y", j)] = nv; nv += 1
            nodes.append((t, A))
    Re, Ce, Ve, be = [], [], [], []
    Ru, Cu, Vu, bu = [], [], [], []
    r = 0
    for (t, A) in nodes:
        Re.append(r); Ce.append(var[(t, A, 0)]); Ve.append(1.0)
        if (t, A, 1) in var:
            Re.append(r); Ce.append(var[(t, A, 1)]); Ve.append(1.0)
        if t == 1:
            be.append(1.0)
        else:
            if A and A[-1] == t - 1:
                pv = var[(t - 1, A[:-1], 1)]
            else:
                pv = var[(t - 1, A, 0)]
            Re.append(r); Ce.append(pv); Ve.append(-1.0); be.append(0.0)
        r += 1
    u = 0
    N = n + m
    for (t, A) in nodes:
        if (t, A, 1) not in var:
            continue
        a = var[(t, A, 1)]
        if force_uniform:                # y = pi * a : exactly the uniform fallback of Definition P6.A
            pi = min(1.0, (m - len(A) - 1) / (N - t))
            for j in range(t + 1, n + 1):
                Re += [r, r]; Ce += [var[(t, A, "y", j)], a]; Ve += [1.0, -pi]; be.append(0.0); r += 1
        for j in range(t + 1, n + 1):
            Ru += [u, u]; Cu += [var[(t, A, "y", j)], a]; Vu += [1.0, -1.0]; bu.append(0.0); u += 1
        if t < n:
            for j in range(t + 1, n + 1):
                Ru.append(u); Cu.append(var[(t, A, "y", j)]); Vu.append(1.0)
            Ru.append(u); Cu.append(a); Vu.append(-float(m - len(A) - 1)); bu.append(0.0); u += 1
    for k in range(0, min(m, n) + 1):
        ck = (m - k) / m
        for S in itertools.combinations(range(1, n + 1), k):
            Ss = set(S)
            for (t, A) in nodes:
                if (t, A, 1) not in var or Ss.intersection(A):
                    continue
                Ru.append(u); Cu.append(var[(t, A, 1)]); Vu.append(-((1.0 if t in Ss else 0.0) - ck))
                if t in Ss:
                    for j in range(t + 1, n + 1):
                        Ru.append(u); Cu.append(var[(t, A, "y", j)]); Vu.append(-((1.0 if j in Ss else 0.0) - ck))
            Ru.append(u); Cu.append(nv); Vu.append(float(m)); bu.append(float(m - k)); u += 1
    for (t, A) in nodes:
        if (t, A, 1) in var:
            Ru.append(u); Cu.append(var[(t, A, 1)]); Vu.append(1.0)
    bu.append(x); u += 1
    Aub = coo_matrix((Vu, (Ru, Cu)), shape=(u, nv + 1)).tocsr()
    Aeq = coo_matrix((Ve, (Re, Ce)), shape=(r, nv + 1)).tocsr()
    res = linprog(np.r_[np.zeros(nv), -1.0], A_ub=Aub, b_ub=np.array(bu), A_eq=Aeq, b_eq=np.array(be),
                  bounds=[(0, None)] * nv + [(None, None)], method="highs")
    if res.status != 0:
        raise RuntimeError(res.message)
    return -res.fun


def b3c():
    t0 = time.time()
    cells = [(4, 4), (5, 5), (6, 6), (7, 7), (4, 6), (6, 9), (3, 9), (5, 15), (6, 4)]
    if not FAST:
        cells += [(8, 8), (8, 12), (9, 6), (7, 21)]
    try:
        sys.path.insert(0, str(HERE / "code"))
        from p6_core import SPVLP          # authors' builder: used ONLY as the object being cross-examined
    except Exception as e:                 # pragma: no cover
        SPVLP = None
        print("authors' SPVLP not importable:", e)
    rows = []
    worst_na = 0.0
    for (n, m) in [(3, 3), (4, 4), (5, 5), (4, 6), (6, 4), (3, 9), (6, 6)]:
        for x in (0.5, 1, 2):
            worst_na = max(worst_na, abs(na_lp(n, m, x, force_uniform=True) - spv_game(n, m, x)))
    check("C0 validation: non-adaptive-fallback LP forced to uniform == SPV matrix game", worst_na <= 1e-8, dict(max_abs_diff=worst_na))
    v = dict(thm=0, order=0, authors=0)
    nonvac = 0
    worst_auth = 0.0
    for (n, m) in cells:
        N = n + m
        beta = m / N
        alp = SPVLP(n, m) if SPVLP else None
        for x in (0, 0.5, 1, 2, 3):
            if x >= (1 - beta) * m:
                continue
            g_spv = beta - spv_game(n, m, x)
            g_opt = beta - collapsed_lp(n, m, x)[0] if n <= 8 else None
            g_na = beta - na_lp(n, m, x) if n <= 8 else None
            ks = admissible(n, m)
            bnd = max((float(thm_bound_num(n, m, Fr(x).limit_denominator(100), k)) / m for k in ks), default=None)
            if bnd is not None:
                v["thm"] += g_spv < bnd - 1e-9
                nonvac += bnd > 0
            if g_opt is not None:
                v["order"] += not (g_opt <= g_na + 1e-8 <= g_spv + 2e-8)
            ga = None
            if alp is not None:
                ga = beta - alp.solve(float(x))[0]
                worst_auth = max(worst_auth, abs(ga - g_spv))
                v["authors"] += abs(ga - g_spv) > 1e-6
            rows.append(dict(n=n, m=m, x=x, g_opt=g_opt, g_nonadaptive_fallback=g_na, g_spv=g_spv, g_spv_authors=ga, p62_bound=bnd))
    RES["B3C_rows"] = rows
    check("B3 P6.2 bound <= own exact SPV optimum (matrix game)", v["thm"] == 0,
          dict(violations=v["thm"], cells=len(rows), cells_with_positive_bound=nonvac))
    check("B3 authors' SPVLP optimum == own SPV matrix-game optimum", v["authors"] == 0, dict(violations=v["authors"], max_abs_diff=worst_auth))
    check("C  g_opt <= g_nonadaptive-fallback <= g_SPV (sanity of class inclusion)", v["order"] == 0,
          dict(violations=v["order"], sec=round(time.time() - t0, 1)))


def d():
    bad = bad2 = 0
    mn = None
    for i in range(1, 2000):
        b = i / 2000
        s = brentq(lambda z: (1 - b) * z - math.log1p(z), b / (1 - b), 1e12)
        cs = math.log1p(s) / b
        lb = -math.log1p(-b)
        bad += not lb < cs
        mn = cs / lb if mn is None or cs / lb < mn else mn
        # analytic sufficient condition: h(s0) < 0 at s0 = beta ln(1/(1-beta))/(1-beta), i.e. (1-b)^(-b) < 1 + s0
        s0 = b * lb / (1 - b)
        bad2 += not (math.exp(b * lb) < 1 + s0)
    check("D ln(1/(1-beta)) < C*_beta on beta = k/2000", bad == 0, dict(violations=bad, min_ratio_Cstar_over_barrier=mn))
    check("D analytic sufficient inequality (1-b)^(-b) < 1 + b ln(1/(1-b))/(1-b)", bad2 == 0, dict(violations=bad2))


def e():
    """Sections 4-5 objects (authors' code is the object under test): sp_worst DP and window_lp."""
    t0 = time.time()
    try:
        sys.path.insert(0, str(HERE / "code"))
        from p6_large import sp_worst, window_lp
    except Exception as ex:               # pragma: no cover
        check("E authors' p6_large importable", False, str(ex)); return
    rng = random.Random(3)
    worst = 0.0
    for (n, m) in [(3, 3), (4, 5), (5, 5), (5, 8), (6, 6), (6, 9)]:
        N = n + m
        for rep in range(4):
            p = [rng.random() * rng.choice([0.2, 0.6, 1.0]) for _ in range(n)]
            best = None
            for k in range(0, n + 1):
                ck = (m - k) / m
                for S in itertools.combinations(range(1, n + 1), k):
                    # direct evaluation: independent probes, first hit at tau, then each later non-advised block w.p. pi
                    val, alive, M = m - k, 1.0, 0
                    for i in range(1, n + 1):
                        if i in S:
                            pi = min(1.0, (m - 1) / (N - i))
                            val += alive * p[i - 1] * ((1 - ck) + pi * ((k - M - 1) - (n - i) * ck))
                            alive *= 1 - p[i - 1]; M += 1
                        else:
                            val += alive * p[i - 1] * (-ck)
                    best = val if best is None or val < best else best
            worst = max(worst, abs(best / m - sp_worst(n, m, p)[0]))
    check("E authors' sp_worst DP == brute force over all S (random p, n<=6)", worst <= 1e-10, dict(max_abs_diff=worst))
    bad = cells = 0
    minratio = None
    for N in range(4, 9):
        for m in range(1, N):
            n = N - m
            if n < 2:
                continue
            for x in (0.5, 1, 2):
                if x >= n:
                    continue
                g = m / N - collapsed_lp(n, m, x)[0]
                L = window_lp(n, m, x)[0]
                bad += L > g + 1e-8; cells += 1
    check("E authors' window-LP lower bound L <= own exact gap (N<=8)", bad == 0, dict(violations=bad, cells=cells, sec=round(time.time() - t0, 1)))


def info():
    """smallest m (beta fixed, N = m/beta integer) at which the bound of Theorem P6.2 is positive."""
    tab = {}
    for (p, q) in [(3, 10), (1, 2), (3, 4)]:
        for x in (0, 1, 2, 3, 4):
            found = None
            for mult in itertools.chain(range(1, 400), range(400, 40000, 50)):
                m = p * mult; N = q * mult; n = N - m
                # f(k - beta n) is unimodal in k: scan a coarse grid around the continuous maximiser
                ks = admissible(n, m)
                if not ks:
                    continue
                cand = set(ks[:: max(1, len(ks) // 60)]) | {ks[0], ks[-1]}
                if any(thm_bound_num(n, m, x, k) > 0 for k in cand):
                    found = m; break
            tab[f"beta={p}/{q},x={x}"] = found
    RES["P62_first_m_with_positive_bound"] = tab
    print("INFO first m with positive P6.2 bound:", tab, flush=True)


def main():
    t0 = time.time()
    a1(); a2(); a3(); b1(); b2(); b3c(); d(); e(); info()
    RES["all_pass"] = not FAILS
    RES["fails"] = FAILS
    RES["sec"] = round(time.time() - t0, 1)
    OUT.write_text(json.dumps(RES, indent=1, default=str), encoding="utf-8")
    print("ALL_PASS", RES["all_pass"], RES["sec"], "s")


if __name__ == "__main__":
    main()
