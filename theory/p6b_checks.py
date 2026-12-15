# -*- coding: utf-8 -*-
"""p6b_checks.py -- machine checks for phase P6B (step 2; revised in P7 after the independent proof check).

K1  Lemma P6B.0 (reduction to the linear loss), exact (Fraction), by full enumeration: every event set E (|E| = m),
    fallback hits computed by ENUMERATING the uniform b-subsets (not by the formula bR/Q0); checks
    L - 1 <= beta m - E[Y | T] <= L + |T| per (E, T).
    K1a: probe sets T of stratified one-per-stratum laws (as in P6B).
    K1b (P7): EVERY deterministic probe set T subset of [n] with |T| <= min(m, 3), the empty set included; the
    inequality holds per (E, T), so this covers every probe law supported on such sets (non-stratified, |T| = 0);
    also checks c(G_T; A) = 1 - |T|/m on E = A for every T.
K2  Proposition P6B.2 (constant-weight game): the recursion value beta(1-beta)a0 + l1 T_r^(J)(0) equals a brute-force
    maximisation over front-loaded per-stratum densities (grid) within grid error; random non-front-loaded
    arrangements never exceed it; for r > r_A the value does not decay with J (plateau), for r < r_A it decays.
    Criterion change (recorded after the independent proof check): the first run (02-12-2026 19:21) used 'value grows beyond r_A'
    and FAILED; Prop P6B.2(c) asserts a positive lower bound (plateau), not growth, so the criterion was changed to
    'no decay for r > r_A, decay for r < r_A' before the second run. Both runs were recorded.
K3  Theorem P6B.1 certificates: re-run every exact (Fraction) certificate of results/v4/p6b_cert.json with the
    AUTHOR'S code and require 'closed' with the same I. This is a reproduction, not an independent check; the
    independent reimplementation is P6/pc_independent_P6B.py part A.
K4  Lemma P6B.4 (deep tail), spot check: exact one-step value with the true pay (fine c-grid, double precision) for
    b_i = beta*delta + kappa*l_i is <= beta*delta + l_{i+1}(T_r(kappa) + pi_{i+1}).
K5  (P7, replaces the P6B version, which was nearly vacuous: bound 2.5-3.8x the exact value at n <= 14)
    Lemma P6B.3 + P6B.0 end to end at moderate n, WITH CONTENT: the exact max_S E_T L(S,T) of SS_J(r) on the actual
    integer strata (dynamic programme over (events before t, events so far in the stratum), double precision; the
    constraint |S| <= min(m, n) is dropped when n > m, which can only increase the left side) must be
    <= n * sup b_1(.; alpha^(n), beta/n) (knot recursion) in every case, and the ratio exact/bound must be >= 0.70
    in every case (an error by a factor > 1.43 in the relaxation would be detected). Cases as in
    pc_independent_P6B.py part A2 (n = 200..480); the DP and the recursion are written here, not imported.
    The P6B small-n enumeration (n <= 14) is kept as K5b.
Output: results/v4/p6b_checks.json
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

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p6b_cert  # noqa: E402

TOPIC = Path(__file__).resolve().parents[1]
OUT = TOPIC / "results" / "v4" / "p6b_checks.json"
R = dict(script="code/p6b_checks.py", checks=[])


def check(name, ok, info):
    R["checks"].append(dict(name=name, ok=bool(ok), info=info))
    print(("PASS " if ok else "FAIL ") + name, info, flush=True)


def strata_of(n, bounds):
    """bounds = [A_0, ..., A_J] (1-based block indices, A_J = n+1); stratum j = A_{j-1} .. A_j - 1."""
    return [list(range(bounds[j - 1], bounds[j])) for j in range(1, len(bounds))]


# ---------------------------------------------------------------- K1
def k1():
    t0 = time.time()
    tests = viol = 0
    for N in range(3, 9):
        for m in range(1, N):
            n = N - m
            beta = Fr(m, N)
            A = list(range(n + 1, N + 1))
            for J in range(1, min(n, m, 3) + 1):          # |T| = J <= m (budget)
                # a few stratifications of [1, n] into J consecutive non-empty strata, first stratum may start > 1
                for start in range(1, n - J + 2):
                    cuts_all = list(itertools.combinations(range(start + 1, n + 1), J - 1))
                    for cuts in cuts_all[:3]:
                        bounds = [start] + list(cuts) + [n + 1]
                        st = strata_of(n, bounds)
                        Ts = list(itertools.product(*st))
                        pT = Fr(1, len(Ts))
                        for E in itertools.combinations(range(1, N + 1), m):
                            Es = set(E)
                            S = [i for i in E if i <= n]
                            k = len(S)
                            for T in Ts:
                                hits = [t for t in T if t in Es]
                                if hits:
                                    tau = min(hits)
                                    s = sum(1 for t in T if t < tau)
                                    b = m - s - 1
                                    rest = list(range(tau + 1, N + 1))
                                    subs = list(itertools.combinations(rest, b)) if b <= len(rest) else [tuple(rest)]
                                    ey = 1 + Fr(sum(sum(1 for q in sub if q in Es) for sub in subs), len(subs))
                                    M = sum(1 for i in S if i < tau)
                                    Lv = Fr(m, N - tau) * (M - beta * tau)
                                else:
                                    a = len(T)
                                    subs = list(itertools.combinations(A, m - a))
                                    ey = Fr(sum(sum(1 for q in sub if q in Es) for sub in subs), len(subs))
                                    Lv = k - beta * n
                                g = beta * m - ey
                                tests += 1
                                if not (Lv - 1 <= g <= Lv + len(T)):
                                    viol += 1
    check("K1a Lemma P6B.0: L-1 <= beta m - E[Y|T] <= L+|T| (exact, all E, stratified T, enumerated fallback), N<=8",
          viol == 0 and tests > 0, dict(tests=tests, violations=viol, sec=round(time.time() - t0, 1)))


def k1b():
    """every deterministic T subset of [n], |T| <= min(m, 3), empty set included (P7, after the independent proof check)."""
    t0 = time.time()
    tests = viol = cviol = 0
    for N in range(2, 9):
        for m in range(1, N):
            n = N - m
            beta = Fr(m, N)
            A = list(range(n + 1, N + 1))
            for size in range(0, min(m, n, 3) + 1):
                for T in itertools.combinations(range(1, n + 1), size):
                    for E in itertools.combinations(range(1, N + 1), m):
                        Es = set(E)
                        S = [i for i in E if i <= n]
                        k = len(S)
                        hits = [t for t in T if t in Es]
                        if hits:
                            tau = min(hits)
                            s_ = sum(1 for t in T if t < tau)
                            b = m - s_ - 1
                            rest = list(range(tau + 1, N + 1))
                            subs = list(itertools.combinations(rest, b)) if b <= len(rest) else [tuple(rest)]
                            ey = 1 + Fr(sum(sum(1 for q in sub if q in Es) for sub in subs), len(subs))
                            M = sum(1 for i in S if i < tau)
                            Lv = Fr(m, N - tau) * (M - beta * tau)
                        else:
                            subs = list(itertools.combinations(A, m - len(T)))
                            ey = Fr(sum(sum(1 for q in sub if q in Es) for sub in subs), len(subs))
                            Lv = k - beta * n
                            if Es == set(A) and ey != m - len(T):
                                cviol += 1
                        tests += 1
                        if not (Lv - 1 <= beta * m - ey <= Lv + len(T)):
                            viol += 1
    check("K1b Lemma P6B.0 for EVERY deterministic T (|T|<=min(m,3), empty set included) and c(G_T;A)=1-|T|/m, N<=8",
          viol == 0 and cviol == 0 and tests > 0,
          dict(tests=tests, violations=viol, consistency_violations=cviol, sec=round(time.time() - t0, 1)))


# ---------------------------------------------------------------- K2
def T_r(k, beta, r):
    e = min(1.0, max(0.0, r * k / (beta * (1 + beta))))
    return max(beta * (1 - beta) / 2 - beta * (1 + beta) * ee * ee / 2 + r * ee * k for ee in (0.0, 1.0, e))


def cw_value(beta, r, J):
    k = 0.0
    for _ in range(J):
        k = T_r(k, beta, r)
    a0 = r ** (-J)
    return beta * (1 - beta) * a0 + (r - 1) * a0 * k


def cw_eval(beta, r, J, D0, plan, rng=None, nsub=0):
    """exact constant-weight loss of a plan: per stratum density d_j; front-loaded (rng None) or random cells."""
    a = r ** (-J)
    G, D, tot = 1.0, D0, 0.0
    for d in plan:
        ell = a * (r - 1)
        c = d * ell
        if rng is None:
            det = beta * (c * D + (1 - beta) * c * c / 2) / ell
        else:                                   # S_j = random union of nsub cells with total measure c
            cells = np.zeros(nsub); kk = int(round(d * nsub)); cells[rng.choice(nsub, kk, replace=False)] = 1
            h = ell / nsub; det = 0.0; seen = 0.0
            for q in range(nsub):
                if cells[q]:
                    y0 = q * h
                    det += beta * (h * (D + seen - beta * y0) + (1 - beta) * h * h / 2) / ell
                    seen += h
            c = kk * h
        tot += G * det
        G *= 1 - c / ell
        D = D + c - beta * ell
        a *= r
    return tot + G * beta * D


def k2():
    t0 = time.time()
    rng = np.random.default_rng(1)
    worst_gap = 0.0; viol_rand = 0; rows = []
    for beta in (0.3, 0.5, 0.75):
        rA = math.sqrt((1 + beta) / (1 - beta))
        for r in (0.9 * rA, rA * 0.99):
            J = 3
            exact = cw_value(beta, r, J)
            # brute force over front-loaded plans on a grid (D0 at its max, the optimum by (a))
            grid = np.linspace(0, 1, 41)
            best = -1e9
            for plan in itertools.product(grid, repeat=J):
                v = cw_eval(beta, r, J, (1 - beta) * r ** (-J), plan)
                best = max(best, v)
            worst_gap = max(worst_gap, (exact - best) / exact)
            for _ in range(300):
                plan = rng.random(J)
                v = cw_eval(beta, r, J, (1 - beta) * r ** (-J), plan, rng=rng, nsub=40)
                viol_rand += v > exact + 1e-12
            rows.append(dict(beta=beta, r=r, recursion=exact, brute=best))
    # growth beyond r_A
    # Prop P6B.2(c): for r > r_A the value does not decay with J (plateau); for r < r_A it decays like r^-J
    grow = all(cw_value(b, 1.1 * math.sqrt((1 + b) / (1 - b)), 60) >= 0.5 * cw_value(b, 1.1 * math.sqrt((1 + b) / (1 - b)), 20)
               and cw_value(b, 0.95 * math.sqrt((1 + b) / (1 - b)), 60) <= 1e-3 * cw_value(b, 0.95 * math.sqrt((1 + b) / (1 - b)), 20)
               for b in (0.3, 0.5, 0.75))
    check("K2 Prop P6B.2: recursion = brute force (front-loaded grid), random arrangements <= recursion, no decay for r>r_A, decay for r<r_A",
          worst_gap < 0.01 and viol_rand == 0 and grow,
          dict(max_rel_gap_recursion_minus_grid=worst_gap, random_violations=viol_rand, plateau_beyond_rA_decay_below=grow,
               criterion_note=("criterion changed after the first run (02-12-2026 19:21) failed under 'growth_beyond_rA'; "
                               "Prop P6B.2(c) asserts a plateau (positive lower bound), not growth"),
               rows=rows, sec=round(time.time() - t0, 1)))


# ---------------------------------------------------------------- K3
def k3():
    t0 = time.time()
    data = json.loads((TOPIC / "results" / "v4" / "p6b_cert.json").read_text(encoding="utf-8"))
    rows = []; bad = 0
    for e in data.get("exact", []):
        res = p6b_cert.certify(Fr(e["beta"]), Fr(e["r"]), K=e["K"], I_max=1000, exact=True)
        ok = res["closed"] and res["I"] == e.get("I")
        bad += not ok
        rA = math.sqrt((1 + float(Fr(e["beta"]))) / (1 - float(Fr(e["beta"]))))
        rows.append(dict(beta=e["beta"], r=e["r"], r_over_rA=float(Fr(e["r"])) / rA, I=res.get("I"),
                         kappa_I=res.get("kappa_I"), kappahat=res.get("kappahat"), C_bound=res.get("C_bound"),
                         exponent=math.log(float(Fr(e["r"]))), artanh=math.atanh(float(Fr(e["beta"]))), ok=ok))
    R["K3_rows"] = rows
    check("K3 Theorem P6B.1 certificates re-run exactly with the author's code (reproduction; independent: pc_independent_P6B.py A)",
          bad == 0 and len(rows) > 0,
          dict(certificates=len(rows), failed=bad, sec=round(time.time() - t0, 1)))


# ---------------------------------------------------------------- K4
def pay_int(D, c, beta, wl, wb):
    cb = 1 - beta

    def Q(z):
        return wb * z * z / 2 if z >= 0 else wl * z * z / 2
    return (Q(D + cb * c) - Q(D)) / cb


def k4():
    t0 = time.time()
    rng = random.Random(7)
    tests = viol = 0; worst = -1e9
    for _ in range(4000):
        beta = rng.choice([0.2, 0.3, 0.5, 0.6, 0.75, 0.9])
        rA = math.sqrt((1 + beta) / (1 - beta))
        r = 1 + (rA - 1) * rng.uniform(0.3, 0.999)
        i = rng.randint(1, 30)
        kh = beta * (1 + beta) / r ** 2
        kappa = rng.uniform(0, kh)
        a_end = r ** (-i); a = a_end / r; ell = a * (r - 1)
        wl = beta / (1 - (1 - beta) * a); wb = beta / (1 - (1 - beta) * a_end)
        D = a * rng.uniform(-beta, 1 - beta)
        best = -1e18
        for c in np.linspace(0, ell, 801):
            Dn = D + c - beta * ell
            v = pay_int(D, c, beta, wl, wb) / ell + (1 - c / ell) * (beta * Dn + kappa * (r * ell))
            best = max(best, v)
        pi = (1 - beta) ** 2 * r ** (1 - i) / (r - 1)
        bound = beta * D + ell * (T_r(kappa, beta, r) + pi)
        tests += 1
        worst = max(worst, (best - bound) / ell)
        viol += best > bound + 1e-12 * ell
    check("K4 Lemma P6B.4 one-step deep-tail inequality (random beta, r<r_A, i, kappa<=kappahat, D)",
          viol == 0, dict(tests=tests, violations=viol, max_normalised_excess=worst, sec=round(time.time() - t0, 1)))


# ---------------------------------------------------------------- K5
def exact_max_EL(n, m, bounds):
    """exact max over S subset of [n] of E_T L(S,T), T one uniform block per stratum (Fraction)."""
    N = n + m; beta = Fr(m, N)
    st = strata_of(n, bounds)
    best = None
    for mask in range(1 << n):
        S = [i + 1 for i in range(n) if mask >> i & 1]
        if len(S) > min(m, n):
            continue
        Sset = set(S)
        # per stratum: positions in S (sorted); detection in stratum j at the first probe hit
        G = Fr(1); tot = Fr(0)
        for blk in st:
            hit = [t for t in blk if t in Sset]
            for t in hit:
                M = sum(1 for q in S if q < t)
                tot += G * Fr(1, len(blk)) * Fr(m, N - t) * (M - beta * t)
            G *= 1 - Fr(len(hit), len(blk))
        tot += G * (len(S) - beta * n)
        best = tot if best is None or tot > best else best
    return best


def knot_bound(n, m, bounds, K=33):
    """n * sup b_1 by the knot recursion (float) on the actual integer strata (normalised by n)."""
    N = n + m; beta = m / N
    alpha = [b / n for b in bounds]                  # alpha_j = A_j / n (A_J = n + 1)
    J = len(bounds) - 1
    w = lambda u: beta / (1 - (1 - beta) * u)
    # terminal at alpha_J: b(delta) = delta + beta/n, range [-beta*alpha_J, (1-beta)*alpha_J]
    lo, hi = -beta * alpha[J], (1 - beta) * alpha[J]
    xs = np.linspace(lo, hi, K); vs = xs + beta / n
    for j in range(J, 0, -1):
        a0, a1 = alpha[j - 1], alpha[j]
        ell = a1 - a0
        wl, wb = w(a0), w(a1)
        lo, hi = -beta * a0, (1 - beta) * a0
        nx = np.linspace(lo, hi, K); nv = np.empty(K)
        for k, D in enumerate(nx):
            best = -1e18
            for c in np.linspace(0, ell, 4001):
                det = pay_int(D, c, beta, wl, wb) / ell
                Dn = D + c - beta * ell
                best = max(best, det + (1 - c / ell) * np.interp(Dn, xs, vs))
            nv[k] = best + 1e-9                     # grid in c under-estimates the max; small safety margin
        xs, vs = nx, nv
    return n * float(vs.max())


def k5b():
    t0 = time.time()
    rows = []; viol = 0
    for (n, m, bounds) in [(8, 8, [2, 4, 9]), (10, 10, [3, 6, 11]), (12, 6, [2, 4, 8, 13]), (12, 18, [3, 6, 13]),
                           (14, 14, [2, 4, 8, 15]), (14, 7, [4, 8, 15])]:
        ex = exact_max_EL(n, m, bounds)
        ub = knot_bound(n, m, bounds)
        ok = float(ex) <= ub + 1e-9
        viol += not ok
        rows.append(dict(n=n, m=m, bounds=bounds, exact_maxEL=float(ex), relaxation_bound=ub, ok=ok))
    R["K5b_rows"] = rows
    check("K5b Lemma P6B.3 relaxation >= exact max_S E L (enumeration of all S, n<=14; no content test)", viol == 0,
          dict(cases=len(rows), violations=viol,
               ratio_exact_over_bound=[round(rw["exact_maxEL"] / rw["relaxation_bound"], 3) for rw in rows],
               sec=round(time.time() - t0, 1)))


def ss_bounds_int(n, r, J):
    """A_0..A_J of the stratified-probing certificate: A_j = ceil(n r^(j-J)) (exact rational ceiling), A_J = n + 1."""
    r = Fr(r)
    out = []
    for j in range(J):
        v = n * r ** (j - J)
        out.append(-((-v.numerator) // v.denominator))
    return out + [n + 1]


def dp_max_EL(n, m, bounds):
    """max over S subset of [n] of E_T L(S,T), one uniform probe per stratum (double precision DP).
    G[M, c]: best value from block t onwards, M = |S cap [1,t)|, c = |S cap stratum cap [A_{j-1}, t)|.
    The constraint |S| <= min(m, n) is not imposed (only matters when n > m; dropping it can only increase the max)."""
    N = n + m
    beta = m / N
    J = len(bounds) - 1
    NEG = -1e300
    V = np.array([M - beta * n for M in range(n + 1)], dtype=float)   # after the last stratum: L = k - beta n
    for j in range(J, 0, -1):
        a0, a1 = bounds[j - 1], bounds[j]
        ell = a1 - a0
        cs = np.arange(ell + 1, dtype=float)
        G = (1.0 - cs / ell)[None, :] * V[:, None]                  # value at the end of stratum j
        Ms = np.arange(n + 1, dtype=float)
        for t in range(a1 - 1, a0 - 1, -1):
            det = (m / (N - t)) * (Ms - beta * t) / ell              # probe lands on t (prob 1/ell), t in S
            take = np.full_like(G, NEG)
            take[:-1, :-1] = det[:-1, None] + G[1:, 1:]
            G = np.maximum(G, take)
        V = G[:, 0].copy()
    return float(V[: bounds[0]].max())                               # M_0 = |S cap [1, A_0)| <= A_0 - 1


def knot_bound_fine(n, m, bounds, K=129, Gc=4001):
    """n * sup b_1(.; alpha^(n), beta/n) of Lemma P6B.3 (float knot recursion, dense c-grid)."""
    N = n + m
    beta = m / N
    alpha = [b / n for b in bounds]
    J = len(bounds) - 1
    w = lambda u: beta / (1 - (1 - beta) * u)
    xs = np.linspace(-beta * alpha[J], (1 - beta) * alpha[J], K)
    vs = xs + beta / n
    gam = np.linspace(0.0, 1.0, Gc)
    for j in range(J, 0, -1):
        a0, a1 = alpha[j - 1], alpha[j]
        ell = a1 - a0
        wl, wb = w(a0), w(a1)
        Q = lambda z: np.where(z >= 0, wb, wl) * z * z / 2
        nx = np.linspace(-beta * a0, (1 - beta) * a0, K)
        D = nx[:, None]
        c = gam[None, :] * ell
        val = ((Q(D + (1 - beta) * c) - Q(D)) / ((1 - beta) * ell)
               + (1 - gam[None, :]) * np.interp(D + c - beta * ell, xs, vs))
        xs, vs = nx, val.max(axis=1) + 1e-12
    return n * float(vs.max())


def k5():
    """P7: end-to-end content check at moderate n (after the independent proof check)."""
    t0 = time.time()
    rows = []; viol = 0; low = 0
    cases = [(480, 480, "69/40", [1, 2, 3, 4, 5]), (240, 240, "69/40", [1, 2, 3, 4]),
             (200, 600, "529/200", [1, 2, 3]), (300, 450, "1999/1000", [1, 2, 3, 4]),
             (350, 150, "53/40", [1, 2, 4, 6])]
    for n, m, rr, Js in cases:
        for J in Js:
            bd = ss_bounds_int(n, rr, J)
            if bd[0] < 1 or any(bd[i] >= bd[i + 1] for i in range(J)):
                continue
            ex = dp_max_EL(n, m, bd)
            ub = knot_bound_fine(n, m, bd)
            ok = ex <= ub * (1 + 1e-6) + 1e-9
            ratio = ex / ub
            viol += not ok
            low += ratio < 0.70
            rows.append(dict(n=n, m=m, r=rr, J=J, bounds=bd, exact_maxEL=ex, relaxation_bound=ub,
                             ratio=ratio, ok=bool(ok), size_constraint_dropped=bool(n > m)))
    R["K5_rows"] = rows
    rs = [rw["ratio"] for rw in rows]
    check("K5 Lemma P6B.3+P6B.0 end to end with content: exact max_S E L <= relaxation and ratio >= 0.70, n=200..480",
          viol == 0 and low == 0 and len(rows) > 0,
          dict(cases=len(rows), violations=viol, ratio_below_0_70=low, ratio_min=min(rs), ratio_max=max(rs),
               sec=round(time.time() - t0, 1)))


def main():
    t0 = time.time()
    k1(); k1b(); k2(); k3(); k4(); k5b(); k5()
    R["all_pass"] = all(c["ok"] for c in R["checks"])
    R["elapsed_sec"] = round(time.time() - t0, 1)
    OUT.write_text(json.dumps(R, indent=1, default=str), encoding="utf-8")
    print("all_pass", R["all_pass"], R["elapsed_sec"], "s")


if __name__ == "__main__":
    main()
