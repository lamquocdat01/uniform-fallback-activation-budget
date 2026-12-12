# -*- coding: utf-8 -*-
"""p6d_checks.py -- P6D V1 small-size checks in exact rational arithmetic (declared in P6/PREREG_P6D_03.md section 2).

K1  Lemma P6D.0 (exact reduction): for every E with |E| = m, a probe set T and an adaptive continuation rule
    (random, history dependent) on blocks tau+1..n, then a uniform subset of A: beta m - E[Y] equals
    (k - beta n) + E[sum_{Act}(c - y_t)] + E[theta], theta = (s+1)c - 1 (detected), and (k - beta n) + |T| c (not).
    E[Y] is computed by brute force over every coin outcome and every uniform subset of A (Fraction).
K2  identity (A - w)(S - c|b|) = -L_A + |b|[delta|A-w| + (beta-c)(A-w)] and the bounds (a), (b) of Lemma P6D.1 on
    an exhaustive rational grid.
K3  uniform-fallback continuation has improvement I = 0 in (*) (exact), and the surrogate gain G_delta of a cell
    equals max_a(-L_a) for the three rates.
K4  negative control: dropping the threshold term (setting c = beta in (*)) breaks K1 on some instance.
Output: results/v4/p6d_checks.json
"""
from __future__ import annotations

import itertools
import json
import random
import time
from fractions import Fraction as Fr
from pathlib import Path

TOPIC = Path(__file__).resolve().parents[1]
OUT = TOPIC / "results" / "v4" / "p6d_checks.json"


def comb_subsets(pool, size):
    return list(itertools.combinations(pool, size))


def run_policy(N, m, E, T, rule):
    """Exact E[Y] and E[RHS of P6D.0] for: probes T (sorted, deterministic) in trust mode; after the first hit at tau
    an adaptive continuation on tau+1..n driven by `rule` (a function of the observed history returning an
    activation probability), budget m - s - 1; then a uniform subset of A with the remaining budget.
    Returns (beta m - E[Y], E[rhs]) as Fractions."""
    n = N - m
    beta = Fr(m, N)
    S = [t for t in E if t <= n]
    k = len(S)
    c = 1 - Fr(k, m)
    y = {t: (1 if t in E else 0) for t in range(1, N + 1)}
    A = list(range(n + 1, N + 1))
    # trust mode
    tau = None
    s = 0
    for t in sorted(T):
        if y[t]:
            tau = t
            break
        s += 1
    if tau is None:
        b = m - len(T)
        hitsA = Fr(0)
        subs = comb_subsets(A, b)
        for R in subs:
            hitsA += sum(y[a] for a in R)
        EY = hitsA / len(subs)
        rhs = (k - beta * n) + len(T) * c
        return beta * m - EY, rhs
    budget = m - s - 1
    # enumerate continuation coin paths (activation decisions) with exact probabilities
    tot_Y = Fr(0)
    tot_rhs = Fr(0)
    stack = [(tau + 1, Fr(1), [], [])]       # (next block, prob, activated list, observed history)
    leaves = []
    while stack:
        t, p, act, hist = stack.pop()
        if t > n or len(act) >= budget:
            leaves.append((p, act))
            continue
        q = rule(t, hist, len(act))
        if q > 0:
            stack.append((t + 1, p * q, act + [t], hist + [(t, y[t])]))
        if q < 1:
            stack.append((t + 1, p * (1 - q), act, hist))
    for p, act in leaves:
        rem = budget - len(act)
        subs = comb_subsets(A, rem)
        hitsA = sum(Fr(sum(y[a] for a in R)) for R in subs) / len(subs)
        Yv = 1 + sum(y[t] for t in act) + hitsA
        tot_Y += p * Yv
        tot_rhs += p * ((k - beta * n) + sum(c - y[t] for t in act) + (s + 1) * c - 1)
    return beta * m - tot_Y, tot_rhs


def rules():
    def r_follow(t, hist, na):              # activate w.p. 2/3 after a hit, 1/4 after a miss, 1/2 at start
        if not hist:
            return Fr(1, 2)
        return Fr(2, 3) if hist[-1][1] else Fr(1, 4)

    def r_density(t, hist, na):             # empirical density of observed blocks, clipped
        if not hist:
            return Fr(1, 3)
        d = Fr(sum(v for _, v in hist), len(hist))
        return min(Fr(1), max(Fr(0), d))

    def r_uniform(t, hist, na):
        return Fr(1, 2)
    return {"follow": r_follow, "density": r_density, "uniform": r_uniform}


def K1(rng):
    cells, bad, worst = 0, 0, Fr(0)
    RS = rules()
    for N in range(4, 8):
        for m in range(1, N):
            n = N - m
            blocks = list(range(1, N + 1))
            Es = comb_subsets(blocks, m)
            if len(Es) > 40:
                Es = rng.sample(Es, 40)
            for E in Es:
                for T in ([1], [1, max(1, n)], list(range(1, min(n, m) + 1))[:3]):
                    T = sorted(set(t for t in T if t <= n))
                    if len(T) > m:
                        continue
                    for name, rule in RS.items():
                        lhs, rhs = run_policy(N, m, set(E), T, rule)
                        cells += 1
                        d = abs(lhs - rhs)
                        worst = max(worst, d)
                        if d != 0:
                            bad += 1
    return dict(cells=cells, mismatches=bad, max_abs_diff=str(worst), ok=(bad == 0 and cells > 0))


def K2():
    vals = [Fr(i, 6) for i in range(7)]
    n_ok = n = 0
    for beta, c, delta, w in itertools.product([Fr(1, 2), Fr(2, 3), Fr(3, 4)], vals, [Fr(0), Fr(1, 12), Fr(1, 6), Fr(1, 3)], vals):
        for A in (Fr(0), w, Fr(1)):
            for bl in (1, 3):
                for S in range(bl + 1):
                    L = -(A - w) * (S - beta * bl) + delta * abs(A - w) * bl
                    lhs = (A - w) * (S - c * bl)
                    term = bl * (delta * abs(A - w) + (beta - c) * (A - w))
                    ok_id = (lhs == -L + term)
                    ok_a = term >= -max(abs(c - beta) - delta, 0) * bl * abs(A - w)
                    if c <= beta:
                        ok_b = term >= -max(beta - c - delta, 0) * w * bl * (1 if A == 0 else 0) - (0 if A in (0, 1) else max(abs(c - beta) - delta, 0) * bl * abs(A - w))
                    else:
                        ok_b = term >= -max(c - beta - delta, 0) * (1 - w) * bl * (1 if A == 1 else 0) - (0 if A in (0, 1) else max(abs(c - beta) - delta, 0) * bl * abs(A - w))
                    n += 1
                    n_ok += ok_id and ok_a and ok_b
    return dict(cases=n, ok_cases=n_ok, ok=(n == n_ok))


def K3(rng):
    n_ok = n = 0
    for _ in range(400):
        L = rng.randint(1, 12)
        yv = [rng.randint(0, 1) for _ in range(L)]
        beta = Fr(rng.choice([1, 2, 3]), 4) + Fr(1, 8)
        c = Fr(rng.randint(0, 8), 8)
        w = Fr(rng.randint(0, 8), 8)
        delta = Fr(rng.randint(0, 3), 8)
        # UF continuation: a_t = w  ->  I = 0
        I_uf = sum((w - w) * (v - c) for v in yv)
        Sx = sum(yv)
        G = max(Fr(0), (1 - w) * (Sx - (beta + delta) * L), w * ((beta - delta) * L - Sx))
        La = {a: -(a - w) * (Sx - beta * L) + delta * abs(a - w) * L for a in (Fr(0), w, Fr(1))}
        n += 1
        n_ok += (I_uf == 0) and (G == max(-v for v in La.values()))
    return dict(cases=n, ok_cases=n_ok, ok=(n == n_ok))


def K4(rng):
    """negative control: replace c by beta in the right-hand side of P6D.0 -> must fail somewhere."""
    RS = rules()
    found = None
    for N in range(4, 8):
        for m in range(1, N):
            n = N - m
            for E in comb_subsets(list(range(1, N + 1)), m):
                E = set(E)
                k = len([t for t in E if t <= n])
                if k == round(m * n / N):
                    continue
                lhs, rhs = run_policy(N, m, E, [1], RS["uniform"])
                # recompute rhs with c -> beta (only meaningful on the detected branch)
                if 1 in E and n >= 2:
                    alt = run_policy_wrong(N, m, E, RS["uniform"])   # detected at tau = 1, c replaced by beta
                    if alt != lhs:
                        found = dict(N=N, m=m, E=sorted(E), lhs=str(lhs), rhs_with_beta=str(alt))
                        return dict(found=found, ok=True)
    return dict(found=None, ok=False)


def run_policy_wrong(N, m, E, rule):
    n = N - m
    beta = Fr(m, N)
    S = [t for t in E if t <= n]
    k = len(S)
    y = {t: (1 if t in E else 0) for t in range(1, N + 1)}
    tau, s = 1, 0
    budget = m - 1
    tot = Fr(0)
    stack = [(tau + 1, Fr(1), [])]
    while stack:
        t, p, act = stack.pop()
        if t > n or len(act) >= budget:
            tot += p * ((k - beta * n) + sum(beta - y[u] for u in act) + (s + 1) * beta - 1)
            continue
        q = rule(t, [], len(act))
        stack.append((t + 1, p * q, act + [t]))
        stack.append((t + 1, p * (1 - q), act))
    return tot


def main():
    t0 = time.time()
    rng = random.Random(20261203)
    res = dict(script="code/p6d_checks.py", K1=K1(rng), K2=K2(), K3=K3(rng), K4=K4(rng))
    res["all_pass"] = all(res[k]["ok"] for k in ("K1", "K2", "K3", "K4"))
    res["sec"] = round(time.time() - t0, 1)
    OUT.write_text(json.dumps(res, indent=1), encoding="utf-8")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
