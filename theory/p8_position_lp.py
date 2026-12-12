# -*- coding: utf-8 -*-
"""p8_position_lp.py -- P8 (03-12-2026): exact value of rho(N, m, x; A) on the canonical family for an ARBITRARY
position of the advised set A (full game on all N blocks, no collapse), with a rational certificate.
Written for the footnote "advice last is not always the worst position" (PROMPT_03_P8, addition of 14:00); it does
not import any code of the independent checker (P6/pc_independent_P6D.py).

Game (Definition def:canon, Assumption F, hard budget m): blocks 1..N in time order; at block t the policy activates
or skips as a function of the outcomes of its past activations (hit / miss); at most m activations on every path.
Event sets E, |E| = m. Coverage = hits/m. rho(N,m,x;A) = max_G min_E E[hits(E)]/m subject to E[hits(A)] >= m - x.

Float step: sequence-form LP (realisation weights of (history, action)), HiGHS.
Certificate (exact, Fractions):
  lower bound: behavioural strategy read off the float plan, rationalised (limit_denominator), mixed with "activate
    exactly A" if needed to make the consistency constraint hold exactly; exact value min_E E[hits(E)]/m.
  upper bound: dual mixture nu over E (from the LP duals, rationalised, renormalised) and multiplier mu >= 0 of the
    consistency row: for every feasible G, min_E hits_E <= sum nu_E hits_E + mu (hits_A - (m - x)), whose maximum
    over ALL policies is an exact best response (backward induction over histories, perfect recall).
  lo == hi  =>  the value is exact.
Usage: python code/p8_position_lp.py   (N = 8, m = 6, x = 1; A first = {1..6}, A last = {3..8})
Output: results/v4/p8_position_lp.json
"""
from __future__ import annotations

import itertools
import json
import time
from fractions import Fraction as Fr
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

TOPIC = Path(__file__).resolve().parents[1]
OUT = TOPIC / "results" / "v4" / "p8_position_lp.json"
SKIP, MISS, HIT = 0, 1, 2


def histories(N, m):
    """all histories (tuples of outcomes of blocks 1..t-1) reachable with at most m activations, t = 1..N."""
    H = [[()]]
    for t in range(1, N):
        nxt = []
        for h in H[-1]:
            na = sum(1 for o in h if o != SKIP)
            nxt.append(h + (SKIP,))
            if na < m:
                nxt.append(h + (MISS,))
                nxt.append(h + (HIT,))
        H.append(nxt)
    return H                       # H[t-1] = histories at block t


def consistent(h, E):
    return all(o == SKIP or ((o == HIT) == ((j + 1) in E)) for j, o in enumerate(h))


def solve_float(N, m, A, x):
    H = histories(N, m)
    Es = [frozenset(c) for c in itertools.combinations(range(1, N + 1), m)]
    idx = {}
    for t, hs in enumerate(H, 1):
        for h in hs:
            na = sum(1 for o in h if o != SKIP)
            idx[(h, 0)] = len(idx)
            if na < m:
                idx[(h, 1)] = len(idx)
    nv = len(idx) + 1                                    # last variable: z
    rows, cols, vals, beq = [], [], [], []
    r = 0
    # root: y(root,0) + y(root,1) = 1
    for a in (0, 1):
        if ((), a) in idx:
            rows.append(r); cols.append(idx[((), a)]); vals.append(1.0)
    beq.append(1.0); r += 1
    for t in range(2, N + 1):
        for h in H[t - 1]:
            parent, o = h[:-1], h[-1]
            for a in (0, 1):
                if (h, a) in idx:
                    rows.append(r); cols.append(idx[(h, a)]); vals.append(1.0)
            rows.append(r); cols.append(idx[(parent, 0 if o == SKIP else 1)]); vals.append(-1.0)
            beq.append(0.0); r += 1
    Aeq = coo_matrix((vals, (rows, cols)), shape=(r, nv)).tocsr()

    def hits_row(E):
        v = np.zeros(nv)
        for t, hs in enumerate(H, 1):
            if t not in E:
                continue
            for h in hs:
                if (h, 1) in idx and consistent(h, E):
                    v[idx[(h, 1)]] += 1.0
        return v
    rows_ub, b_ub = [], []
    for E in Es:                                         # m z - hits(E) <= 0
        v = -hits_row(E); v[-1] = m
        rows_ub.append(v); b_ub.append(0.0)
    vA = -hits_row(frozenset(A))                         # -(hits(A)) <= -(m - x)
    rows_ub.append(vA); b_ub.append(-(m - x))
    c = np.zeros(nv); c[-1] = -1.0
    res = linprog(c, A_ub=np.array(rows_ub), b_ub=b_ub, A_eq=Aeq, b_eq=beq,
                  bounds=[(0, None)] * (nv - 1) + [(None, None)], method="highs")
    assert res.status == 0, res.message
    duals = -res.ineqlin.marginals                       # >= 0
    return dict(H=H, idx=idx, Es=Es, y=res.x, z=res.x[-1], nu=duals[:-1], mu=duals[-1])


def exact_hits(N, m, beh, E):
    """exact E[hits(E)] of the behavioural strategy beh[(h)] = P(activate | h)."""
    tot = Fr(0)
    stack = [((), Fr(1))]
    while stack:
        h, p = stack.pop()
        t = len(h) + 1
        if t > N or p == 0:
            continue
        q = beh.get(h, Fr(0))
        if q < 1:
            stack.append((h + (SKIP,), p * (1 - q)))
        if q > 0:
            if t in E:
                tot += p * q
                stack.append((h + (HIT,), p * q))
            else:
                stack.append((h + (MISS,), p * q))
    return tot


def best_response(N, m, weight):
    """max over all policies of sum_E weight[E] * hits(E) (exact), weight: dict frozenset -> Fraction >= 0."""
    Es = tuple(sorted(weight, key=lambda e: tuple(sorted(e))))

    @lru_cache(maxsize=None)
    def V(t, cons, b):
        if t > N or not cons:
            return Fr(0)
        skip = V(t + 1, cons, b)
        if b == 0:
            return skip
        inE = tuple(E for E in cons if t in E)
        outE = tuple(E for E in cons if t not in E)
        act = sum((weight[E] for E in inE), Fr(0)) + V(t + 1, inE, b - 1) + V(t + 1, outE, b - 1)
        return max(skip, act)
    return V(1, Es, m)


def certify(N, m, A, x, den=1000):
    t0 = time.time()
    fl = solve_float(N, m, A, x)
    H, idx, Es = fl["H"], fl["idx"], fl["Es"]
    A = frozenset(A)
    # ---- primal: behavioural strategy
    beh = {}
    for hs in H:
        for h in hs:
            if (h, 1) not in idx:
                continue
            y1 = fl["y"][idx[(h, 1)]]
            y0 = fl["y"][idx[(h, 0)]]
            tot = y0 + y1
            beh[h] = Fr(y1 / tot).limit_denominator(den) if tot > 1e-12 else Fr(0)
            beh[h] = min(Fr(1), max(Fr(0), beh[h]))
    hA = exact_hits(N, m, beh, A)
    lam = Fr(0)
    if hA < m - x:                                       # mix with "activate exactly A" (hits(A) = m)
        lam = (Fr(m - x) - hA) / (m - hA)
    vals = {E: (1 - lam) * exact_hits(N, m, beh, E) + lam * len(E & A) for E in Es}
    lo = min(vals.values()) / m
    cons_ok = (1 - lam) * hA + lam * m >= m - x
    # ---- dual
    # LP duals: stationarity in z gives m * sum(nu) = 1; rescale both nu and mu by 1/sum(nu) so that the weights
    # of the Lagrangian sum_E nu_E hits_E + mu (hits_A - (m - x)) have sum_E nu_E = 1
    nu = np.maximum(fl["nu"], 0)
    snu = nu.sum()
    nu = nu / snu
    nuF = [Fr(float(v)).limit_denominator(den) for v in nu]
    s = sum(nuF)
    nuF = [v / s for v in nuF]
    mu = Fr(float(max(fl["mu"], 0) / snu)).limit_denominator(den)
    weight = {E: v for E, v in zip(Es, nuF)}
    weight[A] = weight.get(A, Fr(0)) + mu
    hi = (best_response(N, m, weight) - mu * (m - x)) / m
    return dict(A=sorted(A), float_value=float(fl["z"]), lo=str(lo), hi=str(hi), lo_float=float(lo),
                hi_float=float(hi), exact=lo == hi, consistency_ok=bool(cons_ok), mix_lambda=str(lam),
                n_histories=sum(len(h) for h in H), sec=round(time.time() - t0, 1), _lo=lo, _hi=hi)


def main():
    N, m, x = 8, 6, 1
    out = dict(script="code/p8_position_lp.py", N=N, m=m, x=x)
    res = {}
    for name, A in (("first", range(1, m + 1)), ("last", range(N - m + 1, N + 1))):
        res[name] = certify(N, m, A, x)
        print(name, {k: v for k, v in res[name].items() if not k.startswith("_")}, flush=True)
    out["first"] = {k: v for k, v in res["first"].items() if not k.startswith("_")}
    out["last"] = {k: v for k, v in res["last"].items() if not k.startswith("_")}
    out["first_below_last_certified"] = bool(res["first"]["_hi"] < res["last"]["_lo"])
    out["difference_last_minus_first"] = str(res["last"]["_lo"] - res["first"]["_hi"])
    OUT.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps({k: out[k] for k in ("first_below_last_certified", "difference_last_minus_first")}))


if __name__ == "__main__":
    main()
