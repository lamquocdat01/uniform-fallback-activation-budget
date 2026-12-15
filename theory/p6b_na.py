# -*- coding: utf-8 -*-
"""p6b_na.py -- P6B, step 3 (L1): the intermediate class NA next to the optimum and SPV, on the exact cells.

NA = policies whose behaviour after the first hit at a non-advised block is NON-ADAPTIVE (any distribution over
continuation sets of the remaining non-advised blocks, oblivious to later outcomes; the advised phase is collapsed by
Lemma P6.1); trust-mode probing arbitrary. SPV (uniform fallback) is the special case "continuation marginals =
uniform"; so g_opt <= g_NA <= g_SPV.
LP: `na_lp` of P6/pc_independent_P6A.py (independent checker of P6A), ported here with its matrices exposed so that
small cells get a RATIONAL certificate lo <= rho_NA <= hi:
  hi: exact weak-duality bound from the rounded HiGHS duals (t's reduced cost forced to 0 by normalising the S-row
      multipliers; every other variable is a realisation weight in [0,1], so positive reduced costs are charged x1);
  lo: exact robustness of the rounded behavioural policy (activation probability per trust node, continuation
      marginals clipped to [0,1] and to the budget), mixed with the null policy if the trust-mode budget is exceeded.
Cells: every exact cell of results/v4/p6_finite.json (n <= 10, x <= 4; g_opt and g_SPV from P6A), validation
"NA forced uniform == SPV" on a subset, and pushes to n = 11, 12 (beta = 1/2) and n = 11 (beta = 3/4), each LP capped at 900 s (capped cells listed
under "capped"; on 02-12-2026 only n = 11, beta = 1/2 finished), with g_SPV from
p6_core.SPVLP (g_opt unavailable there: P6A stopped at n = 10).
Output: results/v4/p6b_na.json (written after every cell; finished cells are skipped on rerun).
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

TOPIC = Path(__file__).resolve().parents[1]
for _d in (TOPIC / "P6", TOPIC / "p6", TOPIC / "code", TOPIC / "theory"):   # working folder or repository (P9)
    if _d.is_dir():
        sys.path.insert(0, str(_d))
OUT = TOPIC / "results" / "v4" / "p6b_na.json"


def build_na(n, m, x, force_uniform=False):
    """port of pc_independent_P6A.na_lp (same variables/rows); returns LP data and bookkeeping."""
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
            pv = var[(t - 1, A[:-1], 1)] if (A and A[-1] == t - 1) else var[(t - 1, A, 0)]
            Re.append(r); Ce.append(pv); Ve.append(-1.0); be.append(0.0)
        r += 1
    N = n + m
    u = 0
    for (t, A) in nodes:
        if (t, A, 1) not in var:
            continue
        a = var[(t, A, 1)]
        if force_uniform:
            pi = min(1.0, (m - len(A) - 1) / (N - t))
            for j in range(t + 1, n + 1):
                Re += [r, r]; Ce += [var[(t, A, "y", j)], a]; Ve += [1.0, -pi]; be.append(0.0); r += 1
        for j in range(t + 1, n + 1):
            Ru += [u, u]; Cu += [var[(t, A, "y", j)], a]; Vu += [1.0, -1.0]; bu.append(0.0); u += 1
        if t < n:
            for j in range(t + 1, n + 1):
                Ru.append(u); Cu.append(var[(t, A, "y", j)]); Vu.append(1.0)
            Ru.append(u); Cu.append(a); Vu.append(-float(m - len(A) - 1)); bu.append(0.0); u += 1
    srows = []
    for k in range(0, min(m, n) + 1):
        ck = Fr(m - k, m)
        for S in itertools.combinations(range(1, n + 1), k):
            Ss = set(S)
            row = []
            for (t, A) in nodes:
                if (t, A, 1) not in var or Ss.intersection(A):
                    continue
                row.append((var[(t, A, 1)], (1 if t in Ss else 0) - ck))
                if t in Ss:
                    for j in range(t + 1, n + 1):
                        row.append((var[(t, A, "y", j)], (1 if j in Ss else 0) - ck))
            for j, c in row:
                Ru.append(u); Cu.append(j); Vu.append(-float(c))
            Ru.append(u); Cu.append(nv); Vu.append(float(m)); bu.append(float(m - k))
            srows.append((u, k, S, row))
            u += 1
    brow = u
    for (t, A) in nodes:
        if (t, A, 1) in var:
            Ru.append(u); Cu.append(var[(t, A, 1)]); Vu.append(1.0)
    bu.append(x); u += 1
    Aub = coo_matrix((Vu, (Ru, Cu)), shape=(u, nv + 1)).tocsr()
    Aeq = coo_matrix((Ve, (Re, Ce)), shape=(r, nv + 1)).tocsr()
    return dict(var=var, nodes=nodes, nv=nv, Aub=Aub, bub=np.array(bu), Aeq=Aeq, beq=np.array(be), srows=srows, brow=brow)


def solve_na(n, m, x, force_uniform=False, time_limit=None):
    D = build_na(n, m, x, force_uniform)
    nv = D["nv"]
    res = linprog(np.r_[np.zeros(nv), -1.0], A_ub=D["Aub"], b_ub=D["bub"], A_eq=D["Aeq"], b_eq=D["beq"],
                  bounds=[(0, None)] * nv + [(None, None)], method="highs",
                  options=({"time_limit": float(time_limit)} if time_limit else {}))
    if res.status != 0:
        raise RuntimeError(res.message)
    return -res.fun, res, D


def certify_na(n, m, x, den=10 ** 9):
    val, res, D = solve_na(n, m, x)
    X = Fr(x).limit_denominator(10 ** 6)
    nv = D["nv"]
    # ---- hi: weak duality (max t), y >= 0 on ub rows, v free on eq rows
    yu = np.maximum(-res.ineqlin.marginals, 0.0)
    ve = -res.eqlin.marginals
    yF = [Fr(float(v)).limit_denominator(den) if v > 1e-13 else Fr(0) for v in yu]
    vF = [Fr(float(v)).limit_denominator(den) for v in ve]
    srow_ids = [s[0] for s in D["srows"]]
    tot = sum(yF[i] for i in srow_ids)
    for i in srow_ids:                                # t's column is m on every S-row: force reduced cost 0
        yF[i] = yF[i] / (tot * m)
    Aub = D["Aub"].tocoo(); Aeq = D["Aeq"].tocoo()
    red = [Fr(0)] * (nv + 1); red[nv] = Fr(1)
    for i, j, a in zip(Aub.row, Aub.col, Aub.data):
        if yF[i]:
            red[j] -= yF[i] * Fr(float(a)).limit_denominator(10 ** 6)
    for i, j, a in zip(Aeq.row, Aeq.col, Aeq.data):
        if vF[i]:
            red[j] -= vF[i] * Fr(float(a)).limit_denominator(10 ** 6)
    assert red[nv] == 0
    bub = [Fr(float(b)).limit_denominator(10 ** 6) for b in D["bub"]]; bub[D["brow"]] = X
    beq = [Fr(float(b)).limit_denominator(10 ** 6) for b in D["beq"]]
    hi = sum(y * b for y, b in zip(yF, bub) if y) + sum(v * b for v, b in zip(vF, beq) if v) + sum(max(r_, 0) for r_ in red[:nv])
    # ---- lo: rounded behavioural policy, exact weights
    z = res.x
    var = D["var"]
    w = {}
    for (t, A) in D["nodes"]:
        if t == 1:
            W = Fr(1)
        else:
            W = w.get((t - 1, A[:-1], 1), Fr(0)) if (A and A[-1] == t - 1) else w.get((t - 1, A, 0), Fr(0))
        if (t, A, 1) in var:
            s0, s1 = z[var[(t, A, 0)]], z[var[(t, A, 1)]]
            p = Fr(float(s1 / (s0 + s1))).limit_denominator(den) if s0 + s1 > 1e-14 else Fr(0)
            p = min(max(p, Fr(0)), Fr(1))
            w[(t, A, 1)] = W * p; w[(t, A, 0)] = W * (1 - p)
            qs = {}
            for j in range(t + 1, n + 1):
                q = Fr(float(z[var[(t, A, "y", j)]] / s1)).limit_denominator(den) if s1 > 1e-14 else Fr(0)
                qs[j] = min(max(q, Fr(0)), Fr(1))
            budget = m - len(A) - 1
            sq = sum(qs.values())
            if t < n and sq > budget:
                qs = {j: q * budget / sq for j, q in qs.items()}
            for j, q in qs.items():
                w[(t, A, "y", j)] = w[(t, A, 1)] * q
        else:
            w[(t, A, 0)] = W
    used = sum(v for k_, v in w.items() if len(k_) == 3 and k_[2] == 1)
    lam = Fr(1) if used <= X else X / used
    inv = {v: k_ for k_, v in var.items()}
    lo = None
    for (u_, k, S, row) in D["srows"]:
        pay = Fr(m - k) + lam * sum(w.get(inv[j], Fr(0)) * c for j, c in row)
        lo = pay if lo is None or pay < lo else lo
    lo = lo / m
    return dict(lp=val, lo=lo, hi=hi)


def spv_value(n, m, x):
    from p6_core import SPVLP
    return SPVLP(n, m).solve(float(x))[0]


def main():
    t0 = time.time()
    R = json.loads(OUT.read_text(encoding="utf-8")) if OUT.exists() else dict(script="code/p6b_na.py", rows=[], validation=[])
    done = {(r["n"], r["m"], r["x"]) for r in R["rows"]}
    fin = json.loads((TOPIC / "results" / "v4" / "p6_finite.json").read_text(encoding="utf-8"))
    cells = [(c["n"], c["m"], c["x"], c["gap_opt"], c["gap_SPV_opt"]) for c in fin["exact_cells"]]
    if not R["validation"]:
        import pc_independent_P6A as P
        worst = 0.0
        for (n, m) in [(3, 3), (4, 4), (5, 5), (4, 6), (6, 4), (6, 6), (7, 7)]:
            for x in (0.5, 1, 2):
                a = solve_na(n, m, x, force_uniform=True)[0]
                b = P.spv_game(n, m, x)
                worst = max(worst, abs(a - b))
        R["validation"] = [dict(name="NA LP forced uniform == SPV matrix game (pc_independent spv_game)", max_abs_diff=worst)]
        print(R["validation"], flush=True)
    for (n, m, x, gopt, gspv) in sorted(cells, key=lambda c: (c[0], c[1], c[2])):
        if (n, m, x) in done:
            continue
        t1 = time.time()
        beta = m / (n + m)
        row = dict(n=n, m=m, x=x, beta=beta, g_opt=gopt, g_SPV=gspv)
        if n <= 6:
            c = certify_na(n, m, x)
            row.update(g_NA=beta - c["lp"], g_NA_lo=float(Fr(m, n + m) - c["hi"]), g_NA_hi=float(Fr(m, n + m) - c["lo"]),
                       cert_width=float(c["hi"] - c["lo"]))
        else:
            row["g_NA"] = beta - solve_na(n, m, x)[0]
        row["sec"] = round(time.time() - t1, 1)
        R["rows"].append(row)
        print(row, flush=True)
        R["elapsed_sec"] = round(time.time() - t0, 1)
        OUT.write_text(json.dumps(R, indent=1, default=str), encoding="utf-8")
    # pushes beyond P6A's exact range (g_opt unavailable); per-solve cap CAP seconds, capped cells recorded
    CAP = 900
    R.setdefault("capped", [])
    if not any((c["n"], c["m"], c["x"]) == (11, 33, 1) for c in R["capped"]):
        R["capped"].append(dict(n=11, m=33, x=1, sec=900, note="run 02-12 stopped by hand after ~15 min "
                                "(n = 11, m = 11 took 58-84 s); m = 33 cells skipped"))
    capped = {(c["n"], c["m"]) for c in R["capped"]}
    for (n, m) in [(11, 11), (12, 12), (11, 33)]:
        for x in (1, 2, 3):
            if (n, m) in capped:
                break
            if (n, m, x) in done or any((r["n"], r["m"], r["x"]) == (n, m, x) for r in R["rows"]):
                continue
            t1 = time.time()
            beta = m / (n + m)
            try:
                gna = beta - solve_na(n, m, x, time_limit=CAP)[0]
            except RuntimeError as e:
                R["capped"].append(dict(n=n, m=m, x=x, sec=round(time.time() - t1, 1), note=str(e)[:200]))
                print("capped", n, m, x, flush=True)
                OUT.write_text(json.dumps(R, indent=1, default=str), encoding="utf-8")
                capped.add((n, m))
                break
            t2 = time.time()
            gspv = beta - spv_value(n, m, x)
            row = dict(n=n, m=m, x=x, beta=beta, g_opt=None, g_NA=gna, g_SPV=gspv, sec_na=round(t2 - t1, 1),
                       sec_spv=round(time.time() - t2, 1))
            R["rows"].append(row)
            print(row, flush=True)
            R["elapsed_sec"] = round(time.time() - t0, 1)
            OUT.write_text(json.dumps(R, indent=1, default=str), encoding="utf-8")
    R["finished"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    OUT.write_text(json.dumps(R, indent=1, default=str), encoding="utf-8")


if __name__ == "__main__":
    main()
