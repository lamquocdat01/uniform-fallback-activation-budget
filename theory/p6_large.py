# -*- coding: utf-8 -*-
"""p6_large.py -- P6A (02-12-2026): rigorous two-sided brackets for beta - rho_last(N,m,x) at large m.

lower(g) : window LP = min over A-run marginals q (0<=q_i<=1, sum q <= x) of
           max over windows (d, l) of  RHS_lem:window(d,l;q) / (m (N-d-l))          [valid for EVERY policy]
upper(g) : beta - r(G) for one explicit policy G evaluated EXACTLY on every event set S in the collapsed game
           (Collapse Lemma P6.1): trust-mode probes with independent probabilities p_i, after the first hit at tau
           each remaining non-advised block is activated independently w.p. pi_tau = min(1,(m-1)/(N-tau)).
           Requires n <= m (beta >= 1/2) so that the budget never binds on blocks 1..n.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


# ------------------------------------------------------------------------------------------------ policy side
def sp_worst(n, m, p, pi=None):
    """Exact min over S (|S| <= n <= m) of the collapsed payoff of SP(p)+fallback. Returns (rho, k*, payoff/m by k).
    p: array of length n (p[i-1] = probe prob at block i).  pi: array length n, fallback rate after a hit at tau."""
    assert n <= m
    N = n + m
    p = np.asarray(p, float)
    if pi is None:
        tau = np.arange(1, n + 1)
        pi = np.minimum(1.0, (m - 1) / (N - tau))
    ks = np.arange(0, n + 1)                       # rows: k
    c = (m - ks) / m                               # c_k
    INF = 1e18
    # F[k, M] for M = 0..n ; terminal: 0 iff M == k
    F = np.full((n + 1, n + 2), INF)
    F[ks, ks] = 0.0
    Mgrid = np.arange(n + 2)
    for i in range(n, 0, -1):
        pi_i, p_i = pi[i - 1], p[i - 1]
        notS = -p_i * c[:, None] + F                                         # i not in S
        rem = (ks[:, None] - Mgrid[None, :] - 1) - (n - i) * c[:, None]      # remaining events - (n-i)c
        inS = p_i * ((1 - c)[:, None] + pi_i * rem)
        Fs = np.full_like(F, INF)
        Fs[:, :-1] = inS[:, :-1] + (1 - p_i) * F[:, 1:]
        F = np.minimum(notS, Fs)
        F[F > INF / 2] = INF
    pay = (m - ks) + F[:, 0]
    r = pay.min() / m
    return r, int(pay.argmin()), pay / m


def harmonic_p(n, gamma, x):
    """p_i = min(1, gamma/i) for i >= i0, 0 before, with the smallest i0 such that sum p <= x."""
    i = np.arange(1, n + 1)
    base = np.minimum(1.0, gamma / i)
    tail = np.cumsum(base[::-1])[::-1]            # tail[i0-1] = sum_{i>=i0} base
    ok = np.nonzero(tail <= x + 1e-12)[0]
    if len(ok) == 0:
        return np.zeros(n), n + 1
    i0 = ok[0] + 1
    p = np.where(i >= i0, base, 0.0)
    return p, i0


def best_harmonic(n, m, x, gammas):
    beta = m / (n + m)
    best = None
    for g in gammas:
        p, i0 = harmonic_p(n, g, x)
        r, k, _ = sp_worst(n, m, p)
        if best is None or r > best[0]:
            best = (r, g, i0, k)
    sv = sp_worst(n, m, np.full(n, min(1.0, x / n)))[0]
    return dict(gap_harm=beta - best[0], gamma=best[1], i0=best[2], kstar=best[3], gap_sv=beta - sv)


# ------------------------------------------------------------------------------------------------ adversary side
def window_lp(n, m, x, lsmall=24, nlog=40):
    """Lower bound on beta - rho_last valid for every adaptive policy (Lemma lem:window minimised over marginals)."""
    N = n + m
    beta = m / N
    # variables: Q(1..n) [cumulative], P(1..n) [prefix sums of Q], t   ; Q(0)=P(0)=0
    nQ, nP = n, n
    iQ = lambda i: i - 1                 # i >= 1
    iP = lambda i: nQ + i - 1
    it = nQ + nP
    nv = it + 1
    rows, cols, vals, rhs = [], [], [], []
    r = 0
    # Q(i) - Q(i-1) >= 0  -> Q(i-1) - Q(i) <= 0 ;  Q(i) - Q(i-1) <= 1
    for i in range(1, n + 1):
        rows += [r, r] if i > 1 else [r]; cols += ([iQ(i - 1), iQ(i)] if i > 1 else [iQ(i)])
        vals += ([1.0, -1.0] if i > 1 else [-1.0]); rhs.append(0.0); r += 1
        rows += [r, r] if i > 1 else [r]; cols += ([iQ(i), iQ(i - 1)] if i > 1 else [iQ(i)])
        vals += ([1.0, -1.0] if i > 1 else [1.0]); rhs.append(1.0); r += 1
    rows.append(r); cols.append(iQ(n)); vals.append(1.0); rhs.append(float(x)); r += 1
    ub = (rows, cols, vals, rhs, r)
    # equalities P(i) - P(i-1) - Q(i) = 0
    er, ec, ev, eb = [], [], [], []
    for i in range(1, n + 1):
        er += [i - 1, i - 1]; ec += [iP(i), iQ(i)]; ev += [1.0, -1.0]
        if i > 1:
            er.append(i - 1); ec.append(iP(i - 1)); ev.append(-1.0)
        eb.append(0.0)
    # windows: (m-l)(Q(d)-beta d) + (n-d)(beta l - (P(d+l)-P(d)) + l Q(d)) - m(N-d-l) t <= 0
    rows, cols, vals, rhs, r = ub
    nw = 0
    for d in range(0, n):
        Lmax = min(m, n - d)
        ls = set(range(1, min(lsmall, Lmax) + 1))
        if Lmax > lsmall:
            ls |= set(int(round(v)) for v in np.geomspace(lsmall, Lmax, nlog))
        for l in sorted(ls):
            coefQd = (m - l) + (n - d) * l
            const = -(m - l) * beta * d + (n - d) * beta * l
            if d >= 1:
                rows.append(r); cols.append(iQ(d)); vals.append(coefQd)
                rows.append(r); cols.append(iP(d)); vals.append(float(n - d))
            rows.append(r); cols.append(iP(d + l)); vals.append(-float(n - d))
            rows.append(r); cols.append(it); vals.append(-float(m * (N - d - l)))
            rhs.append(-const); r += 1; nw += 1
    Aub = coo_matrix((vals, (rows, cols)), shape=(r, nv)).tocsr()
    Aeq = coo_matrix((ev, (er, ec)), shape=(n, nv)).tocsr()
    c = np.zeros(nv); c[it] = 1.0
    bounds = [(0, None)] * (nQ + nP) + [(0, None)]
    res = linprog(c, A_ub=Aub, b_ub=np.array(rhs), A_eq=Aeq, b_eq=np.array(eb), bounds=bounds, method="highs-ipm")
    if res.status != 0:
        raise RuntimeError(res.message)
    q = np.diff(np.concatenate([[0.0], res.x[:nQ]]))
    return res.fun, q, nw
