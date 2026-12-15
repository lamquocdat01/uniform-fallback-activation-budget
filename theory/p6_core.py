# -*- coding: utf-8 -*-
"""p6_core.py -- P6A (02-12-2026): exact computation of rho_last(N, m, x) through the collapsed game.

Collapse Lemma (Lemma P6.1; paper: Lemma 'Collapse onto the non-advised blocks').  Advice last, n = N - m non-advised blocks 1..n, budget m.
rho_last(N,m,x) * m  =  max over policies G acting on blocks 1..n only, with E[a | S = {}] <= x, of
      min over S subset of [n], |S| <= min(m, n), of   E[ hits_n(S) + (m - a(S)) (m - |S|)/m ]
where a(S) = number of activations of the run on S among blocks 1..n and hits_n(S) the hits among them.

Sequence-form LP over the history tree of blocks 1..n (outcomes 0 skip / 1 miss / 2 hit), HiGHS.
"""
from __future__ import annotations

import itertools
from fractions import Fraction as Fr
from math import comb

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, csr_matrix


class CollapsedLP:
    def __init__(self, n: int, m: int):
        self.n, self.m = n, m
        # info sets per block t (1-based): histories of length t-1, encoded base 3 (digit j = outcome at block j+1)
        self.codes = []          # codes[t-1] = np.array of codes of infos at block t
        self.nact = []           # number of activations in each history
        codes = np.array([0], dtype=np.int64)
        nact = np.array([0], dtype=np.int64)
        for t in range(1, n + 1):
            self.codes.append(codes)
            self.nact.append(nact)
            if t == n:
                break
            p3 = 3 ** (t - 1)
            c0, a0 = codes, nact                      # skip
            c1, a1 = codes + p3, nact + 1             # miss
            c2, a2 = codes + 2 * p3, nact + 1         # hit
            keep1 = a1 <= m
            codes = np.concatenate([c0, c1[keep1], c2[keep1]])
            nact = np.concatenate([a0, a1[keep1], a2[keep1]])
        # variable indices
        self.skip_idx, self.act_idx = [], []      # per t: dict-like arrays aligned with codes[t-1]
        nv = 0
        self.lookup = []                           # per t: array of size 3^(t-1) -> position in codes, -1 if absent
        for t in range(1, n + 1):
            c = self.codes[t - 1]
            k = len(c)
            si = np.arange(nv, nv + k); nv += k
            can = self.nact[t - 1] < m
            ai = -np.ones(k, dtype=np.int64)
            ai[can] = np.arange(nv, nv + int(can.sum())); nv += int(can.sum())
            self.skip_idx.append(si); self.act_idx.append(ai)
            lk = -np.ones(3 ** (t - 1), dtype=np.int64)
            lk[c] = np.arange(k)
            self.lookup.append(lk)
        self.nv = nv + 1                           # last = z
        # flow constraints
        rows, cols, vals, rhs = [], [], [], []
        r = 0
        for t in range(1, n + 1):
            c = self.codes[t - 1]
            si, ai = self.skip_idx[t - 1], self.act_idx[t - 1]
            k = len(c)
            rr = np.arange(r, r + k)
            rows += [rr, rr[ai >= 0]]; cols += [si, ai[ai >= 0]]; vals += [np.ones(k), np.ones(int((ai >= 0).sum()))]
            if t == 1:
                rhs.append(np.ones(1))
            else:
                p3 = 3 ** (t - 2)
                last = c // p3                       # outcome at block t-1
                parent = c - last * p3
                pos = self.lookup[t - 2][parent]
                pidx = np.where(last == 0, self.skip_idx[t - 2][pos], self.act_idx[t - 2][pos])
                rows.append(rr); cols.append(pidx); vals.append(-np.ones(k))
                rhs.append(np.zeros(k))
            r += k
        self.Aeq = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                              shape=(r, self.nv)).tocsr()
        self.beq = np.concatenate(rhs)
        kmax = min(m, n)
        self.Ss = [S for S in range(1 << n) if bin(S).count("1") <= kmax]
        self._rows = None

    # ---- activation variables consistent with S, split by whether the activated block is in S
    def consistent_acts(self, S: int):
        """Return (idx_in_S, idx_not_in_S): activation variables at infos consistent with event set S."""
        inS, outS = [], []
        for t in range(1, self.n + 1):
            nb = t - 1
            A = np.arange(1 << nb, dtype=np.int64)
            code = np.zeros(len(A), dtype=np.int64)
            cnt = np.zeros(len(A), dtype=np.int64)
            for j in range(nb):
                bit = (A >> j) & 1
                cnt += bit
                code += bit * (1 + ((S >> j) & 1)) * (3 ** j)
            ok = cnt < self.m
            pos = self.lookup[t - 1][code[ok]]
            pos = pos[pos >= 0]
            ai = self.act_idx[t - 1][pos]
            ai = ai[ai >= 0]
            (inS if (S >> (t - 1)) & 1 else outS).append(ai)
        cat = lambda L: np.concatenate(L) if L else np.zeros(0, dtype=np.int64)
        return cat(inS), cat(outS)

    def build_rows(self):
        m = self.m
        rows, cols, vals, const = [], [], [], []
        self.acts0 = None
        for r, S in enumerate(self.Ss):
            k = bin(S).count("1")
            cS = (m - k) / m
            a_in, a_out = self.consistent_acts(S)
            rows += [np.full(len(a_in), r), np.full(len(a_out), r)]
            cols += [a_in, a_out]
            vals += [np.full(len(a_in), 1.0 - cS), np.full(len(a_out), -cS)]
            const.append(m - k)
            if S == 0:
                self.acts0 = a_out
        self.cov = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                              shape=(len(self.Ss), self.nv)).tocsr()
        self.const = np.array(const, dtype=float)
        self._rows = True

    def solve(self, x: float, method: str = "highs-ipm"):
        if self._rows is None:
            self.build_rows()
        m = self.m
        # z*m - cov_S.x <= const_S
        A1 = self.cov.copy().tolil()
        A1 = -self.cov
        zcol = csr_matrix((np.full(len(self.Ss), float(m)), (np.arange(len(self.Ss)), np.full(len(self.Ss), self.nv - 1))),
                          shape=(len(self.Ss), self.nv))
        A1 = (A1 + zcol).tocsr()
        cons = csr_matrix((np.ones(len(self.acts0)), (np.zeros(len(self.acts0), dtype=np.int64), self.acts0)),
                          shape=(1, self.nv))
        from scipy.sparse import vstack
        Aub = vstack([A1, cons]).tocsr()
        bub = np.concatenate([self.const, [x]])
        c = np.zeros(self.nv); c[-1] = -1.0
        res = linprog(c, A_ub=Aub, b_ub=bub, A_eq=self.Aeq, b_eq=self.beq,
                      bounds=[(0, None)] * (self.nv - 1) + [(None, None)], method=method,
                      options=dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10))
        if res.status != 0:
            raise RuntimeError(f"collapsed LP failed n={self.n} m={m} x={x}: {res.message}")
        return -res.fun, res


def rho_collapsed(n, m, x, cache={}):
    key = (n, m)
    if key not in cache:
        cache.clear()
        cache[key] = CollapsedLP(n, m)
    return cache[key].solve(x)[0]


# ------------------------------------------------------------------------------------------------
# Exact rational certificate for small n: primal (policy) lower bound and dual (adversary) upper bound
# ------------------------------------------------------------------------------------------------
def _behavioural(lp: CollapsedLP, xvec, den=10 ** 6):
    """Rational behavioural strategy: prob of activating at each info (rounded), as dict (t, code) -> Fraction."""
    beh = {}
    for t in range(1, lp.n + 1):
        si, ai = lp.skip_idx[t - 1], lp.act_idx[t - 1]
        for k, code in enumerate(lp.codes[t - 1]):
            if ai[k] < 0:
                beh[(t, int(code))] = Fr(0)
                continue
            w_s, w_a = max(xvec[si[k]], 0.0), max(xvec[ai[k]], 0.0)
            tot = w_s + w_a
            p = Fr(0) if tot <= 1e-13 else Fr(w_a / tot).limit_denominator(den)
            beh[(t, int(code))] = min(max(p, Fr(0)), Fr(1))
    return beh


def exact_policy_values(n, m, beh):
    """Exact (payoff(S), E[a | S]) for every S under behavioural strategy beh. Returns dict S -> (payoff, ea)."""
    out = {}
    kmax = min(m, n)
    for S in range(1 << n):
        k = bin(S).count("1")
        if k > kmax:
            continue
        cS = Fr(m - k, m)
        # forward over histories consistent with S: dict code -> (prob, nact)
        layer = {0: (Fr(1), 0)}
        pay = Fr(m - k)
        ea = Fr(0)
        for t in range(1, n + 1):
            inS = (S >> (t - 1)) & 1
            nxt = {}
            p3 = 3 ** (t - 1)
            for code, (pr, na) in layer.items():
                if pr == 0:
                    continue
                pa = beh[(t, code)] if na < m else Fr(0)
                if pa > 0:
                    w = pr * pa
                    pay += w * ((1 if inS else 0) - cS)
                    ea += w
                    c2 = code + (2 if inS else 1) * p3
                    nxt[c2] = (nxt.get(c2, (Fr(0), na + 1))[0] + w, na + 1)
                if pa < 1:
                    w = pr * (1 - pa)
                    nxt[code] = (nxt.get(code, (Fr(0), na))[0] + w, na)
            layer = nxt
        out[S] = (pay, ea)
    return out


def exact_best_response(n, m, nu: dict):
    """max over deterministic policies of sum_S nu_S * payoff_S(G); nu: S -> Fraction >= 0. Exact backward induction.
    Info set = (t, history code); consistent S are those agreeing with observed outcomes."""
    kmax = min(m, n)
    Ss = [S for S in nu if nu[S] != 0]
    base = sum(nu[S] * (m - bin(S).count("1")) for S in Ss)
    cS = {S: Fr(m - bin(S).count("1"), m) for S in Ss}

    from functools import lru_cache

    @lru_cache(maxsize=None)
    def V(t, na, cons):            # cons: frozenset of consistent S (tuple sorted)
        if t > n or not cons:
            return Fr(0)
        best = V(t + 1, na, cons)                                       # skip
        if na < m:
            hitS = tuple(S for S in cons if (S >> (t - 1)) & 1)
            missS = tuple(S for S in cons if not (S >> (t - 1)) & 1)
            gain = sum(nu[S] * (1 - cS[S]) for S in hitS) - sum(nu[S] * cS[S] for S in missS)
            act = gain + V(t + 1, na + 1, hitS) + V(t + 1, na + 1, missS)
            best = max(best, act)
        return best

    return base + V(1, 0, tuple(sorted(Ss)))


def certify(n, m, x, lp: CollapsedLP | None = None, den=10 ** 6):
    """Solve the collapsed LP, then certify in exact rationals:
    lower = exact robustness of the rounded policy, scaled to restore feasibility (mix with 'never activate');
    upper = exact Lagrangian dual bound from the rounded adversary mixture and multiplier."""
    lp = lp or CollapsedLP(n, m)
    val, res = lp.solve(x, method="highs-ds")      # vertex solution -> exact rational rounding
    xv = res.x
    beh = _behavioural(lp, xv, den)
    vals = exact_policy_values(n, m, beh)
    X = Fr(x).limit_denominator(10 ** 6)
    ea0 = vals[0][1]
    # mix with the null policy (never activate: payoff m - k >= 0 ... its robustness is m - kmax) if infeasible
    lam_mix = Fr(1) if ea0 <= X else X / ea0
    null = {S: Fr(m - bin(S).count("1")) for S in vals}
    lo = min(lam_mix * vals[S][0] + (1 - lam_mix) * null[S] for S in vals) / m
    # dual: marginals of the S-rows (<= constraints, HiGHS marginals are <= 0 for a max-turned-min)
    mu = -res.ineqlin.marginals
    nS = len(lp.Ss)
    muS = np.maximum(mu[:nS], 0.0)
    lam = max(mu[nS], 0.0)
    tot = muS.sum()
    nu = {}
    for S, w in zip(lp.Ss, muS):
        if w > 1e-12:
            nu[S] = Fr(w / tot).limit_denominator(den)
    s = sum(nu.values())
    nu = {S: w / s for S, w in nu.items()}                 # exact probability vector
    lamF = Fr(lam / tot).limit_denominator(den) if tot > 0 else Fr(0)
    nu0 = dict(nu); nu0[0] = nu0.get(0, Fr(0)) + lamF
    hi = (exact_best_response(n, m, nu0) - lamF * (m - X)) / m
    return dict(lp=val, lo=lo, hi=hi)


# ------------------------------------------------------------------------------------------------
# Best sprinkle-and-verify policy (trust-mode probe plan arbitrary, uniform fallback after the first hit)
# ------------------------------------------------------------------------------------------------
class SPVLP:
    """Collapsed game. Trust-mode infos at block t = set of earlier probed blocks (all misses), bitmask over t-1 bits.
    After the first hit at block t with b remaining budget, uniform fallback over the N - t remaining blocks:
    each remaining non-advised block is activated w.p. pi = min(1, b/(N-t)); the advised phase is collapsed.
    Payoff(S) = (m-k) + sum_trust-acts [1{t in S} - c_k] + sum_{hit at t} pi*[(k - M_t - 1) - (n-t) c_k]."""

    def __init__(self, n: int, m: int):
        self.n, self.m = n, m
        N = n + m
        self.vars = {}
        nv = 0
        for t in range(1, n + 1):
            for A in range(1 << (t - 1)):
                na = bin(A).count("1")
                if na > m:
                    continue
                self.vars[(t, A, 0)] = nv; nv += 1
                if na < m:
                    self.vars[(t, A, 1)] = nv; nv += 1
        self.nv = nv + 1
        rows, cols, vals, rhs = [], [], [], []
        r = 0
        for t in range(1, n + 1):
            for A in range(1 << (t - 1)):
                if bin(A).count("1") > m:
                    continue
                for a in (0, 1):
                    if (t, A, a) in self.vars:
                        rows.append(r); cols.append(self.vars[(t, A, a)]); vals.append(1.0)
                if t == 1:
                    rhs.append(1.0)
                else:
                    last = (A >> (t - 2)) & 1
                    pA = A & ~(1 << (t - 2))
                    rows.append(r); cols.append(self.vars[(t - 1, pA, last)]); vals.append(-1.0); rhs.append(0.0)
                r += 1
        self.Aeq = coo_matrix((vals, (rows, cols)), shape=(r, self.nv)).tocsr()
        self.beq = np.array(rhs)
        kmax = min(m, n)
        self.Ss = [S for S in range(1 << n) if bin(S).count("1") <= kmax]
        R, C, V, const = [], [], [], []
        for ri, S in enumerate(self.Ss):
            k = bin(S).count("1"); c = (m - k) / m
            for t in range(1, n + 1):
                pre = S & ((1 << (t - 1)) - 1)
                M = bin(pre).count("1")
                free = [j for j in range(t - 1) if not (S >> j) & 1]          # probes allowed (misses)
                inS = (S >> (t - 1)) & 1
                for sub in range(1 << len(free)):
                    A = 0
                    for b_, j in enumerate(free):
                        if (sub >> b_) & 1:
                            A |= 1 << j
                    key = (t, A, 1)
                    if key not in self.vars:
                        continue
                    na = bin(A).count("1") + 1
                    if inS:
                        b = m - na
                        pi = min(1.0, b / (N - t))
                        coef = (1 - c) + pi * ((k - M - 1) - (n - t) * c)
                    else:
                        coef = -c
                    R.append(ri); C.append(self.vars[key]); V.append(coef)
            const.append(m - k)
        self.cov = coo_matrix((V, (R, C)), shape=(len(self.Ss), self.nv)).tocsr()
        self.const = np.array(const, float)
        self.acts0 = np.array([v for (t, A, a), v in self.vars.items() if a == 1])

    def solve(self, x: float):
        from scipy.sparse import vstack
        m = self.m
        zcol = csr_matrix((np.full(len(self.Ss), float(m)), (np.arange(len(self.Ss)), np.full(len(self.Ss), self.nv - 1))),
                          shape=(len(self.Ss), self.nv))
        A1 = (-self.cov + zcol).tocsr()
        cons = csr_matrix((np.ones(len(self.acts0)), (np.zeros(len(self.acts0), dtype=np.int64), self.acts0)),
                          shape=(1, self.nv))
        res = linprog(np.r_[np.zeros(self.nv - 1), -1.0], A_ub=vstack([A1, cons]).tocsr(),
                      b_ub=np.r_[self.const, x], A_eq=self.Aeq, b_eq=self.beq,
                      bounds=[(0, None)] * (self.nv - 1) + [(None, None)], method="highs-ipm")
        if res.status != 0:
            raise RuntimeError(res.message)
        return -res.fun, res
