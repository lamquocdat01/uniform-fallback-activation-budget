# -*- coding: utf-8 -*-
"""p6c_explore.py -- P6C Viec 1, numeric plan E1 (declared in P6/PREREG_P6C_03.md section 1), floating point.

Deep (constant-weight) stratum map of SS_f(r): one probe per geometric stratum of ratio r, relative position with
density f, piecewise constant on L equal cells (sum f_i / L = 1). Adversary: theta in [0,1]^L (fraction of cell i
occupied, front-loaded inside the cell -- optimal for a given cell mass by the rank argument). With c = theta / L,
s_i = (i-1)/L, the continuation beta*delta' + kappa*r*(stratum length):
    Phi_kappa(theta) = -(beta/2) c'Mc + sum_i c_i a_i + r kappa - beta^2,
    M_ii = (1+beta) f_i,  M_ik = f_min(i,k),  a_i = beta + f_i (beta^2 (1 - s_i) - r kappa).
Stable at level kappa iff max_theta Phi_kappa(theta) <= kappa. The max over the box is computed EXACTLY (float) by
enumerating active sets (each coordinate at 0, at 1 or free; free coordinates solve the stationarity system).
For fixed (r, kappa) the best f is a semi-infinite LP (Phi is linear in f for fixed theta): cutting planes with exact
separation. r_max(L) = sup{r : min_kappa t(r, kappa) <= 0}. Check: f = 1 must give r_A (front-loading across cells).
Output: results/v4/p6c_explore.json
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

TOPIC = Path(__file__).resolve().parents[1]
OUT = TOPIC / "results" / "v4" / "p6c_explore.json"


def quad(beta, r, kappa, f):
    L = len(f)
    s = np.arange(L) / L
    M = np.empty((L, L))
    for i in range(L):
        for k in range(L):
            M[i, k] = (1 + beta) * f[i] if i == k else f[min(i, k)]
    a = beta + f * (beta ** 2 * (1 - s) - r * kappa)
    # in theta: Phi = -(beta/(2L^2)) th'M th + (1/L) a'th + const
    H = -(beta / L ** 2) * M            # Hessian in theta
    g = a / L
    const = r * kappa - beta ** 2
    return H, g, const


_PAT = {}


def patterns(L):
    if L not in _PAT:
        res = []
        for mask in range(1 << L):
            F = [i for i in range(L) if mask >> i & 1]
            X = [i for i in range(L) if not mask >> i & 1]
            vals = np.array(list(itertools.product((0.0, 1.0), repeat=len(X)))) if X else np.zeros((1, 0))
            res.append((F, X, vals))
        _PAT[L] = res
    return _PAT[L]


def box_max(H, g, const, top=1):
    """exact max of 0.5 th'H th + g'th + const over [0,1]^L by active-set enumeration (top = number of best
    candidate points returned, for extra cuts)."""
    L = len(g)
    cand_v, cand_t = [], []
    for F, X, vals in patterns(L):
        if F:
            HFF = H[np.ix_(F, F)]
            if abs(np.linalg.det(HFF)) < 1e-300:
                continue
            try:
                inv = np.linalg.inv(HFF)
            except np.linalg.LinAlgError:
                continue
            HFX = H[np.ix_(F, X)] if X else np.zeros((len(F), 0))
            rhs = -(g[F][None, :] + vals @ HFX.T)          # (nv, |F|)
            thF = rhs @ inv.T
            ok = np.all((thF >= -1e-12) & (thF <= 1 + 1e-12), axis=1)
            if not ok.any():
                continue
            thF, vv = thF[ok], vals[ok]
            th = np.zeros((len(thF), L))
            th[:, F] = np.clip(thF, 0, 1)
            if X:
                th[:, X] = vv
        else:
            th = vals.copy()
        val = 0.5 * np.einsum("ni,ij,nj->n", th, H, th) + th @ g + const
        j = np.argsort(-val)[:top]
        cand_v.extend(val[j].tolist())
        cand_t.extend(list(th[j]))
    order = np.argsort(-np.array(cand_v))
    if top == 1:
        return float(cand_v[order[0]]), cand_t[order[0]].copy()
    return float(cand_v[order[0]]), [cand_t[k].copy() for k in order[:top]]


def phi_coeffs(beta, r, kappa, theta):
    """Phi as a linear function of f: Phi = sum_k f_k phi_k + psi."""
    L = len(theta)
    c = theta / L
    s = np.arange(L) / L
    tail = np.concatenate([np.cumsum(c[::-1])[::-1][1:], [0.0]])   # sum_{i>k} c_i
    phi = -beta * c * ((1 + beta) * c / 2 + tail) + c * (beta ** 2 * (1 - s) - r * kappa)
    psi = beta * c.sum() + r * kappa - beta ** 2
    return phi, psi


POOL = {}


def best_f(beta, r, kappa, L, iters=30, tol=1e-8, f0=None):
    """semi-infinite LP over f for fixed (r, kappa); cut pool shared across (r, kappa) for this (beta, L)."""
    pool = POOL.setdefault((beta, L), [np.zeros(L), np.ones(L), np.full(L, beta)])
    f = np.ones(L) if f0 is None else f0.copy()
    t, viol = math.inf, math.inf
    for it in range(iters):
        A, b = [], []
        for thc in pool:
            phi, psi = phi_coeffs(beta, r, kappa, thc)
            A.append(list(phi) + [-1.0])
            b.append(kappa - psi)
        res = linprog(np.r_[np.zeros(L), 1.0], A_ub=np.array(A), b_ub=np.array(b),
                      A_eq=np.r_[np.ones(L) / L, 0.0][None, :], b_eq=[1.0],
                      bounds=[(0, None)] * L + [(None, None)], method="highs")
        if res.status != 0:
            return math.inf, f, math.inf
        f, t = res.x[:L], res.x[L]
        H, g, const = quad(beta, r, kappa, f)
        val, ths = box_max(H, g, const, top=3)
        viol = val - kappa
        if viol <= t + tol or t > 1e-5:          # converged, or no f can close at this kappa (LP bound > 0)
            return t, f, viol
        pool.extend(ths)
        if len(pool) > 900:
            del pool[3:303]
    return t, f, viol


def viol_f(beta, r, kappa, f):
    H, g, const = quad(beta, r, kappa, f)
    return box_max(H, g, const)[0] - kappa


def kappa_line(beta, r, f, lo, hi, n=22):
    """min over kappa of the (convex in kappa) violation for fixed f: golden section."""
    gr = (math.sqrt(5) - 1) / 2
    a, b2 = hi - gr * (hi - lo), lo + gr * (hi - lo)
    fa, fb = viol_f(beta, r, a, f), viol_f(beta, r, b2, f)
    for _ in range(n):
        if fa < fb:
            hi, b2, fb = b2, a, fa
            a = hi - gr * (hi - lo); fa = viol_f(beta, r, a, f)
        else:
            lo, a, fa = a, b2, fb
            b2 = lo + gr * (hi - lo); fb = viol_f(beta, r, b2, f)
    return ((a, fa) if fa < fb else (b2, fb))


WARM = {}


def best_kappa(beta, r, L, rounds=6):
    """alternating minimisation over (f, kappa): exact line search in kappa at fixed f, then LP in f at fixed kappa."""
    k, f = WARM.get((beta, L), (0.3 * beta, np.ones(L)))
    best = (math.inf, k, f.copy())
    for _ in range(rounds):
        k, v2 = kappa_line(beta, r, f, 1e-4, 1.2 * beta)
        if v2 < best[0]:
            best = (v2, k, f.copy())
        if best[0] < -1e-6:
            break
        t, fn, v = best_f(beta, r, k, L, f0=f)
        if v < best[0]:
            best = (v, k, fn.copy())
            f = fn
        if best[0] < -1e-6 or t > 1e-5:
            break
    WARM[(beta, L)] = (best[1], best[2])
    return best


def r_max(beta, L, lo, hi, steps=10):
    v, k, f = best_kappa(beta, lo, L)
    if v > 0:
        return None, None
    info = dict(kappa=k, f=f, viol=v)
    for _ in range(steps):
        mid = (lo + hi) / 2
        v, k, f = best_kappa(beta, mid, L)
        if v <= 0:
            lo, info = mid, dict(kappa=k, f=f, viol=v)
        else:
            hi = mid
    return lo, info


def uniform_rmax(beta, L):
    """f = 1: smallest-fixed-point existence by bisection on r (kappa scanned)."""
    f = np.ones(L)
    lo, hi = 1.0 + 1e-6, 1 / (1 - beta)
    for _ in range(30):
        mid = (lo + hi) / 2
        ok = False
        for k in np.linspace(0.01 * beta, 0.8 * beta, 160):
            H, g, c = quad(beta, mid, k, f)
            if box_max(H, g, c)[0] <= k:
                ok = True
                break
        lo, hi = (mid, hi) if ok else (lo, mid)
    return lo


def main():
    t0 = time.time()
    Ls = [int(a) for a in sys.argv[1:]] or [2, 3, 4, 6]
    R = json.loads(OUT.read_text(encoding="utf-8")) if OUT.exists() else dict(script="code/p6c_explore.py", rows=[])
    done = {(row["beta"], row["L"]) for row in R["rows"]}
    for L in Ls:
        for beta in [0.3, 0.4, 0.5, 0.6, 0.75]:
            if (beta, L) in done:
                continue
            t1 = time.time()
            rA, rB = math.sqrt((1 + beta) / (1 - beta)), 1 / (1 - beta)
            ru = uniform_rmax(beta, L) if L <= 4 else None
            ro, info = r_max(beta, L, lo=rA, hi=rB)
            row = dict(beta=beta, L=L, r_A=rA, r_B=rB, rmax_uniform=ru, rmax_opt=ro,
                       r_over_rB=(ro / rB if ro else None), exp_opt=(math.log(ro) if ro else None), ln_rB=math.log(rB),
                       frac_of_barrier=(math.log(ro) / math.log(rB) if ro else None),
                       kappa=(float(info["kappa"]) if info else None),
                       f=([round(float(v), 5) for v in info["f"]] if info else None), sec=round(time.time() - t1, 1))
            R["rows"].append(row)
            print(f"L={L} beta={beta}: rA={rA:.4f} rB={rB:.4f} | uniform={ru} | opt r={ro} "
                  f"({row['r_over_rB']}) exp={row['exp_opt']} f={row['f']} ({row['sec']}s)", flush=True)
            R["elapsed_sec"] = round(time.time() - t0, 1)
            OUT.write_text(json.dumps(R, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
