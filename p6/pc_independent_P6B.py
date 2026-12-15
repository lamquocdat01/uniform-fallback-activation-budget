# -*- coding: utf-8 -*-
"""pc_independent_P6B.py -- independent proof-check computations for phase P6B (paper: Theorem 'Certified rate of stratified
probing at ten values, advice last' and its lemmas).

Written from the statements of the note, NOT importing p6b_cert / p6b_checks / p6b_na.
(p6_core is imported only in part B, for the exact LPs CollapsedLP / SPVLP that were checked in phase P6A.)

A  Certificates of Theorem P6B.1, own exact Fraction implementation (piecewise-quadratic max by exact 3-point
   Lagrange fit per piece, not by the author's coefficient algebra), all 10 betas; negative controls; float
   cross-check of the knot values against a dense-grid recursion.
A2 End-to-end check of Lemma P6B.3 at moderate n: EXACT max_S E L of SS_J(r) on the integer strata (DP over
   (M, c) per block) against n * sup b_1(.; alpha^(n), beta/n) (general-alpha relaxed recursion).
B  Small exact cells (n <= 10): exact gap of SS_x(r) by enumeration of all S and T (Fraction) against the optimal SPV
   value (p6_core.SPVLP); Lemma P6B.0 sandwich; ordering g_opt <= g_NA <= g_SPV against results/v4/p6b_na.json with
   g_opt, g_SPV recomputed (p6_core) and g_NA recomputed by an own NA LP (n <= 7).
C  Proposition P6B.2: brute-force enumeration of all cell-union event sets S in the constant-weight model (exact
   Fraction) against the recursion; fixed point; plateau for r > r_A by forward simulation of an explicit S.
Output: P6/pc_independent_P6B.json
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np

TOPIC = Path(__file__).resolve().parents[1]
OUT = Path(__file__).resolve().parent / "pc_independent_P6B.json"
RES = dict(script="P6/pc_independent_P6B.py", parts={})
ONLY = set(sys.argv[1:])


def want(p):
    return not ONLY or p in ONLY


# =====================================================================================================  A
def w_true(u, beta):
    return beta / (1 - (1 - beta) * u)


def cert_own(beta, r, K=17, Imax=400, P=64, keep=False):
    """u_i(d) := b_i(a_i d)/a_i on d in [-beta, 1-beta], a_i = r^-i, stratum i (from the end) = [a_i, a_i r).
    u_0(d) = d;  u_i(d) = max_{g in [0,1]} { int_0^g pay_i(d + A t) dt + (1-g) r u_{i-1}((d + (r-1)(g-beta))/r) },
    A = (1-beta)(r-1), pay_i(z) = whi z^+ - wlo z^-, wlo <= w(a_i), whi >= w(a_i r)."""
    beta, r = F(beta), F(r)
    A = (1 - beta) * (r - 1)
    khat = beta * (1 + beta) / r ** 2
    mu = beta / 2 * ((1 + beta) / r ** 2 - (1 - beta))
    if mu <= 0:
        return dict(closed=False, reason="mu<=0 (r>=r_A)")
    nodes = [-beta + F(k, K - 1) for k in range(K)]
    U = list(nodes)
    sc = 1 << P
    hist = []

    def interp(x):
        j = math.floor((x + beta) * (K - 1))
        j = min(max(j, 0), K - 2)
        lam = (x - nodes[j]) * (K - 1)
        return U[j] + lam * (U[j + 1] - U[j])

    for i in range(1, Imax + 1):
        a = r ** (-i)
        wlo = F(math.floor(w_true(a, beta) * sc), sc)
        whi = F(-((-w_true(a * r, beta) * sc).__floor__()), sc)
        assert wlo <= w_true(a, beta) and whi >= w_true(a * r, beta)

        def prim(z):
            return (whi if z >= 0 else wlo) * z * z / 2

        def val(d, g):
            return (prim(d + A * g) - prim(d)) / A + (1 - g) * r * interp((d + (r - 1) * (g - beta)) / r)

        new = []
        for d in nodes:
            bps = {F(0), F(1)}
            g = -d / A
            if 0 < g < 1:
                bps.add(g)
            for nd in nodes:
                g = (r * nd - d) / (r - 1) + beta
                if 0 < g < 1:
                    bps.add(g)
            bps = sorted(bps)
            best = None
            for g0, g1 in zip(bps[:-1], bps[1:]):
                f0, f1, fm = val(d, g0), val(d, g1), val(d, (g0 + g1) / 2)
                cands = [f0, f1]
                c2 = 2 * f0 + 2 * f1 - 4 * fm            # q(s) = f0 + c1 s + c2 s^2 on s in [0,1]
                c1 = 4 * fm - 3 * f0 - f1
                if c2 < 0:
                    s = -c1 / (2 * c2)
                    if 0 < s < 1:
                        cands.append(val(d, g0 + s * (g1 - g0)))
                mx = max(cands)
                best = mx if best is None or mx > best else best
            new.append(F(-((-best * sc).__floor__()), sc))          # round up to a multiple of 2^-P
        U = new
        kap = max((U[k] - beta * nodes[k]) / (r - 1) for k in range(K))
        pi_next = (1 - beta) ** 2 * r ** (1 - i) / (r - 1)
        if keep:
            hist.append([i, float(kap), [float(v) for v in U]])
        if kap <= khat and pi_next < mu:
            return dict(closed=True, I=i, kappa_I=float(kap), kappahat=float(khat), mu=float(mu), pi_next=float(pi_next),
                        margin_kappa=float(khat - kap), C_bound=float(beta * (1 - beta) + (r - 1) * khat),
                        exponent=math.log(float(r)), hist=hist)
    return dict(closed=False, reason=f"not closed by I={Imax}", last_kappa=float(kap), kappahat=float(khat), hist=hist)


def float_true_recursion(beta, r, I, K=513, G=4001):
    """dense-grid float approximation of the TRUE b_i (exact w, fine knots): returns kappa_i list (not a bound)."""
    A = (1 - beta) * (r - 1)
    nodes = np.linspace(-beta, 1 - beta, K)
    U = nodes.copy()
    g = np.linspace(0, 1, G)
    out = []
    for i in range(1, I + 1):
        a = r ** (-i)
        wlo, whi = w_true(a, beta), w_true(a * r, beta)
        prim = lambda z: np.where(z >= 0, whi, wlo) * z * z / 2
        d = nodes[:, None]
        z1 = d + A * g[None, :]
        dn = (d + (r - 1) * (g[None, :] - beta)) / r
        v = (prim(z1) - prim(d)) / A + (1 - g[None, :]) * r * np.interp(dn, nodes, U)
        U = v.max(axis=1)
        out.append(float(((U - beta * nodes) / (r - 1)).max()))
    return out


TABLE_41 = [("1/10", "53/50", 141), ("1/5", "59/50", 43), ("3/10", "53/40", 26), ("2/5", "3/2", 17),
            ("1/2", "69/40", 17), ("3/5", "1999/1000", 12), ("7/10", "119/50", 10), ("3/4", "529/200", 8),
            ("4/5", "2999/1000", 7), ("9/10", "2179/500", 5)]
CSTAR = {0.3: 2.252, 0.4: 2.369, 0.5: 2.513, 0.6: 2.698, 0.75: 3.116}


def cstar(beta):
    lo, hi = 1e-9, 1e3                   # positive root of exp((1-beta) s) = 1 + s
    f = lambda s: math.exp((1 - beta) * s) - 1 - s
    lo = 1e-6
    while f(lo) >= 0:
        lo *= 2
    hi = lo
    while f(hi) < 0:
        hi *= 2
    for _ in range(200):
        mid = (lo + hi) / 2
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    return math.log(1 + lo) / beta


def part_A():
    t0 = time.time()
    rows = []
    stored = {(e["beta"], e["r"]): e for e in
              json.loads((TOPIC / "results" / "v4" / "p6b_cert.json").read_text(encoding="utf-8"))["exact"]}
    ok_all = True
    for b, rr, I_claim in TABLE_41:
        t1 = time.time()
        res = cert_own(F(b), F(rr), K=17, Imax=max(200, I_claim + 20))
        res.pop("hist", None)
        beta = float(F(b)); r = float(F(rr))
        rA = math.sqrt((1 + beta) / (1 - beta))
        st = stored.get((b, rr), {})
        tr = float_true_recursion(beta, r, res.get("I", I_claim), K=257, G=2001)
        gam = 1 + (1 - beta) / beta ** 2
        Cs = cstar(beta)
        row = dict(beta=b, r=rr, r_over_rA=r / rA, closed=res["closed"], I=res.get("I"), I_claimed=I_claim,
                   kappa_I=res.get("kappa_I"), kappa_I_author=st.get("kappa_I"), kappahat=res.get("kappahat"),
                   pi_next=res.get("pi_next"), mu=res.get("mu"), C_bound=res.get("C_bound"),
                   kappa_I_true_float_estimate=tr[-1], exponent=math.log(r), artanh=math.atanh(beta),
                   ln_barrier=math.log(1 / (1 - beta)), inv_gamma=1 / gam, Cstar=Cs,
                   ratio_old=Cs * gam, ratio_new=Cs / math.log(r), ratio_reduction=math.log(r) * gam,
                   class_bracket_ratio=math.log(1 / (1 - beta)) / math.log(r), sec=round(time.time() - t1, 1))
        good = (res["closed"] and res.get("I") == I_claim and st and abs(res["kappa_I"] - st["kappa_I"]) < 1e-12
                and tr[-1] <= res["kappa_I"] + 1e-6)
        row["ok"] = bool(good)
        ok_all &= bool(good)
        rows.append(row)
        print("A", row, flush=True)
    # other K and precision for three betas (the theorem allows any K; closing must not hinge on K = 17, P = 64)
    var = []
    for b, rr in [("1/2", "69/40"), ("3/10", "53/40"), ("3/4", "529/200")]:
        for K, P in [(9, 64), (33, 64), (17, 96)]:
            res = cert_own(F(b), F(rr), K=K, Imax=120, P=P)
            var.append(dict(beta=b, r=rr, K=K, P=P, closed=res["closed"], I=res.get("I"), kappa_I=res.get("kappa_I")))
            print("A var", var[-1], flush=True)
    # negative controls: r >= r_A must not close; r just above the author's float r_cert should not close
    neg = []
    for b, rr in [("1/2", "174/100"), ("1/2", "1731/1000"), ("3/10", "135/100"), ("3/10", "1335/1000"),
                  ("2/5", "152/100")]:
        res = cert_own(F(b), F(rr), K=17, Imax=150)
        beta = float(F(b))
        neg.append(dict(beta=b, r=rr, r_over_rA=float(F(rr)) / math.sqrt((1 + beta) / (1 - beta)), closed=res["closed"],
                        reason=res.get("reason"), I=res.get("I")))
        print("A neg", neg[-1], flush=True)
    RES["parts"]["A"] = dict(ok=bool(ok_all), rows=rows, variants=var, negative_controls=neg,
                             sec=round(time.time() - t0, 1))


# =====================================================================================================  A2
def ss_bounds(n, r, J):
    """A_0..A_J of section 4: A_j = ceil(n r^(j-J)) for j < J, A_J = n + 1 (exact rational ceil)."""
    r = F(r)
    return [math.ceil(n * r ** (j - J)) for j in range(J)] + [n + 1]


def exact_maxEL_dp(n, m, bounds):
    """EXACT (double precision) max over all S subset of [n] of E_T L(S,T) for one uniform probe per stratum.
    State inside stratum j: (M = events before t, c = events of S in the stratum so far)."""
    N = n + m
    beta = m / N
    J = len(bounds) - 1
    W = np.arange(n + 2, dtype=float) - beta * n          # W_{J+1}(M) = M - beta n   (L of non-detection)
    W[n + 1] = -np.inf
    for j in range(J, 0, -1):
        a0, a1 = bounds[j - 1], bounds[j]
        ell = a1 - a0
        H = np.full((n + 2, ell + 2), -np.inf)
        cs = np.arange(ell + 1)
        H[:, : ell + 1] = (1 - cs / ell)[None, :] * np.where(np.isfinite(W), W, -1e300)[:, None]
        H[n + 1, :] = -np.inf
        Mv = np.arange(n + 1, dtype=float)
        for t in range(a1 - 1, a0 - 1, -1):
            det = (m / (N - t)) * (Mv - beta * t) / ell      # (1/ell) w_t D_t with D_t = M - beta t
            take = det[:, None] + H[1: n + 2, 1: ell + 2]
            H[: n + 1, : ell + 1] = np.maximum(H[: n + 1, : ell + 1], take)
        W = H[:, 0].copy()
        W[n + 1] = -np.inf
    return float(W[: bounds[0]].max())                       # M_0 = |S cap [1, A_0)| in 0..A_0-1


def relaxed_bound(n, m, bounds, K=129, G=4001):
    """n * sup_delta b_1(delta; alpha^(n), eps = beta/n) of Lemma P6B.3 (float, knots + dense c-grid)."""
    N = n + m
    beta = m / N
    alpha = [b / n for b in bounds]
    J = len(bounds) - 1
    xs = np.linspace(-beta * alpha[J], (1 - beta) * alpha[J], K)
    vs = xs + beta / n
    gam = np.linspace(0, 1, G)
    for j in range(J, 0, -1):
        a0, a1 = alpha[j - 1], alpha[j]
        ell = a1 - a0
        wlo, whi = w_true(a0, beta), w_true(a1, beta)
        prim = lambda z: np.where(z >= 0, whi, wlo) * z * z / 2
        nx = np.linspace(-beta * a0, (1 - beta) * a0, K)
        d = nx[:, None]
        c = gam[None, :] * ell
        det = (prim(d + (1 - beta) * c) - prim(d)) / ((1 - beta) * ell)
        cont = (1 - gam[None, :]) * np.interp(d + c - beta * ell, xs, vs)
        nv = (det + cont).max(axis=1)
        xs, vs = nx, nv
    return n * float(vs.max())


def part_A2():
    t0 = time.time()
    rows = []
    ok = True
    cases = [(480, 480, "69/40", [1, 2, 3, 4, 5]), (240, 240, "69/40", [1, 2, 3, 4]),
             (200, 600, "529/200", [1, 2, 3]), (300, 450, "1999/1000", [1, 2, 3, 4]),
             (350, 150, "53/40", [1, 2, 4, 6])]
    for n, m, rr, Js in cases:
        beta = m / (n + m)
        r = float(F(rr))
        khat = beta * (1 + beta) / r ** 2
        Cb = beta * (1 - beta) + (r - 1) * khat
        for J in Js:
            bd = ss_bounds(n, rr, J)
            if any(bd[i] >= bd[i + 1] for i in range(J)) or bd[0] < 1:
                continue
            ex = exact_maxEL_dp(n, m, bd)
            ub = relaxed_bound(n, m, bd)
            good = ex <= ub * (1 + 1e-6) + 1e-9
            ok &= good
            rows.append(dict(n=n, m=m, beta=beta, r=rr, J=J, bounds=bd, exact_maxEL=ex, relaxed_bound=ub,
                             ratio_exact_over_bound=ex / ub, maxEL_over_n_times_rJ=ex / n * r ** J,
                             asymptotic_constant_beta1mbeta_plus_rm1_khat=Cb,
                             note="constraint |S|<=m ignored (relaxation)" if n > m else "", ok=bool(good)))
            print("A2", rows[-1], flush=True)
    RES["parts"]["A2"] = dict(ok=bool(ok), rows=rows, sec=round(time.time() - t0, 1))


# =====================================================================================================  B
def ss_exact_enum(n, m, bounds):
    """Exact (Fraction) evaluation of SS on every S subset of [n], |S| <= min(m,n), from the definition of G_T:
    E Y(S) (hypergeometric means for the uniform fallback / advised phase) and E L(S)."""
    N = n + m
    beta = F(m, N)
    strata = [list(range(bounds[j - 1], bounds[j])) for j in range(1, len(bounds))]
    Ts = list(itertools.product(*strata))
    J = len(strata)
    worstY = None
    bestL = None
    sandwich_viol = 0
    for mask in range(1 << n):
        S = [i + 1 for i in range(n) if mask >> i & 1]
        k = len(S)
        if k > min(m, n):
            continue
        Sset = set(S)
        EY = F(0)
        EL = F(0)
        for T in Ts:
            hit = [t for t in T if t in Sset]
            if hit:
                tau = min(hit)
                s = sum(1 for t in T if t < tau)
                M = sum(1 for q in S if q < tau)
                b = m - s - 1
                assert 0 <= b <= N - tau
                y = 1 + F(b * (m - M - 1), N - tau)
                L = F(m, N - tau) * (M - beta * tau)
            else:
                y = F((m - J) * (m - k), m)
                L = k - beta * n
            if not (L - 1 <= beta * m - y <= L + J):
                sandwich_viol += 1
            EY += y
            EL += L
        EY /= len(Ts)
        EL /= len(Ts)
        worstY = EY if worstY is None or EY < worstY else worstY
        bestL = EL if bestL is None or EL > bestL else bestL
    gap = beta - worstY / m
    return dict(gap=gap, maxEL=bestL, sandwich_viol=sandwich_viol, J=J)


def na_lp_own(n, m, x, uniform=False):
    """Own LP for the class NA (trust-mode probing arbitrary; after the first hit at (t, A) a non-adaptive continuation
    with marginals y_j on blocks j > t, sum y <= m - |A| - 1; advised phase collapsed).  Returns rho (robustness)."""
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    N = n + m
    idx = {}
    nv = 0
    for t in range(1, n + 1):
        for A in range(1 << (t - 1)):
            if bin(A).count("1") > m:
                continue
            idx[("s", t, A)] = nv; nv += 1
            if bin(A).count("1") < m:
                idx[("a", t, A)] = nv; nv += 1
                for j in range(t + 1, n + 1):
                    idx[("y", t, A, j)] = nv; nv += 1
    z = nv
    Re, Ce, Ve, be = [], [], [], []
    Ru, Cu, Vu, bu = [], [], [], []
    re = ru = 0
    for t in range(1, n + 1):
        for A in range(1 << (t - 1)):
            if ("s", t, A) not in idx:
                continue
            Re.append(re); Ce.append(idx[("s", t, A)]); Ve.append(1.0)
            if ("a", t, A) in idx:
                Re.append(re); Ce.append(idx[("a", t, A)]); Ve.append(1.0)
            if t == 1:
                be.append(1.0)
            else:
                last = (A >> (t - 2)) & 1
                pA = A & ~(1 << (t - 2))
                Re.append(re); Ce.append(idx[("a" if last else "s", t - 1, pA)]); Ve.append(-1.0); be.append(0.0)
            re += 1
            if ("a", t, A) not in idx:
                continue
            a = idx[("a", t, A)]
            bud = m - bin(A).count("1") - 1
            for j in range(t + 1, n + 1):
                y = idx[("y", t, A, j)]
                if uniform:
                    Re += [re, re]; Ce += [y, a]; Ve += [1.0, -min(1.0, bud / (N - t))]; be.append(0.0); re += 1
                else:
                    Ru += [ru, ru]; Cu += [y, a]; Vu += [1.0, -1.0]; bu.append(0.0); ru += 1
            if t < n and not uniform:
                for j in range(t + 1, n + 1):
                    Ru.append(ru); Cu.append(idx[("y", t, A, j)]); Vu.append(1.0)
                Ru.append(ru); Cu.append(a); Vu.append(-float(bud)); bu.append(0.0); ru += 1
    for S in range(1 << n):
        k = bin(S).count("1")
        if k > min(m, n):
            continue
        c = (m - k) / m
        # m z - sum coef * var <= m - k
        for t in range(1, n + 1):
            free = [j for j in range(t - 1) if not (S >> j) & 1]
            inS = (S >> (t - 1)) & 1
            for sub in range(1 << len(free)):
                A = 0
                for q, j in enumerate(free):
                    if sub >> q & 1:
                        A |= 1 << j
                if ("a", t, A) not in idx:
                    continue
                Ru.append(ru); Cu.append(idx[("a", t, A)]); Vu.append(-((1.0 if inS else 0.0) - c))
                if inS:
                    for j in range(t + 1, n + 1):
                        Ru.append(ru); Cu.append(idx[("y", t, A, j)]); Vu.append(-((1.0 if (S >> (j - 1)) & 1 else 0.0) - c))
        Ru.append(ru); Cu.append(z); Vu.append(float(m)); bu.append(float(m - k)); ru += 1
    for key, v in idx.items():
        if key[0] == "a":
            Ru.append(ru); Cu.append(v); Vu.append(1.0)
    bu.append(float(x)); ru += 1
    Aub = coo_matrix((Vu, (Ru, Cu)), shape=(ru, nv + 1)).tocsr()
    Aeq = coo_matrix((Ve, (Re, Ce)), shape=(re, nv + 1)).tocsr()
    res = linprog(np.r_[np.zeros(nv), -1.0], A_ub=Aub, b_ub=np.array(bu), A_eq=Aeq, b_eq=np.array(be),
                  bounds=[(0, None)] * nv + [(None, None)], method="highs")
    if res.status != 0:
        raise RuntimeError(res.message)
    return -res.fun


def part_B():
    t0 = time.time()
    for _d in ("code", "theory"):  # working folder: code/; repository: theory/
        sys.path.insert(0, str(TOPIC / _d))
    import p6_core
    out = dict()
    # ---- B1: SS_x(r) exact at small n against the optimal SPV value
    rows = []
    ok1 = True
    spv_cache = {}
    for n, m, rr in [(10, 10, "69/40"), (10, 15, "1999/1000"), (10, 30, "529/200"), (9, 6, "3/2"), (8, 8, "69/40"),
                     (9, 9, "69/40")]:
        beta = F(m, n + m)
        for J in (1, 2, 3):
            bd = ss_bounds(n, rr, J)
            if any(bd[i] >= bd[i + 1] for i in range(J)):
                continue
            e = ss_exact_enum(n, m, bd)
            if (n, m) not in spv_cache:
                spv_cache[(n, m)] = p6_core.SPVLP(n, m)
            rho_spv = spv_cache[(n, m)].solve(float(J))[0]
            g_spv = float(beta) - rho_spv
            dp = exact_maxEL_dp(n, m, bd) if n <= m else None
            mg = m * e["gap"]
            sand = (e["maxEL"] - 1 <= mg <= e["maxEL"] + J) and e["sandwich_viol"] == 0
            good = sand and g_spv <= float(e["gap"]) + 1e-8 and (dp is None or abs(dp - float(e["maxEL"])) < 1e-9)
            ok1 &= bool(good)
            rows.append(dict(n=n, m=m, r=rr, J=J, bounds=bd, gap_SS_exact=float(e["gap"]), g_SPV_opt_LP=g_spv,
                             ratio_SS_over_SPVopt=float(e["gap"]) / g_spv if g_spv > 1e-12 else None,
                             maxEL=float(e["maxEL"]), m_gap=float(mg), sandwich_ok=bool(sand), maxEL_dp=dp, ok=bool(good)))
            print("B1", rows[-1], flush=True)
    out["B1_SS_vs_SPVopt"] = dict(ok=bool(ok1), rows=rows)
    # ---- B2: ordering against p6b_na.json
    data = json.loads((TOPIC / "results" / "v4" / "p6b_na.json").read_text(encoding="utf-8"))["rows"]
    viol_stored = sum(1 for r_ in data if "g_opt" in r_ and r_.get("g_opt") is not None
                      and not (r_["g_opt"] <= r_["g_NA"] + 1e-8 <= r_["g_SPV"] + 2e-8))
    n_with_opt = sum(1 for r_ in data if r_.get("g_opt") is not None)
    rows = []
    ok2 = viol_stored == 0
    maxd = dict(opt=0.0, spv=0.0, na=0.0, na_uniform_vs_spv=0.0)
    lp_cache = {}
    sample = [r_ for r_ in data if r_.get("g_opt") is not None and (r_["n"] <= 8 or (r_["n"], r_["m"]) in [(9, 9), (10, 10)])]
    for r_ in sample:
        n, m, x = r_["n"], r_["m"], r_["x"]
        beta = m / (n + m)
        t1 = time.time()
        row = dict(n=n, m=m, x=x, stored=dict(g_opt=r_["g_opt"], g_NA=r_["g_NA"], g_SPV=r_["g_SPV"]))
        if n <= 9:
            if ("c", n, m) not in lp_cache:
                lp_cache.clear()
                lp_cache[("c", n, m)] = p6_core.CollapsedLP(n, m)
                lp_cache[("s", n, m)] = p6_core.SPVLP(n, m)
            g_opt = beta - lp_cache[("c", n, m)].solve(float(x))[0]
            row["g_opt_re"] = g_opt
            maxd["opt"] = max(maxd["opt"], abs(g_opt - r_["g_opt"]))
        else:
            if ("s", n, m) not in lp_cache:
                lp_cache.clear()
                lp_cache[("s", n, m)] = p6_core.SPVLP(n, m)
            g_opt = None
        g_spv = beta - lp_cache[("s", n, m)].solve(float(x))[0]
        row["g_SPV_re"] = g_spv
        maxd["spv"] = max(maxd["spv"], abs(g_spv - r_["g_SPV"]))
        g_na = None
        if n <= 7:
            g_na = beta - na_lp_own(n, m, x)
            row["g_NA_own"] = g_na
            maxd["na"] = max(maxd["na"], abs(g_na - r_["g_NA"]))
            if n <= 6:
                g_u = beta - na_lp_own(n, m, x, uniform=True)
                maxd["na_uniform_vs_spv"] = max(maxd["na_uniform_vs_spv"], abs(g_u - g_spv))
        lo = g_opt if g_opt is not None else r_["g_opt"]
        mid = g_na if g_na is not None else r_["g_NA"]
        good = lo <= mid + 1e-7 and mid <= g_spv + 1e-7
        row["ok"] = bool(good)
        row["sec"] = round(time.time() - t1, 1)
        ok2 &= bool(good)
        rows.append(row)
        print("B2", row, flush=True)
    ok2 &= maxd["opt"] < 1e-6 and maxd["spv"] < 1e-6 and maxd["na"] < 1e-6 and maxd["na_uniform_vs_spv"] < 1e-6
    out["B2_ordering"] = dict(ok=bool(ok2), stored_rows=len(data), stored_rows_with_g_opt=n_with_opt,
                              stored_violations=viol_stored, recomputed_cells=len(rows), max_abs_diff=maxd, rows=rows)
    out["ok"] = bool(ok1 and ok2)
    out["sec"] = round(time.time() - t0, 1)
    RES["parts"]["B"] = out


# =====================================================================================================  C
def cw_brute(beta, r, J, cells_per_a0, include_prefix=True):
    """Constant-weight model, S = union of grid cells of width h = a_0 / cells_per_a0. Exact Fraction enumeration of
    ALL cell unions.  Returns (max value, argmax pattern per stratum, whether every argmax is front-loaded)."""
    beta, r = F(beta), F(r)
    a0 = r ** (-J)
    h = a0 / cells_per_a0
    strata = []
    a = a0
    for j in range(J):
        ell = a * (r - 1)
        nc = ell / h
        assert nc.denominator == 1, "stratum not on the grid"
        strata.append((a, ell, int(nc)))
        a *= r
    npre = cells_per_a0 if include_prefix else 0
    nbits = npre + sum(s[2] for s in strata)
    best = None
    arg = []
    for mask in range(1 << nbits):
        if include_prefix:
            pre = bin(mask & ((1 << npre) - 1)).count("1")
            D = pre * h - beta * a0
        else:
            D = (1 - beta) * a0
        G = F(1)
        tot = F(0)
        off = npre
        for (a, ell, nc) in strata:
            seen = F(0)
            for q in range(nc):
                if mask >> (off + q) & 1:
                    y0 = q * h
                    # (beta/ell) * int_{y0}^{y0+h} [D + seen + (y - y0) - beta y] dy
                    tot += G * beta / ell * (h * (D + seen - beta * y0) + (1 - beta) * h * h / 2)
                    seen += h
            G *= 1 - seen / ell
            D += seen - beta * ell
            off += nc
        tot += G * beta * D
        if best is None or tot > best:
            best = tot
            arg = [mask]
        elif tot == best:
            arg.append(mask)

    def front_loaded(mask):
        off = npre
        for (_, _, nc) in strata:
            bits = [(mask >> (off + q)) & 1 for q in range(nc)]
            if any(bits[i] < bits[i + 1] for i in range(nc - 1)):
                return False
            off += nc
        return True

    return best, [m_ for m_ in arg], any(front_loaded(m_) for m_ in arg), all(front_loaded(m_) for m_ in arg), strata, npre


def cw_recursion_grid(beta, r, strata, a0):
    """backward recursion kappa_j = max_{d in multiples of 1/nc_j} [beta(1-beta)d^2/2 + (1-d)(beta(d-beta) + r kappa_{j+1})]"""
    beta, r = F(beta), F(r)
    kap = F(0)
    for (_, _, nc) in reversed(strata):
        kap = max(beta * (1 - beta) * F(q, nc) ** 2 / 2 + (1 - F(q, nc)) * (beta * (F(q, nc) - beta) + r * kap)
                  for q in range(nc + 1))
    return beta * (1 - beta) * a0 + strata[0][1] * kap


def T_cont(k, beta, r):
    e = min(1.0, max(0.0, r * k / (beta * (1 + beta))))
    return beta * (1 - beta) / 2 - beta * (1 + beta) * e * e / 2 + r * e * k


def cw_forward(beta, r, J, dens):
    """explicit S: [0,a_0) full, stratum j front-loaded with density dens[j]; forward evaluation of E Lambda."""
    a = r ** (-J)
    D = (1 - beta) * a
    G, tot = 1.0, 0.0
    for d in dens:
        ell = a * (r - 1)
        c = d * ell
        tot += G * beta / ell * (c * D + (1 - beta) * c * c / 2)
        G *= 1 - d
        D += c - beta * ell
        a *= r
    return tot + G * beta * D


def part_C():
    t0 = time.time()
    rows = []
    ok = True
    for b, rr, J, cpa, pre in [("3/5", "2", 3, 2, True), ("3/4", "2", 3, 2, True), ("9/10", "2", 3, 2, True),
                               ("1/2", "3/2", 2, 4, True), ("2/5", "3/2", 2, 4, True), ("1/2", "3/2", 3, 8, False),
                               ("3/10", "2", 3, 2, True), ("1/2", "2", 3, 2, True)]:
        if pre is False and J == 3 and rr == "3/2":
            cpa_ = 8                      # h = 1/27: strata of 4, 6, 9 cells (19 bits)
        else:
            cpa_ = cpa
        best, arg, any_fl, all_fl, strata, npre = cw_brute(b, rr, J, cpa_, include_prefix=pre)
        a0 = F(rr) ** (-J)
        rec_grid = cw_recursion_grid(b, rr, strata, a0)
        beta, r = float(F(b)), float(F(rr))
        k = 0.0
        for _ in range(J):
            k = T_cont(k, beta, r)
        rec_cont = beta * (1 - beta) * float(a0) + float(strata[0][1]) * k
        prefix_full = all((m_ & ((1 << npre) - 1)) == (1 << npre) - 1 for m_ in arg) if pre else None
        good = (best == rec_grid) and any_fl and float(best) <= rec_cont + 1e-12 and (prefix_full in (True, None))
        ok &= bool(good)
        rows.append(dict(beta=b, r=rr, r_le_rA=r <= math.sqrt((1 + beta) / (1 - beta)) + 1e-12, J=J,
                         cells=[s[2] for s in strata], prefix_cells=npre, subsets=1 << (npre + sum(s[2] for s in strata)),
                         brute_max=float(best), recursion_on_grid=float(rec_grid), exact_equal=bool(best == rec_grid),
                         recursion_continuous=rec_cont, rel_gap_cont=(rec_cont - float(best)) / rec_cont,
                         argmax_count=len(arg), some_argmax_front_loaded=bool(any_fl), all_argmax_front_loaded=bool(all_fl),
                         prefix_full_in_argmax=prefix_full, ok=bool(good)))
        print("C brute", rows[-1], flush=True)
    # fixed point (b) and plateau (c)
    fp = []
    for beta in (0.1, 0.3, 0.5, 0.6, 0.75, 0.9):
        rA = math.sqrt((1 + beta) / (1 - beta))
        for fr in (0.5, 0.9, 0.99, 1.0):
            r = 1 + (rA - 1) * fr if fr < 1 else rA
            disc = max(0.0, 1 - r * r * (1 - beta) / (1 + beta))
            kstar = beta * (1 + beta) * (1 - math.sqrt(disc)) / r ** 2
            k = 0.0
            mono = True
            for _ in range(200000 if fr == 1.0 else 3000):
                k2 = T_cont(k, beta, r)
                mono &= k2 >= k - 1e-15
                k = k2
            tol = 2e-4 if fr == 1.0 else 1e-9          # at r = r_A the convergence is only O(1/J)
            good = mono and k <= kstar + 1e-12 and kstar - k < tol and abs(T_cont(kstar, beta, r) - kstar) < 1e-12
            ok &= bool(good)
            fp.append(dict(beta=beta, r=r, r_over_rA=r / rA, kappa_star=kstar, iterate=k, monotone=bool(mono), ok=bool(good)))
        for fr in (1.01, 1.05, 1.3):
            r = rA * fr
            vals = []
            for J in (10, 40, 160, 400):
                kap = [0.0]
                for _ in range(J):
                    kap.append(T_cont(kap[-1], beta, r))
                # greedy densities: stratum j (1 = first) uses kappa_{j+1} = T^(J-j)(0)
                dens = []
                for j in range(1, J + 1):
                    kn = kap[J - j]
                    e = min(1.0, max(0.0, r * kn / (beta * (1 + beta))))
                    dens.append(1 - e)
                formula = beta * (1 - beta) * r ** (-J) + r ** (-J) * (r - 1) * kap[J]
                fwd = cw_forward(beta, r, J, dens)
                vals.append((J, formula, fwd))
            # (c): value bounded below by a positive constant independent of J (it may be tiny near r_A):
            # require formula = forward evaluation of an explicit S, and no decay from J = 160 to J = 400
            good = all(abs(f - g) <= 1e-9 * abs(f) for _, f, g in vals) and vals[-1][1] >= 0.99 * vals[-2][1] \
                and vals[-1][1] > 1e3 * r ** (-400)
            ok &= bool(good)
            fp.append(dict(beta=beta, r=r, r_over_rA=fr, plateau=[dict(J=J, formula=f, forward_explicit_S=g) for J, f, g in vals],
                           ok=bool(good)))
    for f_ in fp:
        print("C fp", f_, flush=True)
    RES["parts"]["C"] = dict(ok=bool(ok), brute=rows, fixed_point_and_plateau=fp, sec=round(time.time() - t0, 1))


def main():
    t0 = time.time()
    if OUT.exists() and ONLY:
        try:
            RES["parts"] = json.loads(OUT.read_text(encoding="utf-8")).get("parts", {})
        except Exception:
            pass
    if want("C"):
        part_C()
    if want("A"):
        part_A()
    if want("A2"):
        part_A2()
    if want("B"):
        part_B()
    RES["all_ok"] = all(p.get("ok") for p in RES["parts"].values())
    RES["elapsed_sec_last_call"] = round(time.time() - t0, 1)
    OUT.write_text(json.dumps(RES, indent=1, default=str), encoding="utf-8")
    print("all_ok", RES["all_ok"], {k: v.get("ok") for k, v in RES["parts"].items()}, RES["elapsed_sec_last_call"], "s")


if __name__ == "__main__":
    main()
