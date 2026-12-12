# -*- coding: utf-8 -*-
"""p6c_cert.py -- P6C Viec 1: exact rational certificate for Theorem P6C.1 (hybrid policy H(r_e, i_J; r, f, L)),
see P6/THEORY_P6C_03.md.

Policy: shallow part [u_J, 1] = SS(r_e) of P6B (uniform probe, ratio r_e), u_J = r_e^{-i_J};
deep part = geometric strata of ratio r, one probe per stratum, relative position with density f, piecewise
constant on L equal cells (f rational, sum f_i / L = 1).
Certificate (all exact Fractions):
  (1) shallow: P6B certificate C(beta, r_e, 17, I_e) closes (code/p6b_cert.py, exact mode) and i_J >= I_e;
  (2) deep: T := max_{theta in [0,1]^L} Phi_kappa(theta) computed EXACTLY (active-set enumeration, 3^L systems),
      mu_f := kappa - T > 0, where
         Phi_kappa(theta) = -(beta/(2L^2)) theta'M theta + (1/L) a'theta + r kappa - beta^2,
         M_ii = (1+beta) f_i, M_ik = f_min(i,k), a_i = beta + f_i (beta^2 (1 - (i-1)/L) - r kappa);
  (3) perturbation at the junction: pi(u_J) = (1-beta)^2 r u_J / (r-1) <= mu_f;
  (4) junction: kappahat(r_e) (r_e - 1) <= kappa (r - 1), kappahat(r_e) = beta(1+beta)/r_e^2.
Then for every integer x > i_J: limsup_m (beta - rho_SPV(N,m,x)) <= ((1-beta)/beta) C r^{-x},
  C = [beta(1-beta) + kappa (r-1)] (r/r_e)^{i_J}.
Output: results/v4/p6c_cert.json
"""
from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

TOPIC = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
OUT = TOPIC / "results" / "v4" / "p6c_cert.json"


def quad_exact(beta, r, kappa, f):
    """Hessian H (in theta), gradient g, constant: Phi = 1/2 th'H th + g'th + const (exact)."""
    L = len(f)
    H = [[Fr(0)] * L for _ in range(L)]
    for i in range(L):
        for k in range(L):
            Mik = (1 + beta) * f[i] if i == k else f[min(i, k)]
            H[i][k] = -beta * Mik / (L * L)
    g = [(beta + f[i] * (beta * beta * (1 - Fr(i, L)) - r * kappa)) / L for i in range(L)]
    const = r * kappa - beta * beta
    return H, g, const


def phi_val(H, g, const, th):
    L = len(th)
    q = sum(H[i][k] * th[i] * th[k] for i in range(L) for k in range(L))
    return q / 2 + sum(g[i] * th[i] for i in range(L)) + const


def solve(A, B):
    """exact Gaussian elimination: A (n x n) X = B (n x m); returns X or None if singular."""
    n = len(A)
    if n == 0:
        return [[] for _ in range(len(B[0]) if B else 0)]
    m = len(B[0])
    Mt = [list(A[i]) + list(B[i]) for i in range(n)]
    for c in range(n):
        p = next((i for i in range(c, n) if Mt[i][c] != 0), None)
        if p is None:
            return None
        Mt[c], Mt[p] = Mt[p], Mt[c]
        piv = Mt[c][c]
        for i in range(n):
            if i != c and Mt[i][c] != 0:
                fct = Mt[i][c] / piv
                Mt[i] = [a - fct * b for a, b in zip(Mt[i], Mt[c])]
    return [[Mt[i][n + j] / Mt[i][i] for i in range(n)] for j in range(m)]   # m solutions of length n


def box_max_exact(H, g, const):
    """exact max over [0,1]^L: enumerate free sets F; fixed coordinates at 0/1; skip singular H_FF (a maximiser
    then also lies on a lower face, see THEORY_P6C section 2)."""
    L = len(g)
    best, arg, count = None, None, 0
    for mask in range(1 << L):
        F = [i for i in range(L) if mask >> i & 1]
        X = [i for i in range(L) if not mask >> i & 1]
        assigns = []
        for am in range(1 << len(X)):
            assigns.append([Fr((am >> j) & 1) for j in range(len(X))])
        if F:
            A = [[H[i][k] for k in F] for i in F]
            B = [[-(g[i] + sum(H[i][X[j]] * asg[j] for j in range(len(X)))) for asg in assigns] for i in F]
            sols = solve(A, B)
            if sols is None:
                continue
        else:
            sols = [[] for _ in assigns]
        for asg, sF in zip(assigns, sols):
            if any(v < 0 or v > 1 for v in sF):
                continue
            th = [Fr(0)] * L
            for i, v in zip(F, sF):
                th[i] = v
            for i, v in zip(X, asg):
                th[i] = v
            val = phi_val(H, g, const, th)
            count += 1
            if best is None or val > best:
                best, arg = val, th
    return best, arg, count


def psd_exact(Mm):
    """LDL^T test of positive semidefiniteness (exact); returns min pivot (None if a zero pivot with nonzero row)."""
    n = len(Mm)
    A = [row[:] for row in Mm]
    piv = []
    for c in range(n):
        d = A[c][c]
        piv.append(d)
        if d == 0:
            if any(A[c][k] != 0 for k in range(c + 1, n)):
                return False, piv
            continue
        for i in range(c + 1, n):
            fct = A[i][c] / d
            for k in range(c, n):
                A[i][k] -= fct * A[c][k]
    return all(p >= 0 for p in piv), piv


def deep_check(beta, r, f, kappa):
    beta, r, kappa = Fr(beta), Fr(r), Fr(kappa)
    f = [Fr(v) for v in f]
    L = len(f)
    assert sum(f) == L, "sum f_i / L must be 1"
    assert all(v >= 0 for v in f)
    H, g, const = quad_exact(beta, r, kappa, f)
    T, arg, cnt = box_max_exact(H, g, const)
    Mm = [[(1 + beta) * f[i] if i == k else f[min(i, k)] for k in range(L)] for i in range(L)]
    psd, piv = psd_exact(Mm)
    return dict(T=T, mu=kappa - T, argmax=arg, kkt_points=cnt, M_psd=psd, M_min_pivot=float(min(piv)))


def certify_hybrid(beta, r, f, kappa, r_e, i_J=None, shallow=None):
    """full certificate; shallow = result dict of p6b_cert.certify(beta, r_e, 17, exact=True) (closed, I)."""
    import p6b_cert
    t0 = time.time()
    B, R, Re, K = Fr(beta), Fr(r), Fr(r_e), Fr(kappa)
    res = dict(beta=str(beta), r=str(r), L=len(f), f=[str(v) for v in f], kappa=str(kappa), r_e=str(r_e))
    if shallow is None:
        shallow = p6b_cert.certify(B, Re, K=17, I_max=1000, exact=True)
    res["shallow_closed"] = bool(shallow.get("closed"))
    res["I_e"] = shallow.get("I")
    dc = deep_check(B, R, f, K)
    mu = dc["mu"]
    res.update(T=float(dc["T"]), mu_f=float(mu), M_psd=dc["M_psd"], kkt_points=dc["kkt_points"],
               argmax=[float(v) for v in dc["argmax"]])
    kh_e = B * (1 + B) / (Re * Re)
    junction = kh_e * (Re - 1) <= K * (R - 1)
    res["junction_lhs"], res["junction_rhs"], res["junction_ok"] = float(kh_e * (Re - 1)), float(K * (R - 1)), junction
    ok = res["shallow_closed"] and mu > 0 and junction
    if ok:
        need = mu * (R - 1) / ((1 - B) ** 2 * R)      # u_J <= need
        i = max(res["I_e"], 1)
        while Re ** (-i) > need:
            i += 1
        if i_J is not None:
            assert i_J >= i
            i = i_J
        uJ = Re ** (-i)
        pi = (1 - B) ** 2 * R * uJ / (R - 1)
        assert pi <= mu
        C = (B * (1 - B) + K * (R - 1)) * (R / Re) ** i
        res.update(i_J=i, u_J=float(uJ), pi_uJ=float(pi), C=float(C), log10_C=math.log10(float(C)),
                   gap_constant=float((1 - B) / B * C), exponent=math.log(float(R)),
                   r_over_rB=float(R * (1 - B)), frac_of_barrier=math.log(float(R)) / -math.log(float(1 - B)))
    res["closed"] = bool(ok)
    res["sec"] = round(time.time() - t0, 1)
    return res


def main():
    spec_file = sys.argv[1] if len(sys.argv) > 1 else None
    specs = json.loads(Path(spec_file).read_text(encoding="utf-8")) if spec_file else []
    specs = specs["specs"] if isinstance(specs, dict) else specs   # P9 (REVIEW_v5 MAJOR-B1): results/v4/p6c_specs.json
    R = json.loads(OUT.read_text(encoding="utf-8")) if OUT.exists() else dict(script="code/p6c_cert.py", rows=[])
    t0 = time.time()
    for sp in specs:
        res = certify_hybrid(sp["beta"], sp["r"], sp["f"], sp["kappa"], sp["r_e"])
        res["label"] = sp.get("label", "")
        R["rows"] = [e for e in R["rows"] if e.get("label") != res["label"] or not res["label"]] + [res]
        print({k: v for k, v in res.items() if k not in ("argmax",)}, flush=True)
        OUT.write_text(json.dumps(R, indent=1), encoding="utf-8")
    R["elapsed_last_sec"] = round(time.time() - t0, 1)
    OUT.write_text(json.dumps(R, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
