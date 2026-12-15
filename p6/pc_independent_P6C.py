# -*- coding: utf-8 -*-
"""pc_independent_P6C.py -- independent re-computation for the proof check of phase P6C (hybrid policy and interval certificates).

Written by the checker from the definitions in p6/THEORY_P6C_03.md and the paper. It does NOT import
theory/p6c_*.py, theory/p6b_cert.py or any other author script; it only READS the author's result files
(results/v4/p6c_specs.json, p6c_cert.json, p6c_interval.json, *.md tables) to compare.

Parts
  A  Theorem P6C.1: all 10 hybrid certificates (exact Fractions): own shallow certificate (relaxed Bellman recursion on
     17 knots, piecewise-quadratic exact maximisation, rounding up to 2^-64), own exact box-QP maximum (3^L face
     enumeration), mu_f, junction, pi(u_J), minimal i_J; KKT cross-check of the maximiser; ratio table.
  B  negative controls for A (must NOT close): i_J - 1; r raised by 1 % (kappa scan); kappa halved; f = 1 with r > r_A;
     r = r_B (Prop P6C.2); plus a positive control f = 1, r < r_A against the closed form of Prop P6B.2.
  C  Theorem P6C.5: interval certificates (own code), all 60 intervals; soundness spot check (point recursion at beta inside
     the interval on the same knots is dominated knot by knot); dense-grid check of the piecewise maximisation;
     negative controls (next theta up; r >= r_A(b0)).
  D  Corollary P6C.8: hybrid interval certificates, all 18 intervals; check of Lemma P6C.7 (T(beta) <= T_int at b0, mid, b1);
     negative controls (widened interval, r raised).
  E  integrity of results/v4/p6c_interval.json (no r <= 1, contiguity, duplicates, removed entry) and tables vs JSON;
     per-interval minima of ln r / ln r_A(beta) and ln r / ln(1/(1-beta)).
  F  brute force of the stratum step of Lemma P6C.0 (all subsets of a small stratum, true weights m/(N-y)).
  G  constants of Prop P6C.3 on a fine beta grid (rbar > r_A needed by the proof).
  H  exploratory (checker's own): a certificate with the author's f at beta = 1/2, L = 8 and r = 1949/1000.
Output: P6/pc_independent_P6C.json
"""
import bisect
import itertools
import json
import math
import random
import re
import sys
import time
from fractions import Fraction as F
from pathlib import Path

TOPIC = Path(__file__).resolve().parents[1]
RES = TOPIC / "results" / "v4"
OUT = Path(__file__).resolve().parent / "pc_independent_P6C.json"
SCALE = 1 << 64
T00 = time.time()
REPORT = {}


def up(x):
    return F(-((-x.numerator * SCALE) // x.denominator), SCALE)


def down(x):
    return F((x.numerator * SCALE) // x.denominator, SCALE)


# ----------------------------------------------------------------------------------------------------------------
# relaxed Bellman recursion of SS(r) at the exact geometric boundaries, valid for every beta in [b0, b1]
# (b0 = b1 gives the point certificate of P6B).  Normalisation: stratum i (from the end) = [r^-i, r^(1-i)), values
# and deficits in units of r^-i, g = occupied fraction of the stratum.
# ----------------------------------------------------------------------------------------------------------------
def quad_max(c2, c1, c0, a, b):
    best = max((c2 * a + c1) * a + c0, (c2 * b + c1) * b + c0)
    if c2 < 0:
        v = -c1 / (2 * c2)
        if a < v < b:
            best = max(best, (c2 * v + c1) * v + c0)
    return best


class PL:
    """piecewise linear interpolant on fixed knots"""

    def __init__(self, xs, vs):
        self.xs, self.vs = xs, vs
        self.sl = [(vs[j + 1] - vs[j]) / (xs[j + 1] - xs[j]) for j in range(len(xs) - 1)]

    def piece(self, x):
        j = bisect.bisect_right(self.xs, x) - 1
        j = min(len(self.xs) - 2, max(0, j))
        return j

    def affine(self, x):
        j = self.piece(x)
        return self.sl[j], self.vs[j] - self.sl[j] * self.xs[j]

    def __call__(self, x):
        s, c = self.affine(x)
        return s * x + c


def stratum_step(xs, U, d, r, b0, b1, wlo, wup, dense=None):
    """upper bound of the relaxed value at knot d: max_g P(g) + (1-g) r max_{v in [lo(g), hi(g)]} U(v)."""
    A = (1 - b0) * (r - 1)
    lo_of = lambda g: (d + (r - 1) * (g - b1)) / r
    hi_of = lambda g: (d + (r - 1) * (g - b0)) / r
    cuts = {F(0), F(1)}
    gz = None
    if d < 0:
        gz = -d / A
        if 0 < gz < 1:
            cuts.add(gz)
    for x in xs:
        for bb in (b0, b1):
            g = bb + (r * x - d) / (r - 1)
            if 0 < g < 1:
                cuts.add(g)
    cuts = sorted(cuts)
    best = None
    for a, b in zip(cuts, cuts[1:]):
        mid = (a + b) / 2
        if d + A * mid >= 0:                           # P(g) on this piece
            p2, p1, p0 = wup * A / 2, wup * d, ((wup - wlo) * d * d / (2 * A) if d < 0 else F(0))
        else:
            p2, p1, p0 = wlo * A / 2, wlo * d, F(0)
        cand = []
        for bb in (b0, b1):                            # window ends, affine in g
            s, c = U.affine((d + (r - 1) * (mid - bb)) / r)
            cand.append((s * (r - 1) / r, s * (d - (r - 1) * bb) / r + c))
        l, h = lo_of(mid), hi_of(mid)
        for x, v in zip(xs, U.vs):                     # knots strictly inside the window
            if l < x < h:
                cand.append((F(0), v))
        for e1, e0 in cand:
            val = quad_max(p2 - r * e1, p1 + r * (e1 - e0), p0 + r * e0, a, b)
            if best is None or val > best:
                best = val
    if dense:                                          # direct evaluation on a grid (no piecewise coefficients)
        worst = None
        for j in range(dense + 1):
            g = F(j, dense)
            z1 = d + A * g
            if d >= 0:
                P = wup * (d * g + A * g * g / 2)
            elif z1 <= 0:
                P = wlo * (d * g + A * g * g / 2)
            else:
                P = -wlo * d * d / (2 * A) + wup * z1 * z1 / (2 * A)
            l, h = lo_of(g), hi_of(g)
            W = max([U(l), U(h)] + [v for x, v in zip(xs, U.vs) if l <= x <= h])
            val = P + (1 - g) * r * W
            worst = val if worst is None or val > worst else worst
        return best, worst
    return best


def ss_certificate(b0, b1, r, K=17, Imax=200, knots=None, diverge=50, keep=False, dense_at=None):
    b0, b1, r = F(b0), F(b1), F(r)
    out = dict(b0=str(b0), b1=str(b1), r=str(r), K=K)
    if r <= 1:
        return dict(out, closed=False, why="r <= 1")
    mu = b0 / 2 * ((1 + b0) / r ** 2 - (1 - b0))
    if mu <= 0:
        return dict(out, closed=False, why="r >= r_A(b0)")
    khat = b0 * (1 + b0) / r ** 2
    lo, hi = knots if knots else (-b1, 1 - b0)
    xs = [lo + (hi - lo) * F(k, K - 1) for k in range(K)]
    vals = list(xs)
    hist, dense_gap = [], None
    for i in range(1, Imax + 1):
        a = r ** (-i)
        wlo = down(b0 / (1 - (1 - b0) * a))
        wup = up(b1 / (1 - (1 - b1) * a * r))
        U = PL(xs, vals)
        new = []
        for k, d in enumerate(xs):
            if dense_at and i in dense_at and k % 4 == 0:
                v, dv = stratum_step(xs, U, d, r, b0, b1, wlo, wup, dense=240)
                assert dv <= v, "dense grid exceeds piecewise maximum"
                dense_gap = max(dense_gap or 0.0, float(v - dv))
            else:
                v = stratum_step(xs, U, d, r, b0, b1, wlo, wup)
            new.append(up(v))
        vals = new
        if keep:
            hist.append(list(vals))
        kap = max(max(v - b0 * x, v - b1 * x) for v, x in zip(vals, xs)) / (r - 1)
        pi_next = (1 - b0) ** 2 * a * r / (r - 1)
        if kap <= khat and pi_next < mu:
            out.update(closed=True, I=i, kappa_I=float(kap), kappahat=float(khat), mu=float(mu), pi_next=float(pi_next))
            break
        if diverge and kap > diverge * khat:
            out.update(closed=False, why="kappa > %d kappahat at i=%d" % (diverge, i))
            break
    else:
        out.update(closed=False, why="not closed by I=%d" % Imax, kappa_last=float(kap), kappahat=float(khat))
    if dense_gap is not None:
        out["dense_grid_max_gap"] = dense_gap
    if keep:
        out["_hist"] = hist
    return out


# ----------------------------------------------------------------------------------------------------------------
# deep stratum: Phi_kappa(theta) and its exact maximum over the box
# ----------------------------------------------------------------------------------------------------------------
def phi_direct(beta, r, kappa, f, th):
    """Phi from the DEFINITION (Lemma P6C.1, before collecting terms), unit stratum length, delta = 0."""
    L = len(f)
    c = [t / L for t in th]
    det, mass, hit = F(0), F(0), F(0)
    for i in range(L):
        det += f[i] * beta * (c[i] * (mass - beta * F(i, L)) + (1 - beta) * c[i] ** 2 / 2)
        hit += f[i] * c[i]
        mass += c[i]
    return det + (1 - hit) * (beta * (mass - beta) + r * kappa)


def phi_coeffs(beta, r, kappa, f):
    """H, g, c with Phi = 1/2 th'H th + g'th + c, obtained by exact polynomial identification from phi_direct
    (second differences), NOT from the closed form of the note."""
    L = len(f)
    zero = [F(0)] * L
    c0 = phi_direct(beta, r, kappa, f, zero)
    e = lambda *idx: [F(1) if j in idx else F(0) for j in range(L)]
    one = [phi_direct(beta, r, kappa, f, e(i)) for i in range(L)]
    two = [phi_direct(beta, r, kappa, f, [F(2) if j == i else F(0) for j in range(L)]) for i in range(L)]
    H = [[F(0)] * L for _ in range(L)]
    g = [F(0)] * L
    for i in range(L):
        H[i][i] = two[i] - 2 * one[i] + c0
        g[i] = one[i] - c0 - H[i][i] / 2
    for i in range(L):
        for k in range(i + 1, L):
            H[i][k] = H[k][i] = phi_direct(beta, r, kappa, f, e(i, k)) - one[i] - one[k] + c0
    return H, g, c0


def note_coeffs(beta, r, kappa, f):
    """closed form stated in Lemma P6C.1 (for comparison)."""
    L = len(f)
    H = [[-beta * ((1 + beta) * f[i] if i == k else f[min(i, k)]) / L ** 2 for k in range(L)] for i in range(L)]
    g = [(beta + f[i] * (beta ** 2 * (1 - F(i, L)) - r * kappa)) / L for i in range(L)]
    return H, g, r * kappa - beta ** 2


def qval(H, g, c, th):
    n = len(g)
    return sum(H[i][k] * th[i] * th[k] for i in range(n) for k in range(n)) / 2 + sum(g[i] * th[i] for i in range(n)) + c


def lin_solve(A, b):
    n = len(A)
    M = [A[i][:] + [b[i]] for i in range(n)]
    for col in range(n):
        piv = next((i for i in range(col, n) if M[i][col] != 0), None)
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [v / pv for v in M[col]]
        for i in range(n):
            if i != col and M[i][col] != 0:
                fac = M[i][col]
                M[i] = [x - fac * y for x, y in zip(M[i], M[col])]
    return [M[i][n] for i in range(n)]


def box_max(H, g, c):
    """exact max of a quadratic over [0,1]^n: every face (each coordinate 0, 1 or free); a maximiser with minimal
    number of free coordinates has a nonsingular free block (Lemma P6C.2, re-derived), so singular blocks are skipped."""
    n = len(g)
    best, arg, npts, nsing = None, None, 0, 0
    for pat in itertools.product((0, 1, 2), repeat=n):
        free = [i for i in range(n) if pat[i] == 2]
        th = [F(pat[i]) if pat[i] != 2 else None for i in range(n)]
        if free:
            rhs = [-(g[i] + sum(H[i][k] * th[k] for k in range(n) if th[k] is not None)) for i in free]
            sol = lin_solve([[H[i][k] for k in free] for i in free], rhs)
            if sol is None:
                nsing += 1
                continue
            if any(s < 0 or s > 1 for s in sol):
                continue
            for i, s in zip(free, sol):
                th[i] = s
        v = qval(H, g, c, th)
        npts += 1
        if best is None or v > best:
            best, arg = v, th
    return best, arg, npts, nsing


def kkt_ok(H, g, th):
    n = len(g)
    for i in range(n):
        gr = g[i] + sum(H[i][k] * th[k] for k in range(n))
        if (0 < th[i] < 1 and gr != 0) or (th[i] == 0 and gr > 0) or (th[i] == 1 and gr < 0):
            return False
    return True


def is_psd(M):
    """exact: symmetric M is PSD iff symmetric Gaussian elimination never meets a negative pivot, nor a zero pivot
    with a nonzero entry in its row."""
    n = len(M)
    A = [row[:] for row in M]
    for c in range(n):
        if A[c][c] < 0:
            return False
        if A[c][c] == 0:
            if any(A[c][k] != 0 for k in range(c + 1, n)):
                return False
            continue
        for i in range(c + 1, n):
            fac = A[i][c] / A[c][c]
            for k in range(c, n):
                A[i][k] -= fac * A[c][k]
    return True


def cstar(beta):
    lo, hi = 1e-9, 1.0
    fn = lambda s: math.exp((1 - beta) * s) - 1 - s
    while fn(hi) < 0:
        hi *= 2
    lo = hi / 2
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if fn(mid) < 0 else (lo, mid)
    return math.log(1 + lo) / beta


# ----------------------------------------------------------------------------------------------------------------
def part_A():
    t0 = time.time()
    specs = json.loads((RES / "p6c_specs.json").read_text(encoding="utf-8"))["specs"]
    auth = {e["label"]: e for e in json.loads((RES / "p6c_cert.json").read_text(encoding="utf-8"))["rows"]}
    shallow, rows, ok_all = {}, [], True
    rnd = random.Random(1)
    for sp in specs:
        t1 = time.time()
        beta, r, kappa, re_ = F(sp["beta"]), F(sp["r"]), F(sp["kappa"]), F(sp["r_e"])
        f = [F(v) for v in sp["f"]]
        L = len(f)
        a = auth[sp["label"]]
        assert sum(f) == L and min(f) >= 0
        if (beta, re_) not in shallow:
            shallow[(beta, re_)] = ss_certificate(beta, beta, re_, K=17, Imax=300)
        sh = shallow[(beta, re_)]
        H, g, c = phi_coeffs(beta, r, kappa, f)
        same_formula = (H, g, c) == note_coeffs(beta, r, kappa, f)
        T, arg, npts, nsing = box_max(H, g, c)
        mu = kappa - T
        psd = is_psd([[(1 + beta) * f[i] if i == k else f[min(i, k)] for k in range(L)] for i in range(L)])
        # random points never exceed T (sanity of the enumeration)
        exceed = sum(1 for _ in range(3000) if qval(H, g, c, [F(rnd.randint(0, 64), 64) for _ in range(L)]) > T)
        j_l, j_r = beta * (1 + beta) / re_ ** 2 * (re_ - 1), kappa * (r - 1)
        iJ = a["i_J"]
        pi = lambda i: (1 - beta) ** 2 * r * re_ ** (-i) / (r - 1)
        i_min = sh.get("I", 10 ** 6)
        while pi(i_min) > mu and i_min < 10 ** 4:
            i_min += 1
        rA2 = (1 + beta) / (1 - beta)
        closed = bool(sh["closed"] and mu > 0 and j_l <= j_r and iJ >= sh["I"] and pi(iJ) <= mu and 1 < re_ and re_ ** 2 < rA2)
        b = float(beta)
        Cs, gam, lr = cstar(b), 1 + (1 - b) / b ** 2, math.log(float(r))
        row = dict(label=sp["label"], closed=closed, shallow_closed=sh["closed"], I_e=sh.get("I"), I_e_author=a["I_e"],
                   coefficients_equal_note_formula=same_formula, T=float(T), mu_f=float(mu), mu_f_author=a["mu_f"],
                   M_psd=psd, M_psd_author=a["M_psd"], kkt_points=npts, kkt_points_author=a["kkt_points"],
                   singular_blocks_skipped=nsing, argmax_kkt_ok=kkt_ok(H, g, arg), random_points_above_T=exceed,
                   junction_lhs=float(j_l), junction_rhs=float(j_r), i_J_author=iJ, i_J_min_own=i_min,
                   pi_uJ=float(pi(iJ)), pi_le_mu=pi(iJ) <= mu, exponent=lr, r_over_rB=float(r * (1 - beta)),
                   frac_of_barrier=lr / -math.log(1 - b), log10_C=math.log10(float((beta * (1 - beta) + kappa * (r - 1)) * (r / re_) ** iJ)),
                   Cstar=Cs, ratio_HS=Cs * gam, ratio_P6C=Cs / lr, reduction_vs_HS=lr * gam,
                   ratio_if_class_solved=Cs / -math.log(1 - b), class_bracket=-math.log(1 - b) / lr,
                   sec=round(time.time() - t1, 1))
        good = (closed and same_formula and sh["I"] == a["I_e"] and abs(float(mu) - a["mu_f"]) < 1e-15 and psd == a["M_psd"]
                and npts == a["kkt_points"] and i_min == iJ and exceed == 0 and row["argmax_kkt_ok"])
        row["ok"] = bool(good)
        ok_all &= bool(good)
        rows.append(row)
        print("A", {k: row[k] for k in ("label", "closed", "I_e", "mu_f", "i_J_min_own", "exponent", "ratio_P6C", "reduction_vs_HS", "ok", "sec")}, flush=True)
    REPORT["A_theorem_P6C1"] = dict(ok=ok_all, rows=rows, sec=round(time.time() - t0, 1))
    return specs, shallow


def min_gap_over_kappa(beta, r, f, kmax, n=40):
    """min over a kappa grid of T(kappa) - kappa (exact box maxima); T - kappa is convex in kappa."""
    best = None
    for j in range(n + 1):
        kap = kmax * F(j, n)
        H, g, c = note_coeffs(beta, r, kap, f)
        v = box_max(H, g, c)[0] - kap
        if best is None or v < best[0]:
            best = (v, kap)
    return best


def part_B(specs, shallow):
    t0 = time.time()
    rows, ok_all = [], True
    by = {s["label"]: s for s in specs}
    auth = {e["label"]: e for e in json.loads((RES / "p6c_cert.json").read_text(encoding="utf-8"))["rows"]}
    # (1) i_J - 1 (only meaningful when i_J > I_e): pi(u) must exceed mu_f
    for lab in ("beta=3/10 L=8", "beta=3/10 L=6", "beta=3/5 L=8", "beta=3/4 L=8"):
        s, a = by[lab], auth[lab]
        beta, r, kappa, re_ = F(s["beta"]), F(s["r"]), F(s["kappa"]), F(s["r_e"])
        f = [F(v) for v in s["f"]]
        mu = kappa - box_max(*note_coeffs(beta, r, kappa, f))[0]
        i = a["i_J"] - 1
        pi = (1 - beta) ** 2 * r * re_ ** (-i) / (r - 1)
        fails = pi > mu
        rows.append(dict(control="i_J - 1", label=lab, i=i, I_e=a["I_e"], pi=float(pi), mu_f=float(mu), fails_to_close=bool(fails)))
        ok_all &= bool(fails)
    # (2) r raised (same f): no kappa on a grid of [0, beta^2/(r-1)] closes (fixed points need kappa <= beta^2/(r-1))
    for lab, bump in (("beta=1/2 L=6", F(101, 100)), ("beta=3/10 L=6", F(101, 100)), ("beta=3/4 L=6", F(101, 100)),
                      ("beta=1/2 L=6", F(1003, 1000))):
        s = by[lab]
        beta, r, kappa = F(s["beta"]), F(s["r"]) * bump, F(s["kappa"])
        f = [F(v) for v in s["f"]]
        same_kappa = kappa - box_max(*note_coeffs(beta, r, kappa, f))[0]
        v, kap = min_gap_over_kappa(beta, r, f, beta ** 2 / (r - 1))
        fails = v > 0
        rows.append(dict(control="r * %s, same f" % bump, label=lab, mu_at_author_kappa=float(same_kappa),
                         min_T_minus_kappa_on_grid=float(v), at_kappa=float(kap), fails_to_close=bool(fails),
                         expected_to_fail=bump >= F(101, 100)))
        if bump >= F(101, 100):
            ok_all &= bool(fails)
    # (3) kappa halved: junction and/or mu must fail
    s = by["beta=1/2 L=8"]
    beta, r, kappa, re_ = F(s["beta"]), F(s["r"]), F(s["kappa"]) / 2, F(s["r_e"])
    f = [F(v) for v in s["f"]]
    mu = kappa - box_max(*note_coeffs(beta, r, kappa, f))[0]
    junction = beta * (1 + beta) / re_ ** 2 * (re_ - 1) <= kappa * (r - 1)
    rows.append(dict(control="kappa / 2", label=s["label"], mu_f=float(mu), junction_ok=bool(junction),
                     fails_to_close=not (mu > 0 and junction)))
    ok_all &= not (mu > 0 and junction)
    # (4) f = 1: positive control against Prop P6B.2 (closed form) and negative control r > r_A
    for beta, L in ((F(1, 2), 6), (F(3, 10), 4), (F(3, 4), 5)):
        rA = math.sqrt((1 + beta) / (1 - beta))
        r_in = F(math.floor(rA * 0.999 * 1000), 1000)
        r_out = F(math.ceil(rA * 1.001 * 1000), 1000)
        khat = beta * (1 + beta) / r_in ** 2
        T = box_max(*note_coeffs(beta, r_in, khat, [F(1)] * L))[0]
        mu_closed = beta / 2 * ((1 + beta) / r_in ** 2 - (1 - beta))
        pos = (khat - T == mu_closed) and mu_closed > 0
        v, kap = min_gap_over_kappa(beta, r_out, [F(1)] * L, beta ** 2 / (r_out - 1), n=200)
        # closed form of min_kappa T_r(kappa) - kappa for r > r_A (interior branch): beta(1-beta)/2 - beta(1+beta)/(2 r^2)
        closed_min = beta * (1 - beta) / 2 - beta * (1 + beta) / (2 * r_out ** 2)
        rows.append(dict(control="f = 1", beta=str(beta), L=L, r_inside=str(r_in), mu_equals_closed_form=bool(pos),
                         r_outside=str(r_out), min_T_minus_kappa_on_grid=float(v), closed_form_min=float(closed_min),
                         fails_to_close=bool(v > 0)))
        ok_all &= bool(pos) and bool(v > 0) and v >= closed_min > 0
    # (5) r = r_B with the certified densities (Prop P6C.2: no fixed point)
    for lab in ("beta=1/2 L=6", "beta=3/10 L=6"):
        s = by[lab]
        beta = F(s["beta"])
        rB = 1 / (1 - beta)
        f = [F(v) for v in s["f"]]
        v, kap = min_gap_over_kappa(beta, rB, f, beta ** 2 / (rB - 1), n=60)
        rows.append(dict(control="r = r_B, certified f", label=lab, min_T_minus_kappa_on_grid=float(v), fails_to_close=bool(v > 0)))
        ok_all &= bool(v > 0)
    for r_ in rows:
        print("B", r_, flush=True)
    REPORT["B_negative_controls_P6C1"] = dict(ok=ok_all, rows=rows, sec=round(time.time() - t0, 1))


def part_C():
    t0 = time.time()
    J = json.loads((RES / "p6c_interval.json").read_text(encoding="utf-8"))
    arows = {(r["b0"], r["b1"]): r for c in J["cover2"] for r in c["rows"]}
    rows, ok_all = [], True
    picks = sorted(arows, key=lambda k: F(k[0]))            # ALL 60 leaves of the author's cover
    for b0, b1 in picks:
        a = arows[(b0, b1)]
        t1 = time.time()
        res = ss_certificate(b0, b1, a["r"], K=17, Imax=200, dense_at={1, 2, 5} if b0 == "1/2" else None)
        good = res["closed"] and res["I"] == a["I"] and abs(res["kappa_I"] - a["kappa_I"]) < 1e-12 and abs(res["kappahat"] - a["kappahat"]) < 1e-12
        res.update(I_author=a["I"], kappa_I_author=a["kappa_I"], ok=bool(good), sec=round(time.time() - t1, 1))
        rows.append(res)
        ok_all &= bool(good)
        if b0 in ("3/10", "23/50", "1/2", "37/50", "89/100"):
            print("C", res, flush=True)
    print("C intervals reproduced:", sum(1 for x in rows if x["ok"]), "/", len(rows), flush=True)
    # degenerate intervals = P6B certificates (table of Theorem 'Certified rate of stratified probing at ten values')
    for b, r, I in (("3/10", "53/40", 26), ("1/2", "69/40", 17), ("3/4", "529/200", 8)):
        res = ss_certificate(b, b, r)
        res.update(I_P6B=I, ok=bool(res["closed"] and res["I"] == I))
        rows.append(res)
        ok_all &= res["ok"]
        print("C point", res, flush=True)
    # soundness spot check: point recursion at beta inside the interval on the SAME knots is dominated knot by knot
    dom = []
    for b0, b1 in (("1/2", "51/100"), ("3/10", "31/100")):
        a = arows[(b0, b1)]
        full = ss_certificate(b0, b1, a["r"], keep=True, diverge=None)
        Hs = full["_hist"]
        B0, B1 = F(b0), F(b1)
        for beta in (B0, (B0 + B1) / 2, B1, B0 + (B1 - B0) * F(1, 7)):
            pt = ss_certificate(beta, beta, a["r"], knots=(-B1, 1 - B0), keep=True, diverge=None, Imax=len(Hs))
            hp = pt["_hist"]
            n = min(len(hp), len(Hs))
            viol = sum(1 for i in range(n) for k in range(17) if hp[i][k] > Hs[i][k])
            margin = min(float(Hs[i][k] - hp[i][k]) for i in range(n) for k in range(17))
            dom.append(dict(interval=[b0, b1], beta=str(beta), strata_compared=n, violations=viol, min_margin=margin))
            ok_all &= viol == 0
    # negative controls
    neg = []
    for b0, b1, r, why in (("3/10", "31/100", F(math.floor(0.98 * math.sqrt(1.3 / 0.7) * 2000), 2000), "next theta up (0.98 r_A(b0))"),
                           ("1/2", "51/100", F(1731, 1000), "r just below r_A(1/2) = 1.73205"),
                           ("1/2", "51/100", F(1733, 1000), "r >= r_A(b0)"),
                           ("37/50", "3/4", F(2586, 1000), "INFORMATIONAL (not a control): r = 0.9996 r_A(0.74), above the author's theta cap 0.995"),
                           ("3/10", "33/100", "2643/2000", "interval three times wider, same r")):
        res = ss_certificate(b0, b1, r, Imax=150)
        res["control"] = why
        res["expected_to_fail"] = "wider" not in why and "INFORMATIONAL" not in why
        neg.append(res)
        if res["expected_to_fail"]:
            ok_all &= not res["closed"]
        print("C neg", res, flush=True)
    REPORT["C_theorem_P6C5"] = dict(ok=ok_all, rows=rows, domination_spot_check=dom, negative_controls=neg, sec=round(time.time() - t0, 1))


def t_interval(b0, b1, r, f, kappa):
    """T_int of Lemma P6C.7, with the beta-derivative taken by exact differences of the quadratic polynomial in beta
    (Phi is a polynomial of degree <= 2 in beta): dPhi/dbeta(b0) = [4 Phi(b0+h/2) - 3 Phi(b0) - Phi(b0+h)] / h."""
    L = len(f)
    h = F(1)
    c0, c1, c2 = (note_coeffs(b0 + s, r, kappa, f) for s in (F(0), h / 2, h))
    comb = lambda x0, x1, x2: x0 + (b1 - b0) * (4 * x1 - 3 * x0 - x2) / h
    H1 = [[comb(c0[0][i][k], c1[0][i][k], c2[0][i][k]) for k in range(L)] for i in range(L)]
    g1 = [comb(c0[1][i], c1[1][i], c2[1][i]) for i in range(L)]
    T0 = box_max(*c0)[0]
    T1 = box_max(H1, g1, comb(c0[2], c1[2], c2[2]))[0]
    return max(T0, T1), T0, T1


def hybrid_interval(b0, b1, r, f, kappa, re_, iJ=None):
    b0, b1, r, kappa, re_ = F(b0), F(b1), F(r), F(kappa), F(re_)
    f = [F(v) for v in f]
    sh = ss_certificate(b0, b1, re_, Imax=300)
    Tint, T0, T1 = t_interval(b0, b1, r, f, kappa)
    mu = kappa - Tint
    junction = b1 * (1 + b1) / re_ ** 2 * (re_ - 1) <= kappa * (r - 1)
    out = dict(b0=str(b0), b1=str(b1), shallow_closed=sh["closed"], I_e=sh.get("I"), T0=float(T0), T1=float(T1),
               mu_int=float(mu), junction_ok=bool(junction))
    ok = sh["closed"] and mu > 0 and junction
    if ok:
        pi = lambda i: (1 - b0) ** 2 * r * re_ ** (-i) / (r - 1)
        i = sh["I"]
        while pi(i) > mu:
            i += 1
        out.update(i_J_min=i, frac_of_barrier_b1=math.log(float(r)) / -math.log(float(1 - b1)))
        if iJ is not None:
            ok = ok and iJ >= sh["I"] and pi(iJ) <= mu
    out["closed"] = bool(ok)
    return out, (b0, b1, r, f, kappa, Tint)


def part_D():
    t0 = time.time()
    J = json.loads((RES / "p6c_interval.json").read_text(encoding="utf-8"))
    arows = {(r["b0"], r["b1"]): r for r in J["hybrid"]["rows"]}
    rows, neg, ok_all = [], [], True
    for key in sorted(arows, key=lambda k: F(k[0])):         # ALL 18 hybrid intervals
        a = arows[key]
        t1 = time.time()
        res, (b0, b1, r, f, kappa, Tint) = hybrid_interval(a["b0"], a["b1"], a["r"], a["f"], a["kappa"], a["r_e"], iJ=a["i_J"])
        # Lemma P6C.7: exact T(kappa; beta) <= T_int at b0, midpoint, b1
        lem = []
        for beta in (b0, (b0 + b1) / 2, b1):
            Tb = box_max(*note_coeffs(beta, r, kappa, f))[0]
            lem.append(dict(beta=str(beta), T=float(Tb), T_le_Tint=bool(Tb <= Tint)))
        good = (res["closed"] and res["I_e"] == a["I_e"] and res["i_J_min"] == a["i_J"] and abs(res["mu_int"] - a["mu_int"]) < 1e-15
                and abs(res["T0"] - a["T0"]) < 1e-14 and abs(res["T1"] - a["T1"]) < 1e-14 and all(x["T_le_Tint"] for x in lem))
        res.update(I_e_author=a["I_e"], i_J_author=a["i_J"], mu_int_author=a["mu_int"], lemma_P6C7=lem, ok=bool(good),
                   sec=round(time.time() - t1, 1))
        rows.append(res)
        ok_all &= bool(good)
        if key[0] in ("3/10", "9/20", "29/40"):
            print("D", {k: v for k, v in res.items() if k != "lemma_P6C7"}, flush=True)
    print("D hybrid intervals reproduced:", sum(1 for x in rows if x["ok"]), "/", len(rows), flush=True)
    # negative controls
    a = arows[("9/20", "19/40")]
    res, _ = hybrid_interval("9/20", "39/80", a["r"], a["f"], a["kappa"], a["r_e"])
    res["control"] = "[9/20, 19/40] widened to [9/20, 39/80], same parameters"
    neg.append(res)
    a = arows[("1/2", "21/40")]
    res, _ = hybrid_interval("1/2", "21/40", F(a["r"]) * F(101, 100), a["f"], a["kappa"], a["r_e"])
    res["control"] = "[1/2, 21/40], r raised by 1 %"
    neg.append(res)
    a = arows[("29/40", "3/4")]
    res, _ = hybrid_interval("29/40", "3/4", a["r"], a["f"], F(a["kappa"]) * F(9, 10), a["r_e"])
    res["control"] = "[29/40, 3/4], kappa * 0.9"
    neg.append(res)
    for n_ in neg:
        ok_all &= not n_["closed"]
        print("D neg", n_, flush=True)
    REPORT["D_corollary_P6C8"] = dict(ok=ok_all, rows=rows, negative_controls=neg, sec=round(time.time() - t0, 1))


def part_E():
    t0 = time.time()
    txt = (RES / "p6c_interval.json").read_text(encoding="utf-8")
    J = json.loads(txt)
    issues, info = [], {}
    leaves = []
    for c in J["cover2"]:
        ls = [r for r in c["rows"] if not r.get("split")]
        info["cover2 [%s, %s]" % (c["b_lo"], c["b_hi"])] = dict(rows=len(c["rows"]), leaves=len(ls), closed=sum(r["closed"] for r in ls),
                                                               splits=sum(1 for r in c["rows"] if r.get("split")))
        if F(ls[0]["b0"]) != F(c["b_lo"]) or F(ls[-1]["b1"]) != F(c["b_hi"]):
            issues.append("cover2 entry does not span its declared band")
        leaves += ls
    leaves.sort(key=lambda r: F(r["b0"]))
    for x, y in zip(leaves, leaves[1:]):
        if F(x["b1"]) != F(y["b0"]):
            issues.append("gap/overlap between [%s,%s] and [%s,%s]" % (x["b0"], x["b1"], y["b0"], y["b1"]))
    if len({(r["b0"], r["b1"]) for r in leaves}) != len(leaves):
        issues.append("duplicate interval records")
    if F(leaves[0]["b0"]) != F(3, 10) or F(leaves[-1]["b1"]) != F(9, 10):
        issues.append("cover does not span [3/10, 9/10]")
    for r in leaves:
        rr, b0 = F(r["r"]), F(r["b0"])
        if rr <= 1:
            issues.append("r <= 1 in [%s,%s]" % (r["b0"], r["b1"]))
        if rr ** 2 >= (1 + b0) / (1 - b0):
            issues.append("r >= r_A(b0) in [%s,%s]" % (r["b0"], r["b1"]))
        if not r["closed"]:
            issues.append("unclosed leaf [%s,%s]" % (r["b0"], r["b1"]))
        if abs(r["exponent"] - math.log(float(rr))) > 1e-12:
            issues.append("exponent field inconsistent")
    hy = [r for r in J["hybrid"]["rows"] if not r.get("split")]
    for x, y in zip(hy, hy[1:]):
        if F(x["b1"]) != F(y["b0"]):
            issues.append("hybrid gap/overlap at %s" % x["b1"])
    if F(hy[0]["b0"]) != F(3, 10) or F(hy[-1]["b1"]) != F(3, 4) or len(hy) != 18 or len(J["hybrid"]["rows"]) != 18:
        issues.append("hybrid cover does not consist of 18 leaves spanning [3/10, 3/4]")
    for r in hy:
        if not r["closed"] or F(r["r"]) <= 1 or F(r["r_e"]) <= 1 or F(r["r_e"]) ** 2 >= (1 + F(r["b0"])) / (1 - F(r["b0"])):
            issues.append("hybrid row problem at %s" % r["b0"])
    info["any_r_le_1_anywhere_in_file"] = bool(re.search(r'"r": "(\d+)/(\d+)"', txt) and any(
        F(int(a), int(b)) <= 1 for a, b in re.findall(r'"r(?:_e)?": "(\d+)/(\d+)"', txt)))
    info["has_1/10_band_entry"] = any(c["b_lo"] == "1/10" for c in J["cover2"])
    info["removed_entries"] = J.get("removed_entries")
    info["top_level_keys"] = list(J.keys())
    # minima per band (worst beta of each interval: b1, since r_A and 1/(1-beta) increase with beta)
    def mins(lo, hi):
        sel = [r for r in leaves if F(lo) <= F(r["b0"]) and F(r["b1"]) <= F(hi)]
        return dict(n=len(sel),
                    min_lnr_over_lnrA_b1=min(r["exponent"] / math.atanh(float(F(r["b1"]))) for r in sel),
                    min_lnr_over_lnrA_b0=min(r["exponent"] / math.atanh(float(F(r["b0"]))) for r in sel),
                    min_lnr_over_barrier_b1=min(r["exponent"] / -math.log(1 - float(F(r["b1"]))) for r in sel),
                    I_range=[min(r["I"] for r in sel), max(r["I"] for r in sel)])
    for lo, hi in (("3/10", "3/4"), ("3/4", "9/10"), ("3/10", "9/10"), ("3/10", "7/20"), ("7/20", "21/50"), ("21/50", "23/50"), ("23/50", "9/10")):
        info["band [%s, %s]" % (lo, hi)] = mins(lo, hi)
    first = leaves[0]
    info["first_interval_exact_ratio_at_b1"] = first["exponent"] / math.atanh(float(F(first["b1"])))
    info["hybrid_min_frac_of_barrier_b1"] = min(r["frac_of_barrier_b1"] for r in hy)
    info["hybrid_max_frac_of_barrier_b1"] = max(r["frac_of_barrier_b1"] for r in hy)
    info["hybrid_max_i_J"] = max(r["i_J"] for r in hy)
    # hybrid bound / uniform interval bound on the same interval (worst uniform exponent among covering 1/100 intervals)
    ratios = []
    for r in hy:
        sub = [l["exponent"] for l in leaves if F(l["b0"]) < F(r["b1"]) and F(l["b1"]) > F(r["b0"])]   # overlapping
        ratios.append(r["exponent"] / min(sub))
    info["hybrid_over_uniform_same_interval"] = [min(ratios), max(ratios)]
    # interval bound vs P6B point bound at the old betas inside [0.3, 0.9]
    p6b = {"3/10": "53/40", "2/5": "3/2", "1/2": "69/40", "3/5": "1999/1000", "7/10": "119/50", "3/4": "529/200", "4/5": "2999/1000", "9/10": "2179/500"}
    loss = {}
    for b, rr in p6b.items():                      # best interval containing beta (shared endpoints: the better one)
        best = max(l["exponent"] for l in leaves if F(l["b0"]) <= F(b) <= F(l["b1"]))
        loss[b] = 1 - best / math.log(float(F(rr)))
    info["loss_vs_P6B_point_bound_best_interval"] = loss
    info["max_loss_vs_P6B_point_bound"] = max(loss.values())
    # tables (markdown) vs JSON
    def md_rows(path):
        out = []
        for line in Path(path).read_text(encoding="utf-8").splitlines():
            if re.match(r"\| \[\d", line):
                out.append([c.strip() for c in line.strip("|").split("|")])
        return out
    t1 = md_rows(RES / "p6c_interval_table.md")
    mism = 0
    if len(t1) != len(leaves):
        issues.append("p6c_interval_table.md has %d rows, JSON has %d leaves" % (len(t1), len(leaves)))
    for cells, l in zip(t1, leaves):
        if cells[0] != "[%s, %s]" % (l["b0"], l["b1"]) or cells[1] != l["r"] or int(cells[3]) != l["I"] or abs(float(cells[4]) - l["exponent"]) > 6e-5:
            mism += 1
    t2 = md_rows(RES / "p6c_interval_hybrid_table.md")
    if len(t2) != len(hy):
        issues.append("hybrid table row count differs from JSON")
    for cells, l in zip(t2, hy):
        if (cells[0] != "[%s, %s]" % (l["b0"], l["b1"]) or cells[1] != l["r"] or cells[2] != l["r_e"] or int(cells[3]) != l["I_e"]
                or int(cells[4]) != l["i_J"] or abs(float(cells[5]) - l["mu_int"]) > 0.006 * l["mu_int"]
                or abs(float(cells[7]) - l["frac_of_barrier_b1"]) > 6e-4):
            mism += 1
    info["table_rows_mismatching_json"] = mism
    if mism:
        issues.append("%d table rows differ from JSON" % mism)
    # hybrid run log vs JSON (clean rerun): every JSON row must appear in the log with the same r, r_e, I_e, i_J
    log = (RES / "p6c_interval_hybrid_run.log").read_text(encoding="utf-8", errors="replace")
    miss = 0
    for l in hy:
        pat = "'b0': '%s', 'b1': '%s'" % (l["b0"], l["b1"])
        hits = [ln for ln in log.splitlines() if pat in ln]
        if not any(("'r': '%s'" % l["r"]) in ln and ("'r_e': '%s'" % l["r_e"]) in ln and ("'i_J': %d" % l["i_J"]) in ln for ln in hits):
            miss += 1
    info["hybrid_json_rows_not_found_in_run_log"] = miss
    info["hybrid_log_lines_per_interval"] = {"min": min(sum(1 for ln in log.splitlines() if ("'b0': '%s', 'b1': '%s'" % (l["b0"], l["b1"])) in ln) for l in hy),
                                             "max": max(sum(1 for ln in log.splitlines() if ("'b0': '%s', 'b1': '%s'" % (l["b0"], l["b1"])) in ln) for l in hy)}
    # THEORY section 3.1 table vs p6c_cert.json
    cert = {(e["beta"], e["L"]): e for e in json.loads((RES / "p6c_cert.json").read_text(encoding="utf-8"))["rows"]}
    th = (Path(__file__).resolve().parent / "THEORY_P6C_03.md").read_text(encoding="utf-8")
    tmis, nrow = 0, 0
    for line in th.splitlines():
        m = re.match(r"\| (\d+/\d+) \| (\d) \| (\d+/\d+) \| (.*?) \| (\d+/\d+) \| (\d+/\d+) \| (\d+) \| (\d+) \| ([\d.e+-]+) \| ([\d.e+-]+) \| (\S+) \| (\d+) \| \*\*([\d.]+)\*\* \| ([\d.]+) \| ([\d.]+) \| ([\d.]+) \|", line)
        if not m:
            continue
        nrow += 1
        e = cert[(m.group(1), int(m.group(2)))]
        okrow = (e["r"] == m.group(3) and [s.strip() for s in m.group(4).split(",")] == e["f"] and e["kappa"] == m.group(5)
                 and e["r_e"] == m.group(6) and e["I_e"] == int(m.group(7)) and e["i_J"] == int(m.group(8))
                 and abs(float(m.group(9)) - e["mu_f"]) < 0.006 * e["mu_f"] and abs(float(m.group(10)) - e["pi_uJ"]) < 0.006 * e["pi_uJ"]
                 and (m.group(11) == "yes") == e["M_psd"] and int(m.group(12)) == e["kkt_points"]
                 and abs(float(m.group(13)) - e["exponent"]) < 6e-5 and abs(float(m.group(15)) - e["frac_of_barrier"]) < 6e-5)
        tmis += not okrow
    info["theory_table_3_1_rows"] = nrow
    info["theory_table_3_1_mismatch"] = tmis
    if nrow != 10 or tmis:
        issues.append("THEORY section 3.1 table differs from p6c_cert.json")
    REPORT["E_integrity"] = dict(ok=not issues, issues=issues, info=info, sec=round(time.time() - t0, 1))
    print("E", json.dumps(REPORT["E_integrity"], indent=1, default=str), flush=True)


def part_F():
    """one deep stratum with TRUE weights w_y = m/(N-y): exact sup over ALL subsets S vs the relaxed value of
    Lemma P6C.0 at the same cell masses (convex piecewise linear continuation)."""
    t0 = time.time()
    rnd = random.Random(7)
    tests = viol = 0
    tight = []
    for _ in range(40):
        m, n = rnd.randint(3, 12), rnd.randint(11, 16)
        N = m + n
        beta = F(m, N)
        ns = rnd.randint(4, 10)
        start = rnd.randint(1, n - ns + 1)                     # stratum = blocks start .. start+ns-1 (1-based positions)
        L = rnd.randint(1, min(3, ns))
        cuts = [0] + sorted(rnd.sample(range(1, ns), L - 1)) + [ns]
        cells = [list(range(cuts[i], cuts[i + 1])) for i in range(L)]
        raw = [rnd.randint(1, 6) for _ in range(L)]
        q = [F(x, sum(raw)) for x in raw]
        w = [F(m, N - (start + y)) for y in range(ns)]
        wl, wu = F(m, N - start + 0) if False else beta / (1 - (1 - beta) * F(start, n)), beta / (1 - (1 - beta) * F(start + ns, n))
        assert wl <= w[0] and w[-1] <= wu
        D0 = F(rnd.randint(0, start - 1)) - beta * start        # a feasible deficit at the stratum start
        aff = [(F(rnd.randint(0, 10), 10), F(rnd.randint(-6, 6), 3)) for _ in range(3)]
        V = lambda x: max(s * x + c for s, c in aff)
        pay = lambda z: wu * z if z >= 0 else wl * z
        best = {}
        for mask in range(1 << ns):
            S = [y for y in range(ns) if mask >> y & 1]
            val, P = F(0), F(0)
            for i, cell in enumerate(cells):
                for y in cell:
                    if mask >> y & 1:
                        Dy = D0 + sum(1 for z in S if z < y) - beta * y     # deficit at block start+y
                        val += q[i] / len(cell) * w[y] * Dy
                        P += q[i] / len(cell)
            val += (1 - P) * V(D0 + len(S) - beta * ns)
            key = tuple(sum(1 for y in cell if mask >> y & 1) for cell in cells)
            if key not in best or val > best[key]:
                best[key] = val
        for key, ex in best.items():
            rel, M, P = F(0), 0, F(0)
            for i, cell in enumerate(cells):
                Di = D0 + M - beta * cell[0]
                integ = F(0)                                    # int_0^c pay(Di + (1-beta) s) ds, exact
                c = key[i]
                z0 = -Di / (1 - beta)
                pts = sorted({F(0), F(c)} | ({z0} if 0 < z0 < c else set()))
                for a, b in zip(pts, pts[1:]):
                    integ += (pay(Di + (1 - beta) * a) + pay(Di + (1 - beta) * b)) / 2 * (b - a)
                rel += q[i] / len(cell) * integ
                P += q[i] * F(c, len(cell))
                M += c
            rel += (1 - P) * V(D0 + M - beta * ns)
            tests += 1
            viol += ex > rel
            if rel > 0 and ex > 0:
                tight.append(float(ex / rel))
    REPORT["F_lemma_P6C0_bruteforce"] = dict(ok=viol == 0, tests=tests, violations=viol,
                                             tightness_exact_over_relaxed_median=sorted(tight)[len(tight) // 2] if tight else None,
                                             tightness_max=max(tight) if tight else None, sec=round(time.time() - t0, 1))
    print("F", REPORT["F_lemma_P6C0_bruteforce"], flush=True)


def part_G():
    def consts(b):
        rA = math.sqrt((1 + b) / (1 - b))
        e0, rhoA = min(b, 1 - b), rA * b * b / (rA - 1)
        c0 = b ** 3 * (1 - b) / (128 * rhoA)
        c = min(b * e0 * e0 * c0 / (2 * rhoA), e0 * c0 / 2, c0 * c0 / (4 * b))
        return c, c * (rA - 1) / (b * b), rA * (1 - b)             # c, 1 - rbar/r_B, r_A/r_B
    grid = [j / 1000 for j in range(1, 1000)]
    bad = [b for b in grid if not (1 - consts(b)[1] > consts(b)[2])]
    rows = [dict(beta=b, c=consts(b)[0], one_minus_rbar_over_rB=consts(b)[1], rA_over_rB=consts(b)[2]) for b in (0.3, 0.4, 0.5, 0.6, 0.75)]
    REPORT["G_prop_P6C3_constants"] = dict(ok=not bad, rbar_gt_rA_fails_on_grid=bad, rows=rows)
    print("G", REPORT["G_prop_P6C3_constants"], flush=True)


def part_H(specs):
    """EXPLORATORY (checker's own, NOT a claim of the author, NOT selected by the pre-registered rule r <= 0.995 r_max):
    with the author's density f (beta = 1/2, L = 8) and r_e = 307/178, does a certificate C_f close at r = 1949/1000
    (> e^(2/3), i.e. C*/lower bound reduced by >= 2 w.r.t. the harmonic-sprinkling bound at beta = 1/2)?  All four conditions exact."""
    t0 = time.time()
    s = next(x for x in specs if x["label"] == "beta=1/2 L=8")
    beta, re_, f = F(1, 2), F(s["r_e"]), [F(v) for v in s["f"]]
    rows = []
    for r in (F(1949, 1000), F(1951, 1000)):
        best = None
        for j in range(-12, 13):
            kap = F(s["kappa"]) * (1 + F(j, 400))
            mu = kap - box_max(*note_coeffs(beta, r, kap, f))[0]
            if best is None or mu > best[0]:
                best = (mu, kap)
        mu, kap = best
        row = dict(beta="1/2", L=8, r=str(r), kappa=str(kap), mu_f=float(mu), exponent=math.log(float(r)),
                   reduction_vs_HS=3 * math.log(float(r)), frac_of_barrier=math.log(float(r)) / math.log(2))
        if mu > 0:
            sh = ss_certificate(beta, beta, re_, Imax=300)
            junction = beta * (1 + beta) / re_ ** 2 * (re_ - 1) <= kap * (r - 1)
            i = sh["I"]
            while (1 - beta) ** 2 * r * re_ ** (-i) / (r - 1) > mu:
                i += 1
            row.update(shallow_closed=sh["closed"], I_e=sh["I"], junction_ok=bool(junction), i_J=i,
                       pi_uJ=float((1 - beta) ** 2 * r * re_ ** (-i) / (r - 1)),
                       closed=bool(sh["closed"] and junction and re_ ** 2 < 3),
                       r_exceeds_exp_2_3=float(r) > math.exp(2 / 3), Cstar_over_lnr=cstar(0.5) / math.log(float(r)))
        else:
            row.update(closed=False)
        rows.append(row)
        print("H", row, flush=True)
    REPORT["H_exploratory_beta_half"] = dict(ok=True, note="exploratory; see docstring", rows=rows, sec=round(time.time() - t0, 1))


def main():
    only = set(sys.argv[1:])
    run = lambda name: not only or name in only
    specs = shallow = None
    if run("A") or run("B"):
        specs, shallow = part_A()
    if run("B"):
        part_B(specs, shallow)
    if run("C"):
        part_C()
    if run("D"):
        part_D()
    if run("E"):
        part_E()
    if run("F"):
        part_F()
    if run("G"):
        part_G()
    if run("H"):
        if specs is None:
            specs = json.loads((RES / "p6c_specs.json").read_text(encoding="utf-8"))["specs"]
        part_H(specs)
    REPORT["all_ok"] = all(v["ok"] for v in REPORT.values() if isinstance(v, dict))
    REPORT["elapsed_sec"] = round(time.time() - T00, 1)
    REPORT["script"] = "P6/pc_independent_P6C.py"

    def clean(o):
        if isinstance(o, dict):
            return {k: clean(v) for k, v in o.items() if not str(k).startswith("_")}
        if isinstance(o, list):
            return [clean(v) for v in o]
        return o
    if not only:
        OUT.write_text(json.dumps(clean(REPORT), indent=1, default=str), encoding="utf-8")
    print("all_ok", REPORT["all_ok"], REPORT["elapsed_sec"], "s")


if __name__ == "__main__":
    main()
