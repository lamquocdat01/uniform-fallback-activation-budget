# -*- coding: utf-8 -*-
"""v4_numbers.py -- P7 (02-12-2026): every number of manuscript version 4, generated (no hand typing).

Sources (read-only):
  results/v4/p6b_cert.json      exact certificates of Theorem thm:cert (P6B.1)          -> tab_rates.tex, tab_cert.tex
  results/v4/p6b_na.json        exact g_opt, g_NA, g_SPV on 77 cells (+ n = 11 pushes)   -> tab_classes.tex, macros
  results/v4/p6b_na_read.json   shape of the optimal NA continuation (tilt)             -> macros
  results/v4/p6_rate_lp.json    exact optimal gaps (collapsed LP), n <= 10              -> tab_exact.tex, macros
  results/v4/p6_checks.json     P6A machine checks (C1a, C1b rational certificates)      -> tab_exact.tex marks, macros
  results/v4/p6b_checks.json    P6B machine checks (K1-K5)                              -> macros (Appendix B)
  results/v4/p6b_fixf2.json     numerical observation N2 (constant-weight model)        -> macros
  results/v4/p6b_lo_deep.json   numerical attack on SS(r) in the AwP game               -> macros
  P6/pc_independent_P6B.json    independent proof check of P6B                          -> macros (Appendix B)
  results/video_macros.tex      macros of the 121-video illustration                    -> copied macros (Appendix C)
Closed forms computed here: gamma_beta = 1 + (1-beta)/beta^2, C*_beta = ln(1+s*)/beta with e^{(1-beta)s*} = 1+s*,
ln(1/(1-beta)), artanh beta, r_A = sqrt((1+beta)/(1-beta)); the content threshold of thm:barrier (smallest m with a
positive right-hand side) by direct evaluation of its formula.
Output: numbers_v4.tex, numbers_v4.json, tab_rates.tex, tab_cert.tex, tab_classes.tex, tab_exact.tex,
tab_barrier.tex
"""
from __future__ import annotations

import json
import math
import re
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

TOPIC = Path(__file__).resolve().parents[1]
V4 = TOPIC / "results" / "v4"
REV = TOPIC / "Revision_v4"
MAC: dict[str, str] = {}
SRC: dict[str, str] = {}
J: dict = {}


def load(p):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def mac(name, value, source):
    assert re.fullmatch(r"[A-Za-z]+", name), name
    MAC[name] = value
    SRC[name] = source


def f(x, d=3):
    return f"{x:.{d}f}"


def sci(x, d=3):
    if x == 0:
        return "0"
    e = int(math.floor(math.log10(abs(x))))
    mnt = x / 10 ** e
    if round(mnt, d) >= 10:
        mnt /= 10
        e += 1
    if e == 0:
        return f"{mnt:.{d}f}"
    return f"{mnt:.{d}f}\\cdot10^{{{e}}}"


def cstar(beta):
    lo, hi = 1e-9, 200.0                     # root of e^{(1-b)s} - 1 - s, convex, negative near 0+
    g = lambda s: math.exp((1 - beta) * s) - 1 - s
    lo = 1e-6
    while g(lo) >= 0:
        lo /= 2
    for _ in range(200):
        mid = (lo + hi) / 2
        if g(mid) < 0:
            lo = mid
        else:
            hi = mid
    return math.log(1 + lo) / beta


def gamma(beta):
    return 1 + (1 - beta) / beta ** 2


WORDS = {1: "one", 2: "two"}


# ------------------------------------------------------------------------------------------------ certificates
def certificates():
    cert = load(V4 / "p6b_cert.json")
    rows = []
    for e in cert["exact"]:
        b = Fr(e["beta"])
        bf = float(b)
        r = Fr(e["r"])
        rA = math.sqrt((1 + bf) / (1 - bf))
        lnr = math.log(float(r))
        cs = cstar(bf)
        g = gamma(bf)
        rows.append(dict(beta=b, bf=bf, r=r, rA=rA, I=e["I"], kI=e["kappa_I"], kh=e["kappahat"], mu=e["mu"], pert=e["pert"],
                         C=e["C_bound"], lnr=lnr, invg=1 / g, cstar=cs, lnB=math.log(1 / (1 - bf)), artanh=math.atanh(bf),
                         old=cs * g, new=cs / lnr, closed=e["closed"], K=e["K"]))
    rows.sort(key=lambda z: z["bf"])
    assert len(rows) == 10 and all(z["closed"] and z["K"] == 17 for z in rows)
    J["certificates"] = [{k: (str(v) if isinstance(v, Fr) else v) for k, v in z.items()} for z in rows]
    src = "results/v4/p6b_cert.json[exact] + closed forms"
    mac("nCertCount", str(len(rows)), src)
    betas = ", ".join(f"{z['beta'].numerator}/{z['beta'].denominator}" for z in rows)
    mac("nCertBetas", betas, src)
    grid = [0.3, 0.4, 0.5, 0.6, 0.75]
    byb = {round(z["bf"], 4): z for z in rows}
    h = byb[0.5]
    mac("nLnRHalf", f(h["lnr"]), src)
    mac("nRHalf", f"{h['r'].numerator}/{h['r'].denominator}", src)
    mac("nIHalf", str(h["I"]), src)
    mac("nInvGammaHalf", f(h["invg"]), src)
    mac("nCstarHalf", f(h["cstar"]), src)
    mac("nOldRatioHalf", f(h["old"], 2), src)
    mac("nNewRatioHalf", f(h["new"], 2), src)
    mac("nFactorHalf", f(h["old"] / h["new"], 2), src)
    mac("nLnTwo", f(math.log(2)), "closed form")
    mac("nCHalf", f(h["C"]), src)
    nfs = float(h["r"]) ** h["I"]
    mac("nNFirstStratumHalf", f"{round(nfs, -2):,.0f}".replace(",", "{,}"), src + " (r_beta^I_beta at beta = 1/2)")
    mac("nKappaIHalf", f(h["kI"], 6), src)
    mac("nKappaHatHalf", f(h["kh"], 6), src)
    mac("nCstarOverLnTwo", f(h["cstar"] / math.log(2), 2), "closed form")
    gr = [byb[b] for b in grid]
    mac("nNewRatioGridMin", f(min(z["new"] for z in gr), 2), src)
    mac("nNewRatioGridMax", f(max(z["new"] for z in gr), 2), src)
    mac("nOldRatioGridMin", f(min(z["old"] for z in gr), 2), src)
    mac("nOldRatioGridMax", f(max(z["old"] for z in gr), 2), src)
    fac = [z["old"] / z["new"] for z in gr]
    mac("nFactorGridMin", f(min(fac), 2), src)
    mac("nFactorGridMax", f(max(fac), 2), src)
    cls = [z["lnB"] / z["lnr"] for z in gr]
    cls10 = [z["lnB"] / z["lnr"] for z in rows]
    mac("nClassRatioGridMin", f(min(cls), 2), src)
    mac("nClassRatioGridMax", f(max(cls), 2), src)
    mac("nClassRatioTenMax", f(max(cls10), 2), src)
    mac("nClassRatioHalf", f(h["lnB"] / h["lnr"], 2), src)
    mac("nClassRatioOldHalf", f(math.log(2) * gamma(0.5), 2), "closed form")
    mac("nIMax", str(max(z["I"] for z in rows)), src)
    mac("nIMin", str(min(z["I"] for z in rows)), src)
    low = [z for z in rows if z["lnr"] < z["artanh"] * 0.99]
    # how far below the constant-weight value artanh beta (relative), at beta = 0.3 and 0.4
    mac("nBelowCWThree", f"{100 * (1 - byb[0.3]['lnr'] / byb[0.3]['artanh']):.0f}", src)
    mac("nBelowCWFour", f"{100 * (1 - byb[0.4]['lnr'] / byb[0.4]['artanh']):.0f}", src)
    mac("nFactorHighBetaMax", f(max(z['old'] / z['new'] for z in rows if z['bf'] >= 0.6 and z['bf'] <= 0.8), 2), src)
    mac("nFactorHighBetaMin", f(min(z['old'] / z['new'] for z in rows if z['bf'] >= 0.6 and z['bf'] <= 0.8), 2), src)
    # rates table (section 6)
    L = ["% tab_rates.tex -- generated by theory/v4_numbers.py from results/v4/p6b_cert.json; do not edit",
         "\\begin{tabular}{@{}ccc cccc ccc@{}}\\toprule",
         "$\\beta$ & $r_\\beta$ & $I_\\beta$ & $1/\\gamma_\\beta$ & $\\ln r_\\beta$ & $\\ln\\frac1{1-\\beta}$ & $C^\\star_\\beta$ & "
         "$C^\\star_\\beta\\gamma_\\beta$ & $C^\\star_\\beta/\\ln r_\\beta$ & factor\\\\\\midrule"]
    for z in rows:
        L.append(f"${z['beta'].numerator}/{z['beta'].denominator}$ & ${z['r'].numerator}/{z['r'].denominator}$ & {z['I']} & "
                 f"{f(z['invg'])} & \\textbf{{{f(z['lnr'])}}} & {f(z['lnB'])} & {f(z['cstar'])} & {f(z['old'], 2)} & "
                 f"\\textbf{{{f(z['new'], 2)}}} & {f(z['old'] / z['new'], 2)}\\\\")
    L.append("\\bottomrule\\end{tabular}")
    (REV / "tab_rates.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    # certificate table (appendix B)
    L = ["% tab_cert.tex -- generated by theory/v4_numbers.py from results/v4/p6b_cert.json; do not edit",
         "\\begin{tabular}{@{}cc cc ccc cc@{}}\\toprule",
         "$\\beta$ & $r_\\beta$ & $r_\\beta/r_A$ & $I_\\beta$ & $\\kappa_{I}$ & $\\hat\\kappa$ & $\\pi_{I+1}$ & $\\mu$ & "
         "$\\beta(1-\\beta)+(r_\\beta-1)\\hat\\kappa$\\\\\\midrule"]
    for z in rows:
        L.append(f"${z['beta'].numerator}/{z['beta'].denominator}$ & ${z['r'].numerator}/{z['r'].denominator}$ & "
                 f"{z['r'] and float(z['r']) / z['rA']:.4f} & {z['I']} & {f(z['kI'], 6)} & {f(z['kh'], 6)} & "
                 f"${sci(z['pert'], 2)}$ & ${sci(z['mu'], 2)}$ & {f(z['C'])}\\\\")
    L.append("\\bottomrule\\end{tabular}")
    (REV / "tab_cert.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    return rows


# ------------------------------------------------------------------------------------------------ classes
def classes():
    na = load(V4 / "p6b_na.json")
    rows = [r for r in na["rows"] if r.get("g_opt") is not None]
    src = "results/v4/p6b_na.json[rows]"
    cells = [r for r in rows if r["n"] <= 10]
    mac("nClassCells", str(len(cells)), src)
    cert = [r for r in cells if r.get("g_NA_lo") is not None and r["n"] <= 6]
    mac("nClassCertCells", str(len(cert)), src)
    mac("nClassCertWidth", sci(max(r["cert_width"] for r in cert), 1), src)
    viol = sum(1 for r in cells if not (r["g_opt"] <= r["g_NA"] + 1e-8 and r["g_NA"] <= r["g_SPV"] + 1e-8))
    assert viol == 0
    pos = [r for r in cells if r["g_opt"] > 1e-9]
    mac("nClassPosCells", str(len(pos)), src)
    half_up = [r["g_NA"] / r["g_opt"] for r in pos if r["beta"] >= 0.5 - 1e-9]
    mac("nNAoverOptMaxHalfUp", f(max(half_up), 2), src)
    b4 = [r["g_NA"] / r["g_opt"] for r in pos if abs(r["beta"] - 0.4) < 1e-9]
    mac("nNAoverOptMaxFour", f(max(b4), 2), src)
    allr = [(r["g_SPV"] / r["g_NA"], r) for r in pos]
    mx, rmx = max(allr, key=lambda t: t[0])
    mac("nSPVoverNAMaxAll", f"{mx:.0f}", src)
    mac("nSPVoverNAMaxAllCell", f"$\\beta={rmx['beta']:g}$, $n=m={rmx['n']}$, $x={rmx['x']}$" if rmx["n"] == rmx["m"]
        else f"$\\beta={rmx['beta']:g}$, $n={rmx['n']}$, $m={rmx['m']}$, $x={rmx['x']}$", src)
    so = max(r["g_SPV"] / r["g_opt"] for r in pos)
    mac("nSPVoverOptMax", f"{so:.0f}", src)
    # largest m per beta
    tab = []
    for b in sorted({r["beta"] for r in cells}):
        mmax = max(r["m"] for r in cells if r["beta"] == b)
        sel = sorted([r for r in pos if r["beta"] == b and r["m"] == mmax], key=lambda r: r["x"])
        tab += sel
    atmax = {}
    for r in tab:
        atmax.setdefault(r["beta"], []).append(r["g_SPV"] / r["g_NA"])
    mac("nSPVoverNAMaxHalf", f"{max(atmax[0.5]):.0f}", src)
    mac("nSPVoverNAMaxSix", f"{max(atmax[0.6]):.0f}", src)
    L = ["% tab_classes.tex -- generated by theory/v4_numbers.py from results/v4/p6b_na.json; do not edit",
         "\\begin{tabular}{@{}cccc ccc ccc@{}}\\toprule",
         "$\\beta$ & $m$ & $n$ & $x$ & $g_{\\mathrm{opt}}$ & $g_{\\mathrm{NA}}$ & $g_{\\mathrm{UF}}$ & "
         "$g_{\\mathrm{NA}}/g_{\\mathrm{opt}}$ & $g_{\\mathrm{UF}}/g_{\\mathrm{NA}}$ & $g_{\\mathrm{UF}}/g_{\\mathrm{opt}}$\\\\\\midrule"]
    last = None
    for r in tab:
        if last is not None and r["beta"] != last:
            L.append("\\addlinespace[2pt]")
        last = r["beta"]
        L.append(f"{r['beta']:g} & {r['m']} & {r['n']} & {r['x']} & ${sci(r['g_opt'])}$ & ${sci(r['g_NA'])}$ & "
                 f"${sci(r['g_SPV'])}$ & {f(r['g_NA'] / r['g_opt'], 2)} & {f(r['g_SPV'] / r['g_NA'], 2)} & "
                 f"{f(r['g_SPV'] / r['g_opt'], 2)}\\\\")
    L.append("\\bottomrule\\end{tabular}")
    (REV / "tab_classes.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    # n = 11 pushes (no g_opt)
    push = [r for r in na["rows"] if r["n"] == 11]
    push.sort(key=lambda r: r["x"])
    mac("nPushRatios", "; ".join(f(r["g_SPV"] / r["g_NA"], 2) for r in push), src)
    mac("nPushCount", str(len(push)), src)
    mac("nCappedSec", str(int(max(c["sec"] for c in na["capped"]))), "results/v4/p6b_na.json[capped]")
    mac("nNAValidDiff", sci(na["validation"][0]["max_abs_diff"], 1), "results/v4/p6b_na.json[validation]")
    J["classes_table"] = tab
    # NA continuation shape
    rd = load(V4 / "p6b_na_read.json")["rows"]
    mac("nTiltMin", f(min(r["tilt"] for r in rd), 1), "results/v4/p6b_na_read.json")
    mac("nTiltMax", f(max(r["tilt"] for r in rd), 1), "results/v4/p6b_na_read.json")
    mac("nNearFarMax", f(max(r["near_over_far"] for r in rd), 2), "results/v4/p6b_na_read.json")
    # finite slopes of g_UF at beta = 1/2, m = 10 (only to say they exceed ln 2)
    h = sorted([r for r in pos if r["beta"] == 0.5 and r["m"] == 10], key=lambda r: r["x"])
    sl = [math.log(a["g_SPV"] / b["g_SPV"]) for a, b in zip(h, h[1:])]
    mac("nUFSlopesHalf", " / ".join(f(s, 2) for s in sl), src)
    mac("nUFSlopeMinHalf", f(min(sl), 2), src)


# ------------------------------------------------------------------------------------------------ exact game
def exact():
    lp = load(V4 / "p6_rate_lp.json")
    chk = load(V4 / "p6_checks.json")
    cells = [c for c in lp["cells"] if c.get("by", "LP") == "LP"]
    src = "results/v4/p6_rate_lp.json[cells]"
    mac("nExactLPCells", str(len(cells)), src)
    mac("nExactNmax", str(max(c["n"] for c in lp["cells"])), src)
    mac("nExactMmax", str(max(c["m"] for c in cells)), src)
    c1a = chk["checks"]["C1a collapsed LP = full LP (N<=7, recomputed)"]["detail"]
    mac("nCollapseCells", str(c1a["cells"]), "results/v4/p6_checks.json[C1a]")
    mac("nCollapseDiff", sci(c1a["max_abs_diff"], 1), "results/v4/p6_checks.json[C1a]")
    c1b = chk["checks"]["C1b rational certificates (simplex vertex)"]["detail"]
    mac("nRatCertCells", str(c1b["cells"]), "results/v4/p6_checks.json[C1b]")
    mac("nRatCertWidth", sci(c1b["max_width"], 1), "results/v4/p6_checks.json[C1b]")
    certset = {(Fr(c["beta"]), c["m"], c["n"], c["x"]) for c in chk["C1b_certificates"]}
    # table: beta = 1/2, n = m, x = 1..4
    allc = {(Fr(c["beta_frac"]), c["m"], c["n"], c["x"]): c for c in lp["cells"]}
    L = ["% tab_exact.tex -- generated by theory/v4_numbers.py from results/v4/p6_rate_lp.json, p6_checks.json; do not edit",
         "\\begin{tabular}{@{}c cccc@{}}\\toprule",
         "$n=m$ & $x=1$ & $x=2$ & $x=3$ & $x=4$\\\\\\midrule"]
    for n in range(2, 11):
        cols = []
        for x in (1, 2, 3, 4):
            c = allc.get((Fr(1, 2), n, n, x))
            if c is None:
                cols.append("--")
                continue
            g = c["gap"]
            s = "$0$" if g == 0 else f"${sci(g)}$"
            if (Fr(1, 2), n, n, x) in certset:
                s += "$^{\\dagger}$"
            cols.append(s)
        L.append(f"{n} & " + " & ".join(cols) + "\\\\")
    L.append("\\bottomrule\\end{tabular}")
    (REV / "tab_exact.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    g10 = [allc[(Fr(1, 2), 10, 10, x)]["gap"] for x in (1, 2, 3, 4)]
    mac("nGoptHalfTenOne", sci(g10[0]), src)
    mac("nGoptHalfTenFour", sci(g10[3]), src)


# ------------------------------------------------------------------------------------------------ barrier content
def barrier_threshold(beta: Fr, x: int, m_max: int):
    """smallest m (N = m/beta integer) with max_k [f_{n,k}(x)(k - beta n) - x - 2] > 0, k in [1+beta(n-1), min(m,n)]."""
    step = beta.denominator // math.gcd(beta.denominator, beta.numerator) if False else None
    m = 1
    while m <= m_max:
        Nf = Fr(m) / beta
        if Nf.denominator == 1:
            N = int(Nf)
            n = N - m
            if n >= 2 and x <= n:
                bf = float(beta)
                klo = math.ceil(1 + bf * (n - 1) - 1e-12)
                khi = min(m, n)
                if klo <= khi:
                    ks = np.arange(klo, khi + 1, dtype=float)
                    fk = np.ones_like(ks)
                    for i in range(x):
                        fk *= np.clip((n - ks - i) / (n - i), 0, None)
                    val = fk * (ks - bf * n) - x - 2
                    if val.max() > 0:
                        return m
        m += 1
    return None


def barrier():
    rows = []
    for b, xs, mm in ((Fr(3, 10), (0, 1, 2, 3), 2000), (Fr(1, 2), (0, 1, 2, 3), 3000), (Fr(3, 4), (0, 1, 2), 12000)):
        row = [barrier_threshold(b, x, mm) for x in xs]
        rows.append((b, xs, row))
    src = "formula of thm:barrier evaluated in theory/v4_numbers.py (cross-check: p6/pc_independent_P6A.py)"
    d = {(float(b), x): v for b, xs, row in rows for x, v in zip(xs, row)}
    mac("nBarrierHalfOne", str(d[(0.5, 1)]), src)
    mac("nBarrierHalfTwo", str(d[(0.5, 2)]), src)
    mac("nBarrierHalfThree", str(d[(0.5, 3)]), src)
    L = ["% tab_barrier.tex -- generated by theory/v4_numbers.py (formula of thm:barrier); do not edit",
         "\\begin{tabular}{@{}c cccc@{}}\\toprule",
         "$\\beta$ & $x=0$ & $x=1$ & $x=2$ & $x=3$\\\\\\midrule"]
    for b, xs, row in rows:
        cells = {x: (str(v) if v is not None else "--") for x, v in zip(xs, row)}
        L.append(f"{float(b):g} & " + " & ".join(cells.get(x, "--") for x in (0, 1, 2, 3)) + "\\\\")
    L.append("\\bottomrule\\end{tabular}")
    (REV / "tab_barrier.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    J["barrier_threshold"] = {f"{float(b):g}": dict(zip(map(str, xs), row)) for b, xs, row in rows}


# ------------------------------------------------------------------------------------------------ numerics, checks
def numerics_and_checks():
    fx = load(V4 / "p6b_fixf2.json")["rows"]
    r48 = [r for r in fx if r["L"] == 48]
    frac = [r["exp_opt"] / r["ln_rB"] for r in r48]
    mac("nNtwoLo", f"{100 * min(frac):.0f}", "results/v4/p6b_fixf2.json[rows, L=48]")
    mac("nNtwoHi", f"{100 * max(frac):.0f}", "results/v4/p6b_fixf2.json[rows, L=48]")
    mac("nNtwoHalf", f(next(r['exp_opt'] for r in r48 if abs(r['beta'] - 0.5) < 1e-9)), "results/v4/p6b_fixf2.json")
    ld = load(V4 / "p6b_lo_deep.json")["rows"]
    out = {}
    for b in (0.2, 0.3, 0.4):
        bd = [r["r_over_rA"] for r in ld if abs(r["beta"] - b) < 1e-9 and r["verdict"] == "bounded"]
        dv = [r["r_over_rA"] for r in ld if abs(r["beta"] - b) < 1e-9 and r["verdict"] != "bounded"]
        out[b] = (max(bd), min(dv))
    src = "results/v4/p6b_lo_deep.json[rows]"
    mac("nDeepTwoLo", f(out[0.2][0], 2), src); mac("nDeepTwoHi", f(out[0.2][1], 2), src)
    mac("nDeepThreeLo", f(out[0.3][0], 2), src); mac("nDeepThreeHi", f(out[0.3][1], 2), src)
    mac("nDeepFourLo", f(out[0.4][0], 3), src); mac("nDeepFourHi", f(out[0.4][1], 3), src)
    ck = load(V4 / "p6b_checks.json")
    by = {c["name"].split()[0]: c for c in ck["checks"]}
    src = "results/v4/p6b_checks.json"
    assert ck["all_pass"]
    mac("nKoneaTests", str(by["K1a"]["info"]["tests"]), src)
    mac("nKonebTests", str(by["K1b"]["info"]["tests"]), src)
    mac("nKfourTests", str(by["K4"]["info"]["tests"]), src)
    mac("nKfiveCases", str(by["K5"]["info"]["cases"]), src)
    mac("nKfiveRatioMin", f(by["K5"]["info"]["ratio_min"], 2), src)
    mac("nKfiveRatioMax", f(by["K5"]["info"]["ratio_max"], 2), src)
    mac("nChecksSec", f"{ck['elapsed_sec']:.0f}", src)
    pdir = TOPIC / "P6" if (TOPIC / "P6").is_dir() else TOPIC / "p6"   # working folder: P6; repository: p6
    pc = load(pdir / "pc_independent_P6B.json")
    assert pc["all_ok"]
    rows_a = pc["parts"]["A"]["rows"]
    nA = sum(1 for r in rows_a if r["closed"] is True)
    assert len(rows_a) == 10, len(rows_a)
    mac("nIndepCerts", str(nA), "p6/pc_independent_P6B.json[parts.A] (rows with closed = true)")
    a2 = pc["parts"]["A2"]["rows"]
    mac("nIndepAtwoCases", str(len(a2)), "p6/pc_independent_P6B.json[parts.A2]")
    mac("nIndepSec", f"{pc.get('elapsed_sec_last_call', 0):.0f}", "p6/pc_independent_P6B.json")


def video_macros():
    txt = (TOPIC / "results" / "video_macros.tex").read_text(encoding="utf-8")
    keep = ["nVideos", "nVideosEv", "nEvents", "nFrames", "naucAll", "naucBMC", "naucLAS", "naucCDN", "nGroups",
            "ngateA", "ngateLoA", "ngateHiA", "nperA", "nperLoA", "nperHiA", "ngapA", "ngapLoA", "ngapHiA",
            "ngateB", "ngateLoB", "ngateHiB", "ngapB", "ngapLoB", "ngapHiB", "ngateC", "ngateLoC", "ngateHiC",
            "ngapC", "ngapLoC", "ngapHiC", "nAlgPerA", "nAlgPerLoA", "nAlgPerHiA", "nAlgGapA", "nAlgGapLoA", "nAlgGapHiA",
            "nSwCells", "nSwBetter", "nSwWorse", "nSwEqual", "nSwDisjoint", "nAlgAbove", "nAlgCells"]
    found = {}
    for line in txt.splitlines():
        mm = re.match(r"\\newcommand\{\\(\w+)\}\{(.*)\}\s*$", line)
        if mm:
            found[mm.group(1)] = mm.group(2)
    for k in keep:
        mac(k, found[k], "results/video_macros.tex (video illustration, values unchanged)")


TABLES = [
    ("tab_exact.tex", "Table 1 (tab:exact), Section 5", "results/v4/p6_rate_lp.json[cells] (beta = 1/2, n = m, x = 1..4); "
     "dagger = cell listed in results/v4/p6_checks.json[C1b_certificates]"),
    ("tab_rates.tex", "Table 2 (tab:rates), Section 6", "results/v4/p6b_cert.json[exact] (r_beta, I_beta) + closed forms "
     "1/gamma_beta, ln(1/(1-beta)), C*_beta (root of e^{(1-beta)s} = 1 + s by bisection)"),
    ("tab_barrier.tex", "Table 3 (tab:barrier), Section 7", "formula of thm:barrier evaluated on every admissible m "
     "(exact scan; the independent check listed 800 and 5250 for two cells from a coarser scan; exact values 764 "
     "and 5202 were re-verified in rational arithmetic on 02-12-2026)"),
    ("tab_classes.tex", "Table 4 (tab:classes), Section 8", "results/v4/p6b_na.json[rows], cells n <= 10 with "
     "g_opt > 1e-9 at the largest m of each beta"),
    ("tab_cert.tex", "Table 5 (tab:cert), Appendix B", "results/v4/p6b_cert.json[exact]: r, I, kappa_I, kappahat, "
     "pert (= pi_{I+1}), mu, C_bound; r/r_A by closed form"),
]


def write_map():
    L = ["# NUMBERS_MAP_v4 — numbers of `paper_v4.tex` → sources",
         "",
         "Generated by `theory/v4_numbers.py` (do not edit by hand). Every number in the body and the appendices is a macro of "
         "`numbers_v4.tex` or a cell of a table `tab_*.tex`; both are generated by this script from `results/v4/*.json` "
         "(and `p6/pc_independent_P6B.json`), from closed forms, or, for the video appendix only, from the fixed macros "
         "of `results/video_macros.tex`.",
         "",
         "**Intended exceptions (not macros):** (i) numbers *inside the verbatim statements* of the background results "
         "(Theorem `thm:pareto`: 0.067, 0.20, 0.19; Remark `rem:skew`: W = 7, 0.0625, 0.025, 0.1, 0.375; "
         "Lemma `lem:sshape`: χ(1) = ½; the Hedge example), closed-form values of those statements, kept as written; "
         "(ii) method parameters: K = 17 knots, rounding 2^−64, threshold 10^−9 of Table 4, search cap 12 000 of Table 3, "
         "n up to 4000 in check C2c3, n = 200–480 and threshold 0.70 of check K5, J = 100 strata of the numerical attack on SS(r), "
         "W = 7, 64×48, a = 0.10 / 0.20 / 0.333 (β = 0.8), 5 seeds and the 95 % intervals of the video illustration; "
         "(iii) coordinates: the β grid {0.3, 0.4, 0.5, 0.6, 0.75}, β = 0.2 / 0.3 / 0.4 where the numerical attack is reported, x = 1, 2, 3, "
         "n = m = 10 and n = 11; (iv) the reproduction commands of Appendix B (the β:r strings are inputs of the certificates and equal "
         "`results/v4/p6b_cert.json`).",
         "",
         "## Tables",
         "",
         "| File | Place in the paper | Source |",
         "|---|---|---|"]
    for fn, where, src in TABLES:
        L.append(f"| `{fn}` | {where} | {src} |")
    L += ["", "## Macros", "", "| Macro | Value | Source |", "|---|---|---|"]
    for k, v in MAC.items():
        L.append(f"| `\\{k}` | {v.replace('|', '/')} | {SRC[k]} |")
    (REV / "NUMBERS_MAP_v4.md").write_text("\n".join(L) + "\n", encoding="utf-8")


def main():
    REV.mkdir(exist_ok=True)
    certificates()
    classes()
    exact()
    barrier()
    numerics_and_checks()
    video_macros()
    lines = ["% numbers_v4.tex -- generated by theory/v4_numbers.py; do not edit by hand"]
    for k, v in MAC.items():
        lines.append(f"\\newcommand{{\\{k}}}{{{v}}}")
    (REV / "numbers_v4.tex").write_text("\n".join(lines) + "\n", encoding="utf-8")
    J["macros"] = MAC
    J["sources"] = SRC
    (REV / "numbers_v4.json").write_text(json.dumps(J, indent=1, default=str), encoding="utf-8")
    write_map()
    print(len(MAC), "macros")
    for k, v in MAC.items():
        print(f"  \\{k} = {v}")


if __name__ == "__main__":
    main()
