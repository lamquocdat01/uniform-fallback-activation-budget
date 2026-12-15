# -*- coding: utf-8 -*-
"""v5_numbers.py -- P8 (03-12-2026): every number of manuscript version 5, generated (no hand typing).

Builds on theory/v4_numbers.py (same sources, same closed forms; its functions for the barrier table, the machine-check
macros and the video macros are reused unchanged) and adds the P6C results. Changes against v4:
  * directed rounding (theory/dround.py, added after the independent proof check): certified lower bounds on exponents and improvement
    factors are rounded DOWN; ratios "upper end / lower end" and class brackets are rounded UP; the class floor
    C*/ln(1/(1-beta)) (a lower bound on any ratio the class can reach) is rounded DOWN; closed-form constants
    (1/gamma_beta, ln(1/(1-beta)), C*_beta) are rounded to nearest;
  * resolution threshold of the LP values: 1e-8 instead of 1e-9;
  * new macros/tables for the hybrid policy (results/v4/p6c_cert.json, p6c_tables.json), the interval certificates
    (results/v4/p6c_interval.json, p8_interval_compare.json) and the advice-position example (p8_position_lp.json).
Output: tables/numbers_v5.tex, numbers_v5.json, NUMBERS_MAP_v5.md, tab_*.tex
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import v4_numbers as V  # noqa: E402
from dround import down, up  # noqa: E402

TOPIC = HERE.parent
R4 = TOPIC / "results" / "v4"
REV = TOPIC / "tables"
V.REV = REV                         # v4 helpers write their tables into tables/
MAC, SRC, J, mac, load, sci = V.MAC, V.SRC, V.J, V.mac, V.load, V.sci
THR = 1e-8                          # solver resolution


def near(x, d=3):
    return f"{x:.{d}f}"


def frs(fr):
    return f"{fr.numerator}/{fr.denominator}"


def ratio_rA_down(r, b, d=4):
    """rho/r_A rounded DOWN to d decimals, exactly: largest k/10^d with (k/10^d)^2 <= rho^2 (1-b)/(1+b)
    (P9; the column is described as lying slightly below r_A)."""
    sq = Fr(r) ** 2 * (1 - Fr(b)) / (1 + Fr(b))
    s = 10 ** d
    k = math.isqrt(sq.numerator * s * s // sq.denominator)
    while Fr(k + 1, s) ** 2 <= sq:
        k += 1
    while Fr(k, s) ** 2 > sq:
        k -= 1
    return f"{k // s}.{k % s:0{d}d}"


# ------------------------------------------------------------------------------------------------ point certificates (P6B)
def certificates():
    cert = load(R4 / "p6b_cert.json")
    rows = []
    for e in cert["exact"]:
        b = Fr(e["beta"]); bf = float(b); r = Fr(e["r"])
        lnr = math.log(float(r)); cs = V.cstar(bf); g = V.gamma(bf)
        rows.append(dict(beta=b, bf=bf, r=r, rA=math.sqrt((1 + bf) / (1 - bf)), I=e["I"], kI=e["kappa_I"], kh=e["kappahat"],
                         mu=e["mu"], pert=e["pert"], C=e["C_bound"], lnr=lnr, invg=1 / g, cstar=cs, lnB=math.log(1 / (1 - bf)),
                         artanh=math.atanh(bf), old=cs * g, new=cs / lnr, closed=e["closed"], K=e["K"]))
    rows.sort(key=lambda z: z["bf"])
    assert len(rows) == 10 and all(z["closed"] and z["K"] == 17 for z in rows)
    J["certificates"] = [{k: (str(v) if isinstance(v, Fr) else v) for k, v in z.items()} for z in rows]
    src = "results/v4/p6b_cert.json[exact] + closed forms"
    mac("nCertCount", str(len(rows)), src)
    mac("nCertBetas", ",\\allowbreak ".join(frs(z["beta"]) for z in rows), src)
    byb = {round(z["bf"], 4): z for z in rows}
    grid = [byb[b] for b in (0.3, 0.4, 0.5, 0.6, 0.75)]
    h = byb[0.5]
    mac("nLnRHalf", down(h["lnr"]), src + " (rounded down)")
    mac("nRHalf", frs(h["r"]), src)
    mac("nIHalf", str(h["I"]), src)
    mac("nInvGammaHalf", near(h["invg"]), "closed form 1/gamma_beta")
    mac("nCstarHalf", near(h["cstar"]), "closed form C*_beta")
    mac("nOldRatioHalf", up(h["old"], 2), "closed form C*_beta gamma_beta (rounded up)")
    mac("nNewRatioHalf", up(h["new"], 2), src + " (rounded up)")
    mac("nFactorHalf", down(h["old"] / h["new"], 2), src + " (rounded down)")
    mac("nLnTwo", near(math.log(2)), "closed form")
    mac("nCHalf", up(h["C"]), src + " (rounded up)")
    mac("nNFirstStratumHalf", f"{round(float(h['r']) ** h['I'], -2):,.0f}".replace(",", "{,}"), src)
    mac("nCstarOverLnTwo", down(h["cstar"] / math.log(2), 2), "closed form C*/ln 2 (class floor, rounded down)")
    mac("nNewRatioGridMin", up(min(z["new"] for z in grid), 2), src)
    mac("nNewRatioGridMax", up(max(z["new"] for z in grid), 2), src)
    mac("nOldRatioGridMin", up(min(z["old"] for z in grid), 2), "closed form")
    mac("nOldRatioGridMax", up(max(z["old"] for z in grid), 2), "closed form")
    mac("nFactorGridMin", down(min(z["old"] / z["new"] for z in grid), 2), src)
    mac("nFactorGridMax", down(max(z["old"] / z["new"] for z in grid), 2), src)
    mac("nClassRatioGridMin", up(min(z["lnB"] / z["lnr"] for z in grid), 2), src)
    mac("nClassRatioGridMax", up(max(z["lnB"] / z["lnr"] for z in grid), 2), src)
    mac("nClassRatioTenMax", up(max(z["lnB"] / z["lnr"] for z in rows), 2), src)
    mac("nClassRatioHalf", up(h["lnB"] / h["lnr"], 2), src)
    mac("nClassRatioOldHalf", up(math.log(2) * V.gamma(0.5), 2), "closed form")
    mac("nIMax", str(max(z["I"] for z in rows)), src)
    mac("nIMin", str(min(z["I"] for z in rows)), src)
    mac("nBelowCWThree", f"{100 * (1 - byb[0.3]['lnr'] / byb[0.3]['artanh']):.0f}", src)
    mac("nBelowCWFour", f"{100 * (1 - byb[0.4]['lnr'] / byb[0.4]['artanh']):.0f}", src)
    hi = [z["old"] / z["new"] for z in rows if 0.6 <= z["bf"] <= 0.8]
    mac("nFactorHighBetaMin", down(min(hi), 2), src)
    mac("nFactorHighBetaMax", down(max(hi), 2), src)
    mac("nFactorNinety", down(byb[0.9]["old"] / byb[0.9]["new"], 2), src)
    L = ["% tab_rates.tex -- generated by theory/v5_numbers.py from results/v4/p6b_cert.json; do not edit",
         "\\begin{tabular}{@{}ccc cccc cccc@{}}\\toprule",
         "$\\beta$ & $\\varrho_\\beta$ & $I_\\beta$ & $1/\\gamma_\\beta$ & $\\ln \\varrho_\\beta$ & $\\ln\\frac1{1-\\beta}$ & "
         "$C^\\star_\\beta$ & $C^\\star_\\beta\\gamma_\\beta$ & $C^\\star_\\beta/\\ln \\varrho_\\beta$ & improvement & "
         "$\\ln\\frac1{1-\\beta}/\\ln\\varrho_\\beta$\\\\\\midrule"]
    for z in rows:
        L.append(f"${frs(z['beta'])}$ & ${frs(z['r'])}$ & {z['I']} & {near(z['invg'])} & \\textbf{{{down(z['lnr'])}}} & "
                 f"{near(z['lnB'])} & {near(z['cstar'])} & {up(z['old'], 2)} & \\textbf{{{up(z['new'], 2)}}} & "
                 f"{down(z['old'] / z['new'], 2)} & {up(z['lnB'] / z['lnr'], 2)}\\\\")
    L.append("\\bottomrule\\end{tabular}")
    (REV / "tab_rates.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    L = ["% tab_cert.tex -- generated by theory/v5_numbers.py from results/v4/p6b_cert.json; do not edit",
         "\\begin{tabular}{@{}cc cc ccc cc@{}}\\toprule",
         "$\\beta$ & $\\varrho_\\beta$ & $\\varrho_\\beta/r_A$ & $I_\\beta$ & $\\kappa_{I}$ & $\\hat\\kappa$ & $\\pi_{I+1}$ & $\\mu$ & "
         "$\\beta(1-\\beta)+(\\varrho_\\beta-1)\\hat\\kappa$\\\\\\midrule"]
    for z in rows:
        L.append(f"${frs(z['beta'])}$ & ${frs(z['r'])}$ & {ratio_rA_down(z['r'], z['beta'])} & {z['I']} & {up(z['kI'], 6)} & "
                 f"{near(z['kh'], 6)} & ${sci(z['pert'], 2)}$ & ${sci(z['mu'], 2)}$ & {up(z['C'])}\\\\")
    L.append("\\bottomrule\\end{tabular}")
    (REV / "tab_cert.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    return {round(z["bf"], 4): z for z in rows}


# ------------------------------------------------------------------------------------------------ hybrid policy (P6C)
def hybrid(p6b):
    tab = {r["beta"]: r for r in load(R4 / "p6c_tables.json")["rows"]}
    cert = [r for r in load(R4 / "p6c_cert.json")["rows"] if r["L"] == 8]
    cert.sort(key=lambda r: Fr(r["beta"]))
    assert len(cert) == 5 and all(r["closed"] for r in cert)
    src = "results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed]"
    order = ["3/10", "2/5", "1/2", "3/5", "3/4"]
    mac("nHybBetas", ", ".join(order), src)
    mac("nHybRList", ",\\allowbreak ".join(r["r"] for r in cert), src)
    mac("nHybIJList", ",\\allowbreak ".join(str(r["i_J"]) for r in cert), src)
    mac("nHybLnRList", ",\\allowbreak ".join(tab[b]["printed"]["ln_r_P6C"] for b in order), src + " (rounded down)")
    mac("nHybLnRHalf", tab["1/2"]["printed"]["ln_r_P6C"], src)
    mac("nHybRHalf", "7478/3851", src)
    mac("nHybPctList", " / ".join(down(100 * tab[b]["frac_of_barrier_P6C"], 1) for b in order), src + " (rounded down)")
    mac("nHybPctMin", down(100 * min(tab[b]["frac_of_barrier_P6C"] for b in order), 1), src)
    mac("nHybPctMax", down(100 * max(tab[b]["frac_of_barrier_P6C"] for b in order), 1), src)
    mac("nHybRatioList", " / ".join(tab[b]["printed"]["ratio_P6C"] for b in order), src + " (rounded up)")
    mac("nHybRatioHalf", tab["1/2"]["printed"]["ratio_P6C"], src)
    mac("nHybFactorList", " / ".join(tab[b]["printed"]["reduction_vs_HS_P6C"] for b in order), src + " (rounded down)")
    mac("nHybFactorHalf", tab["1/2"]["printed"]["reduction_vs_HS_P6C"], src)
    mac("nHybFactorSix", tab["3/5"]["printed"]["reduction_vs_HS_P6C"], src)
    mac("nHybFactorThreeQ", tab["3/4"]["printed"]["reduction_vs_HS_P6C"], src)
    mac("nPassFactorHalf", tab["1/2"]["printed"]["reduction_vs_HS_if_PASS"], src + " (rounded up)")
    mac("nPassFactorSix", tab["3/5"]["printed"]["reduction_vs_HS_if_PASS"], src + " (rounded up)")
    mac("nClassFloorList", " / ".join(tab[b]["printed"]["ratio_barrier"] for b in order), src + " (rounded down)")
    cb = [tab[b]["class_bracket_ratio_P6C"] for b in order]
    mac("nHybClassMin", up(min(cb)), src + " (rounded up)")
    mac("nHybClassMax", up(max(cb)), src + " (rounded up)")
    mac("nHybClassHalf", tab["1/2"]["printed"]["class_bracket_ratio_P6C"], src)
    mac("nHybLogCMax", up(max(r["log10_C"] for r in cert), 2), src)
    mac("nHybIJMax", str(max(r["i_J"] for r in cert)), src)
    nonpsd = sum(1 for r in load(R4 / "p6c_cert.json")["rows"] if not r["M_psd"])
    mac("nHybNonPSD", str(nonpsd), "results/v4/p6c_cert.json (rows with M_psd = false, of 10)")
    # three-column rate table
    L = ["% tab_rates3.tex -- generated by theory/v5_numbers.py from p6b_cert.json, p6c_cert.json, p6c_tables.json; do not edit",
         "\\begin{tabular}{@{}c ccc cc ccc cc c@{}}\\toprule",
         " & \\multicolumn{3}{c}{lower end of the exponent} & & & \\multicolumn{3}{c}{$C^\\star_\\beta$/lower end} & "
         "\\multicolumn{2}{c}{improvement over $1/\\gamma_\\beta$} & class\\\\"
         "\\cmidrule(lr){2-4}\\cmidrule(lr){7-9}\\cmidrule(lr){10-11}",
         "$\\beta$ & $1/\\gamma_\\beta$ & $\\ln\\varrho_\\beta$ & $\\ln\\varrho$ (hybrid) & $\\ln\\frac1{1-\\beta}$ & $C^\\star_\\beta$ & "
         "Thm~\\ref{thm:rate} & Thm~\\ref{thm:cert} & Thm~\\ref{thm:hybrid} & Thm~\\ref{thm:cert} & Thm~\\ref{thm:hybrid} & "
         "floor\\\\\\midrule"]
    for b in order:
        t = tab[b]; q = t["printed"]; z = p6b[round(float(Fr(b)), 4)]
        L.append(f"${b}$ & {near(z['invg'])} & {q['ln_r_P6B']} & \\textbf{{{q['ln_r_P6C']}}} & {near(z['lnB'])} & {near(z['cstar'])} & "
                 f"{q['ratio_HS']} & {q['ratio_P6B']} & \\textbf{{{q['ratio_P6C']}}} & {q['reduction_vs_HS_P6B']} & "
                 f"\\textbf{{{q['reduction_vs_HS_P6C']}}} & {q['ratio_barrier']}\\\\")
    L.append("\\bottomrule\\end{tabular}")
    (REV / "tab_rates3.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    # certificate tables (appendix)
    L = ["% tab_hybcert.tex -- generated by theory/v5_numbers.py from results/v4/p6c_cert.json (L = 8); do not edit",
         "\\begin{tabular}{@{}c ccc cc ccc cc@{}}\\toprule",
         "$\\beta$ & $\\varrho$ & $\\kappa$ & $\\varrho_e$ & $I_e$ & $i_J$ & $\\mu_f$ & $\\pi(u_J)$ & KKT & $\\ln\\varrho$ & "
         "$\\log_{10}C$\\\\\\midrule"]
    for r in cert:
        L.append(f"${r['beta']}$ & ${r['r']}$ & ${r['kappa']}$ & ${r['r_e']}$ & {r['I_e']} & {r['i_J']} & ${sci(r['mu_f'], 3)}$ & "
                 f"${sci(r['pi_uJ'], 3)}$ & {r['kkt_points']} & {down(r['exponent'], 5)} & {up(r['log10_C'], 2)}\\\\")
    L.append("\\bottomrule\\end{tabular}")
    (REV / "tab_hybcert.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    L = ["% tab_hybf.tex -- generated by theory/v5_numbers.py from results/v4/p6c_cert.json (L = 8); do not edit",
         "\\begin{tabular}{@{}c cccccccc@{}}\\toprule",
         "$\\beta$ & $f_1$ & $f_2$ & $f_3$ & $f_4$ & $f_5$ & $f_6$ & $f_7$ & $f_8$\\\\\\midrule"]
    for r in cert:
        L.append(f"${r['beta']}$ & " + " & ".join(f"${x}$" for x in r["f"]) + "\\\\")
    L.append("\\bottomrule\\end{tabular}")
    (REV / "tab_hybf.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    J["hybrid"] = cert


# ------------------------------------------------------------------------------------------------ interval certificates (P6C)
def intervals():
    Jn = load(R4 / "p6c_interval.json")
    cmp_ = load(R4 / "p8_interval_compare.json")
    assert cmp_["identical_results"]
    uni = sorted([r for c in Jn["cover2"] for r in c["rows"] if not r.get("split")], key=lambda r: Fr(r["b0"]))
    hy = [r for r in Jn["hybrid"]["rows"] if not r.get("split")]
    assert all(r["closed"] for r in uni) and all(r["closed"] for r in hy)
    src = "results/v4/p6c_interval.json (regenerated, p8_interval_compare.json)"
    mac("nIntCount", str(len(uni)), src)
    mac("nIntMinA", cmp_["printed"]["min_lnr_over_lnrA_b1"], src + " (min at beta_1, rounded down)")
    mac("nIntHighA", cmp_["printed"]["subbands"]["[23/50,9/10]"][:4], src + " (beta >= 0.46)")
    lo = [r for r in uni if Fr(r["b1"]) <= Fr(3, 4)]
    hi_ = [r for r in uni if Fr(r["b0"]) >= Fr(3, 4)]
    mac("nIntIRangeLo", f"{min(r['I'] for r in lo)}--{max(r['I'] for r in lo)}", src)
    mac("nIntIRangeHi", f"{min(r['I'] for r in hi_)}--{max(r['I'] for r in hi_)}", src)
    mac("nHybIntCount", str(len(hy)), src)
    mac("nHybIntMinB", down(min(r["frac_of_barrier_b1"] for r in hy)), src + " (rounded down)")
    mac("nHybIntMaxB", down(max(r["frac_of_barrier_b1"] for r in hy)), src + " (rounded down)")
    mac("nHybIntMaxIJ", str(max(r["i_J"] for r in hy)), src)
    # improvement factor gamma_beta * ln r_j >= 2 on every interval up to b1 = 17/40 (allowed sentence 4)
    fac = [(Fr(r["b1"]), V.gamma(float(Fr(r["b1"]))) * r["exponent"]) for r in hy]
    ok = [b for b, f_ in fac if f_ >= 2]
    last = max(b for b in ok if all(f_ >= 2 for bb, f_ in fac if bb <= b))
    assert last == Fr(17, 40), last
    mac("nHybIntFactorTwoUpTo", "0.425", src + " (gamma(b1) * ln r_j >= 2 on every interval with b1 <= 17/40)")
    J["interval_factor_two"] = [(str(b), f_) for b, f_ in fac]
    # interval tables (appendix)
    L = ["% tab_interval.tex -- generated by theory/v5_numbers.py from results/v4/p6c_interval.json; do not edit",
         "\\begin{tabular}{@{}cccc c cccc@{}}\\toprule",
         "$[\\beta_0,\\beta_1]$ & $\\varrho$ & $I$ & $\\frac{\\ln\\varrho}{\\ln r_A(\\beta_1)}$ & \\quad & "
         "$[\\beta_0,\\beta_1]$ & $\\varrho$ & $I$ & $\\frac{\\ln\\varrho}{\\ln r_A(\\beta_1)}$\\\\\\midrule"]
    half = (len(uni) + 1) // 2
    for i in range(half):
        a = uni[i]
        cells = [f"$[{a['b0']},{a['b1']}]$", f"${a['r']}$", str(a["I"]), down(a["exp_over_lnrA_b1"])]
        if i + half < len(uni):
            b = uni[i + half]
            cells += ["", f"$[{b['b0']},{b['b1']}]$", f"${b['r']}$", str(b["I"]), down(b["exp_over_lnrA_b1"])]
        else:
            cells += ["", "", "", "", ""]
        L.append(" & ".join(cells) + "\\\\")
    L.append("\\bottomrule\\end{tabular}")
    (REV / "tab_interval.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    L = ["% tab_hybint.tex -- generated by theory/v5_numbers.py from results/v4/p6c_interval.json[hybrid]; do not edit",
         "\\begin{tabular}{@{}cc cccc cc@{}}\\toprule",
         "$[\\beta_0,\\beta_1]$ & $\\varrho$ & $\\varrho_e$ & $I_e$ & $i_J$ & $\\mu_{\\mathrm{int}}$ & $\\ln\\varrho$ & "
         "$\\ln\\varrho/\\ln\\frac1{1-\\beta_1}$\\\\\\midrule"]
    for r in hy:
        L.append(f"$[{r['b0']},{r['b1']}]$ & ${r['r']}$ & ${r['r_e']}$ & {r['I_e']} & {r['i_J']} & ${sci(r['mu_int'], 2)}$ & "
                 f"{down(r['exponent'], 4)} & {down(r['frac_of_barrier_b1'])}\\\\")
    L.append("\\bottomrule\\end{tabular}")
    (REV / "tab_hybint.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    J["hybrid_f_L6"] = [dict(b0=r["b0"], b1=r["b1"], f=r["f"], kappa=r["kappa"]) for r in hy]


# ------------------------------------------------------------------------------------------------ classes / exact (threshold 1e-8)
def classes():
    na = load(R4 / "p6b_na.json")
    cells = [r for r in na["rows"] if r.get("g_opt") is not None and r["n"] <= 10]
    src = "results/v4/p6b_na.json[rows]"
    mac("nClassCells", str(len(cells)), src)
    cert = [r for r in cells if r.get("g_NA_lo") is not None and r["n"] <= 6]
    mac("nClassCertCells", str(len(cert)), src)
    mac("nClassCertWidth", sci(max(r["cert_width"] for r in cert), 1), src)
    assert all(r["g_opt"] <= r["g_NA"] + 1e-8 and r["g_NA"] <= r["g_SPV"] + 1e-8 for r in cells)
    pos = [r for r in cells if r["g_opt"] > THR]
    mac("nClassPosCells", str(len(pos)), src + " (g_opt > 1e-8)")
    mac("nNAoverOptMaxHalfUp", up(max(r["g_NA"] / r["g_opt"] for r in pos if r["beta"] >= 0.5 - 1e-9), 2), src)
    mac("nNAoverOptMaxFour", up(max(r["g_NA"] / r["g_opt"] for r in pos if abs(r["beta"] - 0.4) < 1e-9), 2), src)
    mx, rmx = max(((r["g_SPV"] / r["g_NA"], r) for r in pos), key=lambda t: t[0])
    mac("nSPVoverNAMaxAll", f"{mx:.0f}", src)
    cellfmt = lambda r: (f"$\\beta={r['beta']:g}$, $n=m={r['n']}$, $x={r['x']}$" if r["n"] == r["m"]
                         else f"$\\beta={r['beta']:g}$, $n={r['n']}$, $m={r['m']}$, $x={r['x']}$")
    mac("nSPVoverNAMaxAllCell", cellfmt(rmx), src)
    so, rso = max(((r["g_SPV"] / r["g_opt"], r) for r in pos), key=lambda t: t[0])
    mac("nSPVoverOptMax", f"{so:.0f}", src)
    mac("nSPVoverOptMaxCell", cellfmt(rso), src)
    tab = []
    for b in sorted({r["beta"] for r in cells}):
        mmax = max(r["m"] for r in cells if r["beta"] == b)
        tab += sorted([r for r in pos if r["beta"] == b and r["m"] == mmax], key=lambda r: r["x"])
    atmax = {}
    for r in tab:
        atmax.setdefault(r["beta"], []).append(r["g_SPV"] / r["g_NA"])
    mac("nSPVoverNAMaxHalf", f"{max(atmax[0.5]):.0f}", src)
    mac("nSPVoverNAMaxSix", f"{max(atmax[0.6]):.0f}", src)
    mac("nSPVoverNALowMax", up(max(v for b, vs in atmax.items() if b <= 0.4 + 1e-9 for v in vs), 2), src)
    L = ["% tab_classes.tex -- generated by theory/v5_numbers.py from results/v4/p6b_na.json (g_opt > 1e-8); do not edit",
         "\\begin{tabular}{@{}cccc ccc ccc@{}}\\toprule",
         "$\\beta$ & $m$ & $n$ & $x$ & $g_{\\mathrm{opt}}$ & $g_{\\NA}$ & $g_{\\UF}$ & "
         "$g_{\\NA}/g_{\\mathrm{opt}}$ & $g_{\\UF}/g_{\\NA}$ & $g_{\\UF}/g_{\\mathrm{opt}}$\\\\\\midrule"]
    last = None
    for r in tab:
        if last is not None and r["beta"] != last:
            L.append("\\addlinespace[2pt]")
        last = r["beta"]
        L.append(f"{r['beta']:g} & {r['m']} & {r['n']} & {r['x']} & ${sci(r['g_opt'])}$ & ${sci(r['g_NA'])}$ & "
                 f"${sci(r['g_SPV'])}$ & {near(r['g_NA'] / r['g_opt'], 2)} & {near(r['g_SPV'] / r['g_NA'], 2)} & "
                 f"{near(r['g_SPV'] / r['g_opt'], 2)}\\\\")
    L.append("\\bottomrule\\end{tabular}")
    (REV / "tab_classes.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    mac("nNAValidDiff", sci(na["validation"][0]["max_abs_diff"], 1), "results/v4/p6b_na.json[validation]")
    h = sorted([r for r in pos if r["beta"] == 0.5 and r["m"] == 10], key=lambda r: r["x"])
    sl = [math.log(a["g_SPV"] / b["g_SPV"]) for a, b in zip(h, h[1:])]
    mac("nUFSlopesHalf", " / ".join(near(s, 2) for s in sl), src)
    J["classes_table"] = tab


def exact():
    V.exact()                                      # tables and C1a/C1b macros (unchanged); then the count at 1e-8
    lp = load(R4 / "p6_rate_lp.json")
    cells = [c for c in lp["cells"] if c.get("by", "LP") == "LP" and c["gap"] > THR]
    mac("nExactLPCells", str(len(cells)), "results/v4/p6_rate_lp.json[cells], gap > 1e-8")


def position():
    p = load(R4 / "p8_position_lp.json")
    assert p["first_below_last_certified"] and p["first"]["exact"] and p["last"]["exact"]
    src = "results/v4/p8_position_lp.json (theory/p8_position_lp.py)"
    mac("nPosFirst", p["first"]["lo"], src)
    mac("nPosLast", p["last"]["lo"], src)
    mac("nPosDiff", p["difference_last_minus_first"], src)


TABLES = [
    ("tab_exact.tex", "Table tab:exact, Section 5", "results/v4/p6_rate_lp.json; dagger = p6_checks.json[C1b_certificates]"),
    ("tab_rates.tex", "Table tab:rates, Section 6", "results/v4/p6b_cert.json[exact] + closed forms; directed rounding"),
    ("tab_rates3.tex", "Table tab:rates3, Section 6", "p6b_cert.json, p6c_cert.json (L = 8), p6c_tables.json[printed]"),
    ("tab_barrier.tex", "Table tab:barrier, Section 7", "formula of thm:barrier (theory/v4_numbers.py:barrier)"),
    ("tab_classes.tex", "Table tab:classes, Section 8", "results/v4/p6b_na.json, cells n <= 10, g_opt > 1e-8, largest m"),
    ("tab_cert.tex", "Table tab:cert, Appendix B", "results/v4/p6b_cert.json[exact]"),
    ("tab_hybcert.tex", "Table tab:hybcert, Appendix B", "results/v4/p6c_cert.json (L = 8 rows)"),
    ("tab_hybf.tex", "Table tab:hybf, Appendix B", "results/v4/p6c_cert.json (L = 8 rows, field f)"),
    ("tab_interval.tex", "Table tab:interval, Appendix B", "results/v4/p6c_interval.json[cover2] (60 leaves)"),
    ("tab_hybint.tex", "Table tab:hybint, Appendix B", "results/v4/p6c_interval.json[hybrid] (18 leaves)"),
]


def write_map():
    L = ["# NUMBERS_MAP_v5 — numbers of `paper_v5.tex` → sources", "",
         "Generated by `theory/v5_numbers.py` (do not edit by hand; built on `theory/v4_numbers.py`). Directed rounding "
         "(`theory/dround.py`): lower bounds on exponents and improvement factors are rounded down; ratios upper end / lower end and "
         "class brackets are rounded up; the floor C*/ln(1/(1−β)) is rounded down; closed-form constants (1/γ_β, ln(1/(1−β)), C*_β) "
         "are rounded to nearest. LP resolution threshold: 10⁻⁸.", "",
         "**Intended exceptions (not macros):** (numbers inside the verbatim statements "
         "of the background results: 0.067, 0.20, 0.19, W = 7, 0.0625, 0.025, 0.1, 0.375, χ(1) = ½; method parameters K = 17, 2^−64, L = 6/8, "
         "widths 1/100 and 1/40, threshold 10⁻⁸; coordinates of the β grid; reproduction commands); in addition, the parameter "
         "fractions of the hybrid policy are in the macros `\\nHybRList`, `\\nHybIJList`.", "",
         "## Tables", "", "| File | Place | Source |", "|---|---|---|"]
    for fn, where, src in TABLES:
        L.append(f"| `{fn}` | {where} | {src} |")
    L += ["", "## Macros", "", "| Macro | Value | Source |", "|---|---|---|"]
    for k, v in MAC.items():
        L.append(f"| `\\{k}` | {v.replace('|', '/')} | {SRC[k]} |")
    (REV / "NUMBERS_MAP_v5.md").write_text("\n".join(L) + "\n", encoding="utf-8")


def main():
    REV.mkdir(exist_ok=True)
    p6b = certificates()
    hybrid(p6b)
    intervals()
    classes()
    exact()
    V.barrier()
    V.numerics_and_checks()
    V.video_macros()
    position()
    lines = ["% numbers_v5.tex -- generated by theory/v5_numbers.py; do not edit by hand"]
    lines += [f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in MAC.items()]
    (REV / "numbers_v5.tex").write_text("\n".join(lines) + "\n", encoding="utf-8")
    J["macros"], J["sources"] = MAC, SRC
    (REV / "numbers_v5.json").write_text(json.dumps(J, indent=1, default=str), encoding="utf-8")
    write_map()
    for fn in ("numbers_v4.tex", "numbers_v4.json", "NUMBERS_MAP_v4.md"):   # v4 helpers never write these here
        assert not (REV / fn).exists(), fn
    print(len(MAC), "macros")
    for k, v in MAC.items():
        print(f"  \\{k} = {v}")


if __name__ == "__main__":
    main()
