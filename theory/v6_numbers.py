# -*- coding: utf-8 -*-
"""v6_numbers.py -- the numbers of the cell-policy results (Section "Beyond uniform fallback" and its appendix).

Every value is read from the stored certificate files and computed with exact fractions; nothing is typed by hand.
Directed rounding (7 decimals): upper bounds on a gap and ratios U/threshold are rounded UP, lower bounds DOWN.
Inputs  (--src, default: cells/ of the code repository, or P6/ of the working copy):
  p6i_one_cert.json   (S2_B36, R2_B45, S3_B39: exact U by two implementations)
  p6h_lower.json      (rational dual certificates at grid G = 1200)
  p6i_s4_cert.json    (R1_B32_it23: two-probe policy, x = 2)
Outputs (--out, default: tables/ of the code repository, or the paper folder of the working copy):
  numbers_v6.json, numbers_v6.tex (macros \\nCell...), tab_cells.tex
Usage: python v6_numbers.py [--src DIR] [--out DIR]
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent


def pick(default_names, arg):
    if arg:
        return Path(arg)
    for d in default_names:
        if d.exists():
            return d
    raise SystemExit("no input folder found; pass --src")


def dec(x: Fr, nd: int, mode: str) -> str:
    """decimal string of x with nd decimals, rounded 'up', 'down' or 'near' (exact integer arithmetic)."""
    s = x * 10 ** nd
    q = math.floor(s) if mode == "down" else math.ceil(s) if mode == "up" else math.floor(s + Fr(1, 2))
    neg = q < 0
    q = abs(q)
    t = str(q).rjust(nd + 1, "0")
    return ("-" if neg else "") + t[:-nd] + "." + t[-nd:]


def L_of_n(r, n: int) -> Fr:
    """Lemma R: L(n) for every n >= G, from the stored exact sums of the dual certificate."""
    beta, x = Fr(r["beta"]), Fr(r["x"])
    mu = (1 - beta) / beta
    sA, sC, Lam, Xi = Fr(r["sum_lam_A"]), Fr(r["sum_lam_C"]), Fr(r["Lambda"]), Fr(r["max_Xi"])
    num = sC - x * Xi - (Lam / n) * (beta + x * (2 + Fr(1, n)))
    den = sA + Lam / (mu * n)
    return num / den


def main(argv):
    a = dict(zip(argv[::2], argv[1::2]))
    topic = HERE.parent
    repo = (topic / "cells" / "p6i_one_cert.json").exists()      # code repository layout (cells/, tables/)
    src = pick([topic / "cells"] if repo else [topic / "P6"], a.get("--src"))
    out = pick([topic / "tables"] if repo else [topic / "Revision_v6"], a.get("--out"))
    one = json.loads((src / "p6i_one_cert.json").read_text())
    low = json.loads((src / "p6h_lower.json").read_text())
    two = json.loads((src / "p6i_s4_cert.json").read_text())
    N, M = {}, {}            # numbers (json), macros (tex)

    def fr(name, v: Fr):
        N[name] = dict(exact=str(v), float=float(v))
        M[name + "Frac"] = r"\tfrac{%d}{%d}" % (v.numerator, v.denominator) if v.denominator != 1 else str(v.numerator)

    def mac(name, s):
        M[name] = s

    # ---- one spare activation, uniform fallback lower bounds (cor:barrier, x = 1)
    ufHalf, ufTwoFive = Fr(1, 16), Fr(2, 15)
    # cor:barrier: (1-b)/b (e-b)(1-e)^x, maximised over e in (b, min(1, b/(1-b))]
    assert Fr(1, 1) * (Fr(3, 4) - Fr(1, 2)) * (1 - Fr(3, 4)) == ufHalf
    assert Fr(3, 2) * (Fr(2, 3) - Fr(2, 5)) * (1 - Fr(2, 3)) == ufTwoFive
    assert (Fr(2, 3) - Fr(1, 2)) * (1 - Fr(2, 3)) ** 2 == Fr(1, 54)
    certs = {"Half": ("S2_B36", "beta=1/2,x=1,G=1200", Fr(1, 2), ufHalf),
             "TwoFive": ("R2_B45", "beta=2/5,x=1,G=1200", Fr(2, 5), ufTwoFive)}
    for tag, (ck, lk, beta, thr) in certs.items():
        c, l = one[ck], low[lk]
        assert c["agree_I_II"] is True and c["feasible"] is True and Fr(c["sum_f"]) <= 1
        assert Fr(c["II"]["U_exact"]) == Fr(c["U_exact"])
        U, L = Fr(c["U_exact"]), Fr(l["L_G_exact"])
        # L_G recomputed from the stored sums (Lemma R): must equal the stored value
        x = Fr(l["x"])
        assert (Fr(l["sum_lam_C"]) - x * Fr(l["max_Xi"])) / Fr(l["sum_lam_A"]) == L
        assert U < thr and L > 0 and L < U
        fr("nCellU" + tag, U); mac("nCellU" + tag, dec(U, 7, "up"))
        fr("nCellL" + tag, L); mac("nCellL" + tag, dec(L, 7, "down"))
        fr("nCellRatio" + tag, U / thr); mac("nCellRatio" + tag, dec(U / thr, 4, "up"))
        mac("nCellB" + tag, str(c["B"])); mac("nCellSumF" + tag, r"\tfrac{%s}{%s}" % tuple(c["sum_f"].split("/")))
        mac("nCellVmin" + tag, "{:,}".format(c["I"]["vmin"]).replace(",", "{,}"))
        mac("nCellNear" + tag, "{:,}".format(c["I"]["n_near"]).replace(",", "{,}"))
        mac("nCellArg" + tag, c["I"]["argmin"]["type"] if isinstance(c["I"]["argmin"], dict) else str(c["I"]["argmin"]))
        mac("nCellSecs" + tag, str(round((c["secs_I"] + c["II"]["secs"]) / 60)))   # minutes, both implementations
        mac("nCellWin" + tag, str(l["n_support"]))
        N["nCell" + tag + "_meta"] = dict(cert_key=ck, lower_key=lk, B=c["B"], LO=c.get("LO", 14), q=c["q"], SC=c["SC"],
                                         vmin=c["I"]["vmin"], n_near=c["I"]["n_near"], argmin=c["I"]["argmin"],
                                         secs_I=c["secs_I"], secs_II=c["II"]["secs"], windows=l["n_support"],
                                         denominator=l["denominator_D"], G=l["G"])
    mac("nCellGrid", str(low["beta=1/2,x=1,G=1200"]["G"]))
    # ---- finite-m forms (appendix): B = 36 at beta = 1/2, B = 39 at beta = 2/5; lower bound at n = G
    c39 = one["S3_B39"]
    assert c39["agree_I_II"] is True and Fr(c39["II"]["U_exact"]) == Fr(c39["U_exact"])
    U39 = Fr(c39["U_exact"])
    fr("nCellUThreeNine", U39); mac("nCellUThreeNine", dec(U39, 7, "up"))
    mac("nCellSumFThreeNine", r"\tfrac{%s}{%s}" % tuple(c39["sum_f"].split("/")))
    for tag, lk, n in (("Half", "beta=1/2,x=1,G=1200", 1200), ("TwoFive", "beta=2/5,x=1,G=1200", 1200)):
        v = L_of_n(low[lk], n)
        fr("nCellLfin" + tag, v); mac("nCellLfin" + tag, dec(v, 6, "down"))
        # L(n) increasing in n (numerator up, denominator down; numerator > 0 at n = G)
        assert v > 0 and L_of_n(low[lk], n + 1) > v
    mac("nCellErrThirtySix", str(10 * 36 + 3)); mac("nCellErrThirtyNine", str(10 * 39 + 3))
    mac("nCellMinThirtySix", str(4 * 36)); mac("nCellMinThirtyNine", str(4 * 39))
    # least m at which the finite upper bounds fall below the LIMITING uniform-fallback bound (no finite claim on UF)
    U36 = Fr(one["S2_B36"]["U_exact"])

    def least(pred, start, step):
        m = start
        while not pred(m):
            m += step
        return m
    mDivHalf = least(lambda m: U36 + Fr(2, m) < ufHalf, 36, 36)                       # 36 | m (B | n, n = m)
    mAllHalf = least(lambda m: m >= 144 and U36 + Fr(363, m) < ufHalf, 144, 1)
    mDivTF = least(lambda m: U39 + Fr(2, m) < ufTwoFive, 26, 26)                        # 39 | 3m/2  <=>  26 | m
    mAllTF = least(lambda m: m >= 156 and U39 + Fr(393, m) < ufTwoFive, 156, 2)          # m even
    for k, v in (("nCellMdivHalf", mDivHalf), ("nCellMallHalf", mAllHalf), ("nCellMdivTwoFive", mDivTF),
                 ("nCellMallTwoFive", mAllTF)):
        mac(k, "{:,}".format(v).replace(",", "{,}")); N[k] = v
    # ---- two spare activations (Theorem x = 2)
    t = two["R1_B32_it23"]
    assert t["agree_I_II"] is True and t["feasible_I"] is True and t["feasible_II"] is True
    U2 = Fr(t["U2_exact"]); assert Fr(t["II"]["U2_exact"]) == U2 and U2 < Fr(1, 54)
    fr("nCellUTwo", U2); mac("nCellUTwo", dec(U2, 7, "up"))
    fr("nCellRatioTwo", U2 * 54); mac("nCellRatioTwo", dec(U2 * 54, 4, "up"))
    mac("nCellMarginTwo", dec((Fr(1, 54) - U2) * 54 * 100, 2, "down"))          # percent below 1/54
    mac("nCellBTwo", str(t["B"])); mac("nCellKTwo", str(t["K"]))
    mac("nCellKwidths", r",\allowbreak ".join(map(str, t["k"])))
    mac("nCellVminTwo", "{:,}".format(t["I"]["vmin"]).replace(",", "{,}"))
    mac("nCellNearTwo", "{:,}".format(t["II"]["n_near"]).replace(",", "{,}"))
    gap = Fr(1, 54) - U2
    mdiv = math.floor(6 / gap) + 1
    mdiv = ((mdiv + t["K"] - 1) // t["K"]) * t["K"]
    assert U2 + Fr(6, mdiv) < Fr(1, 54) and U2 + Fr(6, mdiv - t["K"]) >= Fr(1, 54)
    mall = math.floor(Fr(20 * t["B"] + 10) / gap) + 1
    assert U2 + Fr(20 * t["B"] + 10, mall) < Fr(1, 54) and mall >= 4 * t["B"]
    mac("nCellMdivTwo", "{:,}".format(mdiv).replace(",", "{,}")); mac("nCellMallTwo", "{:,}".format(mall).replace(",", "{,}"))
    mac("nCellErrTwo", str(20 * t["B"] + 10))
    N["nCellTwo_meta"] = dict(cert_key="R1_B32_it23", B=t["B"], K=t["K"], SC=t["SC"], k=t["k"], vmin=t["I"]["vmin"],
                              n_near=t["II"]["n_near"], argmin=t["II"]["argmin"], m_div=mdiv, m_all=mall,
                              secs_I=t["secs_I"], secs_II=t["II"].get("secs"))
    mac("nCellSecsTwo", str(round((t["secs_I"] + (t["II"].get("secs") or 0)) / 60)))
    # ---- outputs
    out.mkdir(parents=True, exist_ok=True)
    (out / "numbers_v6.json").write_text(json.dumps(dict(script="v6_numbers.py", numbers=N, macros=M), indent=1), encoding="utf-8")
    lines = ["%% numbers_v6.tex -- generated by v6_numbers.py from p6i_one_cert.json, p6h_lower.json, p6i_s4_cert.json;",
             "%% do not edit. Upper bounds and ratios rounded up, lower bounds rounded down (7 decimals unless stated)."]
    for k in sorted(M):
        lines.append(r"\newcommand{\%s}{%s}" % (k, M[k]))
    (out / "numbers_v6.tex").write_text("\n".join(lines) + "\n", encoding="utf-8")
    # table of the certificates
    rows = []
    for tag, beta in (("Half", r"$\tfrac12$"), ("TwoFive", r"$\tfrac25$")):
        m = N["nCell" + tag + "_meta"]
        rows.append(r"%s & $1$ & one-probe & $%d$ & $%s$ & $%s$ & %s & $\le%s$ & $%s$ \\" % (
            beta, m["B"], M["nCellVmin" + tag], M["nCellNear" + tag], m["argmin"]["type"] if isinstance(m["argmin"], dict) else m["argmin"],
            M["nCellU" + tag], M["nCellSecs" + tag]))
    m = N["nCellTwo_meta"]
    rows.append(r"$\tfrac12$ & $2$ & two-probe (K) & $%d$ & $%s$ & $%s$ & %s & $\le%s$ & $%s$ \\" % (
        m["B"], M["nCellVminTwo"], M["nCellNearTwo"], m["argmin"]["type"], M["nCellUTwo"], M["nCellSecsTwo"]))
    tab = [r"\begin{tabular}{lllrrrlrr}", r"\toprule",
           r"$\beta$ & $x$ & class & $B$ & vertex min.\ (integer) & near vertices & minimiser & $U$ & min \\", r"\midrule"]
    tab += rows + [r"\bottomrule", r"\end{tabular}"]
    (out / "tab_cells.tex").write_text("\n".join(tab) + "\n", encoding="utf-8")
    for k in sorted(M):
        print(k, "=", M[k])
    print("wrote", out / "numbers_v6.tex", out / "tab_cells.tex", out / "numbers_v6.json")


if __name__ == "__main__":
    main(sys.argv[1:])
