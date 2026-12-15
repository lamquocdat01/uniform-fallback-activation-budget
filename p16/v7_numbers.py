# -*- coding: utf-8 -*-
"""v7_numbers.py -- numbers of the new subsection 'A sharper bound for uniform fallback and an interval of beta'
(numbers_v7.tex, tab_points.tex, numbers_v7.json), generated from the certificate files of P16/P17.

Directed rounding: lower bounds (L) rounded DOWN, upper bounds (U) rounded UP, ratios U/L UP, factors L/U DOWN,
right ends of certified beta-intervals DOWN, left ends UP.  All roundings are done on exact Fractions.
Usage: python v7_numbers.py [certificate directory, default ../P6]
"""
import json, os, sys
from fractions import Fraction as F
from math import floor, ceil

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = sys.argv[1] if len(sys.argv) > 1 else HERE
J = lambda name: json.load(open(os.path.join(SRC, name)))


def dn(x, d):
    s = 10 ** d; v = F(floor(F(x) * s), s); return "%.*f" % (d, v)


def up(x, d):
    s = 10 ** d; v = F(ceil(F(x) * s), s); return "%.*f" % (d, v)


def tfrac(x):
    x = F(x); return r"\tfrac{%d}{%d}" % (x.numerator, x.denominator) if x.denominator != 1 else str(x.numerator)


def grp(n):
    s = "{:,}".format(n); return s.replace(",", "{,}")


summ = {r["beta"]: r for r in J("p16_summary.json")}
ufc = J("p16_uf_cert.json"); ufk = J("p16_uf_check.json")
nac = J("p16_na_cert.json"); nau = J("p16_na_upper.json")
iv = J("p16_interval.json"); ivc = J("p16_interval_check.json"); sc = J("p16_v3_scan.json")
nint = J("p17_na_int.json")

N = {}
# ---- Theorem (UF lower bound) at beta = 1/2
r = ufc["1/2|B24r2"]
L_half = F(r["L_exact"])
def uf_ok(key):
    return ufc[key]["C_holds"] and ufk[key]["C_holds_exact"] and ufk[key]["agrees_with_I"] and ufk[key]["L_exact"] == ufc[key]["L_exact"]
assert uf_ok("1/2|B24r2")
N["nUFLHalf"] = dn(L_half, 5); N["nUFLHalfFrac"] = tfrac(L_half); N["nUFBHalf"] = str(r["B"])
N["nUFSuppHalf"] = str(r["support"])
mu = F(1); B = 24; Kb = 1 + 2 * mu + mu * mu / 4
eps_const = B / mu + (1 + B * Kb / mu)
assert eps_const == 103
N["nUFEpsHalf"] = str(eps_const)
N["nUFOldHalf"] = r"\tfrac1{16}"
N["nUFGainPct"] = str(floor((L_half * 16 - 1) * 100))           # increase over 1/16, percent, rounded down
for key, name in (("2/5|B24r2", "TwoFive"), ("1/3|B20", "Third")):
    N["nUFL" + name] = dn(F(ufc[key]["L_exact"]), 5)

# ---- NA upper bounds at 1/2 and 2/5: P16 policies and the v6 certificates (Theorem cellone)
U_half_p16 = F(nac["B22_mu1"]["U_exact"]); U_half_v6 = F(summ["1/2"]["U_exact"])
U_25_p16 = F(nac["B18_mu3_2"]["U_exact"]); U_25_v6 = F(summ["2/5"]["U_exact"])
L_25 = F(summ["2/5"]["L_exact"]); assert L_half == F(summ["1/2"]["L_exact"])
assert U_half_v6 == F(3616441, 72000000)
N["nNAUHalfOwn"] = up(U_half_p16, 5); N["nNABHalfOwn"] = str(nac["B22_mu1"]["B"])
N["nNAUTwoFiveOwn"] = up(U_25_p16, 5); N["nNABTwoFiveOwn"] = str(nac["B18_mu3_2"]["B"])
N["nFacHalfVsix"] = dn(L_half / U_half_v6, 2); N["nFacHalfOwn"] = dn(L_half / U_half_p16, 2)
N["nFacTwoFiveVsix"] = dn(L_25 / U_25_v6, 2); N["nFacTwoFiveOwn"] = dn(L_25 / U_25_p16, 2)
N["nRatHalfVsix"] = up(U_half_v6 / L_half, 4); N["nRatTwoFiveVsix"] = up(U_25_v6 / L_25, 4)
N["nUHalfVsixUp"] = up(U_half_v6, 4)                      # 0.0503 (four decimals, rounded up)

# ---- intervals
def chain(name):
    return [c for c in sc[name]["chain"] if not c.get("fail")]

def rec_of(c, k2=False):
    key = "%s..%s|%s|%s" % (c["b_lo"], c["b_hi"], c["na"], c["uf"]) + ("|k2" if k2 else "")
    return key, iv[key]

C1 = chain("1/3..3/5|B18") + chain("3/5..7/10|B18") + chain("7/10..3/4|B18")
C2 = chain("2/5..1/2|B24|k2"); C0 = chain("1/4..1/3|B18")
for C, k2 in ((C1, False), (C2, True), (C0, False)):
    for a, b in zip(C, C[1:]):
        assert a["b_hi"] == b["b_lo"]
    for c in C:
        key, rr = rec_of(c, k2)
        assert rr["ok"] and F(rr["Delta"]) < 0
        assert ivc[key]["ok"] and ivc[key]["Delta"] == rr["Delta"], key           # implementation (II)
        assert nint[key]["ok"] and nint[key]["same_Delta_as_I"], key              # integer screen
assert C1[0]["b_lo"] == "1/3" and C1[-1]["b_hi"] == "12899/17600" and not C1[-1]["open_hi"]
assert C2[0]["b_lo"] == "2/5" and C2[-1]["b_hi"] == "3403/6880" and not C2[-1]["open_hi"]
assert C0[0]["b_lo"] == "1/4" and C0[-1]["b_hi"] == "403/1600" and not C0[-1]["open_hi"]
hi1 = F(C1[-1]["b_hi"]); hi2 = F(C2[-1]["b_hi"]); hi0 = F(C0[-1]["b_hi"])
N["nIvHiFrac"] = tfrac(hi1); N["nIvHi"] = dn(hi1, 4); N["nIvLen"] = dn(hi1 - F(1, 3), 4)
N["nIvCount"] = str(len(C1)); N["nIvHalfOpen"] = str(sum(c["open_hi"] for c in C1))
N["nKtHiFrac"] = tfrac(hi2); N["nKtHi"] = dn(hi2, 4); N["nKtCount"] = str(len(C2))
N["nLowHiFrac"] = tfrac(hi0); N["nLowHi"] = dn(hi0, 4); N["nLowCount"] = str(len(C0))
d1 = max(F(rec_of(c)[1]["Delta"]) for c in C1); d2 = max(F(rec_of(c, True)[1]["Delta"]) for c in C2)
e1 = floor(-d1 * 10 ** 5 * 10) / 10; e2 = floor(-d2 * 10 ** 5 * 10) / 10
N["nIvMarg"] = r"%.1f\cdot10^{-5}" % e1; N["nKtMarg"] = r"%.1f\cdot10^{-5}" % e2
nas1 = sorted({c["na"] for c in C1}); nas2 = sorted({c["na"] for c in C2})
B_na1 = sorted({nau[k]["B"] for k in nas1}); B_na2 = sorted({nau[k]["B"] for k in nas2})
N["nIvNAPolicies"] = str(len(nas1)); N["nKtNAPolicies"] = str(len(nas2))
N["nIvNAB"] = ", ".join(map(str, B_na1)); N["nKtNAB"] = ", ".join(map(str, B_na2))
N["nIvUFCerts"] = str(len({c["uf"] for c in C1})); N["nIvUFB"] = "18"
N["nCertTotal"] = str(len(C1) + len(C2))
N["nIntSecsMax"] = str(ceil(max(nint[k]["secs"] for k in nint) / 60))

# ---- table of points
rows = []
order = ["1/4", "3/10", "1/3", "2/5", "9/20", "1/2", "11/20", "3/5", "2/3", "7/10", "5/7", "8/11", "3/4", "5/23", "2/11"]
own = {"2/5": ("B18_mu3_2", U_25_p16), "1/2": ("B22_mu1", U_half_p16)}
for b in order:
    s = summ[b]; Lx = F(s["L_exact"])
    if b in own:
        Ux = own[b][1]; Bn = nac[own[b][0]]["B"]
    else:
        Ux = F(s["U_exact"]); Bn = int(s["U_src"].split("B")[-1])
    Lsrc = s["L_src"]; BL = "--" if "barrier" in Lsrc else Lsrc.split("B")[-1]
    fac = Lx / Ux
    sep = Ux < Lx
    rows.append(dict(beta=b, L=dn(Lx, 5), BL=BL, U=up(Ux, 5), BN=str(Bn), ratio=up(Ux / Lx, 3),
                     factor=dn(fac, 3), sep=sep, grid=s["grid"], extra=(b in own)))

def btex(b):
    return "$%s$" % b

lines = [r"\begin{tabular}{lrrrrrl}", r"\toprule",
         r"$\beta$ & $\gm_{\UF}(1)\ge$ & $B'$ & $\gp_{\NA}(1)\le$ & $B$ & $U/L\le$ & $L/U\ge$ \\", r"\midrule"]
for i, r in enumerate(rows):
    if r["beta"] == "5/7":
        lines.append(r"\midrule")
    BL = r["BL"] if r["BL"] != "--" else r"$\ddagger$"
    fac = r["factor"] if r["sep"] else r["factor"] + r" (no)"
    lines.append(r"%s & $%s$ & %s & $%s$ & %s & $%s$ & $%s$%s \\" % (btex(r["beta"]), r["L"], BL, r["U"], r["BN"],
                 r["ratio"], r["factor"], "" if r["sep"] else r"$^{\ast}$"))
    if r["beta"] == "2/5":
        lines.append(r"& & & $%s$ & $45^{\dagger}$ & $%s$ & $%s$ \\" % (up(U_25_v6, 5), up(U_25_v6 / L_25, 3), dn(L_25 / U_25_v6, 3)))
    if r["beta"] == "1/2":
        lines.append(r"& & & $%s$ & $36^{\dagger}$ & $%s$ & $%s$ \\" % (up(U_half_v6, 5), up(U_half_v6 / L_half, 3), dn(L_half / U_half_v6, 3)))
lines += [r"\bottomrule", r"\end{tabular}"]
open(os.path.join(HERE, "tab_points.tex"), "w").write("\n".join(lines) + "\n")
N["nPtsPass"] = str(sum(1 for r in rows if r["grid"] and F(r["ratio"]) <= F(98, 100)))
N["nPtsGrid"] = str(sum(1 for r in rows if r["grid"]))
N["nFacMinPts"] = "2.02"

# ---- the 20 policy points of the factor-2 statement (L/U >= 2.02): recomputed from the certificate files
pts20 = []
for k, v in nac.items():
    mu_ = F(v["mu"]); bq = 1 / (1 + mu_)
    if F(2, 5) <= bq <= F(1, 2) and v["B"] in (18, 20, 22):
        cands = [kk for kk in ufc if kk.startswith(str(bq) + "|B24")]
        if cands:
            assert all(uf_ok(kk) for kk in cands) and v["agree_I_II"]
            Lb = max(F(ufc[kk]["L_exact"]) for kk in cands)
            pts20.append((bq, Lb / F(v["U_exact"])))
best = {}
for bq, f in pts20:
    best[bq] = max(best.get(bq, 0), f)
N["nFacPts"] = str(len(best)); N["nFacPtsMin"] = dn(min(best.values()), 2)

with open(os.path.join(HERE, "numbers_v7.tex"), "w") as fh:
    fh.write("%% numbers_v7.tex -- generated by v7_numbers.py from the P16/P17 certificate files; do not edit.\n")
    fh.write("%% Lower bounds rounded down, upper bounds and U/L up, factors L/U down, interval right ends down.\n")
    for k in sorted(N):
        fh.write("\\newcommand{\\%s}{%s}\n" % (k, N[k]))
json.dump(dict(numbers=N, points=rows), open(os.path.join(HERE, "numbers_v7.json"), "w"), indent=1)
print(json.dumps(N, indent=1))
