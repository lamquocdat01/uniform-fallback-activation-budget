# -*- coding: utf-8 -*-
"""p6c_tables.py -- P6C, step 3: ratio tables (old -> new) from the exact certificates.
Reads results/v4/p6b_cert.json (P6B, exact rows), results/v4/p6c_cert.json (P6C, closed rows; best exponent per beta),
results/v4/p6c_explore.json (E1 float r_max per L). Closed forms: 1/gamma_beta = beta^2/(beta^2 + 1 - beta),
C*_beta = ln(1+s*)/beta with e^{(1-beta)s*} = 1 + s* (as theory/v4_numbers.py).
Output: results/v4/p6c_tables.json, results/v4/p6c_tables.md
P8 (after the independent proof check): printed numbers use DIRECTED rounding (theory/dround.py): lower bounds (ln r, fractions of the
barrier, reduction factors) are rounded down, upper bounds (C*/lower bound, class-bracket ratio) up. The JSON keeps the
full floats and adds the printed strings under "printed".
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction as Fr
from pathlib import Path

TOPIC = Path(__file__).resolve().parents[1]
V4 = TOPIC / "results" / "v4"
sys.path.insert(0, str(Path(__file__).resolve().parent))
from dround import down, up  # noqa: E402


def cstar(beta):
    g = lambda s: math.exp((1 - beta) * s) - 1 - s
    lo, hi = 1e-6, 200.0
    while g(lo) >= 0:
        lo /= 2
    for _ in range(200):
        mid = (lo + hi) / 2
        if g(mid) < 0:
            lo = mid
        else:
            hi = mid
    return math.log(1 + lo) / beta


def main():
    P6B = {Fr(r["beta"]): r for r in json.loads((V4 / "p6b_cert.json").read_text(encoding="utf-8"))["exact"]}
    P6C = json.loads((V4 / "p6c_cert.json").read_text(encoding="utf-8"))["rows"]
    E1 = json.loads((V4 / "p6c_explore.json").read_text(encoding="utf-8"))["rows"]
    out = []
    for b in (Fr(3, 10), Fr(2, 5), Fr(1, 2), Fr(3, 5), Fr(3, 4)):
        bf = float(b)
        rows = [r for r in P6C if Fr(r["beta"]) == b and r["closed"]]
        best = max(rows, key=lambda r: r["exponent"]) if rows else None
        invg = bf * bf / (bf * bf + 1 - bf)
        cs = cstar(bf)
        lnB = -math.log(1 - bf)
        old = P6B[b]["exponent"] if b in P6B else None
        new = best["exponent"] if best else None
        e1 = {r["L"]: r["frac_of_barrier"] for r in E1 if abs(r["beta"] - bf) < 1e-9}
        out.append(dict(
            beta=str(b), inv_gamma_HS=invg, ln_r_P6B=old, r_P6B=P6B[b]["r"] if b in P6B else None,
            ln_r_P6C=new, r_P6C=best["r"] if best else None, L_P6C=best["L"] if best else None,
            r_over_rB_P6C=best["r_over_rB"] if best else None,
            ln_rB=lnB, Cstar=cs,
            ratio_HS=cs / invg, ratio_P6B=(cs / old if old else None), ratio_P6C=(cs / new if new else None),
            ratio_barrier=cs / lnB,
            reduction_vs_HS_P6B=(invg and old and (cs / invg) / (cs / old)),
            reduction_vs_HS_P6C=(new and (cs / invg) / (cs / new)),
            reduction_vs_HS_if_PASS=(cs / invg) / (cs / lnB),
            frac_of_barrier_P6C=(new / lnB if new else None),
            phi_P6C=((new - old) / (lnB - old) if (new and old) else None),
            class_bracket_ratio_P6C=(lnB / new if new else None),
            class_bracket_ratio_P6B=(lnB / old if old else None),
            E1_frac_of_barrier_by_L=e1))
        o = out[-1]
        o["printed"] = dict(
            inv_gamma_HS=down(o["inv_gamma_HS"]), ln_r_P6B=down(o["ln_r_P6B"]), ln_r_P6C=down(o["ln_r_P6C"]),
            ln_rB=up(o["ln_rB"]), Cstar=up(o["Cstar"]), ratio_HS=up(o["ratio_HS"], 2),
            ratio_P6B=up(o["ratio_P6B"], 2), ratio_P6C=up(o["ratio_P6C"], 2), ratio_barrier=down(o["ratio_barrier"], 2),
            reduction_vs_HS_P6B=down(o["reduction_vs_HS_P6B"], 2),
            reduction_vs_HS_P6C=down(o["reduction_vs_HS_P6C"], 2),
            reduction_vs_HS_if_PASS=up(o["reduction_vs_HS_if_PASS"], 2),
            frac_of_barrier_P6C=down(o["frac_of_barrier_P6C"]),
            class_bracket_ratio_P6C=up(o["class_bracket_ratio_P6C"]),
            class_bracket_ratio_P6B=up(o["class_bracket_ratio_P6B"]))
    (V4 / "p6c_tables.json").write_text(json.dumps(dict(script="code/p6c_tables.py", rows=out), indent=1),
                                       encoding="utf-8")
    f = lambda x, d=3: "—" if x is None else f"{x:.{d}f}"   # neutral values only (r/r_B, phi)
    md = ["| β | 1/γ_β (HS) | ln r_β (P6B) | **ln r (P6C)** | r/r_B | ln r_B | C*_β | C*/LB HS | C*/LB P6B | **C*/LB P6C** | "
          "C*/ln r_B (PASS ceiling) | reduction vs HS: P6B | **P6C** | if PASS | ln r_B/ln r (class bracket) | φ |",
          "|" + "---|" * 16]
    for r in out:
        p = r["printed"]
        md.append(f"| {r['beta']} | {p['inv_gamma_HS']} | {p['ln_r_P6B']} | **{p['ln_r_P6C']}** | "
                  f"{f(r['r_over_rB_P6C'])} | {p['ln_rB']} | {p['Cstar']} | {p['ratio_HS']} | "
                  f"{p['ratio_P6B']} | **{p['ratio_P6C']}** | {p['ratio_barrier']} | "
                  f"{p['reduction_vs_HS_P6B']}× | **{p['reduction_vs_HS_P6C']}×** | "
                  f"{p['reduction_vs_HS_if_PASS']}× | {p['class_bracket_ratio_P6C']} | {f(r['phi_P6C'], 2)} |")
    md.append("")
    md.append("Lower bounds (ln r, 1/γ_β, reduction factors, the class floor C*/ln r_B) rounded down; upper bounds (C*, ratios upper/lower, class bracket, best reduction a class policy could give) rounded "
              "up (theory/dround.py).")
    (V4 / "p6c_tables.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
