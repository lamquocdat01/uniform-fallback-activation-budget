# -*- coding: utf-8 -*-
"""p16_summary.py -- P16 tables from the certificate JSONs (no new computation of bounds).
L_UF(beta) = max(closed form of Cor. barrier (paper v6, proved), best mixture certificate with (I) = (II));
U_NA(beta) = min(p16 NA certificates with (I) = (II) and feasible, v6 certified values at 1/2 (B = 36), 2/5 (B = 45)).
Point PASS: U_NA <= 0.98 * L_UF.  Output: p16_summary.json and a markdown table on stdout.
"""
import json, os, math
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
GRID = ["1/4", "3/10", "1/3", "2/5", "9/20", "1/2", "11/20", "3/5", "2/3", "7/10"]
EXTRA = ["2/11", "5/23", "5/7", "8/11", "3/4"]
V6 = {"1/2": ("v6 B36", Fr(3616441, 72000000)), "2/5": ("v6 B45", Fr(28675466741813, 374235120000000))}


def fl5(x):   # round DOWN to 5 decimals (lower bounds)
    return "%.5f" % (math.floor(Fr(x) * 10**5) / 10**5)


def ce5(x):   # round UP to 5 decimals (upper bounds)
    return "%.5f" % (math.ceil(Fr(x) * 10**5) / 10**5)


def closed_form(b):
    mu = (1 - b) / b
    e = min((1 + b) / 2, b / (1 - b))
    return mu * (e - b) * (1 - e) if e > b else Fr(0)


def main():
    uf = json.load(open(os.path.join(HERE, "p16_uf_cert.json")))
    ufc = json.load(open(os.path.join(HERE, "p16_uf_check.json")))
    na = json.load(open(os.path.join(HERE, "p16_na_cert.json")))
    rows = []
    for bs in GRID + EXTRA:
        b = Fr(bs); mu = (1 - b) / b
        cands = [("Cor.barrier", closed_form(b))]
        for k, r in uf.items():
            if Fr(r["beta"]) == b and k in ufc and ufc[k]["agrees_with_I"] and ufc[k]["C_holds_exact"]:
                cands.append(("mix B%d" % r["B"], Fr(r["L_exact"])))
        Lsrc, L = max(cands, key=lambda z: z[1])
        ucands = [("NA B%d" % r["B"], Fr(r["U_exact"]) if "U_exact" in r else Fr(r["U_frac"]))
                  for k, r in na.items() if Fr(r["mu"]) == mu and r.get("feasible") and r.get("agree_I_II")]
        if bs in V6:
            ucands.append(V6[bs])
        if not ucands:
            continue
        Usrc, U = min(ucands, key=lambda z: z[1])
        ratio = U / L if L > 0 else None
        rows.append(dict(beta=bs, L_UF=float(L), L_src=Lsrc, L_exact=str(L), U_NA=float(U), U_src=Usrc, U_exact=str(U),
                         ratio=float(ratio) if ratio is not None else None,
                         separated=bool(ratio is not None and ratio < 1),
                         pass98=bool(ratio is not None and ratio <= Fr(98, 100)), factor=float(L / U), grid=bs in GRID))
    json.dump(rows, open(os.path.join(HERE, "p16_summary.json"), "w"), indent=1)
    print("| beta | L_UF (down, source) | U_NA (up, source) | U/L (up) | L/U (down) | <= 0.98 |")
    print("|---|---|---|---|---|---|")
    for r in rows:
        print("| %s%s | %s (%s) | %s (%s) | %s | %s | %s |" % (
            r["beta"], "" if r["grid"] else " *", fl5(r["L_exact"]), r["L_src"], ce5(r["U_exact"]), r["U_src"],
            "%.3f" % (math.ceil(Fr(r["U_exact"]) / Fr(r["L_exact"]) * 1000) / 1000),
            "%.2f" % (math.floor(Fr(r["L_exact"]) / Fr(r["U_exact"]) * 100) / 100),
            "pass" if r["pass98"] else ("separated, < 1" if r["separated"] else "no")))
    print("grid PASS: %d/10" % sum(r["pass98"] for r in rows if r["grid"]))


if __name__ == "__main__":
    main()
