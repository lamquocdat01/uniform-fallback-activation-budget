# -*- coding: utf-8 -*-
"""p6c_e2.py -- P6C E2 (numeric plan fixed before the runs): choose rational parameters
(r, f, kappa, r_e) for Theorem P6C.1 from the float exploration E1 (results/v4/p6c_explore.json) and run the EXACT
certificate theory/p6c_cert.py:certify_hybrid. Parameter search is float (heuristic, untrusted); only the exact check
counts. Writes the chosen specs to results/v4/p6c_specs.json and certificates to results/v4/p6c_cert.json.

usage: python p6c_e2.py L [beta ...]   (L = number of cells; E1 must contain the row (beta, L))
"""
from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p6c_cert as PC                     # noqa: E402
import p6c_explore as PE                  # noqa: E402

TOPIC = Path(__file__).resolve().parents[1]
EXP = TOPIC / "results" / "v4" / "p6c_explore.json"
SPECS = TOPIC / "results" / "v4" / "p6c_specs.json"
CERT = TOPIC / "results" / "v4" / "p6c_cert.json"


def rat_f(f, L, den=2000):
    q = [Fr(int(round(v * den)), den) for v in f]
    q[-1] += L - sum(q)                       # exact normalisation sum f_i = L
    assert sum(q) == L and all(v >= 0 for v in q)
    return q


def exact_mu(beta, r, f, kappa):
    return PC.deep_check(beta, r, f, kappa)["mu"]


def pick_deep(beta, L, r_float):
    """float search for (f, kappa) at ratio r, then rationalise and check mu > 0 exactly; best kappa on a grid."""
    v, k, f = PE.best_kappa(beta, r_float, L)
    if v > 0:
        return None
    fr = rat_f(f, L)
    ff = np.array([float(x) for x in fr])
    B, R = Fr(beta).limit_denominator(1000), Fr(r_float).limit_denominator(4000)
    # kappa window where the float violation is negative; take the largest kappa with exact mu > 0 (junction-friendly)
    ks = np.linspace(max(1e-4, 0.5 * k), 1.5 * k, 61)
    vs = [PE.viol_f(beta, float(R), kk, ff) for kk in ks]
    good = [kk for kk, vv in zip(ks, vs) if vv < 0]
    if not good:
        return None
    best = None
    for kk in sorted(good, reverse=True)[:6] + [good[len(good) // 2]]:
        K = Fr(kk).limit_denominator(100000)
        mu = exact_mu(B, R, fr, K)
        if mu > 0 and (best is None or K > best[1]):
            best = (mu, K)
    if best is None:
        return None
    return dict(beta=B, r=R, f=fr, kappa=best[1], mu=best[0])


def junction_lhs(B, Re):
    return B * (1 + B) * (Re - 1) / (Re * Re)


def main():
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    betas = [float(b) for b in sys.argv[2:]] or [0.3, 0.4, 0.5, 0.6, 0.75]
    E = json.loads(EXP.read_text(encoding="utf-8"))
    S = json.loads(SPECS.read_text(encoding="utf-8")) if SPECS.exists() else dict(script="code/p6c_e2.py", specs=[])
    C = json.loads(CERT.read_text(encoding="utf-8")) if CERT.exists() else dict(script="code/p6c_cert.py", rows=[])
    import p6b_cert
    for beta in betas:
        t0 = time.time()
        row = [e for e in E["rows"] if abs(e["beta"] - beta) < 1e-9 and e["L"] == L and e["rmax_opt"]]
        if not row:
            print("no E1 row", beta, L)
            continue
        rmax = row[0]["rmax_opt"]
        PE.WARM[(beta, L)] = (row[0]["kappa"], np.array(row[0]["f"]))
        deep = None
        for back in (0.005, 0.008, 0.016, 0.03):    # rule fixed before the runs: r <= 0.995 r_max(L)
            deep = pick_deep(beta, L, rmax * (1 - back))
            if deep:
                deep["backoff"] = back
                break
        if not deep:
            print("deep part did not close", beta, L)
            continue
        B, R, K = deep["beta"], deep["r"], deep["kappa"]
        rA = math.sqrt((1 + beta) / (1 - beta))
        # shallow ratio r_e: largest candidate (in r_A units) meeting the junction and whose P6B certificate closes
        res = None
        for th in (0.99, 0.98, 0.96, 0.94, 0.92, 0.9, 0.87, 0.84, 0.8, 0.76, 0.72, 0.68, 0.64, 0.6, 0.55, 0.5):
            Re = Fr(1 + th * (rA - 1)).limit_denominator(200)
            if Re <= 1 or junction_lhs(B, Re) > K * (R - 1):
                continue
            sh = p6b_cert.certify(B, Re, K=17, I_max=1000, exact=True)
            if not sh.get("closed"):
                continue
            res = PC.certify_hybrid(B, R, deep["f"], K, Re, shallow=sh)
            if res["closed"]:
                break
        if res is None:
            print("no r_e candidate", beta, L)
            continue
        label = f"beta={B} L={L}"
        res["label"] = label
        res["backoff"] = deep["backoff"]
        res["rmax_float_E1"] = rmax
        res["sec_total"] = round(time.time() - t0, 1)
        spec = dict(label=label, beta=str(B), r=str(R), f=[str(v) for v in deep["f"]], kappa=str(K), r_e=res["r_e"])
        S["specs"] = [s for s in S["specs"] if s["label"] != label] + [spec]
        C["rows"] = [e for e in C["rows"] if e.get("label") != label] + [res]
        SPECS.write_text(json.dumps(S, indent=1), encoding="utf-8")
        CERT.write_text(json.dumps(C, indent=1), encoding="utf-8")
        print({k: v for k, v in res.items() if k not in ("argmax", "f")}, flush=True)


if __name__ == "__main__":
    main()
