# -*- coding: utf-8 -*-
"""p6i_s4_cert.py -- R1 verdict for a stored two-probe (K) policy (P6I).

Path (no float): (8.1)+(K) in Python ints by two codes (p6i_s4_enum.feasible; checker's two_probe_feasible);
implementation (I) p6i_s4_enum.Enum.certify (exact vertices + exact 128-bit edge test + Fraction finish + witness
re-evaluated from (8.2)); implementation (II) the checker's C2 via p6i_pc_shim (unchanged logic).  Agreement required on
vmin, number of near vertices and the final minimum (Fraction).  PASS iff U_2 < 1/54 (Fraction) and agreement.
Usage: python p6i_s4_cert.py <json file> <key> <name> [--no-II]
"""
import json, os, sys, time
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p6i_s4_enum as E

OUT = os.path.join(HERE, "p6i_s4_cert.json")


def log(s):
    print(time.strftime("%H:%M:%S"), s, flush=True)


def load(path, key):
    rr = json.load(open(path))[key]
    B, K, SC, k = rr["B"], rr["K"], rr["SC"], [int(v) for v in rr["k"]]
    W = [[int(v) for v in row] for row in rr["W"]]; Y = [[int(v) for v in row] for row in rr["Y"]]
    F = [int(v) for v in rr["F"]]
    Z = {tuple(int(t) for t in s.split(",")): int(v) for s, v in rr["Z"].items() if int(v) != 0}
    return B, K, SC, k, W, Z, Y, F


def run(path, key, name, use_II=True):
    B, K, SC, k, W, Z, Y, F = load(path, key)
    bad = E.feasible(B, K, SC, k, W, Z, Y, F)
    res = {"source": os.path.basename(path), "key": key, "B": B, "K": K, "SC": SC, "k": k,
           "feasible_I": not bad, "violations_I": [str(b) for b in bad[:10]]}
    t0 = time.time()
    rI = E.Enum(B, K, SC, k, W, Z).certify(log=log)
    res["I"] = rI; res["secs_I"] = round(time.time() - t0, 1)
    UI = Fr(rI["U2_exact"])
    agree = None
    if use_II:
        import p6i_pc_shim as S
        bad2 = S.pc.two_probe_feasible(B, K, SC, k, W, Z, Y, F)
        t1 = time.time()
        Pmin, Pv, r2 = S.pc.run_two_probe(B, K, SC, k, W, Z, L=min(B, 20))
        UII = Fr(1, 2) - Pmin
        res["feasible_II"] = not bad2
        res["II"] = {"vmin": r2["vmin"], "n_near": r2["n_near"], "U2_exact": str(UII), "argmin": r2["argmin"],
                     "secs": round(time.time() - t1, 1)}
        agree = (r2["vmin"] == rI["vmin"] and r2["n_near"] == rI["n_near"] and UII == UI)
        log("II: vmin=%d near=%d U2=%.10f  agree=%s (%.0fs)" % (r2["vmin"], r2["n_near"], float(UII), agree, time.time() - t1))
    res["agree_I_II"] = agree
    res["U2_exact"] = str(UI); res["U2"] = float(UI); res["threshold"] = "1/54"
    res["PASS"] = bool(UI < Fr(1, 54) and not bad and agree is True and res.get("feasible_II", False))
    data = json.load(open(OUT)) if os.path.exists(OUT) else {}
    data[name] = res
    json.dump(data, open(OUT, "w"), indent=1)
    log("%s: U2=%s=%.10f  1/54=%.10f  PASS %s" % (name, UI, float(UI), 1 / 54, res["PASS"]))
    return res


if __name__ == "__main__":
    a = sys.argv[1:]
    run(os.path.join(HERE, a[0]), a[1], a[2], use_II="--no-II" not in a)
