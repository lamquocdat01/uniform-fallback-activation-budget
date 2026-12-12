# -*- coding: utf-8 -*-
"""p6i_one_cert.py -- exact U(w) of a stored one-probe cell policy by implementation (I) (p6i_one_enum) and,
optionally, (II) the checker's C1 via p6i_pc_shim (logic unchanged).  No float in the decision path.
Usage: python p6i_one_cert.py <json file> <key> <name> [--II] [--lo L]
(--lo: split of the 2^B vertex scan into 2^(B-L) rows x 2^L low subsets, passed to both (I) and (II);
 default 14. 11-12-2026: L = 17 at B = 45 because the per-row minimum array 2^(B-L) int64 is 17 GB at L = 14.)
"""
import json, os, sys, time
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p6i_one_enum as O

OUT = os.path.join(HERE, "p6i_one_cert.json")


def log(s):
    print(time.strftime("%d-%m %H:%M:%S"), s, flush=True)


def load(path, key):
    r = json.load(open(path))[key]
    B = r["B"]; mu = Fr(r["mu"]); SC = r["scale"]
    W = [[0] * B for _ in range(B)]; it = iter(r["W_int_upper_rowmajor"])
    for b in range(B):
        for b2 in range(b + 1, B):
            W[b][b2] = int(next(it))
    return B, mu, SC, W


def run(path, key, name, use_II=False, lo=None):
    B, mu, SC, W = load(path, key)
    u = mu / B; assert u.numerator == 1; q = u.denominator; beta = 1 / (1 + mu)
    F = sum(max(Fr(max(W[b]), SC), u * Fr(sum(W[b]), SC)) for b in range(B))
    res = {"source": os.path.basename(path), "key": key, "B": B, "mu": str(mu), "q": q, "SC": SC,
           "sum_f": str(F), "feasible": F <= 1, "LO": lo or min(14, B // 2)}
    t0 = time.time()
    best, rI = O.OneEnum(W, q, SC, lo).certify(log=log)
    U = beta - best / (q * q * SC)
    res["I"] = rI; res["U_exact"] = str(U); res["U"] = float(U); res["secs_I"] = round(time.time() - t0, 1)
    agree = None
    if use_II:
        import p6i_pc_shim as S
        t1 = time.time()
        Pmin, Pv, r2 = S.pc.run_one_probe(W, SC, q, lo)
        UII = beta - Pmin
        agree = (r2["vmin"] == rI["vmin"] and r2["n_near"] == rI["n_near"] and UII == U)
        res["II"] = {"vmin": r2["vmin"], "n_near": r2["n_near"], "U_exact": str(UII), "argmin": r2["argmin"],
                     "secs": round(time.time() - t1, 1)}
        log("II: vmin=%d near=%d U=%.10f agree=%s (%.0fs)" % (r2["vmin"], r2["n_near"], float(UII), agree, time.time() - t1))
    res["agree_I_II"] = agree
    log("RESULT %s %s" % (name, json.dumps(res)))  # 11-12: record before writing (file-lock safety; no logic change)
    for k in range(60):
        try:
            data = json.load(open(OUT)) if os.path.exists(OUT) else {}
            data[name] = res
            with open(OUT + ".tmp", "w") as fh:
                json.dump(data, fh, indent=1)
            os.replace(OUT + ".tmp", OUT)
            break
        except OSError as e:
            log("write retry %d: %s" % (k, e)); time.sleep(10)
    log("%s: U=%s=%.10f feasible=%s" % (name, U, float(U), res["feasible"]))
    return U, res


if __name__ == "__main__":
    a = sys.argv[1:]
    lo = int(a[a.index("--lo") + 1]) if "--lo" in a else None
    run(os.path.join(HERE, a[0]), a[1], a[2], use_II="--II" in a, lo=lo)
