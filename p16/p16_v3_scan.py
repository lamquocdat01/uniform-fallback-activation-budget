# -*- coding: utf-8 -*-
"""p16_v3_scan.py -- P16 task 3 driver: cover [start, stop] by consecutive subintervals [b_i, b_{i+1}], each checked by
p16_interval.run (subinterval certificate).  NA policy: the stored policy of the largest grid point <= b_i (feasible for beta >= its
own beta).  UF mixture: a fresh LP at b_i (B_UF cells), certified by p16_uf_lower.certify and stored in p16_uf_cert.json
(checked later by p16_uf_check.py, implementation II).  Step: try delta, halve on failure down to dmin.
Subinterval end points never cross the next policy point (where floor(1/u) jumps).
Usage: python p16_v3_scan.py <start> <stop> <B_UF> <na_spec> [<na_spec> ...]   na_spec = beta:key  (e.g. 1/3:B18_mu2)
Output: p16_v3_scan.json (chain), p16_interval.json (each check)
"""
import json, os, sys, time, math
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p16_uf_lower as U
import p16_interval as I

OUT = os.path.join(HERE, "p16_v3_scan.json")
NA_JSON = os.path.join(HERE, "p16_na_upper.json")


def uf_cert_at(beta, B):
    R = int(os.environ.get("P16_RUNS", "0"))      # restricted LP columns (<= R zero runs), as in p16_uf_lower
    key = "%s|B%d" % (beta, B) + ("" if R == 0 else "r%d" % R)
    data = json.load(open(U.OUT)) if os.path.exists(U.OUT) else {}
    if key in data:
        return key
    mu = (1 - beta) / beta
    Kmax = min(B, int(math.floor(B / mu)))
    masks = U.patterns(B, Kmax) if R == 0 else U.patterns_runs(B, Kmax, R)
    z, nu = U.lp_mixture(float(beta), B, masks)
    r = U.certify(beta, B, U.rationalise(nu, masks))
    r["LP_float"] = z; r["lp_columns"] = "all" if R == 0 else "zero-runs<=%d" % R
    data = json.load(open(U.OUT)) if os.path.exists(U.OUT) else {}
    data[key] = r
    with open(U.OUT + ".tmp", "w") as fh:
        json.dump(data, fh, indent=1)
    os.replace(U.OUT + ".tmp", U.OUT)
    return key


def main():
    start, stop = Fr(sys.argv[1]), Fr(sys.argv[2]); BUF = int(sys.argv[3])
    kappa = Fr(os.environ.get("P16_KAPPA", "1"))      # factor version (factor version): certify U < L/kappa
    nas = sorted((Fr(s.split(":")[0]), s.split(":")[1]) for s in sys.argv[4:])
    chain = []; b = start; d = Fr(1, 100); dmin = Fr(1, 2000)
    t0 = time.time()
    while b < stop:
        cand = [k for g, k in nas if g <= b]
        if not cand:
            print("no NA policy <= %s" % b); break
        na_key = cand[-1]
        ufk = uf_cert_at(b, BUF)
        ok = False
        while d >= dmin:
            nxt = [g for g, _ in nas if g > b]
            hi = min([stop, b + d] + nxt[:1])        # never cross the next policy point (new vertices appear there)
            oh = bool(nxt) and hi == nxt[0]
            r = I.run(b, hi, NA_JSON, na_key, ufk, quiet=True, open_hi=oh, kappa=kappa)
            if r["ok"]:
                ok = True; break
            d /= 2
        if not ok:
            print("FAIL at %s (%.4f): smallest step %s does not close" % (b, float(b), d * 2), flush=True)
            chain.append({"b_lo": str(b), "fail": True})
            break
        data = json.load(open(I.OUT)) if os.path.exists(I.OUT) else {}
        data["%s..%s|%s|%s" % (b, hi, na_key, ufk) + ("" if kappa == 1 else "|k%s" % kappa)] = r
        with open(I.OUT + ".tmp", "w") as fh:
            json.dump(data, fh, indent=1)
        os.replace(I.OUT + ".tmp", I.OUT)
        chain.append({"b_lo": str(b), "b_hi": str(hi), "open_hi": r["open_hi"], "na": na_key, "uf": ufk, "Delta": r["Delta_f"]})
        print("  [%.4f, %.4f] na=%s uf=%s Delta=%.5f (%.0fs)" % (b, hi, na_key, ufk, r["Delta_f"], time.time() - t0), flush=True)
        b = hi; d = min(Fr(1, 50), d * 2)
        part = json.load(open(OUT)) if os.path.exists(OUT) else {}          # checkpoint after every step
        part["%s..%s|B%d" % (start, stop, BUF) + ("" if kappa == 1 else "|k%s" % kappa) + "|partial"] = {
            "chain": chain, "reached": str(b), "reached_f": float(b), "secs": round(time.time() - t0, 1)}
        with open(OUT + ".tmp", "w") as fh:
            json.dump(part, fh, indent=1)
        os.replace(OUT + ".tmp", OUT)
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    res["%s..%s|B%d" % (start, stop, BUF) + ("" if kappa == 1 else "|k%s" % kappa)] = {"chain": chain, "reached": str(b), "reached_f": float(b),
                                               "secs": round(time.time() - t0, 1)}
    json.dump(res, open(OUT, "w"), indent=1)
    print("reached %s (%.4f)" % (b, float(b)))


if __name__ == "__main__":
    main()
