# -*- coding: utf-8 -*-
"""p17_regen_m4.py -- regenerate the three subinterval records of chain 1/3..3/5 that were produced before the
theta-cap fix of the monotonicity lemma (NA side) (records produced before the cap theta <= 1/u_min - |T| was added).  Re-runs implementation (I) with the stored parameters,
overwrites the record in p16_interval.json (old record kept under key '<key>|legacy_theta01'), updates the Delta of the
chain entry in p16_v3_scan.json; implementation (II) is then run separately on the same keys."""
import json, os, sys
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from p16_interval import run

KEYS = ["1/3..103/300|B18_mu2|1/3|B18", "103/300..209/600|", "5/14..257/700|"]
ivp = os.path.join(HERE, "p16_interval.json"); scp = os.path.join(HERE, "p16_v3_scan.json")
iv = json.load(open(ivp)); sc = json.load(open(scp))
done = []
for pre in KEYS:
    ks = [k for k in iv if k.startswith(pre if pre.endswith("|") is False else pre) and "legacy" not in k and k.count("|") == 3]
    assert len(ks) == 1, (pre, ks)
    k = ks[0]; r = iv[k]
    new = run(Fr(r["b_lo"]), Fr(r["b_hi"]), os.path.join(HERE, "p16_na_upper.json"), r["na"], r["uf"], quiet=False,
              open_hi=bool(r.get("open_hi", False)), kappa=Fr(r.get("kappa", "1")))
    assert new["ok"] and Fr(new["Delta"]) <= Fr(r["Delta"])
    iv[k + "|legacy_theta01"] = r; iv[k] = new; done.append(k)
    for c in sc["1/3..3/5|B18"]["chain"]:
        if c["b_lo"] == r["b_lo"] and c["b_hi"] == r["b_hi"] and c["na"] == r["na"]:
            c["Delta_legacy_theta01"] = c["Delta"]; c["Delta"] = new["Delta_f"]
    print(k, r["Delta_f"], "->", new["Delta_f"], flush=True)
for p, d in ((ivp, iv), (scp, sc)):
    with open(p + ".tmp", "w") as fh:
        json.dump(d, fh, indent=1)
    os.replace(p + ".tmp", p)
print("KEYS", json.dumps(done))
