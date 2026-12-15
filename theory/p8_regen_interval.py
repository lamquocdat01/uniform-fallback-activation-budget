# -*- coding: utf-8 -*-
"""p8_regen_interval.py -- P8 (03-12-2026), after the independent proof check: regenerate results/v4/p6c_interval.json by ONE clean
sequence of runs of the final theory/p6c_interval.py (no hand edits), compare with the previous (hand-edited) file and
write the two coverage tables with directed rounding (lower bounds rounded down, theory/dround.py).

Steps (sequential, one heavy process at a time):
  0. move results/v4/p6c_interval.json -> results/v4/p6c_interval_pre_p8.json (kept for the comparison; never edited)
  1. python theory/p6c_interval.py check
  2. python theory/p6c_interval.py cover2 3/10 3/4 1/100
  3. python theory/p6c_interval.py cover2 3/4 9/10 1/100
  4. python theory/p6c_interval.py hybrid 3/10 3/4 1/40 6
Then: results/v4/p8_interval_compare.json, results/v4/p6c_interval_table.md, results/v4/p6c_interval_hybrid_table.md.
Logs: results/v4/p8_regen_interval_run.log.
Usage: python theory/p8_regen_interval.py [run|compare]   (compare = only steps after the runs)
"""
from __future__ import annotations

import json
import math
import subprocess
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOPIC = HERE.parent
V4 = TOPIC / "results" / "v4"
NEW = V4 / "p6c_interval.json"
OLD = V4 / "p6c_interval_pre_p8.json"
LOG = V4 / "p8_regen_interval_run.log"
sys.path.insert(0, str(HERE))
from dround import down, up  # noqa: E402

STEPS = [["check"], ["cover2", "3/10", "3/4", "1/100"], ["cover2", "3/4", "9/10", "1/100"],
         ["hybrid", "3/10", "3/4", "1/40", "6"]]


def run():
    if NEW.exists() and not OLD.exists():
        NEW.rename(OLD)
    elif NEW.exists():
        NEW.unlink()                 # a previous regeneration attempt; the pre-P8 file is already saved
    with LOG.open("w", encoding="utf-8") as lg:
        for st in STEPS:
            t0 = time.time()
            lg.write(f"=== python theory/p6c_interval.py {' '.join(st)}  ({time.strftime('%H:%M:%S')})\n")
            lg.flush()
            p = subprocess.run([sys.executable, str(HERE / "p6c_interval.py"), *st], cwd=str(TOPIC),
                               stdout=lg, stderr=subprocess.STDOUT, env=dict(__import__("os").environ,
                                                                             PYTHONIOENCODING="utf-8"))
            lg.write(f"=== exit {p.returncode}, {time.time() - t0:.1f} s\n")
            lg.flush()
            if p.returncode != 0:
                raise SystemExit(f"step {st} failed")


def leaves(entry):
    return [r for r in entry["rows"] if not r.get("split")]


def key(r):
    return (r["b0"], r["b1"])


def compare():
    old, new = json.loads(OLD.read_text(encoding="utf-8")), json.loads(NEW.read_text(encoding="utf-8"))
    out = dict(script="code/p8_regen_interval.py", old_file=OLD.name, new_file=NEW.name,
               old_top_keys=sorted(old.keys()), new_top_keys=sorted(new.keys()))
    # check mode
    out["check"] = dict(old=[(c["beta"], c.get("closed"), c.get("I")) for c in old.get("check", [])],
                        new=[(c["beta"], c.get("closed"), c.get("I")) for c in new.get("check", [])])
    out["check"]["same"] = out["check"]["old"] == out["check"]["new"]
    # cover2
    oc = {(c["b_lo"], c["b_hi"]): c for c in old.get("cover2", [])}
    nc = {(c["b_lo"], c["b_hi"]): c for c in new.get("cover2", [])}
    out["cover2_bands_old"], out["cover2_bands_new"] = sorted(oc), sorted(nc)
    diffs, n = [], 0
    for band in nc:
        nl = {key(r): r for r in leaves(nc[band])}
        ol = {key(r): r for r in leaves(oc[band])} if band in oc else {}
        for k, r in nl.items():
            n += 1
            o = ol.get(k)
            fields = ("closed", "r", "theta", "I")
            if o is None or any(o.get(f) != r.get(f) for f in fields) or abs(o.get("kappa_I", 0) - r.get("kappa_I", 0)) > 1e-15:
                diffs.append(dict(band=band, interval=k, old={f: (o or {}).get(f) for f in fields},
                                  new={f: r.get(f) for f in fields}))
        for k in ol:
            if k not in nl:
                diffs.append(dict(band=band, interval=k, old="present", new="absent"))
    out["cover2_leaves_compared"], out["cover2_diffs"] = n, diffs
    # hybrid
    oh, nh = old.get("hybrid", {}), new.get("hybrid", {})
    ol = {key(r): r for r in leaves(oh)} if oh else {}
    hd, m = [], 0
    for r in leaves(nh):
        m += 1
        o = ol.get(key(r))
        fields = ("closed", "r", "f", "kappa", "r_e", "I_e", "i_J")
        if o is None or any(o.get(f) != r.get(f) for f in fields) or abs(o.get("mu_int", 0) - r.get("mu_int", 0)) > 1e-15:
            hd.append(dict(interval=key(r), old={f: (o or {}).get(f) for f in fields}, new={f: r.get(f) for f in fields}))
    out["hybrid_leaves_compared"], out["hybrid_diffs"] = m, hd
    out["identical_results"] = out["check"]["same"] and not diffs and not hd and set(oc) == set(nc)
    out["new_runs"] = new.get("runs")
    # summary of the bounds on the whole intervals (at b1), directed rounding
    allc = [r for c in nc.values() for r in leaves(c) if r["closed"]]
    out["n_uniform_closed"], out["n_uniform"] = len(allc), sum(len(leaves(c)) for c in nc.values())
    out["min_lnr_over_lnrA_b1"] = min(r["exp_over_lnrA_b1"] for r in allc)
    hy = [r for r in leaves(nh) if r["closed"]]
    out["n_hybrid_closed"], out["n_hybrid"] = len(hy), len(leaves(nh))
    out["min_hybrid_lnr_over_lnrB_b1"] = min(r["frac_of_barrier_b1"] for r in hy)
    subbands = [(Fr(3, 10), Fr(35, 100)), (Fr(35, 100), Fr(42, 100)), (Fr(42, 100), Fr(46, 100)), (Fr(46, 100), Fr(9, 10)),
                (Fr(3, 10), Fr(3, 4)), (Fr(3, 4), Fr(9, 10))]
    out["subband_min_lnr_over_lnrA_b1"] = {
        f"[{a},{b}]": min(r["exp_over_lnrA_b1"] for r in allc if Fr(r["b0"]) >= a and Fr(r["b1"]) <= b)
        for a, b in subbands}
    out["printed"] = dict(min_lnr_over_lnrA_b1=down(out["min_lnr_over_lnrA_b1"]),
                          min_hybrid_lnr_over_lnrB_b1=down(out["min_hybrid_lnr_over_lnrB_b1"]),
                          subbands={k: down(v) for k, v in out["subband_min_lnr_over_lnrA_b1"].items()})
    (V4 / "p8_interval_compare.json").write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")
    tables(nc, nh, allc)
    print(json.dumps({k: v for k, v in out.items() if k not in ("cover2_diffs", "hybrid_diffs", "new_runs")},
                     indent=1, default=str))
    print("cover2 diffs", len(diffs), "hybrid diffs", len(hd))


def tables(nc, nh, allc):
    md = ["# P6C — Theorem P6C.5 (uniform SS(r), on intervals of β), regenerated cleanly by `theory/p8_regen_interval.py` (P8)", "",
          "The bound valid on the **whole** interval [β₀, β₁] is the one at the end β₁; every lower bound is rounded down.", "",
          "| [β₀, β₁] | r | θ | I | ln r | ln r / ln r_A(β₁) | ln r / ln(1/(1−β₁)) |", "|---|---|---|---|---|---|---|"]
    for band in sorted(nc, key=lambda b: Fr(b[0])):
        for r in leaves(nc[band]):
            if r["closed"]:
                md.append(f"| [{r['b0']}, {r['b1']}] | {r['r']} | {r['theta']} | {r['I']} | {down(r['exponent'], 5)} | "
                          f"{down(r['exp_over_lnrA_b1'], 4)} | {down(r['exp_over_lnrB_b1'], 4)} |")
            else:
                md.append(f"| [{r['b0']}, {r['b1']}] | — | — | — | not closed | — | — |")
    (V4 / "p6c_interval_table.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    md = ["# P6C — Corollary P6C.8 (hybrid policy on intervals of β, L = 6), regenerated cleanly by `theory/p8_regen_interval.py`", "",
          "Every lower bound is rounded down. Last column: ln r divided by the largest uniform bound of Theorem P6C.5 over the "
          "uniform intervals that overlap [β₀, β₁] (a lower bound on the improvement factor).", "",
          "| [β₀, β₁] | r | r_e | I_e | i_J | μ_int | ln r | ln r / ln(1/(1−β₁)) | ln r / bound of P6C.5 |",
          "|---|---|---|---|---|---|---|---|---|"]
    for r in leaves(nh):
        if not r["closed"]:
            md.append(f"| [{r['b0']}, {r['b1']}] | not closed | | | | | | | |")
            continue
        b0, b1 = Fr(r["b0"]), Fr(r["b1"])
        ov = [u["exponent"] for u in allc if Fr(u["b0"]) < b1 and Fr(u["b1"]) > b0]
        md.append(f"| [{r['b0']}, {r['b1']}] | {r['r']} | {r['r_e']} | {r['I_e']} | {r['i_J']} | {r['mu_int']:.2e} | "
                  f"{down(r['exponent'], 5)} | {down(r['frac_of_barrier_b1'], 4)} | {down(r['exponent'] / max(ov))} |")
    (V4 / "p6c_interval_hybrid_table.md").write_text("\n".join(md) + "\n", encoding="utf-8")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "run"
    if mode == "run":
        run()
    compare()
