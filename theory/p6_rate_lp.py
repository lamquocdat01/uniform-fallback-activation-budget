# -*- coding: utf-8 -*-
"""p6_rate_lp.py -- P6A, step 1 (02-12-2026): exact beta - rho_last(N,m,x) through the collapsed game.

Stage A  exact LP (collapsed game, HiGHS IPM) on the grid beta in {0.3,0.4,0.5,0.6,0.75}, x = 1..12, n <= NMAX;
         K1 cross-check vs the full history-tree LP of p5_checks.py (N <= 7);
         K2 exact rational certificate (lo = hi) for n <= 6.
Output:  results/v4/p6_rate_lp.json (written after every cell).
Usage:   python theory/p6_rate_lp.py [NMAX]
"""
from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import psutil

sys.path.insert(0, str(Path(__file__).resolve().parent))
from p6_core import CollapsedLP, certify  # noqa: E402

TOPIC = Path(__file__).resolve().parents[1]
OUT = TOPIC / "results" / "v4" / "p6_rate_lp.json"
BETAS = [(3, 10), (2, 5), (1, 2), (3, 5), (3, 4)]          # beta = p/q exactly
XS = list(range(1, 13))
NCERT = 6


def ram_ok():
    return psutil.virtual_memory().available / 1e9 >= 6.0


def dump(R):
    OUT.parent.mkdir(parents=True, exist_ok=True)
    txt = json.dumps(R, indent=1)
    for k in range(20):                      # a file-sync client may lock the file for a moment
        try:
            tmp = OUT.with_suffix(".tmp")
            tmp.write_text(txt, encoding="utf-8")
            tmp.replace(OUT)
            return
        except PermissionError:
            time.sleep(0.5 + 0.5 * k)
    OUT.write_text(txt, encoding="utf-8")


def k1_crosscheck(R):
    from p5_checks import AdaptiveLP
    worst, cells = 0.0, 0
    for N in range(3, 8):
        for m in range(1, N):
            full, col = AdaptiveLP(N, m), CollapsedLP(N - m, m)
            last = tuple(range(N - m + 1, N + 1))
            for x in (0.0, 0.5, 1.0, 1.5, 2.0):
                a, b = full.solve(last, x)[0], col.solve(x)[0]
                worst = max(worst, abs(a - b)); cells += 1
    R["K1"] = dict(cells=cells, max_abs_diff=worst, ok=worst <= 1e-9)
    dump(R)


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    R = dict(script="code/p6_rate_lp.py", started=time.strftime("%Y-%m-%dT%H:%M:%S"), nmax=nmax, cells=[])
    t0 = time.time()
    k1_crosscheck(R)
    plan = []
    for p, q in BETAS:
        k = 1
        while True:
            m, N = p * k, q * k
            n = N - m
            if n > nmax:
                break
            plan.append((p, q, m, N, n))
            k += 1
    plan.sort(key=lambda r: (r[4], r[2]))
    R["plan"] = [dict(beta=f"{p}/{q}", m=m, N=N, n=n) for p, q, m, N, n in plan]
    for p, q, m, N, n in plan:
        if not ram_ok():
            R["stopped"] = f"RAM < 6 GB before n={n} m={m}"; dump(R); return
        beta = Fr(p, q)
        xs = [x for x in XS if x < (1 - beta) * m]
        tb = time.time()
        lp = CollapsedLP(n, m)
        lp.build_rows()
        for x in xs:
            ts = time.time()
            if n <= NCERT:
                c = certify(n, m, x, lp)
                rho = c["lp"]
                cell = dict(lo=str(c["lo"]), hi=str(c["hi"]), exact=c["lo"] == c["hi"],
                            gap_exact=str(beta - c["lo"]) if c["lo"] == c["hi"] else None)
            else:
                rho = lp.solve(float(x))[0]
                cell = {}
            cell.update(beta=float(beta), beta_frac=f"{p}/{q}", m=m, N=N, n=n, x=x, rho=rho,
                        gap=float(beta) - rho, sec=round(time.time() - ts, 2))
            R["cells"].append(cell)
            print(f"beta={p}/{q} m={m} n={n} x={x} gap={cell['gap']:.10f} ({cell['sec']}s)", flush=True)
            dump(R)
        for x in XS:
            if x >= (1 - beta) * m:
                R["cells"].append(dict(beta=float(beta), beta_frac=f"{p}/{q}", m=m, N=N, n=n, x=x, rho=float(beta),
                                       gap=0.0, by="Prop zerogap (x >= (1-beta)m)"))
        del lp
        R["elapsed_sec"] = round(time.time() - t0, 1)
        dump(R)
        if time.time() - tb > 3600:
            R["stopped"] = f"block n={n} took > 1 h; larger n skipped"; dump(R); return
    R["finished"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    dump(R)


if __name__ == "__main__":
    main()
