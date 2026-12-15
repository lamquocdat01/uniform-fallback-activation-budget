# -*- coding: utf-8 -*-
"""p8_run_checks.py -- P8 (03-12-2026): run the machine checks one after the other (one heavy process at a time),
each with its own log, and summarise all_pass / all_ok in results/v4/p8_checks_summary.json.
Usage: python theory/p8_run_checks.py [names...]   (default: all)
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOPIC = HERE.parent
V4 = TOPIC / "results" / "v4"
# working folder: code\ and P6\; repository: theory/ and p6/ (the scripts sit next to this file either way)
P6 = next((d for d in (TOPIC / "P6", TOPIC / "p6") if d.is_dir()), TOPIC / "p6")
JOBS = {
    "p6c_checks": ([str(HERE / "p6c_checks.py")], V4 / "p6c_checks.json", "all_pass", V4 / "p6c_checks_run.log"),
    "p6b_checks": ([str(HERE / "p6b_checks.py")], V4 / "p6b_checks.json", "all_pass", V4 / "p6b_checks_run.log"),
    "p6_checks": ([str(HERE / "p6_checks.py")], V4 / "p6_checks.json", "all_pass", V4 / "p6_checks_run.log"),
    "p6d_checks": ([str(HERE / "p6d_checks.py")], V4 / "p6d_checks.json", "all_pass", V4 / "p6d_checks_run.log"),
    "pc_independent_P6C": ([str(P6 / "pc_independent_P6C.py")], P6 / "pc_independent_P6C.json", "all_ok",
                           V4 / "p8_pc_independent_P6C_run.log"),
    "pc_independent_P6B": ([str(P6 / "pc_independent_P6B.py")], P6 / "pc_independent_P6B.json", "all_ok",
                           V4 / "p8_pc_independent_P6B_run.log"),
}


def main():
    names = sys.argv[1:] or list(JOBS)
    summ_p = V4 / "p8_checks_summary.json"
    summ = json.loads(summ_p.read_text(encoding="utf-8")) if summ_p.exists() else {}
    for nm in names:
        args, res, key, log = JOBS[nm]
        t0 = time.time()
        with log.open("w", encoding="utf-8") as lg:
            p = subprocess.run([sys.executable, *args], cwd=str(TOPIC), stdout=lg, stderr=subprocess.STDOUT,
                               env=dict(os.environ, PYTHONIOENCODING="utf-8"))
        ok = None
        try:
            ok = json.loads(res.read_text(encoding="utf-8")).get(key)
        except Exception as e:                       # noqa: BLE001
            ok = f"unreadable: {e}"
        summ[nm] = dict(exit=p.returncode, **{key: ok}, sec=round(time.time() - t0, 1), log=str(log.relative_to(TOPIC)),
                        finished=time.strftime("%Y-%m-%dT%H:%M:%S"))
        print(nm, summ[nm], flush=True)
        summ_p.write_text(json.dumps(summ, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
