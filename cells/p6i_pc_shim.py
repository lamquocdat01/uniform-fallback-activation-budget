# -*- coding: utf-8 -*-
"""p6i_pc_shim.py -- run the checker's independent code (pc_independent_P6H.py) through a chosen C compiler.

The checker's logic is used UNCHANGED.  The shim only
  * on Windows: compiles its embedded C programs with clang + libomp, given by the environment variable CC (path of
    clang.exe; libomp is looked up in the lib folder next to its bin folder), and rewrites the printf/scanf formats
    %ld / %lu -> %lld / %llu (on Windows `long` is 32 bit; the variables are int64);
    elsewhere: keeps the checker's own build (gcc -O3 -march=native -fopenmp, or $CC if set);
  * redirects its result file to p6i_pc_results.json (pc_independent_P6H.json is not touched).
Usage:
  python p6i_pc_shim.py s4 <key of p6h_s4_upper.json> ...        (checker's own section, results -> p6i_pc_results.json)
  python p6i_pc_shim.py s4p6i <key of p6i_s4_upper.json> ...     (same routine on a P6I policy)
  python p6i_pc_shim.py selftest
"""
import json, os, re, subprocess, sys, time
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
CC = os.environ.get("CC", "clang" if os.name == "nt" else "gcc")
LLVM = os.path.dirname(os.path.dirname(os.path.abspath(CC))) if os.path.isabs(CC) else None
if LLVM:
    os.environ["PATH"] = os.path.join(LLVM, "bin") + os.pathsep + os.environ["PATH"]

import pc_independent_P6H as pc     # noqa: E402

pc.OUT = os.path.join(HERE, "p6i_pc_results.json")


def _port(src):
    """formats only, plus the MSVC CRT spelling of aligned allocation (C11 aligned_alloc is absent there; every
    free() in the checker's C code releases such a block)."""
    src = re.sub(r"%l([du])", r"%ll\1", src)
    shim = "#include <malloc.h>\n#define aligned_alloc(a, s) _aligned_malloc((s), (a))\n#define free(p) _aligned_free(p)\n"
    return src.replace("#include <omp.h>\n", "#include <omp.h>\n" + shim, 1)


def build(name, src):
    src = _port(src)
    c = os.path.join(pc.TMP, name + "_win.c"); exe = os.path.join(pc.TMP, name + "_win.exe")
    if not os.path.exists(exe) or not os.path.exists(c) or open(c).read() != src:
        open(c, "w").write(src)
        lib = ["-L" + os.path.join(LLVM, "lib")] if LLVM else []
        subprocess.check_call([CC, "-O3", "-march=native", "-fopenmp",
                               "-Wno-format", "-D_CRT_SECURE_NO_WARNINGS", "-o", exe, c] + lib + ["-llibomp"])
    return exe


def build_posix(name, src):
    c = os.path.join(pc.TMP, name + ".c"); exe = os.path.join(pc.TMP, name)
    if not os.path.exists(exe) or not os.path.exists(c) or open(c).read() != src:
        open(c, "w").write(src)
        subprocess.check_call([CC, "-O3", "-march=native", "-fopenmp", "-o", exe, c])
    return exe


pc.build = build if os.name == "nt" else build_posix


def load_policy(path, key):
    rr = json.load(open(path))[key]
    B, K, SC, k = rr["B"], rr["K"], rr["SC"], [int(v) for v in rr["k"]]
    W = [[int(v) for v in row] for row in rr["W"]]; Y = [[int(v) for v in row] for row in rr["Y"]]
    F = [int(v) for v in rr["F"]]
    Z = {tuple(int(t) for t in s.split(",")): int(v) for s, v in rr["Z"].items() if int(v) != 0}
    return B, K, SC, k, W, Z, Y, F


def s4_policy(path, key, tag):
    """the checker's sec_s4 body, applied to a policy stored in `path` (identical calls)."""
    B, K, SC, k, W, Z, Y, F = load_policy(path, key)
    bad = pc.two_probe_feasible(B, K, SC, k, W, Z, Y, F)
    t0 = time.time()
    Pmin, Pv, r = pc.run_two_probe(B, K, SC, k, W, Z, L=min(B, 20))
    U = Fr(1, 2) - Pmin; V = Fr(1, 2) - Pv
    r.update({"K": K, "SC": SC, "feasible_(8.1)+(K)": not bad, "violations": [str(b) for b in bad[:10]],
              "U2_exact": str(U), "U2": float(U), "V2": float(V), "U2_lt_1/54": bool(U < Fr(1, 54)),
              "secs_total": round(time.time() - t0, 1), "source": os.path.basename(path)})
    pc.save(tag + ":" + key, r)
    pc.log("%s %s: feasible=%s U2=%s=%.10f <1/54: %s vmin=%d near=%d argmin=%s (%.0fs)" % (
        tag, key, not bad, U, float(U), r["U2_lt_1/54"], r["vmin"], r["n_near"], r["argmin"]["type"], time.time() - t0))
    return r


if __name__ == "__main__":
    sec = sys.argv[1]
    if sec == "selftest":
        pc.sec_selftest()
    elif sec == "s4":
        for key in sys.argv[2:]:
            s4_policy(os.path.join(HERE, "p6h_s4_upper.json"), key, "s4")
    elif sec == "s4p6i":
        for key in sys.argv[2:]:
            s4_policy(os.path.join(HERE, "p6i_s4_upper.json"), key, "s4p6i")
    else:
        raise SystemExit("unknown section")
