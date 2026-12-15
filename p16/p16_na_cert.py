# -*- coding: utf-8 -*-
"""p16_na_cert.py -- P16 task 2: exact U(w) of a policy stored in p16_na_upper.json by the two implementations used in
v6 (I: p6i_one_enum, II: pc_independent_P6H via p6i_pc_shim), logic unchanged; output p16_na_cert.json.
Usage: python p16_na_cert.py <key> <name> [--lo L]
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(1, os.path.join(HERE, "..", "cells"))  # v6 cell programs
import p6i_one_cert as C
C.OUT = os.path.join(HERE, "p16_na_cert.json")
if __name__ == "__main__":
    key, name = sys.argv[1], sys.argv[2]
    lo = int(sys.argv[sys.argv.index("--lo") + 1]) if "--lo" in sys.argv else None
    C.run(os.path.join(HERE, "p16_na_upper.json"), key, name, use_II=True, lo=lo)
