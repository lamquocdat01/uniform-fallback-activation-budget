# -*- coding: utf-8 -*-
"""p16_na_upper.py -- P16 task 2: policy search for the NA cell game at a new beta = 1/(1+mu).
Thin wrapper: runs p6h_upper.main() UNCHANGED (cutting-plane LP, float, not in the decision path; W rounded down to
integers, feasibility checked with Fractions) but writes to p16_na_upper.json instead of the P6H record.
Usage: python p16_na_upper.py <mu> <B> <time_limit_s>
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(1, os.path.join(HERE, "..", "cells"))  # v6 cell programs
import p6h_upper as U
U.OUT = os.path.join(HERE, "p16_na_upper.json")
if __name__ == "__main__":
    U.main()
