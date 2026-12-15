# p16/ -- certificates of Section 7.5 (mixed adversary for uniform fallback; separation on an interval of beta)

Run from the repository root (Python 3, numpy, scipy; `numba` and a C compiler for the v6 cell programs in `cells/`).

| file | role |
|---|---|
| `p16_uf_lower.py` | distributions nu (LP search, not part of the proof) and condition (C), implementation (I), integer DP with outward rounding |
| `p16_uf_check.py` | condition (C) and the value L, implementation (II), exact Python integers |
| `p16_na_upper.py`, `../cells/p6h_upper.py` | cell-policy search (cutting-plane LP; not part of the proof) |
| `p16_na_cert.py` | exact U(w) of a cell policy by the two v6 programs in `cells/` |
| `p16_interval.py` | Delta of a subinterval certificate, implementation (I) |
| `p17_na_int.py` | P*_e of every stored subinterval with an integer screen (no floating point in any decision) |
| `p16_interval_check.py` | Delta of every stored subinterval, implementation (II) |
| `p16_v3_scan.py` | builds the chains of subintervals (`p16_v3_scan.json`) |
| `p17_regen_m4.py`, `p17_check_m4.py` | regenerate and re-check three early subinterval records with the current code |
| `p16_summary.py`, `v7_numbers.py` | tables and the numbers of Section 7.5 (`numbers_v7.tex`, `tab_points.tex`) |
| `p16_uf_finite_check.py` | sanity check of the mixed-adversary bound at finite m (numbers only) |

Commands:
```
python p16/p16_uf_check.py "1/2|B24r2"        # re-check a distribution exactly
P16_RUNS=2 python p16/p16_uf_lower.py 1/2 24   # propose and certify it again (about 3 GB of memory)
python p16/p16_na_cert.py B22_mu1 B22_mu1      # U(w) of a cell policy, both implementations
python p16/p16_interval_check.py               # implementation (II) on every stored subinterval (*)
python p16/p17_na_int.py                       # integer-screen recomputation of every subinterval (about 10 min) (*)
python p16/v7_numbers.py                       # numbers and tables of Section 7.5, with consistency asserts
```

(*) Both scripts resume: entries already in their output file (`p16_interval_check.json`, `p17_na_int.json`) are
skipped. To recompute everything, move that file away first, or pass the keys to re-check.
