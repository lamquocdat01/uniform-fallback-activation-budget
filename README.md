# Uniform fallback is suboptimal on an interval of budget shares: checking an untrusted prediction under a hard activation budget

Code, certificates and derived data for the paper of the same title (Dat Lam Quoc). A policy activates at most
*m* of *N* blocks online; each activation reveals whether an event occupies the block, and an untrusted prediction
marks *m* blocks. The scripts solve the advice-last minimax game by linear programming, produce the exact-rational
certificates of the computer-assisted proofs (point, interval and hybrid certificates for uniform fallback; exact
evaluations of the cell policies and dual window certificates beyond uniform fallback), run the machine checks of the
lemmas and the independent re-computations, and regenerate every number and table of the paper.

Release tag: **`v7`**.

## Requirements

Python 3 with `numpy`, `scipy`, `highspy`, and `numba` for `cells/` (`matplotlib` for `theory/validate_frontier.py`
only). The second implementation of the cell certificates (`--II`) compiles C programs with OpenMP: `gcc` on
Linux/macOS (or `$CC`); on Windows set `CC` to the full path of `clang.exe` of an LLVM installation that ships `libomp`.

```bash
python -m venv .venv
.venv/Scripts/pip install -r requirements.txt      # .venv/bin/pip on Linux/macOS
```

Tested with Python 3.11.9, numpy 2.4.6, scipy 1.17.1, highspy 1.16.1, numba 0.65.1 (Windows 11, 4 cores, 32 GB).

## Reproduction (the commands of Appendix E, from the repository root)

Uniform fallback (Sections 4–6, Appendices B–C):

```bash
python theory/p6b_cert.py exact 17 1/10:53/50 1/5:59/50 3/10:53/40 2/5:3/2 1/2:69/40 3/5:1999/1000 7/10:119/50 3/4:529/200 4/5:2999/1000 9/10:2179/500
python theory/p6c_cert.py results/v4/p6c_specs.json
python theory/p8_regen_interval.py run      # about six minutes
python theory/p8_run_checks.py              # about 15 minutes
python theory/p6b_checks.py                 # about 25 s
python theory/p6_checks.py
python theory/p6_rate_lp.py 10              # about 35 minutes
python theory/p6b_na.py                     # about 30 minutes
python theory/p8_position_lp.py
python theory/v5_numbers.py                 # numbers and tables of Sections 3-6, 7.1, 9
```

Beyond uniform fallback (Section 7, Appendix D):

```bash
python cells/verify_lower.py                                              # < 1 s, lower ends (exact)
python cells/p6i_one_cert.py p6h_upper.json B36_mu1 S2_B36 --II           # about 1 minute, < 1 GB
python cells/p6i_one_cert.py p6h_upper.json B39_mu3_2 S3_B39 --II         # about 10 minutes, < 1 GB
python cells/p6i_one_cert.py p6i_policy_B45_heur.json B45_mu3_2 R2_B45 --II --lo 17   # about 6 hours, about 3 GB
python cells/p6i_s4_cert.py p6i_s4_policy_B32_it23.json "B=32,gamma=0.5,K=960,first=1" R1_B32_it23   # about 15 minutes
python cells/p6h_lower.py 1/2 1 1200                                      # about 10 minutes (LP proposing multipliers)
python cells/p6h_lower.py 2/5 1 1200
python theory/v6_numbers.py                 # numbers of Section 7 and Table D.1 (tables/)
```

Mixed adversary for uniform fallback and separation on an interval of beta (Section 7.5, Appendix D.1; directory `p16/`,
details in `p16/README.md`):

```bash
python p16/p16_uf_check.py "1/2|B24r2"        # condition (C) and the bound L in exact arithmetic, implementation (II)
P16_RUNS=2 python p16/p16_uf_lower.py 1/2 24   # propose and certify the distribution again, implementation (I) (about 3 GB)
python p16/p16_na_cert.py B22_mu1 B22_mu1      # exact U(w) of a cell policy, both v6 programs of cells/
python p16/p16_interval_check.py               # Delta of every stored subinterval certificate, implementation (II)
python p16/p17_na_int.py                       # every subinterval again with an integer screen (about 10 minutes)
python p16/v7_numbers.py                       # numbers and Table 'points' of Section 7.5, with consistency asserts
```

`p16_interval_check.py` and `p17_na_int.py` resume: entries already in their output file are skipped; move
`p16/p16_interval_check.json` or `p16/p17_na_int.json` away to recompute everything.
`p16/MANIFEST_release_add.json` lists the sha256 of every file added for Section 7.5 (paths relative to the repository
root). `v7_numbers.py` writes `numbers_v7.tex`, `numbers_v7.json` and `tab_points.tex` next to itself.

| Command | Output |
|---|---|
| `p6b_cert.py`, `p6c_cert.py`, `p8_regen_interval.py`, `p8_run_checks.py`, `p6b_checks.py`, `p6_checks.py`, `p6_rate_lp.py`, `p6b_na.py`, `p8_position_lp.py` | `results/v4/` (certificates, LP values, check summaries) |
| `v5_numbers.py` | `tables/numbers_v5.*` and tables; map `tables/NUMBERS_MAP_v5.md` |
| `cells/verify_lower.py` | re-evaluates the window certificates of `cells/p6h_lower.json` from their definitions (`cells/verify_lower.json`) |
| `cells/p6i_one_cert.py … --II` | exact limit value U(w) of a one-probe cell policy by two implementations: (I) `p6i_one_enum.py` (numba), (II) the C program of the independent checker `pc_independent_P6H.py` through `p6i_pc_shim.py`; `cells/p6i_one_cert.json` |
| `cells/p6i_s4_cert.py` | feasibility, constraint (K) and exact U₂ of the two-probe policy, two implementations; `cells/p6i_s4_cert.json` |
| `cells/p6h_lower.py` | floating-point LP proposing the multipliers; `cells/p6h_lower.json` (the proof uses only the exact re-evaluation) |
| `v6_numbers.py` | `tables/numbers_v6.*`, `tables/tab_cells.tex`; map `tables/NUMBERS_MAP_v6.md` |

Notes.
- `--lo 17` splits the 2^45 vertices into 2^28 rows; the default (2^31 rows) needs about 17 GB of memory.
- The certificate scripts overwrite their entry in the JSON file of `cells/`; the stored files also keep exploratory
  runs (`rep_*`, `S3_B39_fast`, `S3_B39_lo17`), which the paper does not use.
- `p6b_na.py` resumes from an existing `results/v4/p6b_na.json`; to re-solve every cell, move that file away first.
- `p6b_checks.py` and `p6/pc_independent_P6B.py` record their wall-clock time, which `v5_numbers.py` prints in the
  paper, so these two numbers change when the checks are re-run on another machine.
- `results/v4/p9_clean_repro.json` records a re-run of the commands of Sections 4–6 from a clean checkout
  (3 December 2026); `results/v6_clean_repro.json` records the re-run of the fast commands from this repository.

Online Resource 1 (the supplement) also cites `theory/p5_checks.py` (output `results/p5_checks.json`) and `theory/validate_frontier.py`
(`results/frontier_general.csv`, `results/fig3_frontier_general.png`).

## Layout

```
theory/   generators, certificates and machine checks (uniform fallback); v5_numbers.py, v6_numbers.py
cells/    cell policies, dual multipliers, the two certificate implementations and their results (Section 7)
p16/      mixed adversary, subinterval certificates (two implementations and an integer screen), numbers of Section 7.5
p6/       independent checkers of the uniform-fallback certificates, their outputs, THEORY_P6C_03.md (derivation
          record of the hybrid policy and the interval certificates, with the table that pc_independent_P6C.py checks)
results/  certificates, LP values, check summaries; video_macros.tex (macros of the video illustration of Online Resource 1)
tables/   numbers_v5.json, numbers_v6.json and the maps NUMBERS_MAP_v5.md, NUMBERS_MAP_v6.md
```

The raw video corpora (BMC, LASIESTA, CDnet2014) are not redistributed. They are available from their maintainers.

## Labels in file names and comments

File names, the identifiers of the machine checks and the keys of the certificate files carry the labels of the
derivation steps. They map to the paper as follows.

| label | content | paper |
|---|---|---|
| P5 | background results (frontier, early verification, operational rules) | Appendices A and F, Online Resource 1 |
| P6, P6A | exact game: Lemma P6.1 (collapse), Theorem P6.2 and Corollary P6.3 (barrier) | Sections 4–5, Appendix B |
| P6B | stratified probing SS(r): Theorem P6B.1 (certificates), Lemma P6B.0 (linear loss), Lemma P6B.3 (Bellman relaxation), Lemma P6B.4 (deep tail), Proposition P6B.2 (constant-weight model); the class NA (`p6b_na.py`) | Sections 6.1–6.2 and 7.1, Appendices B–C |
| P6C | hybrid policy and interval certificates; labels listed in `p6/THEORY_P6C_03.md` | Section 6.3, Appendix B |
| P6D | exact reduction for a continuation after the first hit (small-size checks) | Section 7.2 |
| P6H, P6I | cell policies, window certificates, one and two spare activations | Sections 7.2–7.4, Appendix D |
| P7, P8, P9 | revisions of the code: directed rounding (`dround.py`), clean regeneration of the interval file, clean re-runs | — |
| P16, P17 | mixed adversary for uniform fallback and separation on an interval of β | Section 7.5, Appendix D.1 |

Within a phase, "step" or "task" numbers and identifiers such as K1–K5, Q1–Q9 or C1a–C2c3 name individual checks.
Some JSON files keep, as metadata, the folder names of the working copy in which they were produced (`code/`, `P6/`);
in this repository these folders are `theory/` and `p6/`.

## Licence

MIT, see `LICENSE`.
