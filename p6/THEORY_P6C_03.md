# THEORY_P6C_03 — hybrid policy with a decreasing probing density, and interval certificates (derivation record, 03-12-2026)

This file is the derivation record of phase P6C. The paper gives the complete statements and proofs: Section 6.3,
Theorem 'Certified rate of stratified probing on an interval of β', Corollary 'The hybrid policy on an interval of β',
and Appendix B (subsections 'The hybrid policy', 'Proof of Proposition (constant-weight model: no affine fixed point
near the barrier)' and 'Interval certificates'). The file keeps the certificate table of §3.1, which
`p6/pc_independent_P6C.py` (part E) compares row by row with `results/v4/p6c_cert.json`, and the summaries of the runs.

## Labels

| label in the code | statement in the paper |
|---|---|
| Lemma P6C.0 | Lemma 'Bellman relaxation with cells' |
| Lemma P6C.1 | Lemma 'One deep step' |
| Lemma P6C.2 | Lemma 'Exact maximum of a quadratic on a box' |
| Theorem P6C.1 | Theorem 'Certified rate of the hybrid policy, advice last' |
| Proposition P6C.2 | Lemma 'No fixed point at r_B, constant-weight model' |
| Proposition P6C.3 | Proposition 'Constant-weight model: no affine fixed point near the barrier' |
| Lemma P6C.4 | Lemma 'Interval certificate' |
| Theorem P6C.5 | Theorem 'Certified rate of stratified probing on an interval of β' |
| Lemma P6C.7 | Lemma 'Φ is concave in β' |
| Corollary P6C.8 | Corollary 'The hybrid policy on an interval of β' |
| Theorem P6B.1, Lemmas P6B.0, P6B.3, P6B.4 | Theorem 'Certified rate of stratified probing at ten values', Lemmas 'Linear loss', 'Bellman relaxation', 'Deep tail' |

Notation: advice last, n = N − m, β = m/N, w(u) = β/(1 − (1−β)u), r_A = √((1+β)/(1−β)), r_B := 1/(1−β).
Scope of every claim: advice last; the iterated limit "x fixed, m → ∞ (N = m/β integer), then x → ∞"; **no** bound at
finite m; computer-assisted statements hold only at the values (or intervals) of β listed in their tables.

## §1 Hybrid policy H(r_e, i_J; r, f, L)

Shallow strata (the last i_J strata, geometric ratio r_e): one uniformly random probe per stratum, as in stratified
probing SS(r_e). Deep strata (ratio r): each stratum is split into L equal cells; cell i is chosen with probability
f_i/L (f_i ≥ 0 rational, Σ_i f_i = L) and a uniformly random block of that cell is probed. Probes are independent
across strata; after the first hit the policy falls back to a uniformly random set (uniform fallback).

## §3 Certificate C_f(β, r, f, κ, r_e, i_J) (exact rational arithmetic, `theory/p6c_cert.py`)

1. (shallow part) the stratified-probing certificate C(β, r_e, 17, I_e) closes (`theory/p6b_cert.py`, exact mode) and i_J ≥ I_e;
2. (deep part) μ_f := κ − T_{r,f}(κ) > 0, where T_{r,f}(κ) := max_{θ∈[0,1]^L} Φ_κ(θ),
   Φ_κ(θ) := −(β/(2L²)) θᵀMθ + (1/L)Σ_i a_iθ_i + rκ − β², M_ii = (1+β)f_i, M_ik = f_{min(i,k)} (i ≠ k),
   a_i = β + f_i(β²(1 − (i−1)/L) − rκ); the maximum is computed exactly by Lemma P6C.2 (enumeration of 3^L systems);
3. (junction noise) π(u_J) ≤ μ_f, π(u) := (1−β)² r u/(r−1), u_J = r_e^{−i_J};
4. (junction) κ̂(r_e)(r_e − 1) ≤ κ(r − 1), κ̂(r_e) := β(1+β)/r_e².

If C_f closes, then for every integer x > i_J:
limsup_m(β − ρ_SPV(N,m,x)) ≤ ((1−β)/β)·[β(1−β) + κ(r−1)]·(r/r_e)^{i_J}·r^{−x}, so the exponent of the class is ≥ ln r.

### 3.1 Certificates (`results/v4/p6c_cert.json`; parameters `results/v4/p6c_specs.json`)

The parameters were chosen in floating point (E1 `theory/p6c_explore.py`, then E2 `theory/p6c_e2.py`; untrusted),
with r a rational ≤ 0.995·r_max(L) of E1 (rule fixed before the runs); **only the exact check counts**. All 10 rows
**close**. The columns ln r, r/r_B and ln r / ln r_B are rounded **down** to 5 decimals, log₁₀C is rounded up (full
values: `results/v4/p6c_cert.json`). "M ⪰ 0 = no" (7 of 10 rows) means that Φ_κ is not concave in θ; the maximum over
the box is still exact by Lemma P6C.2.

| β | L | r | f (L cells, Σ = L) | κ | r_e | I_e | i_J | μ_f | π(u_J) | M ⪰ 0 | KKT points | **ln r** | r/r_B | ln r / ln r_B | log₁₀C (≤) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 3/10 | 8 | 826/585 | 1163/1000, 1111/1000, 17/16, 2033/2000, 973/1000, 931/1000, 1781/2000, 341/400 | 16239/83215 | 65/49 | 30 | 32 | 1.99e-04 | 1.99e-04 | no | 1097 | **0.34498** | 0.98837 | 0.96721 | 0.34 |
| 2/5 | 8 | 5713/3492 | 2477/2000, 289/250, 2167/2000, 407/400, 383/400, 901/1000, 847/1000, 799/1000 | 18983/90188 | 235/156 | 24 | 24 | 1.13e-04 | 4.97e-05 | no | 2021 | **0.49226** | 0.98161 | 0.96367 | 0.44 |
| 1/2 | 8 | 7478/3851 | 167/125, 1207/1000, 2213/2000, 407/400, 469/500, 1727/2000, 1607/2000, 91/125 | 1207/6026 | 307/178 | 17 | 17 | 2.84e-04 | 4.87e-05 | no | 2639 | **0.66363** | 0.97091 | 0.95741 | 0.52 |
| 3/5 | 8 | 7879/3311 | 567/400, 127/100, 2289/2000, 1027/1000, 37/40, 167/200, 1497/2000, 253/400 | 2318/12541 | 199/100 | 9 | 11 | 2.11e-04 | 1.42e-04 | no | 2251 | **0.86695** | 0.95185 | 0.94615 | 0.55 |
| 3/4 | 8 | 7869/2167 | 1629/1000, 1389/1000, 599/500, 1033/1000, 1767/2000, 1517/2000, 607/1000, 251/500 | 12151/95395 | 305/116 | 5 | 6 | 6.69e-04 | 2.61e-04 | no | 1187 | **1.28958** | 0.90782 | 0.93024 | 0.56 |
| 3/10 | 6 | 968/687 | 577/500, 543/500, 2049/2000, 1931/2000, 1823/2000, 1717/2000 | 6818/34267 | 65/49 | 30 | 36 | 6.89e-05 | 6.45e-05 | yes | 220 | **0.34289** | 0.98631 | 0.96137 | 0.41 |
| 2/5 | 6 | 5090/3121 | 489/400, 1123/1000, 129/125, 1897/2000, 109/125, 401/500 | 18917/89899 | 235/156 | 24 | 24 | 2.28e-04 | 4.99e-05 | yes | 340 | **0.48912** | 0.97853 | 0.95751 | 0.40 |
| 1/2 | 6 | 2985/1543 | 2607/2000, 1163/1000, 83/80, 1853/2000, 207/250, 1483/2000 | 19461/95639 | 307/178 | 17 | 17 | 9.19e-05 | 4.89e-05 | yes | 371 | **0.65987** | 0.96727 | 0.95199 | 0.50 |
| 3/5 | 6 | 7005/2957 | 2801/2000, 1201/1000, 1037/1000, 1801/2000, 313/400, 1357/2000 | 12267/66281 | 199/100 | 9 | 10 | 3.76e-04 | 2.84e-04 | no | 370 | **0.86244** | 0.94758 | 0.94123 | 0.46 |
| 3/4 | 6 | 5195/1449 | 3167/2000, 2577/2000, 419/400, 213/250, 697/1000, 1063/2000 | 12879/99082 | 305/116 | 5 | 6 | 6.57e-04 | 2.62e-04 | no | 251 | **1.27682** | 0.89630 | 0.92103 | 0.53 |

Conclusion (Theorem P6C.1, computer-assisted, at five values of β): the exponent of the class is ≥ ln r, best (L = 8):
β = 0.3: **0.34498**; 0.4: **0.49226**; 0.5: **0.66363**; 0.6: **0.86695**; 0.75: **1.28958**, that is at least
96.7 / 96.3 / 95.7 / 94.6 / 93.0 % of ln(1/(1−β)).

## §5 Interval certificates

### 5.1 Uniform probe on intervals of β (Theorem P6C.5; `results/v4/p6c_interval.json`, all 60 rows in `results/v4/p6c_interval_table.md`)

Command: `python theory/p6c_interval.py cover2 <β_lo> <β_hi> 1/100`; every interval has width 1/100; r is the rational
(denominator 2000) just below θ·r_A(β₀) for the first θ that closes in (0.995, 0.99, 0.98, 0.97, 0.96, 0.95, 0.93, 0.9);
an interval is bisected if no θ closes (down to width 1/2000). The degenerate intervals reproduce the point certificates
(β = 0.3 / 0.5 / 0.75: I = 26 / 17 / 8). The whole file is regenerated by `python theory/p8_regen_interval.py run`.

| band | intervals | closed | bisected | min ln r / ln r_A(β) (every β in the band) | min ln r / ln(1/(1−β)) | I |
|---|---|---|---|---|---|---|
| [0.3, 0.75] | 45 | **45** | 0 | 0.869 | 0.682 | 6–64 |
| [0.75, 0.9] | 15 | **15** | 0 | 0.962 | 0.615 | 3–5 |

By sub-band (ratio at the end β₁ of each interval, where the bound is weakest, rounded down): [0.3, 0.35): ≥ 0.869·ln r_A;
[0.35, 0.42): ≥ 0.915; [0.42, 0.46): ≥ 0.951; [0.46, 0.9]: ≥ 0.962·ln r_A. "Rational β" is a restriction of the model
(β = m/N), not of the certificate: its inequalities hold for every real β in [b₀, b₁].

### 5.2 Hybrid policy on intervals of β (Corollary P6C.8; `results/v4/p6c_interval_hybrid_table.md`)

Command: `python theory/p6c_interval.py hybrid 3/10 3/4 1/40 6` (L = 6, parameters chosen at b₀, bisection down to 1/200).
**18 of 18 intervals of width 1/40 covering [0.3, 0.75] close without bisection.** For every rational β in the band the
exponent of the class is ≥ ln r_j ≥ **0.860·ln(1/(1−β))** (0.860 to 0.886 per interval, rounded down); i_J ≤ 40.

## §6 Numerical evidence (not a theorem): one probe per stratum with a piecewise-constant density (E1)

`theory/p6c_explore.py` (floating point; `results/v4/p6c_explore.json`): r_max(L) of the one-probe-per-stratum family with
f constant on L cells, the adversary θ ∈ [0,1]^L solved exactly (enumeration of 3^L systems). Entries: r_max/r_B
(in brackets: ln r_max / ln r_B). Check: f ≡ 1 gives r_A (error < 4·10⁻⁵, L = 2, 3, 4).

| β | r_A/r_B | L = 2 | L = 3 | L = 4 | L = 6 | L = 8 | f* (L = 8) |
|---|---|---|---|---|---|---|---|
| 0.3 | 0.9539 | 0.9752 (0.930) | 0.9830 (0.952) | 0.9871 (0.964) | 0.9913 (0.975) | 0.9933 (0.981) | 1.16 → 0.85 |
| 0.4 | 0.9165 | 0.9538 (0.907) | 0.9681 (0.937) | 0.9756 (0.952) | 0.9834 (0.967) | 0.9865 (0.973) | 1.24 → 0.80 |
| 0.5 | 0.8660 | 0.9236 (0.885) | 0.9469 (0.921) | 0.9592 (0.940) | 0.9721 (0.959) | 0.9758 (0.965) | 1.34 → 0.73 |
| 0.6 | 0.8000 | 0.8824 (0.863) | 0.9172 (0.906) | 0.9361 (0.928) | 0.9523 (0.947) | 0.9566 (0.952) | 1.42 → 0.63 |
| 0.75 | 0.6614 | 0.7887 (0.829) | 0.8482 (0.881) | 0.8816 (0.909) | 0.9008 (0.925) | 0.9124 (0.934) | 1.63 → 0.50 |

Reading: r_max(L) grows with L, more and more slowly; the optimal density decreases inside a stratum at every β, more
steeply for larger β, in line with the exponential form (1−β)^t of Proposition P6C.2.
