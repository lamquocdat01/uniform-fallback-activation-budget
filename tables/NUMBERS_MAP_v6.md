# NUMBERS_MAP_v6 — the numbers of Section 7 (Beyond uniform fallback), Appendix D and Table D.1

Every macro below is written by `theory/v6_numbers.py` (topic copy `code/v6_numbers.py`) into `numbers_v6.tex`
(`numbers_v6.json` holds the exact fractions). Nothing is typed by hand. Inputs (folder `cells/` of the code
repository, `P6/` of the topic): `p6i_one_cert.json`, `p6h_lower.json`, `p6i_s4_cert.json`. The script asserts:
agreement of the two implementations (vmin, number of near vertices, exact U), F ≤ 1, L_G recomputed from the stored
sums equals the stored value, L < U < UF bound, L(n) increasing at n = G. Directed rounding: upper bounds and
ratios UP, lower bounds DOWN (7 decimals; ratios 4). All other numbers of the paper: `NUMBERS_MAP_v5.md` (unchanged,
`theory/v5_numbers.py`). The repository run of `theory/v6_numbers.py` reproduces `numbers_v6.tex`, `tab_cells.tex`
byte for byte and `numbers_v6.json` exactly (12-12-2026).

| Macro | Value | Source |
|---|---|---|
| `\nCellArgHalf` | vertex | type of the minimiser (vertex/edge) |
| `\nCellArgTwoFive` | edge | type of the minimiser (vertex/edge) |
| `\nCellBHalf` | 36 | `B` of the certificate |
| `\nCellBTwo` | 32 | `B` of the certificate |
| `\nCellBTwoFive` | 45 | `B` of the certificate |
| `\nCellErrThirtyNine` | 393 | 10B+3, B = 39 |
| `\nCellErrThirtySix` | 363 | 10B+3, B = 36 (Lemma A error) |
| `\nCellErrTwo` | 650 | 20B+10, B = 32 (Lemma A₂) |
| `\nCellGrid` | 1200 | `G` of the dual certificates |
| `\nCellKTwo` | 960 | `K` of R1_B32_it23 |
| `\nCellKwidths` | 8,\allowbreak 11,\allowbreak 13,\allowbreak 16,\allowbreak 17,\allowbr | `k` of R1_B32_it23 |
| `\nCellLHalf` | 0.0254312 | `p6h_lower.json` beta=1/2,x=1,G=1200 `L_G_exact`, recomputed from the stored sums (Lemma R); rounded down |
| `\nCellLHalfFrac` | \tfrac{12206978238886597}{479999999997847600} | exact fraction of the same quantity |
| `\nCellLTwoFive` | 0.0384548 | `p6h_lower.json` beta=2/5,x=1,G=1200 `L_G_exact`; rounded down |
| `\nCellLTwoFiveFrac` | \tfrac{2768748233729713}{72000000000060240} | exact fraction of the same quantity |
| `\nCellLfinHalf` | 0.024009 | L(n) of Lemma R at n = 1200 from the stored sums; rounded down |
| `\nCellLfinHalfFrac` | \tfrac{34593719923840549}{1440810615705433200} | exact fraction of the same quantity |
| `\nCellLfinTwoFive` | 0.035793 | L(n) at n = 1200, beta = 2/5; rounded down |
| `\nCellLfinTwoFiveFrac` | \tfrac{51580192029627369}{1441053737632573600} | exact fraction of the same quantity |
| `\nCellMallHalf` | 29{,}581 | least m (all admissible m) with U + err/m below the limiting UF bound |
| `\nCellMallTwo` | 2{,}796{,}015 | least m (all admissible m) with U + err/m below the limiting UF bound |
| `\nCellMallTwoFive` | 6{,}960 | least m (all admissible m) with U + err/m below the limiting UF bound |
| `\nCellMarginTwo` | 1.25 | 100 (1 − U2·54), percent |
| `\nCellMdivHalf` | 180 | least m along the divisible subsequence with U + 2/m (x=1) resp. U2 + 6/m (x=2) below the limiting UF bound |
| `\nCellMdivTwo` | 25{,}920 | least m along the divisible subsequence with U + 2/m (x=1) resp. U2 + 6/m (x=2) below the limiting UF bound |
| `\nCellMdivTwoFive` | 52 | least m along the divisible subsequence with U + 2/m (x=1) resp. U2 + 6/m (x=2) below the limiting UF bound |
| `\nCellMinThirtyNine` | 156 | 4B, B = 39 |
| `\nCellMinThirtySix` | 144 | 4B, B = 36 |
| `\nCellNearHalf` | 4{,}588 | `I.n_near` (near vertices, Lemma P) |
| `\nCellNearTwo` | 700{,}790 | `I.n_near` (near vertices, Lemma P) |
| `\nCellNearTwoFive` | 16{,}777 | `I.n_near` (near vertices, Lemma P) |
| `\nCellRatioHalf` | 0.8037 | U36 / (1/16), rounded up |
| `\nCellRatioHalfFrac` | \tfrac{3616441}{4500000} | exact fraction of the same quantity |
| `\nCellRatioTwo` | 0.9875 | U2 / (1/54), rounded up |
| `\nCellRatioTwoFive` | 0.5747 | U45 / (2/15), rounded up |
| `\nCellRatioTwoFiveFrac` | \tfrac{28675466741813}{49898016000000} | exact fraction of the same quantity |
| `\nCellRatioTwoFrac` | \tfrac{2161096380750211847721}{2188570781696000000000} | exact fraction of the same quantity |
| `\nCellSecsHalf` | 1 | minutes, `secs_I + II.secs` |
| `\nCellSecsTwo` | 15 | minutes, `secs_I + II.secs` |
| `\nCellSecsTwoFive` | 360 | minutes, `secs_I + II.secs` |
| `\nCellSumFHalf` | \tfrac{499993}{500000} | `sum_f` of the certificate (F ≤ 1) |
| `\nCellSumFThreeNine` | \tfrac{3249953}{3250000} | `sum_f` of the certificate (F ≤ 1) |
| `\nCellSumFTwoFive` | \tfrac{14999717}{15000000} | `sum_f` of the certificate (F ≤ 1) |
| `\nCellUHalf` | 0.0502284 | `p6i_one_cert.json` S2_B36 `U_exact` (I = II); rounded up |
| `\nCellUHalfFrac` | \tfrac{3616441}{72000000} | exact fraction of the same quantity |
| `\nCellUThreeNine` | 0.0768540 | `p6i_one_cert.json` S3_B39 `U_exact` (I = II); rounded up (finite form, App. D) |
| `\nCellUThreeNineFrac` | \tfrac{480463722829}{6251648000000} | exact fraction of the same quantity |
| `\nCellUTwo` | 0.0182861 | `p6i_s4_cert.json` R1_B32_it23 `U2_exact` (I = II); rounded up |
| `\nCellUTwoFive` | 0.0766243 | `p6i_one_cert.json` R2_B45 `U_exact` (I = II, LO = 17); rounded up |
| `\nCellUTwoFiveFrac` | \tfrac{28675466741813}{374235120000000} | exact fraction of the same quantity |
| `\nCellUTwoFrac` | \tfrac{240121820083356871969}{13131424690176000000000} | exact fraction of the same quantity |
| `\nCellVminHalf` | 582{,}904{,}062 | `I.vmin` (least integer vertex value) |
| `\nCellVminTwo` | 4{,}439{,}686{,}243{,}060 | `I.vmin` (least integer vertex value) |
| `\nCellVminTwoFive` | 291{,}045{,}920 | `I.vmin` (least integer vertex value) |
| `\nCellWinHalf` | 570 | `n_support` (windows with λ > 0) |
| `\nCellWinTwoFive` | 690 | `n_support` (windows with λ > 0) |
