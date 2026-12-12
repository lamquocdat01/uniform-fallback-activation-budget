# NUMBERS_MAP_v5 — số của `paper_v5.tex` → nguồn

Sinh tự động bởi `code\v5_numbers.py` (không sửa tay; dựa trên `code\v4_numbers.py`). Làm tròn có hướng (`code\dround.py`): cận dưới của số mũ và hệ số cải thiện làm tròn xuống; tỉ số đầu trên/đầu dưới và kẹp lớp làm tròn lên; sàn C*/ln(1/(1−β)) làm tròn xuống; hằng số dạng đóng (1/γ_β, ln(1/(1−β)), C*_β) làm tròn gần nhất. Ngưỡng phân giải LP: 10⁻⁸.

**Ngoại lệ có chủ đích (không phải macro):** (số trong phát biểu nguyên văn của các kết quả nền: 0.067, 0.20, 0.19, W = 7, 0.0625, 0.025, 0.1, 0.375, χ(1) = ½; tham số phương pháp K = 17, 2^−64, L = 6/8, độ rộng 1/100 và 1/40, ngưỡng 10⁻⁸; tọa độ lưới β; lệnh tái lập); thêm: các phân số của câu được phép 1 (PROOF_CHECK_P6C §6) nằm trong macro `\nHybRList`, `\nHybIJList`.

## Bảng

| Tệp | Vị trí | Nguồn |
|---|---|---|
| `tab_exact.tex` | Table tab:exact, Section 5 | results/v4/p6_rate_lp.json; dagger = p6_checks.json[C1b_certificates] |
| `tab_rates.tex` | Table tab:rates, Section 6 | results/v4/p6b_cert.json[exact] + closed forms; directed rounding |
| `tab_rates3.tex` | Table tab:rates3, Section 6 | p6b_cert.json, p6c_cert.json (L = 8), p6c_tables.json[printed] |
| `tab_barrier.tex` | Table tab:barrier, Section 7 | formula of thm:barrier (code/v4_numbers.py:barrier) |
| `tab_classes.tex` | Table tab:classes, Section 8 | results/v4/p6b_na.json, cells n <= 10, g_opt > 1e-8, largest m |
| `tab_cert.tex` | Table tab:cert, Appendix B | results/v4/p6b_cert.json[exact] |
| `tab_hybcert.tex` | Table tab:hybcert, Appendix B | results/v4/p6c_cert.json (L = 8 rows) |
| `tab_hybf.tex` | Table tab:hybf, Appendix B | results/v4/p6c_cert.json (L = 8 rows, field f) |
| `tab_interval.tex` | Table tab:interval, Appendix B | results/v4/p6c_interval.json[cover2] (60 leaves) |
| `tab_hybint.tex` | Table tab:hybint, Appendix B | results/v4/p6c_interval.json[hybrid] (18 leaves) |

## Macro

| Macro | Giá trị | Nguồn |
|---|---|---|
| `\nCertCount` | 10 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nCertBetas` | 1/10,\allowbreak 1/5,\allowbreak 3/10,\allowbreak 2/5,\allowbreak 1/2,\allowbreak 3/5,\allowbreak 7/10,\allowbreak 3/4,\allowbreak 4/5,\allowbreak 9/10 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nLnRHalf` | 0.545 | results/v4/p6b_cert.json[exact] + closed forms (rounded down) |
| `\nRHalf` | 69/40 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nIHalf` | 17 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nInvGammaHalf` | 0.333 | closed form 1/gamma_beta |
| `\nCstarHalf` | 2.513 | closed form C*_beta |
| `\nOldRatioHalf` | 7.54 | closed form C*_beta gamma_beta (rounded up) |
| `\nNewRatioHalf` | 4.61 | results/v4/p6b_cert.json[exact] + closed forms (rounded up) |
| `\nFactorHalf` | 1.63 | results/v4/p6b_cert.json[exact] + closed forms (rounded down) |
| `\nLnTwo` | 0.693 | closed form |
| `\nCHalf` | 0.433 | results/v4/p6b_cert.json[exact] + closed forms (rounded up) |
| `\nNFirstStratumHalf` | 10{,}600 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nCstarOverLnTwo` | 3.62 | closed form C*/ln 2 (class floor, rounded down) |
| `\nNewRatioGridMin` | 3.21 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nNewRatioGridMax` | 8.01 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nOldRatioGridMin` | 4.51 | closed form |
| `\nOldRatioGridMax` | 19.77 | closed form |
| `\nFactorGridMin` | 1.40 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nFactorGridMax` | 2.47 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nClassRatioGridMin` | 1.26 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nClassRatioGridMax` | 1.43 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nClassRatioTenMax` | 1.81 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nClassRatioHalf` | 1.28 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nClassRatioOldHalf` | 2.08 | closed form |
| `\nIMax` | 141 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nIMin` | 5 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nBelowCWThree` | 9 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nBelowCWFour` | 4 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nFactorHighBetaMin` | 1.39 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nFactorHighBetaMax` | 1.46 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nFactorNinety` | 1.65 | results/v4/p6b_cert.json[exact] + closed forms |
| `\nHybBetas` | 3/10, 2/5, 1/2, 3/5, 3/4 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] |
| `\nHybRList` | 826/585,\allowbreak 5713/3492,\allowbreak 7478/3851,\allowbreak 7879/3311,\allowbreak 7869/2167 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] |
| `\nHybIJList` | 32,\allowbreak 24,\allowbreak 17,\allowbreak 11,\allowbreak 6 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] |
| `\nHybLnRList` | 0.344,\allowbreak 0.492,\allowbreak 0.663,\allowbreak 0.866,\allowbreak 1.289 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] (rounded down) |
| `\nHybLnRHalf` | 0.663 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] |
| `\nHybRHalf` | 7478/3851 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] |
| `\nHybPctList` | 96.7 / 96.3 / 95.7 / 94.6 / 93.0 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] (rounded down) |
| `\nHybPctMin` | 93.0 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] |
| `\nHybPctMax` | 96.7 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] |
| `\nHybRatioList` | 6.53 / 4.82 / 3.79 / 3.12 / 2.42 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] (rounded up) |
| `\nHybRatioHalf` | 3.79 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] |
| `\nHybFactorList` | 3.02 / 2.33 / 1.99 / 1.83 / 1.86 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] (rounded down) |
| `\nHybFactorHalf` | 1.99 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] |
| `\nHybFactorSix` | 1.83 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] |
| `\nHybFactorThreeQ` | 1.86 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] |
| `\nPassFactorHalf` | 2.08 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] (rounded up) |
| `\nPassFactorSix` | 1.94 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] (rounded up) |
| `\nClassFloorList` | 6.31 / 4.63 / 3.62 / 2.94 / 2.24 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] (rounded down) |
| `\nHybClassMin` | 1.034 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] (rounded up) |
| `\nHybClassMax` | 1.075 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] (rounded up) |
| `\nHybClassHalf` | 1.045 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] |
| `\nHybLogCMax` | 0.56 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] |
| `\nHybIJMax` | 32 | results/v4/p6c_cert.json (L = 8 rows) + p6c_tables.json[printed] |
| `\nHybNonPSD` | 7 | results/v4/p6c_cert.json (rows with M_psd = false, of 10) |
| `\nIntCount` | 60 | results/v4/p6c_interval.json (regenerated, p8_interval_compare.json) |
| `\nIntMinA` | 0.869 | results/v4/p6c_interval.json (regenerated, p8_interval_compare.json) (min at beta_1, rounded down) |
| `\nIntHighA` | 0.96 | results/v4/p6c_interval.json (regenerated, p8_interval_compare.json) (beta >= 0.46) |
| `\nIntIRangeLo` | 6--64 | results/v4/p6c_interval.json (regenerated, p8_interval_compare.json) |
| `\nIntIRangeHi` | 3--5 | results/v4/p6c_interval.json (regenerated, p8_interval_compare.json) |
| `\nHybIntCount` | 18 | results/v4/p6c_interval.json (regenerated, p8_interval_compare.json) |
| `\nHybIntMinB` | 0.860 | results/v4/p6c_interval.json (regenerated, p8_interval_compare.json) (rounded down) |
| `\nHybIntMaxB` | 0.886 | results/v4/p6c_interval.json (regenerated, p8_interval_compare.json) (rounded down) |
| `\nHybIntMaxIJ` | 40 | results/v4/p6c_interval.json (regenerated, p8_interval_compare.json) |
| `\nHybIntFactorTwoUpTo` | 0.425 | results/v4/p6c_interval.json (regenerated, p8_interval_compare.json) (gamma(b1) * ln r_j >= 2 on every interval with b1 <= 17/40) |
| `\nClassCells` | 77 | results/v4/p6b_na.json[rows] |
| `\nClassCertCells` | 27 | results/v4/p6b_na.json[rows] |
| `\nClassCertWidth` | 4.1\cdot10^{-10} | results/v4/p6b_na.json[rows] |
| `\nClassPosCells` | 75 | results/v4/p6b_na.json[rows] (g_opt > 1e-8) |
| `\nNAoverOptMaxHalfUp` | 2.28 | results/v4/p6b_na.json[rows] |
| `\nNAoverOptMaxFour` | 5.20 | results/v4/p6b_na.json[rows] |
| `\nSPVoverNAMaxAll` | 274 | results/v4/p6b_na.json[rows] |
| `\nSPVoverNAMaxAllCell` | $\beta=0.5$, $n=m=9$, $x=4$ | results/v4/p6b_na.json[rows] |
| `\nSPVoverOptMax` | 305 | results/v4/p6b_na.json[rows] |
| `\nSPVoverOptMaxCell` | $\beta=0.5$, $n=m=9$, $x=4$ | results/v4/p6b_na.json[rows] |
| `\nSPVoverNAMaxHalf` | 131 | results/v4/p6b_na.json[rows] |
| `\nSPVoverNAMaxSix` | 175 | results/v4/p6b_na.json[rows] |
| `\nSPVoverNALowMax` | 4.53 | results/v4/p6b_na.json[rows] |
| `\nNAValidDiff` | 1.3\cdot10^{-15} | results/v4/p6b_na.json[validation] |
| `\nUFSlopesHalf` | 1.30 / 1.42 / 1.96 | results/v4/p6b_na.json[rows] |
| `\nExactLPCells` | 75 | results/v4/p6_rate_lp.json[cells], gap > 1e-8 |
| `\nExactNmax` | 10 | results/v4/p6_rate_lp.json[cells] |
| `\nExactMmax` | 30 | results/v4/p6_rate_lp.json[cells] |
| `\nCollapseCells` | 100 | results/v4/p6_checks.json[C1a] |
| `\nCollapseDiff` | 2.2\cdot10^{-16} | results/v4/p6_checks.json[C1a] |
| `\nRatCertCells` | 27 | results/v4/p6_checks.json[C1b] |
| `\nRatCertWidth` | 3.0\cdot10^{-11} | results/v4/p6_checks.json[C1b] |
| `\nGoptHalfTenOne` | 2.599\cdot10^{-2} | results/v4/p6_rate_lp.json[cells] |
| `\nGoptHalfTenFour` | 5.762\cdot10^{-6} | results/v4/p6_rate_lp.json[cells] |
| `\nBarrierHalfOne` | 49 | formula of thm:barrier evaluated in code/v4_numbers.py (cross-check: PROOF_CHECK_P6A section 4.3) |
| `\nBarrierHalfTwo` | 219 | formula of thm:barrier evaluated in code/v4_numbers.py (cross-check: PROOF_CHECK_P6A section 4.3) |
| `\nBarrierHalfThree` | 764 | formula of thm:barrier evaluated in code/v4_numbers.py (cross-check: PROOF_CHECK_P6A section 4.3) |
| `\nNtwoLo` | 96 | results/v4/p6b_fixf2.json[rows, L=48] |
| `\nNtwoHi` | 99 | results/v4/p6b_fixf2.json[rows, L=48] |
| `\nNtwoHalf` | 0.673 | results/v4/p6b_fixf2.json |
| `\nDeepTwoLo` | 0.97 | results/v4/p6b_lo_deep.json[rows] |
| `\nDeepTwoHi` | 0.98 | results/v4/p6b_lo_deep.json[rows] |
| `\nDeepThreeLo` | 0.98 | results/v4/p6b_lo_deep.json[rows] |
| `\nDeepThreeHi` | 0.99 | results/v4/p6b_lo_deep.json[rows] |
| `\nDeepFourLo` | 0.995 | results/v4/p6b_lo_deep.json[rows] |
| `\nDeepFourHi` | 1.000 | results/v4/p6b_lo_deep.json[rows] |
| `\nKoneaTests` | 12640 | results/v4/p6b_checks.json |
| `\nKonebTests` | 5695 | results/v4/p6b_checks.json |
| `\nKfourTests` | 4000 | results/v4/p6b_checks.json |
| `\nKfiveCases` | 20 | results/v4/p6b_checks.json |
| `\nKfiveRatioMin` | 0.79 | results/v4/p6b_checks.json |
| `\nKfiveRatioMax` | 0.89 | results/v4/p6b_checks.json |
| `\nChecksSec` | 25 | results/v4/p6b_checks.json |
| `\nIndepCerts` | 10 | P6/pc_independent_P6B.json[parts.A] (rows with closed = true) |
| `\nIndepAtwoCases` | 20 | P6/pc_independent_P6B.json[parts.A2] |
| `\nIndepSec` | 402 | P6/pc_independent_P6B.json |
| `\nVideos` | 121 | results/video_macros.tex (video illustration, values unchanged) |
| `\nVideosEv` | 77 | results/video_macros.tex (video illustration, values unchanged) |
| `\nEvents` | 791 | results/video_macros.tex (video illustration, values unchanged) |
| `\nFrames` | 131{,}325 | results/video_macros.tex (video illustration, values unchanged) |
| `\naucAll` | 0.455 | results/video_macros.tex (video illustration, values unchanged) |
| `\naucBMC` | 0.346 | results/video_macros.tex (video illustration, values unchanged) |
| `\naucLAS` | 0.463 | results/video_macros.tex (video illustration, values unchanged) |
| `\naucCDN` | 0.505 | results/video_macros.tex (video illustration, values unchanged) |
| `\nGroups` | 13 | results/video_macros.tex (video illustration, values unchanged) |
| `\ngateA` | 0.238 | results/video_macros.tex (video illustration, values unchanged) |
| `\ngateLoA` | 0.192 | results/video_macros.tex (video illustration, values unchanged) |
| `\ngateHiA` | 0.291 | results/video_macros.tex (video illustration, values unchanged) |
| `\nperA` | 0.796 | results/video_macros.tex (video illustration, values unchanged) |
| `\nperLoA` | 0.760 | results/video_macros.tex (video illustration, values unchanged) |
| `\nperHiA` | 0.831 | results/video_macros.tex (video illustration, values unchanged) |
| `\ngapA` | -0.558 | results/video_macros.tex (video illustration, values unchanged) |
| `\ngapLoA` | -0.631 | results/video_macros.tex (video illustration, values unchanged) |
| `\ngapHiA` | -0.489 | results/video_macros.tex (video illustration, values unchanged) |
| `\ngateB` | 0.471 | results/video_macros.tex (video illustration, values unchanged) |
| `\ngateLoB` | 0.402 | results/video_macros.tex (video illustration, values unchanged) |
| `\ngateHiB` | 0.534 | results/video_macros.tex (video illustration, values unchanged) |
| `\ngapB` | -0.529 | results/video_macros.tex (video illustration, values unchanged) |
| `\ngapLoB` | -0.593 | results/video_macros.tex (video illustration, values unchanged) |
| `\ngapHiB` | -0.465 | results/video_macros.tex (video illustration, values unchanged) |
| `\ngateC` | 0.655 | results/video_macros.tex (video illustration, values unchanged) |
| `\ngateLoC` | 0.594 | results/video_macros.tex (video illustration, values unchanged) |
| `\ngateHiC` | 0.714 | results/video_macros.tex (video illustration, values unchanged) |
| `\ngapC` | -0.345 | results/video_macros.tex (video illustration, values unchanged) |
| `\ngapLoC` | -0.406 | results/video_macros.tex (video illustration, values unchanged) |
| `\ngapHiC` | -0.282 | results/video_macros.tex (video illustration, values unchanged) |
| `\nAlgPerA` | 0.800 | results/video_macros.tex (video illustration, values unchanged) |
| `\nAlgPerLoA` | 0.781 | results/video_macros.tex (video illustration, values unchanged) |
| `\nAlgPerHiA` | 0.820 | results/video_macros.tex (video illustration, values unchanged) |
| `\nAlgGapA` | -0.562 | results/video_macros.tex (video illustration, values unchanged) |
| `\nAlgGapLoA` | -0.613 | results/video_macros.tex (video illustration, values unchanged) |
| `\nAlgGapHiA` | -0.516 | results/video_macros.tex (video illustration, values unchanged) |
| `\nSwCells` | 54 | results/video_macros.tex (video illustration, values unchanged) |
| `\nSwBetter` | 30 | results/video_macros.tex (video illustration, values unchanged) |
| `\nSwWorse` | 6 | results/video_macros.tex (video illustration, values unchanged) |
| `\nSwEqual` | 18 | results/video_macros.tex (video illustration, values unchanged) |
| `\nSwDisjoint` | 1 | results/video_macros.tex (video illustration, values unchanged) |
| `\nAlgAbove` | 0 | results/video_macros.tex (video illustration, values unchanged) |
| `\nAlgCells` | 54 | results/video_macros.tex (video illustration, values unchanged) |
| `\nPosFirst` | 56/75 | results/v4/p8_position_lp.json (code/p8_position_lp.py) |
| `\nPosLast` | 121/162 | results/v4/p8_position_lp.json (code/p8_position_lp.py) |
| `\nPosDiff` | 1/4050 | results/v4/p8_position_lp.json (code/p8_position_lp.py) |
