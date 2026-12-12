# THEORY_P6C_03 — P6C: SS_f (mật độ thăm dò giảm dần trong tầng) và định lý theo khoảng β · 03-12-2026

Khai trước: `P6\PREREG_P6C_03.md` (ghi trước mọi phép tính). Ký hiệu, (H1)–(H5), Bổ đề P6B.0, P6B.3, P6B.4 và chứng chỉ C(β, r, K, I) như `P6\THEORY_P6B_03.md`. Advice last, n = N − m, β = m/N, w(u) = β/(1 − (1−β)u) (= w_t tại u = t/n), r_A = √((1+β)/(1−β)), r_B := 1/(1−β). Mọi kiểm máy: `code\p6c_checks.py` → `results\v4\p6c_checks.json`.

**Sửa sau kiểm độc lập (P8, 03-12-2026, theo `P6\PROOF_CHECK_P6C_03.md`):** M1 — mọi cận dưới in ra được làm tròn **xuống** (mã `code\dround.py`; bảng sinh bởi `code\p6c_tables.py`, `code\p8_regen_interval.py`); m1–m14 sửa tại chỗ, đánh dấu [P8-mk]. Đường dẫn cũ (thư mục kết quả "results4", mã "code4_numbers.py") đã đổi thành `results\v4\…`, `code\v4_numbers.py` (m9). `results\v4\p6c_interval.json` sinh lại bằng một lượt sạch (m8; so sánh ở `results\v4\p8_interval_compare.json`).

**Phạm vi mọi khẳng định dưới đây:** advice last; thứ tự giới hạn "x cố định, m → ∞ (N = m/β nguyên), rồi x → ∞"; **không** có cận ở m hữu hạn; **không** nói gì về vị trí advice khác; định lý có trợ giúp máy chỉ đúng tại các β (hoặc khoảng β) ghi trong bảng của nó.

---

## §1 Chính sách lai H(r_e, i_J; r, f, L)

Cho r_e, r > 1 hữu tỉ, số nguyên i_J ≥ 1, L ≥ 1 và f = (f_1, …, f_L) hữu tỉ không âm với Σ_i f_i = L (mật độ hằng từng ô trên L ô bằng nhau của một tầng; q_i := f_i/L là xác suất ô i). Với x > i_J, J := x − i_J, đặt biên chuẩn hoá (từ cuối):
- α*_{x−j} := r_e^{−j}, j = 0, …, i_J (vùng nông, u_J := r_e^{−i_J});
- α*_{x−i_J−j} := u_J·r^{−j}, j = 0, …, J (vùng sâu; α*_0 = u_J r^{−J}).

Ở cỡ n: A_k := ⌈nα*_k⌉ (0 ≤ k < x), A_x := n + 1, tầng k = {A_{k−1}, …, A_k − 1}. **Tầng nông** (k > x − i_J): một khối thăm dò đều trong tầng (như SS của P6B). **Tầng sâu** (k ≤ x − i_J): chia tầng thành L ô liên tiếp E_{k,1..L} (biên A_{k−1} + ⌈(A_k − A_{k−1})·i/L⌉); chọn ô i với xác suất q_i rồi một khối đều trong ô. Thăm dò độc lập giữa các tầng; T = tập x khối thăm dò; chính sách = G_T của Bổ đề P6B.0 (fallback đều sau lần trúng đầu, pha advised đều). Vì |T| = x ≤ m: G_T thuộc lớp SPV và c(G_T;A) = 1 − x/m (P6B.0). [P8-m11] Với x cố định và m đủ lớn mọi tầng và mọi ô đều khác rỗng (độ dài ô ≈ n·ℓ_k/L → ∞); mọi phát biểu dưới đây chỉ dùng chế độ đó (giới hạn m → ∞), nên không cần quy ước cho ô rỗng.

## §2 Ba bổ đề

**Bổ đề P6C.0 (nới Bellman có ô).** Với tầng nông k dùng b_k của Bổ đề P6B.3. Với tầng sâu k, đặt λ_{k,i} := |E_{k,i}|/n, o_{k,i} := (khối đầu của E_{k,i} − A_{k−1})/n, ℓ_k := Σ_iλ_{k,i}, w̲_k ≤ w(α_{k−1}), w̄_k ≥ w(α_k), pay_k(z) := w̄_k z⁺ − w̲_k z⁻ và

  b_k(δ) := sup_{c ∈ Π_i [0, λ_{k,i}]} { Σ_i (q_i/λ_{k,i}) ∫₀^{c_i} pay_k(δ_{k,i}(c) + (1−β)σ) dσ + (1 − Σ_i q_i c_i/λ_{k,i}) · b_{k+1}(δ + Σ_i c_i − βℓ_k) },
  δ_{k,i}(c) := δ + Σ_{i′<i} c_{i′} − β o_{k,i},

b_{x+1}(δ) := δ + β/n. Khi đó max_S 𝔼L ≤ n·sup{b_1(δ) : δ ∈ [−βα_0, (1−β)α_0]}; mỗi b_k lồi, xác định và liên tục trên cả ℝ, và liên tục đồng thời theo (δ, biên tầng, biên ô, ε).

*Chứng minh.* Như P6B.3; chỉ khác bước một tầng sâu. Cố định S, S_i := S ∩ E_{k,i}, D := D_{A_{k−1}}. Khối y ∈ E_{k,i} được thăm dò với xác suất q_i/|E_{k,i}|. Nếu y ∈ S_i: D_y = D_i + rank(y) − β(y − start_i) ≤ D_i + (1−β)rank(y), với D_i := D + Σ_{i′<i}|S_{i′}| − β(start_i − A_{k−1}) và rank(y) := |S_i ∩ [start_i, y)| ≤ y − start_i. Vì w_y ∈ [w̲_k, w̄_k] nên w_yD_y ≤ pay_k(D_y) ≤ pay_k(D_i + (1−β)rank(y)) (pay_k không giảm), và Σ_{y∈S_i} pay_k(D_i + (1−β)rank(y)) = Σ_{s=0}^{|S_i|−1} pay_k(D_i + (1−β)s) ≤ ∫₀^{|S_i|} pay_k(D_i + (1−β)σ)dσ (tổng Riemann trái của hàm không giảm). Không trúng ở tầng k (xác suất 1 − Σ_i q_i|S_i|/|E_{k,i}|): sống tới A_k với thiếu hụt D + Σ_i|S_i| − β(A_k − A_{k−1}). Chia cho n (pay thuần nhất dương) và quy nạp ngược như P6B.3. Lồi: với c cố định, mỗi tích phân lồi theo δ (pay_k lồi vì w̄_k ≥ w̲_k), b_{k+1}(δ + hằng) lồi theo quy nạp, hệ số không âm; sup của hàm lồi là lồi. Liên tục: viết c_i = γ_iλ_{k,i}, γ ∈ [0,1]^L (compact cố định); (q_i/λ_{k,i})∫₀^{γ_iλ_{k,i}} pay(·)dσ = q_i∫₀^{γ_i} pay(· + (1−β)λ_{k,i}σ′)dσ′ liên tục theo mọi tham số; áp dụng định lý cực đại Berge. □

**Bổ đề P6C.1 (một bước sâu).** Ở biên giới hạn: tầng [u/r, u) với L ô bằng nhau, ℓ = (r−1)u/r, w̲ = w(u/r), w̄ = w(u), u ≤ 1. Giả sử b_next(δ′) ≤ βδ′ + κ(r−1)u trên [−βu, (1−β)u]. Khi đó trên [−βu/r, (1−β)u/r]:

  b(δ) ≤ βδ + ℓ·[T_{r,f}(κ) + π(u)],  π(u) := (1−β)² r u/(r−1),  T_{r,f}(κ) := max_{θ∈[0,1]^L} Φ_κ(θ),

  Φ_κ(θ) := −(β/(2L²)) θᵀMθ + (1/L)Σ_i a_iθ_i + rκ − β²,  M_ii = (1+β)f_i,  M_ik = f_{min(i,k)} (i ≠ k),  a_i = β + f_i(β²(1 − (i−1)/L) − rκ).

T_{r,f} không giảm theo κ.
*Chứng minh.* Đặt c_i = θ_iℓ/L. Đối số của b_next là δ + Σc_i − βℓ ∈ [−βu, (1−β)u] (vì δ khả thi tại u/r và u/r + ℓ = u). Mọi đối số z = δ_i + (1−β)σ của pay là một thiếu hụt khả thi (cận hạng) tại vị trí ≤ u nên z⁺ ≤ (1−β)u; w̲ ≥ β; w̄ − β = w(u) − β ≤ (1−β)u (w lồi, w(0) = β, w(1) = 1: dưới dây cung). Vậy pay(z) ≤ βz + (w̄ − β)z⁺ ≤ βz + (1−β)²u². Phần dư cộng lại ≤ (1−β)²u²·Σ_iq_ic_i/λ_i ≤ (1−β)²u² = ℓπ(u). Phần βz cùng phần tiếp βδ′ + κrℓ: hệ số của βδ là Σ_iq_iθ_i + (1 − Σ_iq_iθ_i) = 1; phần còn lại thuần nhất bậc 1 theo ℓ và bằng ℓ·Φ_κ(θ) (khai triển: β Σ_i f_i[c̃_i(M̃_i − β(i−1)/L) + (1−β)c̃_i²/2] + (1 − Σ_i f_ic̃_i)(β(Σc̃ − β) + rκ) với c̃ = θ/L, M̃_i = Σ_{i′<i}c̃_{i′}; gom bậc hai: −β[(1+β)/2·Σf_ic̃_i² + Σ_{i′<i} f_{i′}c̃_{i′}c̃_i]). T không giảm vì hệ số của κ là r(1 − Σf_iθ_i/L) ≥ 0. □
(Kiểm: với f ≡ 1, max_θ Φ_κ = T_r(κ) của Mệnh đề P6B.2 với mọi L — kiểm chính xác K2 của `p6c_checks.py`.)

**Bổ đề P6C.2 (cực đại chính xác của bậc hai trên hộp).** Cho Φ(θ) = ½θᵀHθ + gᵀθ + c trên [0,1]^L. Tồn tại một điểm cực đại θ* sao cho, với F := {i : 0 < θ*_i < 1} và X := phần bù: H_FF khả nghịch (hoặc F = ∅) và θ*_F là nghiệm duy nhất của H_FFθ_F = −(g_F + H_FXθ*_X), θ*_X ∈ {0,1}^X. Do đó liệt kê mọi (F, θ_X ∈ {0,1}^X) (3^L hệ tuyến tính), giữ nghiệm thuộc [0,1]^F, cho đúng max Φ.
*Chứng minh.* Lấy điểm cực đại θ* có |F| nhỏ nhất. ∂_iΦ(θ*) = 0 với i ∈ F (cực đại trong phần trong theo toạ độ đó). Nếu H_FF suy biến, lấy v ≠ 0 tựa trên F với H_FFv_F = 0: Φ(θ* + tv) = Φ(θ*) + t∇Φ(θ*)·v + (t²/2)vᵀHv = Φ(θ*); tăng |t| tới khi một toạ độ của F chạm 0 hoặc 1 được điểm cực đại có |F| nhỏ hơn — mâu thuẫn. □

## §3 Định lý P6C.1 (chứng minh có trợ giúp máy, số học hữu tỉ chính xác)

**Chứng chỉ C_f(β, r, f, κ, r_e, i_J)** (mọi đại lượng hữu tỉ, kiểm chính xác bằng `code\p6c_cert.py`):
1. (vùng nông) chứng chỉ P6B C(β, r_e, 17, I_e) đạt (`code\p6b_cert.py`, chế độ exact) và i_J ≥ I_e;
2. (vùng sâu) μ_f := κ − T_{r,f}(κ) > 0, T tính chính xác bằng Bổ đề P6C.2;
3. (nhiễu ở mối nối) π(u_J) ≤ μ_f, u_J = r_e^{−i_J};
4. (mối nối) κ̂(r_e)(r_e − 1) ≤ κ(r − 1), κ̂(r_e) := β(1+β)/r_e².

**Định lý P6C.1.** Dưới (H1)–(H5) (advice last), m → ∞ với N = m/β nguyên. Nếu C_f(β, r, f, κ, r_e, i_J) đạt (β, r, r_e hữu tỉ, 1 < r_e < r_A; [P8-m12] chỉ r_e cần < r_A, còn r được phép > r_A và ở mọi chứng chỉ của bảng §3.1 đều > r_A) thì với mọi số nguyên x > i_J:

  limsup_{m→∞}(β − ρ_SPV(N,m,x)) ≤ limsup_{m→∞}(β − r(H;A)) ≤ ((1−β)/β)·[β(1−β) + κ(r−1)]·(r/r_e)^{i_J}·r^{−x},

do đó liminf_{x→∞}(1/x)ln(1/limsup_m(β − ρ_SPV)) ≥ ln r. Các bộ tham số đã chứng nhận: bảng §3.1. [P8-m12] Hằng số chứa thừa số (r/r_e)^{i_J} (log₁₀C ≤ 0,56 ở bảng); phát biểu chỉ là giới hạn lặp và **không** có nội dung ở cỡ hữu hạn: vùng nông cần n ≳ r_e^{i_J}·r^{x−i_J}, riêng vùng nông đã ≳ 3·10²–2·10⁴.

*Chứng minh.* Bổ đề P6B.0: m(β − r(H;A)) ≤ max_S𝔼L + x. Bổ đề P6C.0: max_S𝔼L/n ≤ sup_δ b_1(δ; α^{(m)}, ô^{(m)}, β/n), với lựa chọn cố định w̲_k := w(α_{k−1}), w̄_k := w(α_k) (liên tục theo α). Với x cố định, m → ∞: α^{(m)} → α*, biên ô → i/L, β/n → 0; b_1 là hợp của x bước liên tục (P6C.0) nên limsup_m max_S𝔼L/n ≤ sup_δ b_1(δ; α*, ô*, 0). Ở biên giới hạn: (i) các tầng nông là đúng hình học của P6B với tỉ số r_e; chứng chỉ P6B (điều kiện 1) cho b ≤ βδ + κ_{I_e}ℓ ≤ βδ + κ̂(r_e)ℓ ở độ sâu I_e, Bổ đề P6B.4 lan tới độ sâu i_J: tại u_J, b(δ) ≤ βδ + κ̂(r_e)(r_e − 1)u_J ≤ βδ + κ(r − 1)u_J (điều kiện 4). (ii) Vùng sâu: quy nạp theo Bổ đề P6C.1 với mức cố định κ: nếu b tại u ≤ βδ + κ(r−1)u thì b tại u/r ≤ βδ + ℓ[T_{r,f}(κ) + π(u)] ≤ βδ + ℓ[T_{r,f}(κ) + π(u_J)] ≤ βδ + ℓκ = βδ + κ(r−1)(u/r) (π giảm khi u giảm; điều kiện 2–3). (iii) Tại α*_0 = u_J r^{−J}: sup_{δ ≤ (1−β)α*_0} b_1 ≤ [β(1−β) + κ(r−1)]α*_0, và α*_0 = (r/r_e)^{i_J} r^{−x}. Cộng lại, dùng n/m = (1−β)/β và x/m → 0. Bất đẳng thức đầu vì H ∈ SPV. □

### 3.1 Chứng chỉ đã chạy (`results\v4\p6c_cert.json`; tham số `results\v4\p6c_specs.json`)

Tham số chọn bằng dấu phẩy động (E1 `code\p6c_explore.py` → E2 `code\p6c_e2.py`, không tin cậy), r = số hữu tỉ ≤ 0,995·r_max(L) của E1 (khai trước); **chỉ kiểm chính xác được tính** (`code\p6c_cert.py:certify_hybrid`, Fraction; vùng nông = `code\p6b_cert.py` chế độ exact, K = 17). Cả 10 dòng **đóng**. [P8-M1] Các cột ln r, r/r_B, ln r/ln r_B làm tròn **xuống** 5 chữ số, log₁₀C làm tròn lên (giá trị đủ: `results\v4\p6c_cert.json`). "M ⪰ 0 = không" (7/10 dòng: cả 5 dòng L = 8 và L = 6 tại β = 3/5, 3/4) nghĩa là Φ_κ không lõm theo θ: max trên hộp vẫn chính xác nhờ Bổ đề P6C.2 (liệt kê 3^L hệ) — đó là chỗ dừng (a) của P6B được xử lý.

| β | L | r | f (L ô, Σ = L) | κ | r_e | I_e | i_J | μ_f | π(u_J) | M ⪰ 0 | điểm KKT | **ln r** | r/r_B | ln r / ln r_B | log₁₀C (≤) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 3/10 | 8 | 826/585 | 1163/1000, 1111/1000, 17/16, 2033/2000, 973/1000, 931/1000, 1781/2000, 341/400 | 16239/83215 | 65/49 | 30 | 32 | 1.99e-04 | 1.99e-04 | không | 1097 | **0.34498** | 0.98837 | 0.96721 | 0.34 |
| 2/5 | 8 | 5713/3492 | 2477/2000, 289/250, 2167/2000, 407/400, 383/400, 901/1000, 847/1000, 799/1000 | 18983/90188 | 235/156 | 24 | 24 | 1.13e-04 | 4.97e-05 | không | 2021 | **0.49226** | 0.98161 | 0.96367 | 0.44 |
| 1/2 | 8 | 7478/3851 | 167/125, 1207/1000, 2213/2000, 407/400, 469/500, 1727/2000, 1607/2000, 91/125 | 1207/6026 | 307/178 | 17 | 17 | 2.84e-04 | 4.87e-05 | không | 2639 | **0.66363** | 0.97091 | 0.95741 | 0.52 |
| 3/5 | 8 | 7879/3311 | 567/400, 127/100, 2289/2000, 1027/1000, 37/40, 167/200, 1497/2000, 253/400 | 2318/12541 | 199/100 | 9 | 11 | 2.11e-04 | 1.42e-04 | không | 2251 | **0.86695** | 0.95185 | 0.94615 | 0.55 |
| 3/4 | 8 | 7869/2167 | 1629/1000, 1389/1000, 599/500, 1033/1000, 1767/2000, 1517/2000, 607/1000, 251/500 | 12151/95395 | 305/116 | 5 | 6 | 6.69e-04 | 2.61e-04 | không | 1187 | **1.28958** | 0.90782 | 0.93024 | 0.56 |
| 3/10 | 6 | 968/687 | 577/500, 543/500, 2049/2000, 1931/2000, 1823/2000, 1717/2000 | 6818/34267 | 65/49 | 30 | 36 | 6.89e-05 | 6.45e-05 | có | 220 | **0.34289** | 0.98631 | 0.96137 | 0.41 |
| 2/5 | 6 | 5090/3121 | 489/400, 1123/1000, 129/125, 1897/2000, 109/125, 401/500 | 18917/89899 | 235/156 | 24 | 24 | 2.28e-04 | 4.99e-05 | có | 340 | **0.48912** | 0.97853 | 0.95751 | 0.40 |
| 1/2 | 6 | 2985/1543 | 2607/2000, 1163/1000, 83/80, 1853/2000, 207/250, 1483/2000 | 19461/95639 | 307/178 | 17 | 17 | 9.19e-05 | 4.89e-05 | có | 371 | **0.65987** | 0.96727 | 0.95199 | 0.50 |
| 3/5 | 6 | 7005/2957 | 2801/2000, 1201/1000, 1037/1000, 1801/2000, 313/400, 1357/2000 | 12267/66281 | 199/100 | 9 | 10 | 3.76e-04 | 2.84e-04 | không | 370 | **0.86244** | 0.94758 | 0.94123 | 0.46 |
| 3/4 | 6 | 5195/1449 | 3167/2000, 2577/2000, 419/400, 213/250, 697/1000, 1063/2000 | 12879/99082 | 305/116 | 5 | 6 | 6.57e-04 | 2.62e-04 | không | 251 | **1.27682** | 0.89630 | 0.92103 | 0.53 |

**Kết luận Định lý P6C.1 (đã chứng minh, có trợ giúp máy, tại 5 giá trị β, advice last, giới hạn lặp):** số mũ lớp SPV ≥ ln r với r ở bảng; tốt nhất (L = 8): β = 0,3: **0,34498**; 0,4: **0,49226**; 0,5: **0,66363**; 0,6: **0,86695**; 0,75: **1,28958** (ba chữ số, làm tròn xuống: 0,344 / 0,492 / 0,663 / 0,866 / 1,289) — tức ≥ 96,7 / 96,3 / 95,7 / 94,6 / 93,0 % của ln(1/(1−β)) (so với P6B.1: 0,281 / 0,405 / 0,545 / 0,692 / 0,972). [P8-M1: các số cũ 0,3450 / 0,4923 / 0,8670 / 1,2896 và 96,4 % là làm tròn lên.]

## §4 Mệnh đề P6C.2 — họ một thăm dò mỗi tầng không có điểm bất động tại r_B (mô hình trọng số hằng)

**Mô hình** (như Mệnh đề P6B.2, chỉ đổi luật thăm dò): mô hình trọng số hằng của vùng sâu (w ≡ β), một tầng chuẩn hoá [0,1), tầng sau dài r, **một** điểm thăm dò có mật độ f ∈ L¹([0,1)) (f ≥ 0, ∫f = 1), đối thủ chọn S ⊆ [0,1) đo được; thế tiếp βD + κr. Ánh xạ tầng: T_{r,f}(κ) := sup_S Φ_κ(S), Φ_κ(S) := β∫_S f(y)(|S ∩ [0,y)| − βy)dy + (1 − ∫_Sf)(β(|S| − β) + rκ). (Với f hằng từng ô, T_{r,f} trùng với max của Bổ đề P6C.1: trong một ô, dồn đầu ô là tối ưu với khối lượng ô cho trước.)

**Mệnh đề P6C.2** (mô hình trọng số hằng). Với mọi f như trên và mọi κ ≥ 0: T_{r_B,f}(κ) > κ. Hệ quả: tập {r > 1 : T_{r,f} có điểm bất động} là **rỗng hoặc** một khoảng (1, r_max(f)] với **r_max(f) < r_B**. [P8-m1: tập có thể rỗng, ví dụ f tập trung trên [0, δ) với δ < 1 − β: S = [δ, 1) cho Φ = β(1−δ−β) + rκ > κ với mọi r > 1; khi đó r_max(f) không xác định.]

*Chứng minh.* (Nới sang mật độ.) Với s ∈ L^∞([0,1);[0,1]) đặt Φ_κ(s) := β∫f s(S(y) − βy)dy + (1 − ∫fs)(β(∫s − β) + rκ), S(y) := ∫₀^y s. Mọi s là giới hạn yếu-* của các chỉ hàm 1_{S_j} (lược mịn); khi đó S_j(y) → S(y) đều theo y và ∫f1_{S_j}G_j → ∫fsG với G_j → G đều, f ∈ L¹; nên Φ_κ(1_{S_j}) → Φ_κ(s) và T_{r,f}(κ) ≥ sup_s Φ_κ(s). Chỉ cần tìm s với Φ_κ(s) > κ.
(Khai triển đúng.) Tại r = r_B, (1−β)r_B = 1. Với s = β + η (|η| ≤ min(β, 1−β)), H(y) := ∫₀^yη, F̄(t) := ∫_t^1 f: Φ_κ là bậc hai theo s nên
  Φ_κ(β + η) − κ = ∫₀^1 η(t)·h(t)dt + Q(η),  h(t) := β²F̄(t) + β(1−β) − r_Bκ f(t),  Q(η) := −β∫₀^1 f(y)η(y)(∫_y^1 η(t)dt)dy
(dùng ∫fH = ∫ηF̄ và ∫fs = β + ∫fη).
(Trường hợp 1: h không bằng 0 h.k.n.) η := ε·sgn(h): Φ_κ − κ ≥ ε∫|h| − βε² > 0 với ε nhỏ (|Q| ≤ β ε²).
(Trường hợp 2: h = 0 h.k.n.) Nếu κ = 0 thì h ≥ β(1−β) > 0 — loại. Vậy f = (β²F̄ + β(1−β))/(r_Bκ) h.k.n., liên tục tuyệt đối; φ := β²F̄ + β(1−β) thoả φ′ = −β²φ/(r_Bκ), φ(0) = β, φ(1) = β(1−β), nên **f(t) = (ln r_B/β)·(1−β)^t** (giảm ngặt). Lấy η := ε(1_{[0,h)} − 1_{[1−h,1)}), 0 < h < ½, 0 < ε ≤ min(β, 1−β) (thêm sự kiện ở đầu tầng, bớt ở cuối, |S| không đổi). Với y ∈ [0,h): ∫_y^1η = ε(h − y) − εh = −εy; với y ∈ [1−h,1): ∫_y^1η = −ε(1−y); nên
  Q(η) = βε²[∫₀^h f(y)·y dy − ∫_{1−h}^1 f(y)(1 − y)dy] ≥ βε²h²(f(h) − f(1−h))/2 > 0
  (f giảm ngặt: ∫₀^h f y ≥ f(h)h²/2, ∫_{1−h}^1 f(1−y) ≤ f(1−h)h²/2). Vậy Φ_κ − κ = Q(η) > 0.
(Hệ quả, [P8-m1].) Gọi R_f := {r > 1 : T_{r,f}(κ) ≤ κ với một κ ≥ 0} (đúng điều kiện mà chứng chỉ C_f dùng). T_{r,f}(κ) chỉ phụ thuộc (r, κ) qua tích rκ và là sup của các hàm affine theo rκ, nên lồi, hữu hạn, do đó liên tục theo (r, κ); nó không giảm theo r (hệ số (1 − ∫fs)κ ≥ 0). Vì T không giảm theo r, r ∈ R_f và 1 < r′ < r kéo theo r′ ∈ R_f. Nếu r_k ∈ R_f, r_k → r* > 1 với κ_k tương ứng, thì κ_k ≤ β²/(r_k − 1) (lấy S = ∅: T ≥ rκ − β²) bị chặn, một dãy con κ_k → κ* và tính liên tục cho T_{r*,f}(κ*) ≤ κ*: R_f đóng trong (1, ∞). Vậy R_f rỗng hoặc là (1, r_max(f)]; r_B ∉ R_f theo phần chính, và không r > r_B nào thuộc R_f vì R_f đóng xuống dưới. □

**Mệnh đề P6C.3 (khoảng cách đều).** Cùng mô hình. Đặt ε₀ := min(β, 1−β), ρ_A := r_Aβ²/(r_A − 1), c₀ := β³(1−β)/(128ρ_A),
  c(β) := min{ βε₀²c₀/(2ρ_A), ε₀c₀/2, c₀²/(4β) },   r̄(β) := r_B·(1 − c(β)(r_A − 1)/β²) < r_B.
Với mọi r > r̄(β), mọi mật độ f và mọi κ ≥ 0: T_{r,f}(κ) > κ. Vậy sup_f r_max(f) ≤ r̄(β) < r_B: trong mô hình trọng số hằng, **không** họ dừng nào "một thăm dò mỗi tầng, tỉ số r cố định, cùng mật độ f ở mọi tầng" có điểm bất động affine ở tỉ số > r̄(β). Ngoài ra r̄(β) > r_A với mọi β ∈ (0,1). [P8-m3] Gọi 𝓕 là họ chính sách của mô hình gồm, với mỗi số nguyên x, x tầng hình học tỉ số r (a_j = r^{j−x}, a_x = 1, một điểm thăm dò mỗi tầng với cùng mật độ f), với mọi r > 1 và mọi f; khi đó trong mô hình này, với mọi chính sách của 𝓕, liminf_x (1/x)·ln(1/sup_S 𝔼Λ_β) ≤ ln r̄(β) < ln(1/(1−β)).

*Chứng minh.* (r̄ > r_A, [P8-m2].) r̄ > r_A ⇔ c(β)(r_A − 1)/β² < 1 − r_A/r_B = 1 − √(1−β²), và 1 − √(1−β²) ≥ β²/2; nên đủ chứng minh c(β)(r_A − 1) < β⁴/2. Ta có c₀ = β³(1−β)(r_A−1)/(128 r_Aβ²) = β(1−β)(r_A−1)/(128 r_A) và c(β) ≤ c₀²/(4β) = β(1−β)²(r_A−1)²/(65536 r_A²). Vì r_A − 1 = (r_A² − 1)/(r_A + 1) ≤ (r_A² − 1)/2 = β/(1−β), được c(β)(r_A − 1) ≤ β(1−β)²β³/((1−β)³·65536 r_A²) = β⁴/(65536(1−β)r_A²) = β⁴/(65536(1+β)) < β⁴/2. (Kiểm số Q9 ở 5 β và lưới 999 điểm của người kiểm khớp.)
(T > κ.) Cho r > r̄(β); theo bước trên r > r_A. Nếu κ > β²/(r−1): S = ∅ cho T ≥ rκ − β² > κ. Giả sử 0 ≤ κ ≤ β²/(r−1), nên rκ ≤ rβ²/(r−1) ≤ ρ_A (giảm theo r). Khai triển đúng (như P6C.2, nay ở r tuỳ ý): với |η| ≤ ε₀,
  Φ_κ(β + η) − κ = −κ(1 − (1−β)r) + ∫η h_r + Q(η),  h_r := β²F̄ + β(1−β) − rκf,  |Q(η)| ≤ β‖η‖²_∞.
Gọi G := sup_{|η|≤ε₀}(∫ηh_r + Q(η)) và a := ∫|h_r|.
(A) η = ε·sgn(h_r), ε = min(ε₀, a/(2β)): G ≥ εa − βε² ≥ min(ε₀a/2, a²/(4β)).
(B) η = ±ε₀(1_{[0,½)} − 1_{[½,1)}), dấu chọn để ∫ηh_r ≥ 0: G ≥ Q(η) = βε₀²∫₀^½(f(y) − f(1−y))y dy. Khi κ > 0, rκf = β²F̄ + β(1−β) − h_r nên
  rκ∫₀^½(f(y) − f(1−y))y dy ≥ β²J − a/2,  J := ∫₀^½(F̄(y) − F̄(1−y))y dy = ∫₀^1 f(s)·min(s,1−s)²/2 ds ≥ (1/32)∫_{1/4}^{3/4}f,
  và rκ∫_{1/4}^{3/4}f = ∫_{1/4}^{3/4}(β²F̄ + β(1−β) − h_r) ≥ β(1−β)/2 − a.
Nếu a ≤ c₀ (≤ β(1−β)/4): β²J ≥ β²(β(1−β)/4)/(32ρ_A) = c₀, nên G ≥ βε₀²(c₀ − a/2)/(rκ) ≥ βε₀²c₀/(2ρ_A). Nếu a > c₀ (gồm κ = 0, khi h_r ≥ β(1−β)): theo (A), G ≥ min(ε₀c₀/2, c₀²/(4β)). Vậy G ≥ c(β).
Điểm bất động (T_{r,f}(κ) ≤ κ) đòi κ(1 − (1−β)r) ≥ G ≥ c(β); với κ ≤ β²/(r−1): 1 − (1−β)r ≥ c(β)(r−1)/β² ≥ c(β)(r_A − 1)/β², tức r ≤ r̄(β).
(Số mũ của họ 𝓕, [P8-m3].) Như chứng minh Mệnh đề P6B.2(a) (pay tuyến tính trong mô hình nên ánh xạ tầng biến đúng βD + κℓ_{j+1} thành βD + T_{r,f}(κ)ℓ_j): sup_S 𝔼Λ_β = β(1−β)a₀ + ℓ₁κ₁, với κ_{x+1} := 0, κ_j := T_{r,f}(κ_{j+1}), a₀ = r^{−x}, ℓ₁ = (r−1)r^{−x}. Ta có T_{r,f} ≥ 0 (S = [0,1) cho Φ = β(1−β)∫f(y)y dy ≥ 0), nên κ₁ ≥ 0 và sup_S 𝔼Λ_β ≥ β(1−β)r^{−x}: với r ≤ r̄(β), liminf_x(1/x)ln(1/sup_S 𝔼Λ_β) ≤ ln r ≤ ln r̄(β). Với r > r̄(β): T_{r,f} liên tục, không giảm và T(κ) > κ với mọi κ ≥ 0, nên dãy k_0 := 0, k_{i+1} := T(k_i) tăng ngặt và không bị chặn (nếu bị chặn thì hội tụ tới một điểm bất động — mâu thuẫn); gọi j₀ (chỉ phụ thuộc r, f) là chỉ số đầu tiên với k_{j₀} ≥ β²/(r−1) + 1. Với x ≥ j₀: κ_{x+1−j₀} = k_{j₀}, và từ T(κ) ≥ rκ − β² (S = ∅) được κ_j − β²/(r−1) ≥ r(κ_{j+1} − β²/(r−1)), nên κ₁ ≥ r^{x−j₀} và sup_S 𝔼Λ_β ≥ ℓ₁κ₁ ≥ (r−1)r^{−j₀} > 0 với mọi x: số mũ 0. Hai trường hợp cho khẳng định về 𝓕. □

**Đọc.** (i) P6C.2 và P6C.3 là phát biểu về **mô hình trọng số hằng của vùng sâu** và về **phương pháp điểm bất động affine** (bước từ "không có điểm bất động" tới số mũ của họ 𝓕 nay nằm trong chứng minh, [P8-m3]), **không** phải về trò chơi AwP (cùng giới hạn như P6B.2, luật M2). [P8-m13] Phát biểu chặt được phép về **phương pháp**: không chứng chỉ dạng C_f nào (thế affine, một thăm dò mỗi tầng, cùng f) đóng được với r > r̄(β), vì điều kiện 2 của C_f chính là T_{r,f}(κ) < κ của mô hình. (ii) Hằng số c(β) rất nhỏ (Q9: r̄/r_B = 1 − 10⁻⁶ bậc), nên P6C.3 chỉ là **định tính**: nó loại trừ "với mọi ε" cho họ dừng một-thăm-dò, không cho cận định lượng có ích; khoảng cách thực (2–8 % r_B ở L nhỏ) là số (§6). (iii) Không xét họ không dừng (f, r đổi theo tầng) và họ nhiều thăm dò mỗi tầng (hướng 3, §6). (iv) Bậc một xác định đúng dạng mật độ mũ (1−β)^t — khớp f* của N2 (β = 0,3: 1,19 → 0,85).

## §5 Việc 2 — định lý theo khoảng β

**Bổ đề P6C.4 (chứng chỉ khoảng).** Cho khoảng hữu tỉ [b₀, b₁] ⊂ (0,1), r hữu tỉ với 1 < r < r_A(b₀), K nút cố định d_k trên [−b₁, 1−b₀] (không phụ thuộc β). Đặt U_0(k) := d_k và, với i ≥ 1, U_i(k) := cận trên (làm tròn lên bội 2⁻⁶⁴) của
  max_{g∈[0,1]} { ∫₀^g pay_i⁺(d_k + A⁺σ)dσ + (1−g)·r·max_{v ∈ [d′_{b₁}(g), d′_{b₀}(g)]} Ū_{i−1}(v) },
với pay_i⁺(z) := w̄_i z⁺ − w̲_i z⁻, w̄_i ≥ w(b₁; r^{1−i}), w̲_i ≤ w(b₀; r^{−i}), A⁺ := (1−b₀)(r−1), d′_β(g) := (d + (r−1)(g−β))/r, Ū_{i−1} := nội suy tuyến tính từng khúc của U_{i−1}. Khi đó với mọi β ∈ [b₀, b₁], mọi i và mọi δ khả thi: b_i^β(δ) ≤ Ū_i(δ), trong đó b_i^β là giá trị Bellman nới của Bổ đề P6B.3 ở biên hình học tỉ số r (chuẩn hoá theo a_i = r^{−i}).
*Chứng minh.* Quy nạp theo i. b_i^β lồi và xác định trên cả ℝ (P6B.3) nên b_i^β ≤ nội suy tuyến tính các giá trị nút của nó ≤ Ū_i khi b_i^β(d_k) ≤ U_i(k) với mọi k; miền khả thi [−β, 1−β] ⊂ [−b₁, 1−b₀]. Bước một tầng (dạng P6B.3 với khối lượng chiếm g): pay không giảm theo z, theo w̄ và không tăng theo w̲; w(β; u) tăng theo β và theo u nên w(β; u) ∈ [w̲_i, w̄_i] trên tầng i với mọi β ∈ [b₀, b₁]; hệ số hạng (1−β) ≤ 1−b₀ và σ ≥ 0 nên pay(d + (1−β)(r−1)σ) ≤ pay_i⁺(d + A⁺σ); đối số tiếp d′_β(g) giảm theo β nên nằm trong cửa sổ [d′_{b₁}(g), d′_{b₀}(g)], và giả thiết quy nạp cho b_{i−1}^β ≤ Ū_{i−1} ≤ max cửa sổ. Max của hàm tuyến tính từng khúc trên cửa sổ đạt ở đầu cửa sổ hoặc ở nút trong cửa sổ; trên mỗi khoảng con của g giữa các điểm gãy (z = 0, đầu cửa sổ đi qua nút) mục tiêu là max của các đa thức bậc ≤ 2 theo g, max được tính chính xác (Fraction). □

**Chứng chỉ khoảng CI(b₀, b₁, r, K, I):** κ_I := max_k max_{β∈{b₀,b₁}} (U_I(k) − βd_k)/(r−1) ≤ κ̂(b₀) := b₀(1+b₀)/r² và π_{I+1}(b₀) := (1−b₀)² r^{−I}·r/(r−1) < μ(b₀) := (b₀/2)((1+b₀)/r² − (1−b₀)).

**Định lý P6C.5 (theo khoảng β).** Nếu CI(b₀, b₁, r, 17, I) đạt thì với **mọi β hữu tỉ ∈ [b₀, b₁]** (m → ∞ với N = m/β nguyên), mọi số nguyên x ≥ I: limsup_m(β − ρ_SPV(N,m,x)) ≤ limsup_m(β − r(SS_x(r);A)) ≤ ((1−β)/β)[β(1−β) + κ̂(β)(r−1)]·r^{−x}; do đó số mũ lớp SPV (advice last, giới hạn lặp) ≥ ln r trên cả khoảng.
*Chứng minh.* Với β cố định trong khoảng: (U_I − βd)/(r−1) affine theo β nên max trên [b₀,b₁] đạt ở đầu mút; vậy b_I^β(δ) ≤ βδ + κ_I(r−1) với κ_I ≤ κ̂(b₀) ≤ κ̂(β) (κ̂ tăng theo β). μ(β) tăng theo β trên {μ ≥ 0} (đạo hàm = ½((1+β)/r² − (1−β)) + (β/2)(1/r² + 1) > 0) và π giảm theo β, nên π_{I+1}(β) ≤ π_{I+1}(b₀) < μ(b₀) ≤ μ(β); r < r_A(b₀) ≤ r_A(β). Đây đúng là điều kiện của chứng chỉ P6B tại β với cùng I; phần còn lại là chứng minh Định lý P6B.1 (P6B.4, Berge, P6B.0) nguyên văn. □

### 5.1 Kết quả phủ (`results\v4\p6c_interval.json`, bảng đủ 60 dòng: `results\v4\p6c_interval_table.md`)

Cách chạy (khai trước §3 của PREREG; danh sách θ cố định trong mã trước khi chạy): `python code\p6c_interval.py cover2 <β_lo> <β_hi> 1/100`; mỗi khoảng độ rộng 1/100, r = số hữu tỉ (mẫu 2000) ngay dưới θ·r_A(β₀) với θ đầu tiên đóng trong (0,995; 0,99; 0,98; 0,97; 0,96; 0,95; 0,93; 0,9); chia đôi nếu không θ nào đóng (tới 1/2000). Kiểm đầu: khoảng suy biến tái lập đúng chứng chỉ P6B (β = 0,3 / 0,5 / 0,75: I = 26 / 17 / 8).

| Dải | số khoảng | đóng | chia đôi | min ln r / ln r_A(β) (mọi β trong dải) | min ln r / ln(1/(1−β)) | I |
|---|---|---|---|---|---|---|
| [0,3; 0,75] (tối thiểu) | 45 | **45** | 0 | 0,869 | 0,682 | 6–64 |
| [0,75; 0,9] (thêm) | 15 | **15** | 0 | 0,962 | 0,615 | 3–5 |
| [0,1; 0,3] (thêm) | — | **chưa phủ** | — | — | — | — |

Theo dải con (tỉ số tại đầu β₁ của mỗi khoảng, nơi cận yếu nhất, làm tròn xuống — [P8-M1]): [0,3; 0,35): ≥ 0,869·ln r_A; [0,35; 0,42): ≥ 0,915; [0,42; 0,46): ≥ 0,951; [0,46; 0,9]: ≥ 0,962·ln r_A. (Cột "min ln r / ln r_A(β)" của bảng trên cũng là cực tiểu tại β₁; bảng khoảng nay có thêm cột ln r / ln r_A(β₁).) [P8-m6] Độ sát: danh sách θ dừng ở 0,995 nên ở β ≥ 0,46 cận không sát (ví dụ người kiểm: [37/50, 3/4] đóng cả với r = 1293/500 = 0,9996·r_A(0,74)); cực tiểu 0,8697 đến từ [0,30; 0,35] (θ = 0,97, khoảng rộng 1/100) và khoảng hẹp hơn sẽ nâng nó. Không ảnh hưởng tính đúng.

**Hệ quả P6C.6 (Việc 2: PASS trên dải tối thiểu).** Dưới (H1)–(H5), advice last, giới hạn lặp: với **mọi β hữu tỉ ∈ [0,3; 0,9]**, số mũ của lớp SPV (bằng SS_x(r_j), r_j của khoảng chứa β) ≥ ln r_j ≥ 0,869·ln r_A (≥ 0,96·ln r_A khi β ≥ 0,46). [P8-m5] Tại các β cũ của P6B.1 trong dải, cận khoảng (lấy khoảng tốt hơn khi β là đầu mút chung) thấp hơn cận điểm ≤ 0,94 % ở β = 0,3…0,8, nhưng **3,75 % tại β = 0,9** (chỉ thuộc một khoảng: 1,4168 so với 1,4720); lấy khoảng xấu hơn: tới 3,48 % (β = 0,4) — cận điểm vẫn đúng và được giữ. [P8-m10] "β hữu tỉ" là hạn chế **của mô hình**, không của chứng chỉ: β = m/N luôn hữu tỉ và giới hạn m → ∞ với β cố định đòi N = m/β nguyên. Các bất đẳng thức của chứng chỉ khoảng đúng cho mọi β **thực** trong [b₀, b₁]. Chưa chứng minh (không khẳng định): phiên bản đều theo β (dãy m/N thay đổi trong khoảng, hoặc m/N → β vô tỉ).
Ghi chú [0,1; 0,3]: lượt chạy đầu (03-12 07:28) dùng θ·r_A, ở β ≈ 0,1 cho r < 1 và một dòng "đóng" vô nghĩa (cùng lỗi P7 đã gặp ở P6B); đã thêm chặn r ≤ 1 → không đóng, dừng lượt đó, **không dùng** kết quả nào của nó. (Lệnh dừng không giết tiến trình Python con: lượt đó chạy tiếp tới 07:50 và ghi một mục `cover2 [1/10, 3/10]` (85 khoảng lá, 61 không đóng, có dòng r < 1) vào JSON; đã xoá mục này, ghi lại ở khoá `removed_entries`; log còn ở `results\v4\p6c_interval_ext_run.log`.) Thử tay: khoảng [0,1; 0,101] với r = 53/50 đóng (I = 141), [0,1; 0,11] với r = 21/20 không đóng tới I = 400 — dải β nhỏ cần khoảng hẹp; xem §7.

### 5.2 Định lý P6C.1 theo khoảng β (phần lai)

**Bổ đề P6C.7 (Φ lõm theo β).** Với f, r, κ cố định và mọi θ ∈ [0,1]^L, β ↦ Φ_κ(θ; β) là đa thức bậc ≤ 2 (M tuyến tính theo β) và ∂²Φ/∂β² = −(1/L²)Σ_i f_iθ_i² + (2/L)Σ_i f_i(1 − (i−1)/L)θ_i − 2 ≤ (2/L)Σf_i − 2 = 0. Do đó với β ∈ [b₀, b₁]: Φ_κ(θ; β) ≤ Φ_κ(θ; b₀) + (β − b₀)∂_βΦ_κ(θ; b₀), vế phải affine theo β, nên
  max_{β∈[b₀,b₁]} T_{r,f}(κ; β) ≤ T_int := max{ max_θ Φ_κ(θ; b₀), max_θ [Φ_κ(θ; b₀) + (b₁ − b₀)∂_βΦ_κ(θ; b₀)] },
hai cực đại hộp tính chính xác bằng Bổ đề P6C.2. (Đạo hàm theo β: ∂H = −(M + β·diag f)/L², ∂g_i = (1 + 2βf_i(1 − (i−1)/L))/L, ∂c = −2β, với Φ = ½θᵀHθ + gᵀθ + c, H = −(β/L²)M.)

**Chứng chỉ khoảng lai CH(b₀, b₁; r, f, κ, r_e):** (1) CI(b₀, b₁, r_e, 17, I_e) của §5 đóng; (2) μ_int := κ − T_int > 0; (3) π(u_J; b₀) ≤ μ_int với u_J = r_e^{−i_J}, i_J ≥ I_e; (4) κ̂(r_e; b₁)(r_e − 1) ≤ κ(r − 1) (κ̂(r_e; β) = β(1+β)/r_e² tăng theo β).
**Hệ quả P6C.8.** Nếu CH đạt thì kết luận của Định lý P6C.1 đúng cho **mọi β hữu tỉ ∈ [b₀, b₁]** với cùng (r, f, κ, r_e, i_J). *Chứng minh.* Với mỗi β trong khoảng: (1) + Định lý P6C.5 cho phần nông với I_e (κ_I ≤ κ̂(r_e; β)); (4) vì κ̂ tăng theo β; (2) vì T_{r,f}(κ; β) ≤ T_int; (3) vì π giảm theo β. Đó là đủ bốn điều kiện của C_f tại β; phần còn lại là chứng minh Định lý P6C.1. □

Kết quả (`python code\p6c_interval.py hybrid 3/10 3/4 1/40 6`, L = 6, tham số chọn tại b₀, chia đôi tới 1/200): **18/18 khoảng rộng 1/40 phủ [0,3; 0,75] đóng, không chia đôi** (224 s; lượt sinh lại sạch P8: 232 s, kết quả trùng từng khoảng; bảng: `results\v4\p6c_interval_hybrid_table.md`). Với mọi β hữu tỉ trong dải: số mũ lớp SPV ≥ ln r_j ≥ **0,860·ln(1/(1−β))** (theo khoảng, ln r / ln(1/(1−β₁)) từ 0,860 tới 0,886, làm tròn xuống; [P8-M1]: số cũ 0,861 là làm tròn lên của 0,8608), tức cao hơn cận đều P6C.5 trên cùng khoảng 1,198–1,322 lần nếu so với cận đều nhỏ nhất trên các khoảng đều chồng lên (1,117–1,262 nếu so với cận đều lớn nhất); i_J ≤ 40. Tham số chọn tại β₀ với L = 6 (không phải L = 8) và độ rộng 1/40 nên thấp hơn cận điểm 93–97 % ở §3.1; khoảng hẹp hơn hoặc L = 8 sẽ cho cao hơn (chưa chạy).
Sự cố: lượt chạy đầu của mục này (08:01) bị TaskStop dừng nhưng tiến trình Python con không chết; nó chạy song song với lượt thứ hai (08:53–08:59, vi phạm "một tiến trình nặng mỗi lúc" ~6 phút, RAM trống > 11 GB) và ghi JSON cuối cùng bằng phiên bản mã cũ. Đã xoá bản ghi đó và **chạy lại sạch** (kết quả trên; khớp từng khoảng với hai lượt trước về đóng/không đóng).

## §6 Kết quả số (E1, hướng 3) — bằng chứng số, không phải định lý

**E1** (`code\p6c_explore.py`, dấu phẩy động; `results\v4\p6c_explore.json`): r_max(L) của họ một-thăm-dò-mỗi-tầng với f hằng trên L ô, đối thủ θ ∈ [0,1]^L **chính xác** (liệt kê 3^L, mặt cắt LP theo f, tìm κ một chiều). Ô: r_max/r_B (trong ngoặc: ln r_max / ln r_B). Kiểm: f ≡ 1 cho đúng r_A (sai số < 4·10⁻⁵, L = 2, 3, 4).

| β | r_A/r_B | L = 2 | L = 3 | L = 4 | L = 6 | L = 8 | f* (L = 8) |
|---|---|---|---|---|---|---|---|
| 0.3 | 0.9539 | 0.9752 (0.930) | 0.9830 (0.952) | 0.9871 (0.964) | 0.9913 (0.975) | 0.9933 (0.981) | 1.16 → 0.85 |
| 0.4 | 0.9165 | 0.9538 (0.907) | 0.9681 (0.937) | 0.9756 (0.952) | 0.9834 (0.967) | 0.9865 (0.973) | 1.24 → 0.80 |
| 0.5 | 0.8660 | 0.9236 (0.885) | 0.9469 (0.921) | 0.9592 (0.940) | 0.9721 (0.959) | 0.9758 (0.965) | 1.34 → 0.73 |
| 0.6 | 0.8000 | 0.8824 (0.863) | 0.9172 (0.906) | 0.9361 (0.928) | 0.9523 (0.947) | 0.9566 (0.952) | 1.42 → 0.63 |
| 0.75 | 0.6614 | 0.7887 (0.829) | 0.8482 (0.881) | 0.8816 (0.909) | 0.9008 (0.925) | 0.9124 (0.934) | 1.63 → 0.50 |

Đọc: (i) r_max(L) tăng theo L, chậm dần: ở β = ½ khoảng thiếu 1 − r_max/r_B = 0,076 / 0,053 / 0,041 / 0,028 / 0,024 (L = 2…8) — giảm gần 1/L tới L = 6 rồi chậm lại; khớp Mệnh đề P6C.3 (có khoảng cách đều, nhưng hằng số chứng minh được nhỏ hơn nhiều so với khoảng thấy bằng số). (ii) Mật độ tối ưu giảm dần trong tầng ở mọi β, dốc hơn khi β lớn (β = 0,75: 1,63 → 0,50), đúng dạng mũ (1−β)^t của §4. (iii) Ở β lớn họ một thăm dò yếu nhất (β = 0,75: 0,912 r_B ở L = 8). (iv) N2 của P6B (hợp ô, L = 24/48) cho ≈ 0,98 r_B ở β = ½; E1 (ô một phần, chặt hơn cho đối thủ) ở L = 8 cho 0,976.

**Hướng 3 (k = 2 thăm dò mỗi siêu tầng, `code\p6c_k2.py test 3 0.5 0.75`, `results\v4\p6c_k2.json`):** mô hình trọng số hằng, siêu tầng tỉ số r² chia hai tầng con (L = 3 ô mỗi tầng con), luật đồng thời tuỳ ý trên cặp ô ("cross": một thăm dò mỗi tầng con; "free": mọi cặp), đối thủ θ ∈ [0,1]^6, tách bằng tìm kiếm heuristic (đỉnh + nhiều điểm đầu L-BFGS-B) — **không phải chứng chỉ**. Tiêu chí đọc (khai trước): k = 2 "có ích" nếu đóng tại r* = r_max^{(1)} + 0,005·r_B.

| β | chế độ | r | r / r_max^{(1)} | đóng? | vi phạm | thời gian |
|---|---|---|---|---|---|---|
| 0,5 | cross (kiểm hợp lý) | 1,8748 | 0,99 | **có** | −4,7·10⁻⁴ | 181 s |
| 0,5 | cross | 1,9038 = r* | 1,0053 | không | +7,3·10⁻⁴ | 233 s |
| 0,5 | free | 1,9038 = r* | 1,0053 | không | +4,0·10⁻³ | 227 s |
| 0,75 | cross (kiểm hợp lý) | 3,3590 | 0,99 | **không** ✗ | +3,0·10⁻⁴ | 145 s |
| 0,75 | cross | 3,4130 = r* | 1,0059 | không | +5,0·10⁻⁴ | 199 s |
| 0,75 | free | 3,4130 = r* | 1,0059 | không | +1,2·10⁻² | 188 s |

Đọc (nguyên văn, kể cả phần âm): ở β = ½ kiểm hợp lý đạt và k = 2 **không** đạt tiêu chí (không đóng tại r*) — không thấy lợi ích ≥ 0,005·r_B ở L = 3. Nhưng chế độ "free" (chứa "cross") cho vi phạm **lớn hơn** "cross" ⇒ bộ tối ưu chưa hội tụ ở "free"; bằng chứng yếu. Ở β = 0,75 **kiểm hợp lý thất bại** ("cross" chứa SS_f cùng ô nhưng không đóng ở 0,99·r_max^{(1)}) ⇒ bộ giải heuristic không tin được ở đó; **không kết luận** cho β = 0,75. Hướng 3 vì vậy **không cho kết luận** về việc nhiều thăm dò mỗi tầng có vượt được rào của P6C.3 hay không; không chạy thêm (trần 3 hướng, mỗi lần giải ≈ 4–5 phút).

## §7 Mức đạt, lệch kế hoạch, câu được phép

**Mức đạt (theo tiêu chí khai trước, PREREG §1, §3):**
- Việc 1: **MỘT PHẦN** (không phải "một phần mạnh"). Đã chứng minh (Định lý P6C.1, máy, chính xác) ln r > ln r_β ở cả 5 β, φ = 0,84 / 0,82 / 0,80 / 0,78 / 0,77; ln r/ln r_B = 0,967 / 0,964 / 0,957 / **0,946 / 0,930** — dưới ngưỡng 0,95 ở β = 0,6 và 0,75 nên không đạt "một phần mạnh". **PASS (mọi ε) không đạt**, và Mệnh đề P6C.3 cho thấy họ một-thăm-dò-mỗi-tầng dừng **không thể** PASS trong mô hình vùng sâu (đúng dự đoán H-P6C). Hướng 3 (k = 2): không kết luận (§6).
- Việc 2: **PASS** trên dải tối thiểu [0,3; 0,75] (45/45 khoảng đóng), thêm [0,75; 0,9] (15/15); ≥ 0,869·ln r_A trên cả dải [P8-M1]. [0,1; 0,3] chưa phủ. Phần lai theo khoảng (Hệ quả P6C.8): **18/18 khoảng đóng** trên [0,3; 0,75], ≥ 0,860·ln(1/(1−β)) với mọi β hữu tỉ trong dải.
- Ba chỗ dừng của P6B: (a) ô một phần — Bổ đề P6C.2 (liệt kê chính xác, kể cả khi Φ không lõm: 7/10 chứng chỉ có M không nửa xác định dương [P8-m4]); (b) vùng cuối w > β với f không đều — tránh bằng thiết kế lai (vùng nông đều); (c) m → ∞ — Bổ đề P6C.0 (liên tục, Berge) như P6B.1.

**Lệch kế hoạch (so với PREREG):** [P8-m14: các mục 8–9 dưới đây thêm sau kiểm độc lập; xem thêm `PREREG_P6C_03.md` §5.]
1. E1: thuật toán tối ưu (f, κ) đổi từ "mặt cắt + vàng theo κ lồng nhau" sang **luân phiên** (LP theo f ở κ cố định; tìm κ một chiều ở f cố định), vì bản đầu quá chậm (hàng giờ). Chỉ là cách *chọn tham số* (không tin cậy); không đổi phát biểu, tiêu chí hay chứng chỉ.
2. Hướng 3: thay chia đôi r_max^{(2)} (≈ 5 phút mỗi lần giải, ~45 phút mỗi (β, chế độ)) bằng **kiểm trực tiếp tiêu chí đọc** tại r* = r_max^{(1)} + 0,005·r_B, cộng một kiểm hợp lý ở 0,99·r_max^{(1)}; chỉ L = 3, β ∈ {0,5; 0,75}.
3. Việc 2: chọn r mỗi khoảng theo danh sách θ cố định (ghi trong mã trước khi chạy) thay vì một θ chung — PREREG chỉ yêu cầu "r cố định hữu tỉ mỗi khoảng"; lượt đầu của dải thêm [0,1; 0,3] có lỗi r < 1 (đã chặn, bỏ toàn bộ lượt đó, §5.1).
4. Mệnh đề P6C.3 (khoảng cách đều) **thêm** ngoài kế hoạch (PREREG chỉ khai P6C.2 với từng f): nó mạnh hơn, cùng mô hình, cùng luật M2. Không đổi phát biểu nào đã khai sau khi xem số.
5. Không đổi tiêu chí PASS / một phần / một phần mạnh; L ≤ 8 giữ đúng khai trước (không chạy L > 8 dù L = 10 có thể đưa β = 0,6 qua 0,95).
6. Việc 2 phần lai: dùng cận lõm theo β (Bổ đề P6C.7, tiếp tuyến) thay cho "cận Lipschitz" khai trước — chặt hơn, cùng bản chất; L = 6, độ rộng 1/40.
7. Sự cố vận hành: hai lần TaskStop không giết tiến trình Python con (Windows) → (i) lượt [0,1; 0,3] lỗi chạy tiếp và ghi JSON (đã xoá mục đó); (ii) hai lượt phần lai chạy song song ~6 phút (vi phạm "một tiến trình nặng mỗi lúc"; RAM trống luôn > 11 GB) — đã chạy lại sạch. Không kết quả nào trong báo cáo đến từ tiến trình mồ côi. [P8-m8] `results\v4\p6c_interval.json` đã được sinh lại từ đầu bằng một chuỗi lượt chạy sạch của mã cuối (`code\p8_regen_interval.py`: check, cover2 [0,3; 0,75], cover2 [0,75; 0,9], hybrid; mã băm sha256 của `p6c_interval.py` ghi ở khoá `runs`); bản cũ giữ ở `results\v4\p6c_interval_pre_p8.json`; so sánh `results\v4\p8_interval_compare.json`: **0 khác biệt** (60/60 khoảng đều, 18/18 khoảng lai, 3 kiểm suy biến).
8. [P8-m14] Đối chứng âm khai trước ("r ngay trên ngưỡng, f ≡ 1 với r > r_A, mối nối sai") ban đầu chỉ được cài bằng quét dấu phẩy động và κ/4; Q8(d) cũ rỗng (bị chặn ở μ ≤ 0 trước đệ quy). P8 thêm đối chứng chính xác có nội dung: Q8(d1)–(d3) (đệ quy khoảng chạy thật và không đóng), Q8(e) (i_J − 1 cho π > μ_f; r tăng 1 % cho μ_f < 0), Q8(f) (P6C.8: nới khoảng, r tăng 1 %, κ·9/10).
9. [P8, tuỳ chọn] Chứng chỉ r = 1949/1000 tại β = ½ (L = 8, cùng f và r_e = 307/178, κ = 117079/602600; người kiểm tìm ra) được tái lập bằng mã của tác giả (`code\p8_cert_1949.py` → `results\v4\p8_cert_1949.json`): **đóng**, ln r = 0,66731, C*/ln r = 3,766, hệ số giảm 2,0019×; đối chứng r = 1951/1000 không đóng. Tham số chọn **sau khi biết ngưỡng** — không theo quy tắc khai trước r ≤ 0,995·r_max(L); không dùng cho các phát biểu chính.

Grep cụm cấm (`code\p8_forbidden_grep.py`, kết quả `results\v4\p8_forbidden_grep.json`; [P9-m14] lượt P6C gốc chạy `code\p7_forbidden_grep.py`, tệp kết quả cũ nay thay bằng tệp của P8): 0 hit trong các file P6C viết sau khi chạy (THEORY, REPORT, cột P6C của A8); 1 hit ở `PREREG_P6C_03.md` dòng 8 ("điểm tới hạn bắt buộc", nghĩa toán học) — giữ nguyên vì là bản khai trước; 8 hit còn lại ở `Revision_v4\REVIEW_v4_03.md` (file của người phản biện, có trước P6C). Cách nói "artanh β" làm thước đo đã đổi thành ln r_A (= artanh β, r_A là ngưỡng của mô hình trọng số hằng) theo luật R.

**Câu được phép (đề xuất, cho bước kiểm):**
- "At β ∈ {0.3, 0.4, 0.5, 0.6, 0.75}, with advice last and in the iterated limit, a sprinkle-and-verify policy with uniform fallback and a within-stratum probe density that decreases attains an exponent of at least 93–97 % of ln(1/(1−β)) (computer-assisted proof in exact rational arithmetic)."
- "For every rational β in [0.3, 0.9], stratified probing with a uniform probe attains at least 0.869·ln r_A (r_A = √((1+β)/(1−β))) (interval certificates)." [P8-M1; danh sách câu được phép có hiệu lực là §6 của `PROOF_CHECK_P6C_03.md`.]
- "In the constant-weight model of the deep regime, no stationary one-probe-per-stratum policy reaches ln(1/(1−β))."
**Câu cấm:** "the rate of the SPV class is ln(1/(1−β))"; "for every β" (không kèm khoảng); bất kỳ câu nào về P6C.2/P6C.3 trong trò chơi AwP (chỉ mô hình); "every ε"; bất kỳ câu nào về m hữu hạn hay vị trí advice khác.
