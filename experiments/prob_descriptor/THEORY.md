# Tích phân xác suất trên bin Voronoi: định nghĩa và tính chất

Ký hiệu theo bản thảo (Định nghĩa 2.10, Mệnh đề 2.11–2.13): x* là đỉnh ứng viên, A_i(x*) = x* + A_i là bin vòng–sector, Φ là độ phủ, 0 ≤ g ≤ M là bề ngoài, |·| là diện tích. Đây là phần mở rộng đề xuất, **không** có trong bản thảo.

## Định nghĩa

- Trường tán cây ngẫu nhiên Z(x) ∈ {0, 1}, p(x) = P(Z(x) = 1 | ảnh), p = 0 ngoài vùng hợp lệ.
- Vị trí đỉnh có sai số δ ~ N(0, s²I), độc lập với Z.
- Tích phân ngẫu nhiên: G_i = ∫ 1_{A_i}(x − x* − δ) Z(x) dx và H_i = ∫ 1_{A_i}(x − x* − δ) g(x) Z(x) dx.
- Descriptor mới: μ_i = E[G_i], η_i = E[H_i] (128 giá trị), kèm Var G_i, Var H_i (128 giá trị).

Với K_i = 1_{A_i} * N(0, s²I) (bin mềm), Fubini và tính đối xứng của N(0, s²I) cho

μ_i(x*) = ∫ K_i(x − x*) p(x) dx = ∫_{A_i(x*)} (N_s * p)(y) dy, và tương tự với g·p.

## Tính chất của kỳ vọng

1. **Tổng quát hóa.** p = Φ, s = 0 cho đúng Định nghĩa 2.10.
2. **Tuyến tính, đơn điệu.** μ_i tuyến tính theo p; p ≤ q kéo theo μ_i(p) ≤ μ_i(q), vì K_i ≥ 0.
3. **Bị chặn (mở rộng 2.11).** 0 ≤ μ_i ≤ |A_i| vì ∫K_i = |A_i|; 0 ≤ η_i ≤ M μ_i.
4. **Bảo toàn.** Σ_i K_i(x) = P(x + δ ∈ đĩa R) ≤ 1 (đổi dấu δ không đổi phân phối), nên Σ_i μ_i ≤ ∫p: không điểm nào bị đếm trùng dù các bin mềm chồng nhau.
5. **Ổn định theo trường (mở rộng 2.12–2.13).** Do 0 ≤ K_i ≤ 1 và Σ K_i ≤ 1: Σ_i |μ_i(p) − μ_i(q)| ≤ ‖p − q‖_{L1}, Σ_i |η_i(g,p) − η_i(g̃,q)| ≤ M‖p − q‖_{L1} + ‖g − g̃‖_{L1}. Với s > 0, chuẩn phải lấy trên cả miền, không chỉ trên A_i.
6. **Liên tục theo tâm.** |μ_i(x* + h) − μ_i(x*)| ≤ |h| · min(Per A_i, |A_i| √(2/π)/s).
   Chứng minh: ∫|K_i(x − h) − K_i(x)|dx ≤ |h| Per A_i vì tích chập với mật độ xác suất không làm tăng biến phân; mặt khác ∫|N_s(z − h) − N_s(z)|dz ≤ |h| E|∂_h log N_s| = |h| √(2/π)/s, nhân với |A_i|.

**Điều không nên nói quá:** ở mức liên tục, tích phân gốc (s = 0) *cũng* Lipschitz với hằng số Per A_i. Bin mềm chỉ có chặn tốt hơn khi s > |A_i|√(2/π)/Per A_i; với R = 80 px, bin ngoài cùng cần s cỡ 4,6 px. Lợi ích thật ở s nhỏ nằm ở bản rời rạc: tổng pixel của bin cứng nhảy bậc khi tâm pixel qua biên bin, còn bản mềm trong `integrals.py` thì không.

## Phương sai

Var G_i = E_δ[Var(G_i | δ)] + Var_δ(E[G_i | δ]) (phương sai toàn phần).

- Mô hình bậc hai: Cov(Z(x), Z(y)) = √(v(x)v(y)) exp(−|x−y|²/(2ℓ²)), v = p(1 − p). Hàm này xác định dương (tích Schur). Đây là giả thiết về mômen bậc hai; không phải mọi cặp (p, ℓ) đều có một trường nhị phân thực hiện được.
7. **Không âm; bằng 0 khi chắc chắn.** p ∈ {0, 1} hầu khắp nơi và s = 0 cho phương sai 0.
8. **Bỏ qua tương quan là đánh giá thấp.** Mọi số hạng chéo ≥ 0, nên Var tăng theo ℓ và nhỏ nhất ở ℓ = 0 (các pixel độc lập).

**Xấp xỉ trong mã:** số hạng đầu tính tại δ = 0, tương quan cắt ở 3ℓ mỗi trục; số hạng sau dùng cầu phương Gauss–Hermite 3 × 3. Tổng hai số hạng lệch trung vị dưới 5 % và từng bin dưới 25 % so với Monte Carlo trong test. Phương sai chưa gồm sai số của chính p (ánh sáng, hai lớp Gauss không đúng, khác máy ảnh).

## So khớp

- D_W trên (μ, η) vẫn là metric như bản thảo.
- Điểm Gauss: Σ_k λ_k Σ_i [Δ²_{k,i}/V_{k,i} + ln V_{k,i}], V = Var query + Var reference + sàn. Đây **không** phải metric (có thể âm, không bằng 0 khi hai descriptor trùng nhau), nên Định lý 3.1 không áp dụng trực tiếp. Nó coi các bin độc lập, trong khi G_i và H_i tương quan mạnh; vì thế khối lượng softmax quá tự tin và không được gọi là xác suất đúng nếu chưa hiệu chuẩn.
