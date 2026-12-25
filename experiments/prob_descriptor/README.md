> **Older notes.** The localization results on this page come from a search over 15 scales and from fixed scales such as 0.80. The numbers of the paper are in the [root README](../../README.md).

# Descriptor tích phân có yếu tố xác suất (2026-12-23)

Thử thay tích phân tất định của Feature 4 bằng kỳ vọng và phương sai của tích phân một trường tán cây ngẫu nhiên. Định nghĩa, chứng minh và các xấp xỉ: [THEORY.md](THEORY.md). Đây là phần mở rộng, không có trong bản thảo; `core/`, `cpp/` và `python/gvd_uav/` không đổi. Mọi thứ của thử nghiệm nằm trong thư mục này.

## Kết luận

1. **Thay Φ bằng xác suất tán cây p làm định vị kém đi rõ rệt.** Dò tỉ lệ, ≤ 20 m: demo 1 từ 48/48 còn 42/48, demo 2 từ 14/14 còn 11/14. p gần 1 trên phần lớn rừng, nên nhiều khả năng đã mất kết cấu ExG bên trong tán mà Φ còn giữ.
2. **Giữ Φ, dùng bin mềm (s = 4 px = 0,8 m): bền hơn khi sai tỉ lệ, không đổi kết quả chính.** Tỉ lệ ≤ 20 m trung bình trên 15 tỉ lệ dùng riêng: demo 1 tăng 6,2 điểm (KTC 95 % 4,2–8,3), demo 2 tăng 3,3 điểm (0,0–7,1). Khi dò tỉ lệ vẫn 48/48 và 14/14; ở tỉ lệ cố định 0,8, demo 2 giảm từ 14 còn 12 ảnh.
3. **Điểm Gauss có phương sai bù được phần lớn thiệt hại của p**, và khi dò tỉ lệ thì ≤ 10 m nhỉnh hơn mốc (46 so với 45; 9 so với 6). Nhưng ở tỉ lệ cố định 0,8 nó kém mốc (43 so với 45; 13 so với 14), và trên 15 tỉ lệ thì demo 1 giảm 4,0 điểm. Chưa đủ để thay mốc.
4. **Độ tin cậy softmax chưa phải xác suất đúng.** Demo 1: tin cậy trung bình 0,95 nhưng chỉ đúng 0,77 (sai số hiệu chuẩn 0,19). Nó chỉ dùng được để xếp hạng.

## Kết quả

τ_s = 20 px, R = 80 px, λg = 1, λa = 0,5; cùng đỉnh, góc xoay và 15 tỉ lệ như [`rung_sac_lambda`](../rung_sac_lambda/README.md). Sai số là tâm ảnh ước lượng so với GPS camera. Tham số chọn trên demo 1 theo quy tắc viết sẵn trong `evaluate.py`, rồi khóa cho demo 2. "15 tỉ lệ" là tỉ lệ (ảnh, bội số) ≤ 20 m khi dùng riêng từng bội số. AUC đo khả năng khoảng cách điểm tới vị trí thay thế (> 10 m) tách ca đúng khỏi ca sai.

### Demo 1 (48 ảnh, dùng để chọn tham số)

| Biến thể | Dò tỉ lệ ≤ 5 / 10 / 20 m | Trung vị / P90 / max (m) | Cố định 0,8 ≤ 5 / 10 / 20 m | Trung vị / P90 / max (m) | 15 tỉ lệ | AUC |
|---|---|---|---|---|---:|---:|
| Mốc: Φ, bin cứng | 22 / 45 / 48 | 5,33 / 8,87 / 10,9 | 22 / 43 / 45 | 5,48 / 10,11 / 215 | 0,807 | 0,932 |
| Φ, bin mềm s = 4 | 23 / 45 / 48 | 5,21 / 8,87 / 10,9 | 22 / 43 / 45 | 5,48 / 10,11 / 215 | 0,869 | 0,939 |
| p, bin cứng | 20 / 40 / 42 | 5,76 / 174,6 / 512 | 17 / 37 / 38 | 6,69 / 331 / 584 | 0,581 | 0,858 |
| p, bin mềm s = 1 | 20 / 40 / 42 | 5,75 / 110,0 / 509 | 16 / 35 / 36 | 6,88 / 421 / 639 | 0,593 | 0,857 |
| p + phương sai (s = 1, ℓ = 2, sàn 0,02) | 25 / 46 / 48 | 4,95 / 8,62 / 10,5 | 22 / 41 / 43 | 5,96 / 34,1 / 445 | 0,767 | 0,945 |

### Demo 2 (14 ảnh, tham số đã khóa)

| Biến thể | Dò tỉ lệ ≤ 5 / 10 / 20 m | Trung vị / P90 / max (m) | Cố định 0,8 ≤ 5 / 10 / 20 m | Trung vị / P90 / max (m) | 15 tỉ lệ | AUC |
|---|---|---|---|---|---:|---:|
| Mốc: Φ, bin cứng | 0 / 6 / 14 | 10,39 / 12,42 / 12,8 | 0 / 7 / 14 | 9,75 / 12,92 / 13,7 | 0,833 | 0,737 |
| Φ, bin mềm s = 4 | 0 / 5 / 14 | 10,53 / 12,50 / 12,9 | 0 / 7 / 12 | 9,84 / 18,69 / 65,8 | 0,867 | 0,742 |
| p, bin cứng | 0 / 7 / 11 | 9,48 / 90,5 / 135 | 0 / 7 / 9 | 10,05 / 116 / 139 | 0,638 | 0,839 |
| p, bin mềm s = 1 | 0 / 7 / 10 | 9,48 / 90,9 / 135 | 0 / 7 / 10 | 9,98 / 116 / 182 | 0,643 | 0,864 |
| p + phương sai (s = 1, ℓ = 2, sàn 0,02) | 0 / 9 / 14 | 9,25 / 12,75 / 16,0 | 0 / 8 / 13 | 9,19 / 12,10 / 66,7 | 0,876 | 0,884 |

- Ca xấu đi ở tỉ lệ 0,8 khi dùng p + phương sai: DJI_0312 (3 → 445 m), DJI_0316 (4 → 297 m), DJI_0032 (13 → 67 m). Với Φ bin mềm: DJI_0032 (13 → 66 m), DJI_0037 (14 → 21 m).
- Mốc trùng từng ảnh với kết quả cũ của `rung_sac_lambda` (chênh 0,0 m trên 62 ảnh).

## Bin cứng nhảy bậc vì sai số làm tròn

Khi đỉnh có tọa độ lẻ như 90,625, cả hàng pixel nằm đúng trên ranh giới sector 45°. Dịch đỉnh cỡ 1e-13 px (chỉ do đổi hệ tọa độ) đã làm một bin của descriptor gốc đổi 6,5–18,9 px². Gặp 17 đỉnh, ở 17 trong 930 lượt (ảnh, tỉ lệ). Bin mềm không bị; có test riêng.

## Giới hạn

- Tham số được chọn trên chính demo 1, nên số của demo 1 lạc quan; s = 4 nằm ở biên lưới, có thể s lớn hơn còn tốt hơn. KTC lấy mẫu lại theo ảnh, coi các ảnh độc lập dù ảnh liền nhau chồng lấn nhiều.
- 14 ảnh demo 2 quá ít để khẳng định khác biệt 1–3 ảnh. Sai số demo 2 có độ lệch hệ thống so với GPS khoảng 9 m.
- Tỉ lệ cố định 0,8 được chọn từ trước bằng GPS; chỉ dùng để so sánh.
- p chưa được kiểm chứng vì không có nhãn tán cây. Trên ảnh R demo 1, EM chạm trần 500 vòng và cho ngưỡng giữa 7,8 thay vì Otsu 13,0, nên mô hình hai lớp Gauss ở đó đáng ngờ.
- Query là ảnh của chính chuyến bay nhiều khả năng đã tạo ra ảnh R; chưa có chuyến bay độc lập.
- Chi phí: khoảng 0,3 s mỗi đỉnh (máy đang tải nặng, tính cả 4 mức s, 3 mức ℓ).

## Chạy lại

```bash
. /workspace/Feature4/.tools/activate.sh
python -B -m experiments.prob_descriptor.describe --dataset 1 --workers 6
python -B -m experiments.prob_descriptor.describe --dataset 2 --workers 2
python -B -m experiments.prob_descriptor.evaluate --describe <run demo 1> <run demo 2>
python -B -m experiments.prob_descriptor.figure <run evaluate>
python -B -m pytest -p no:cacheprovider --basetemp=experiments/prob_descriptor/runs/tests/tmp experiments/prob_descriptor/tests
```

`describe` không đọc GPS; `evaluate` băm SHA-256 mọi dự đoán trước khi đọc GPS. Lượt đang dùng: `runs/describe/demo_1/run`, `runs/describe/demo_2/run_2`, `runs/evaluate/run_2` (`metrics.json`, `all_settings_*.csv`, `per_image_*.csv`, `figures/success_by_scale.png`). `runs/describe/demo_2/run` là lượt thử một ảnh.
