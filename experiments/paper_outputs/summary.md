# Kết quả xuất cho bài báo, 1 tỉ lệ query (1,00 × EXIF)

Tạo bằng `python -B -m experiments.paper_outputs.make_paper_outputs`. Chỉ đọc kết quả đã lưu, không chạy lại mô hình hay descriptor. Không có số nào từ mức 0,80 hoặc lượt dò 15 tỉ lệ.

## Bước 0: khớp toàn bộ

| Dataset | Method | Queries | <= 10 m | <= 20 m | <= 50 m | Median (m) | Max (m) | R@1 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Rung Sac 1 | Ours | 48 | 19 | 22 | 27 | 34.07 | 601.73 | 20/48 |
| Rung Sac 1 | DenseUAV | 48 | 6 | 11 | 15 | 164.74 | 506.50 | 9/48 |
| Rung Sac 2 | Ours | 14 | 2 | 10 | 12 | 14.03 | 173.38 | 7/14 |
| Rung Sac 2 | DenseUAV | 14 | 4 | 8 | 13 | 16.23 | 86.68 | 6/14 |

| Dataset | Only Ours correct | Only DenseUAV correct | McNemar mid-p |
|---|---:|---:|---:|
| Rung Sac 1 | 14 | 3 | 0.0075 |
| Rung Sac 2 | 4 | 3 | 0.7266 |

Sai số và R@1 của cả 62 ảnh được tính lại từ tọa độ và trùng giá trị đã lưu (lệch dưới 1e-6 m).

## Nguồn

- **Rung Sac 1**
  - Ours: `experiments/single_scale/runs/multiple_1.000/rung_sac_1/run/evaluation/run/per_query.csv`
  - DenseUAV, sai số và tile top-1: `experiments/denseUAV/runs/evaluation/run_6/per_query.csv`
  - DenseUAV, xếp hạng gốc: `experiments/denseUAV/runs/localization/demo1_finetuned_demo2/run_2/inference/rankings.csv`
  - Tọa độ tile: `experiments/denseUAV/runs/dataset/demo2_to_demo1/run/gallery.csv`
- **Rung Sac 2**
  - Ours: `experiments/single_scale/runs/multiple_1.000/rung_sac_2/run/evaluation/run/per_query.csv`
  - DenseUAV, sai số và tile top-1: `experiments/denseUAV/runs/evaluation/run_4/per_query.csv`
  - DenseUAV, xếp hạng gốc: `experiments/denseUAV/runs/localization/demo2_finetuned_demo1/run/inference/rankings.csv`
  - Tọa độ tile: `experiments/denseUAV/runs/dataset/run_2/gallery.csv`
- **Ảnh trong Figure 3:** `experiments/denseUAV/runs/dataset/run_2/test_demo2/`

## Ghi chú

- Figure 3: ảnh query giữ trọn khung sau khi xoay, đệm trắng thành hình vuông (653 px), còn tile là 523 px. Hai loại vì vậy hiển thị lệch tỉ lệ khoảng 25 %.
- Cột "Ours": hình là tile gần tâm ảnh ước lượng nhất, số là sai số của tâm ảnh ước lượng. R@1 xét theo tâm tile, nên DJI_0034 ghi 16,8 m; tâm tile cách 21,7 m.
- "Predicted footprint" trong caption được hiểu là vùng phủ mặt đất tính từ độ cao và góc nhìn trong EXIF, lấy trung vị trên cả tập (mức 1,00).
- `$\checkmark$` cần `amssymb`; `[H]` cần `float`.
- `per_query_single_scale.csv` ở đây khác file cùng tên trong `single_scale/lambda_sweep/runs/run/` (file đó quét λ).

## Phần thiếu

- **`cangio_descriptors.csv` không được xuất.** Không tìm thấy descriptor 128 chiều của 7 điểm v1–v7 và 4 điểm B1–B4 trong repo hay `Dataset/`. Lịch sử Git chỉ có descriptor của ví dụ Can Gio khác (ảnh 876 × 1095, 21 điểm). Ảnh gốc 2048 × 1536 của ví dụ cũng không có, nên không tính lại được.
