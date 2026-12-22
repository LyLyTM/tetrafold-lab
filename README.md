# tetrafold-lab — gấp protein lưới tứ diện, neo khả thi và mixer hai giai đoạn

Mô phỏng chính xác cơ chế của thuật toán quantum-walk hai giai đoạn cho
gấp protein trên lưới tứ diện (AQWOA), lấy cảm hứng từ abstract
[arXiv:2612.34632](https://arxiv.org/abs/2612.34632v1) (nộp 21/12/2026).
**Chỉ đọc abstract, chưa đọc toàn văn** — mô hình dưới đây là tái dựng
tường minh bằng proxy cổ điển, số liệu là của mô phỏng này, không phải
của bài báo. Số liệu bài báo công bố trong abstract: tỉ lệ cấu hình tự
tránh dưới 5% ở 13 residue; trạng thái neo đạt xác suất khả thi ít
nhất 98,8% cho chuỗi 5–13 residue; trên 300 chuỗi 6–11 residue xác
suất trạng thái nền trung bình ở 11 residue tăng từ 0,02% (QWOA chuẩn)
lên 17,5% (AQWOA).

## Mô hình

Lưới tứ diện = lưới kim cương: 4 vector kề `(1,1,1)`, `(1,-1,-1)`,
`(-1,1,-1)`, `(-1,-1,1)`, bước lẻ dùng vector âm. Cấu hình `n` residue
mã hoá bằng `n-1` lựa chọn hướng trong `{0,1,2,3}`; tự tránh (SAW) =
mọi vị trí phân biệt (chọn lại cùng chỉ số hướng ở bước kế là quay
lui). Năng lượng HP: `E = -(số tiếp xúc H-H không kề theo chuỗi mà hai
residue kề lưới)`. Proxy cổ điển của hai giai đoạn:

- **chuẩn**: đều trên *mọi* walk + mixer/thiên lệch năng lượng không
  ràng buộc;
- **neo**: đều trên walk tự tránh (neo lý tưởng hoá, khả thi 100%);
- **mixer neo**: thay đổi một vị trí hướng, chỉ chấp nhận nếu vẫn tự
  tránh;
- **thiên lệch Gibbs** trọng số `w^(tiếp xúc H-H)`, `w` nguyên, phân
  phối dừng tính chính xác bằng `Fraction` trên toàn bộ không gian
  trạng thái; rò rỉ mixer lan truyền vector nguyên chính xác; chỉ
  động học quét Gibbs hữu hạn bước dùng float (ghi rõ). Thư viện
  chuẩn thuần.

## Phát hiện chính (benchmark 8 bảng ~154 giây; 22 test ~26 giây)

- **Tỉ lệ tự tránh khớp abstract và sụp theo cấp số nhân**: 42,19%
  (n=5) → 17,07% (8) → 6,69% (11) → **3,56% (13, dưới 5% như
  abstract)** → 1,89% (15); mỗi residue thêm nhân tỉ lệ ~0,73, kỳ
  vọng rejection để lấy một cấu hình khả thi từ đều-mọi-walk là 14,94
  lần thử ở n=11 và 52,91 ở n=15. Đây là bức tường mà giai đoạn neo
  phải vượt.
- **Neo nhân xác suất nền đúng bằng nghịch đảo tỉ lệ SAW**: trên 300
  chuỗi HP (seed 7), P(nền) trung bình đều-mọi-walk so neo là
  0,718% so 10,722% ở n=11 (14,9× = 1/0,0669), 1,782% so 19,412% ở
  n=10. Nhưng lưu ý suy biến nền khổng lồ (trung bình 7.525 cấu hình
  ở n=11) vì lưới kim cương thưa: tối đa chỉ 2 tiếp xúc không kề
  chuỗi ở n=11, tiếp xúc nền trung bình 1,447 — "trạng thái nền" ở
  quy mô này là một cao nguyên, không phải một cấu hình duy nhất.
- **Mixer không ràng buộc rò rỉ neo gần như ngay lập tức**: từ neo khả
  thi 100%, một bước lấy mẫu lại một vị trí hướng đã rơi xuống
  62,28% (n=8) / 61,51% (9) / 60,95% (10); sau 4 bước còn
  28,91/26,24/24,23%, tiến về tỉ lệ SAW dừng 17,07/12,51/9,18%.
  Chuẩn bị neo tốt mà mixer tự do thì neo tan trong vài bước — đây là
  lý do giai đoạn hai cần mixer riêng, không chỉ warm start.
- **Thiên lệch năng lượng không ràng buộc chủ động đẩy khối lượng ra
  khỏi vùng khả thi**: phân phối dừng Gibbs `w^e` trên mọi walk
  (50 chuỗi, n=11): khối lượng khả thi 6,694% (w=1) → 2,311% (2) →
  0,909% (5) → 0,544% (100), và khối lượng nền *giảm* theo w
  (0,926% → 0,543%). Cơ chế: walk va chạm tự tạo tiếp xúc — ở n=11
  walk tự tránh tối đa 2 tiếp xúc (73,60% có 0 tiếp xúc) trong khi
  mọi-walk trải tới 20 tiếp xúc, chỉ 4,93% có 0. Pha năng lượng
  không biết ràng buộc thì thưởng cho cấu hình bất khả thi. Ngược
  lại Gibbs giới hạn trong SAW đưa khối lượng nền 13,833% (w=1) →
  79,596% (w=100) ở cùng n=11: cùng một thiên lệch, dấu hiệu quả đảo
  ngược hoàn toàn tuỳ mixer có tôn trọng ràng buộc hay không.
- **Ablation động học: cả hai thành phần đều chịu lực, thiếu một là
  sụp** (quét Gibbs w=5, n=9, chuỗi nền 2 tiếp xúc): chuẩn
  đều+mixer tự do khả thi 12,51% → 0,40%, nền 0,02%; neo+mixer tự do
  khả thi 100% → 0,40% sau 10 quét (neo tan, nền 0,02%); đều+mixer
  khả thi giữ nguyên khả thi 12,51% (khối lượng bất khả thi bị đóng
  băng, không bao giờ vào được vùng khả thi) nền chỉ 0,68%; hai giai
  đoạn neo+mixer khả thi giữ 100% và nền 0,29% → 5,41%. Khớp định
  tính khẳng định abstract "lợi ích mà từng thành phần riêng lẻ
  không đạt được", và chỉ rõ cơ chế cổ điển tương ứng: neo đặt khối
  lượng vào đúng vùng, mixer khả thi ngăn rò rỉ đồng thời tập trung
  năng lượng.
- **Mixer neo một vị trí là ergodic trên SAW**: đồ thị cấu hình tự
  tránh dưới thay đổi một hướng liên thông một thành phần duy nhất
  mọi n=7..11 (bậc trung bình 9,16 → 14,14, bậc min ≥ 6), nên mixer
  đề xuất-đều-chấp-nhận-nếu-khả-thi có phân phối dừng đều trên SAW và
  tới được mọi cấu hình nền — không có túi khả thi bị cô lập ở quy
  mô này.
- **Chuẩn bị neo cổ điển rẻ nhưng lệch**: sinh trưởng tuần tự (chọn
  đều hướng không va chạm) không bao giờ chết ở n≤12 trên lưới này,
  nhưng phân phối lệch khỏi đều-trên-SAW tăng theo n: TV 0,0376
  (n=8) → 0,0988 (12), ESS tương đối 0,982 → 0,937, p_max/p_min tới
  3,0. Neo lượng tử trong bài báo nhắm khả thi ≥98,8% mà không cần
  đều; proxy cho thấy cái giá cổ điển của neo gần-đều là rejection
  ~1/tỉ lệ-SAW lần thử, còn neo sinh trưởng nhanh thì phải trả bằng
  độ lệch cần reweight.
- **Suy biến nền phụ thuộc mạnh thành phần H**: n=11, P(nền|neo)
  trung bình 54,46% khi chỉ 3 H (nền thường 0 tiếp xúc, suy biến
  38.227) sụp xuống 1,40% ở 8 H rồi bật lại 4,24% ở 11 H (mọi cặp
  đều H, nền = 2.976 cấu hình 2 tiếp xúc). So sánh xác suất nền giữa
  các thuật toán mà không cố định thành phần chuỗi là vô nghĩa ở quy
  mô này.

## Chạy

```bash
python3 -m unittest discover -s tests   # 22 test
python3 -m benchmarks.bench              # 8 bảng
```

## English summary

Exact classical-proxy simulation of two-stage anchored quantum-walk
protein folding on the tetrahedral (diamond) lattice, inspired by the
abstract of arXiv:2612.34632 (abstract only; explicit reconstruction).
Self-avoiding fraction falls 42.19% (n=5) to 3.56% (n=13, matching the
abstract's <5%) to 1.89% (n=15). An ideal anchor (uniform over
self-avoiding walks) multiplies mean ground-state probability by
exactly 1/SAW-fraction (0.718% → 10.722% at n=11 over 300 HP
sequences), but an unconstrained single-site mixer leaks feasibility
100% → ~61% in one step, and unconstrained Gibbs energy bias actively
pushes mass *out* of the feasible set (6.694% → 0.544% feasible as
w goes 1 → 100 at n=11) because colliding walks manufacture contacts
(SAW max 2 contacts vs up to 20 for arbitrary walks), while the same
bias restricted to SAW raises ground mass 13.833% → 79.596%. Ablation
shows both stages are load-bearing: anchor alone decays to 0.40%
feasible, feasible mixer alone freezes infeasible mass outside, only
the combination keeps 100% feasibility and concentrates ground mass.
The single-site feasible graph is connected for n=7..11, so the anchor
mixer is ergodic on SAW. Sequential-growth anchor preparation never
dies at n≤12 but drifts from uniform (TV up to 0.0988, ESS 0.937).
