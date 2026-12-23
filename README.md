# gammapos-lab

Kiểm chứng chính xác tính gamma-dương (γ-positivity) của đa thức
nghịch đảo descent trên hoán vị có số peak cố định, theo hướng bài
"Combinatorics of γ-positivity of inverse descent polynomials with
fixed peaks" của Rongjian Ge và Zhicong Lin (arXiv:2612.33330, nộp
20/12/2026). Chỉ đọc abstract nên đây là tái dựng tường minh: với
hoán vị w của [n],

- ides(w) = #{i : vị trí của i đứng sau vị trí của i+1}
  (nghịch đảo descent),
- pk(w) = #{i ∈ 2..n−1 : w_{i−1} < w_i > w_{i+1}} (peak),
- P_{n,k}(x) = Σ_{w : pk(w)=k} x^{ides(w)}.

Giả thuyết Gessel–Zhuang (bài báo chứng minh bằng tác động nhóm,
kèm hai tinh chỉnh) nói các đa thức này gamma-dương: cắt bỏ hệ số
0 ở hai đầu được đa thức palindromic bậc d, khai triển
Σ γ_i x^i (1+x)^{d−2i} với mọi γ_i ≥ 0. Lab liệt kê toàn bộ n!
hoán vị (n ≤ 10), số học nguyên/`Fraction` chính xác, thư viện
chuẩn thuần, không phụ thuộc ngoài. Đây là kiểm chứng census hữu
hạn, không phải tái lập chứng minh của tác giả.

## Phát hiện chính (benchmark 8 bảng, test 26 ca)

- **Gamma-dương đúng tuyệt đối mọi lớp, n ≤ 10.** Mọi (n, k) với
  n = 3..10 cho γ_i ≥ 0, không ngoại lệ. Cấu trúc giá đỡ cứng:
  k = 0 thì ides chạy trọn 0..n−1; k ≥ 1 thì ides ∈ [1, n−2] đúng
  hai đầu mút (ides = 0 là hoán vị đồng nhất, ides = n−1 là hoán vị
  ngược, cả hai đều không peak), nên đa thức cắt gọn luôn có bậc
  n−3 và dịch đúng 1. Ví dụ n=10, k=3: γ = [240, 18240, 127232,
  104448]; n=9, k=4: γ = [2, 184, 1104, 448].
- **Lớp không peak là nhị thức thuần.** P_{n,0}(x) = (1+x)^{n−1},
  γ = [1, 0, …, 0]: hoán vị không peak đúng là hoán vị hình thung
  lũng (giảm rồi tăng, kiểm chứng toàn census), có 2^{n−1} hoán vị
  và ides phân phối nhị thức. Toàn bộ "độ cong" gamma nằm ở các
  lớp có peak.
- **Tinh chỉnh theo tập peak cũng đúng — và đó mới là phần khó.**
  Cố định tập peak (không chỉ số lượng) vẫn gamma-dương mọi lớp:
  n=9 có 34 lớp, 0 lớp hỏng; tập valley cũng vậy (34/34). Nhưng
  phép đảo ngược (reverse) chỉ giải thích palindromic theo *số*
  peak: nó gửi tập peak S thành tập gương của S, nên palindromic
  trong từng lớp tập peak cần tác động nhóm mịn hơn — đúng chỗ bài
  báo phải dùng group action. Đối xứng gương thấy rõ trong bảng:
  lớp (2,4,7) và (2,5,7) ở n=8 có cùng γ = [4, 136, 288].
- **Hầu hết tinh chỉnh khác đều gãy, gãy theo hai kiểu khác nhau.**
  Audit 15 tinh chỉnh ở n=8: chỉ số peak, tập peak, tập valley,
  số valley, số peak nghịch đảo sống sót. Tập left-peak (quy ước
  w_0 = 0) hỏng 24/34 lớp, tập right-peak hỏng 24/34, tập peak của
  hoán vị nghịch đảo hỏng 19/21, pk + số valley hỏng 4/10 (lớp
  (0,0) chỉ gồm đồng nhất + ngược: 1 + x^7, γ = [1, −7, 14, −7]
  palindromic nhưng γ âm), pk + excedance hỏng 21/24, pk + số chu
  trình hỏng 25/28. Đáng chú ý nhất: giữ tập peak nhưng thay ides
  bằng des thường thì hỏng 19/21 lớp — chữ "nghịch đảo" trong
  nghịch đảo descent là thiết yếu, không phải trang trí.
- **Descent thường theo số peak suy biến thành một hạng tử gamma
  duy nhất.** Đa thức des của lớp k là C·x^k(1+x)^{n−1−2k} (mọi
  γ_i, i ≥ 1, đều bằng 0), trong khi ides trải γ ra mọi vị trí.
  Hệ quả: γ của đa thức Eulerian chính là các hệ số dẫn đầu đó —
  n=8: γ Eulerian = [1, 240, 3072, 3968]. Khoảng cách L1 giữa hai
  phân phối (chuẩn hoá theo tổng lớp) ở n=8 là 0, 1/6, 5/64,
  43/124 theo k = 0..3: lớp nhiều peak nhất lệch nhau nhiều nhất.
- **Moment chính xác: tâm cứng, phương sai co theo peak.** Trung
  bình ides đúng (n−1)/2 ở mọi lớp (hệ quả palindromic). Phương sai
  ides giảm đơn điệu theo k: n=9 là 2, 270/247 ≈ 1,093, 227/264 ≈
  0,860, 3193/4288 ≈ 0,745, 167/248 ≈ 0,673, trong khi phương sai
  des là 2, 3/2, 1, 1/2, 0 (lớp k=4 ở n=9 có des cố định = 4 còn
  ides vẫn dao động). Tương quan des–ides trong lớp giảm 1 →
  0,759 → 0,570 → 0,379 → 0 theo k: càng nhiều peak, hai thống kê
  càng tách nhau, dù không điều kiện chúng cùng phân phối Eulerian.
- **Diễn giải tổ hợp cho γ_i: các đoán kiểu Foata–Strehl đều hụt.**
  γ_0 luôn bằng số hoán vị ides tối thiểu của lớp. Nhưng đoán
  γ_i = #{pk=k, ides=1+i, không descent kề} đếm thừa (n=9, k=2:
  đoán [252, 5179, 14690, 9750] so γ thật [252, 6528, 15584,
  2944] — thừa ở đuôi, thiếu ở giữa); "không ides kề" thừa nặng
  hơn; "số valley = số peak" cũng không khớp. Ngoại lệ lẻ: n=9,
  k=4, γ_1 = 184 khớp đúng số hoán vị ides=2 không ides kề, nhưng
  γ_2, γ_3 thì không. Diễn giải đúng cần quỹ đạo tác động nhóm,
  không phải một điều kiện cấm cục bộ đơn giản.
- **Đối chứng độc lập khớp.** Tổng các lớp peak cho đúng hàng
  Eulerian tính bằng truy hồi cổ điển (n ≤ 10), tổng lớp bằng n!,
  ba involution reverse/complement/inverse thoả luật biến đổi
  thống kê trên toàn census n=7 (5040/5040), điểm cố định của
  inverse là 232, của reverse-complement là 48.

Bắt/sửa trong lúc dựng: ví dụ tay ides đếm thiếu một nghịch đảo
descent (test bắt, sửa test theo định nghĩa); ca roundtrip gamma
chọn bậc không khớp số hệ số; khẳng định "des một hạng tử gamma"
phải phát biểu là một hệ số γ khác 0 duy nhất (các γ còn lại bằng
0, không phải vắng mặt).

## Chạy

```bash
python3 -m unittest discover -s tests   # 26 test, ~3,5 giây
python3 -m benchmarks.bench             # 8 bảng, ~47 giây
```

## English summary

Exact census verification (n ≤ 10, all n! permutations, integer and
`Fraction` arithmetic, standard library only) of gamma-positivity
of inverse descent polynomials with fixed peak count, following the
abstract of Ge–Lin (arXiv:2612.33330). Every peak-count class is
gamma-positive; the peak-free class is exactly (1+x)^(n−1); the
stronger peak-set and valley-set refinements also hold for all 34
classes at n=9, while left/right peak sets (24/34 bad), the inverse
peak set (19/21 bad), joint refinements with valleys/excedances/
cycles, and the same peak-set refinement with ordinary descents
instead of inverse descents (19/21 bad) all fail. Ordinary descent
polynomials by peak count collapse to a single gamma term
C·x^k(1+x)^(n−1−2k), so Eulerian gamma coefficients are exactly
those leading constants; inverse descents spread gamma across all
positions, with variance shrinking in k and des–ides correlation
decaying from 1 to 0. Simple Foata–Strehl style interpretations of
the gamma coefficients overcount and do not match.
