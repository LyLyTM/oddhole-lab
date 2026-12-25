# oddhole-lab — Đồ thị odd-hole-free: chi so với omega ở quy mô nhỏ

Lab census exact (thư viện chuẩn Python, không phụ thuộc ngoài) cho câu hỏi:
đồ thị không chứa **odd hole** (chu trình cảm sinh độ dài lẻ >= 5) thì số
màu `chi` có thể vượt số clique `omega` bao nhiêu — và phát biểu phân hoạch
đi kèm trong bài báo chặt tới đâu ở quy mô kiểm chứng được bằng vét cạn?

Cảm hứng từ abstract arXiv:2612.39184 (Ran Chen, Qiming Hu, Di Wu, Baogang
Xu, nộp 23/12/2026), khẳng định mọi đồ thị odd-hole-free thỏa
`chi <= 2^(4*omega*(log2 omega)^2)` (cải thiện cận doubly exponential của
Scott–Seymour), kèm phát biểu: với `A, B` rời nhau trong đồ thị
odd-hole-free, `k = omega(A) >= 1`, mỗi đỉnh của `B` có kề trong `A`, và mọi
đường cảm sinh có hai đầu không kề nhau trong `A`, đỉnh trong nằm trong `B`
đều có độ dài chẵn, thì `B` phân hoạch được thành tối đa `k^(2*log2 k + 2)`
tập sao cho mọi clique khác rỗng trong mỗi tập có một kề chung trong `A`.
Lab này **chỉ đọc abstract**: không tái lập chứng minh của tác giả. Mọi định
nghĩa là định nghĩa chuẩn nêu trong abstract, mọi con số dưới đây do lab tự
tính exact (census có nhãn, backtracking DSATUR, DP tập con) và tự kiểm chứng.

## Mô hình của lab

- Đồ thị = tuple bitmask kề; hole = tập đỉnh cảm sinh chu trình độ dài >= 4.
- `chi` exact bằng DSATUR backtracking, đối chiếu độc lập bằng DP phân hoạch
  thành tập độc lập; `omega`/`alpha` bằng liệt kê tập con và branch-and-bound
  kiểu Tomita (đối chiếu nhau trên đồ thị ngẫu nhiên).
- Census có nhãn `n <= 7` bằng mask cạnh: odd hole nhận diện bằng tập mask
  chu trình cảm sinh tiền tính cho từng tập con 5/7 đỉnh.
- Phát biểu phân hoạch: giả thiết kiểm tra trực tiếp (đường cảm sinh liệt kê
  bằng DFS), số phần tối thiểu exact bằng DP trên tập con của `B`
  ("tập tốt" = mọi clique khác rỗng trong tập có kề chung trong `A`).

## Phát hiện chính (benchmark 10 bảng, ~169 giây)

- **Census `n <= 6`: odd-hole-free ép `chi = omega` tuyệt đối.** Tỉ lệ
  odd-hole-free giảm 1,0000 (`n <= 4`) → 0,9883 (`n=5`, 1012/1024) → 0,9407
  (`n=6`) → 0,8306 (`n=7`, 1.741.976/2.097.152), nhưng tới `n=6` vẫn không
  một đồ thị odd-hole-free nào có `chi > omega`.
- **`n=7`: đúng 360 đồ thị odd-hole-free có gap, và chúng là antihole.**
  Toàn bộ gap là `(omega, chi) = (3, 4)` với đúng 360 đồ thị có nhãn —
  bằng đúng `7!/(2*7) = 360`, số antihole `C7` có nhãn; ví dụ đầu tiên kiểm
  chứng phần bù là `C7`. Đối lập: trong mọi đồ thị `n=7`, 60.066 đồ thị có
  gap 1. Gap odd-hole-free ở quy mô này là hiện tượng antihole thuần túy.
- **`omega = 2` sụp đổ hoàn toàn: `chi <= 2`, không phải 256.** Đồ thị không
  hai phía luôn chứa chu trình lẻ ngắn nhất, chu trình đó cảm sinh; độ dài 3
  là tam giác, độ dài >= 5 là odd hole. Nên triangle-free + odd-hole-free =>
  hai phía. Cận của bài báo tại `omega=2` cho 256, tại `omega=3` cho
  `2^30,15 ≈ 1,19e9`, trong khi `chi` lớn nhất lab tìm được theo `omega =
  1..8` chỉ là `1,2,4,5,6,7,8,9` (antihole và `K_{p/3}`) — cận là tiệm cận,
  độ chùng ở quy mô nhỏ là thiên văn.
- **Antihole là họ gap bền:** phần bù của `C7, C9, ..., C17` đều
  odd-hole-free với `chi = omega + 1` (chứng nhận bằng cận `ceil(n/alpha)`
  khớp tô màu tham lam). Riêng antihole `C5` chính là `C5` nên không
  odd-hole-free.
- **Circular complete `K_{p/3}` có ngưỡng odd-hole-free sắc tại `p=11`:**
  `p=7..10` đều chứa odd hole, `p=11..20` (kiểm chứng) đều odd-hole-free,
  với `chi = omega` khi `3 | p` và `chi = omega + 1` ngược lại. Lưới
  `K_{p/q}`, `p <= 15`: `q=2` odd-hole-free mọi `p >= 6` (gap 1 khi `p` lẻ),
  `q=3` odd-hole-free từ `p=11`, `q >= 4` không bao giờ odd-hole-free trừ
  trường hợp suy biến `q = p/2`.
- **Gap lớn mà không odd-hole-free thì rẻ:** Petersen `(omega, chi) = (2,3)`
  chứa 12 odd hole, Grötzsch/Mycielski(C5) `(2,4)` chứa 31 odd hole. Ngược
  lại các phép dựng giữ odd-hole-free trong lab (blow-up antihole, join,
  hợp rời, `K_{2,2,2,2}`, thế antihole7[K2]) đều giữ gap <= 1; phép thế
  antihole7[C6] (42 đỉnh, `omega=6`, `alpha=6`) cho `7 <= chi <= 8`, gap
  ít nhất 1 nhưng chưa chứng nhận exact và chưa kiểm odd-hole-free ở cỡ đó.
- **Phát biểu phân hoạch: đúng trong mọi ca vét cạn, nhưng rất chùng.**
  Census `n=5` mọi cặp `A, B` rời nhau: dưới đủ giả thiết, số phần tối thiểu
  tối đa là 2 (k=2: 1800 ca cần 2 phần so cận 16; k=3: 120 ca cần 2 phần so
  cận ~293; k=1: luôn đúng 1 phần, cận 1 là chặt). Đồ thị ngẫu nhiên
  odd-hole-free `n=12`, `|A|=4`, `|B|=8`: 122 ca đủ giả thiết, số phần tối
  thiểu vẫn chỉ 1–2.
- **Điều kiện chẵn lẻ chịu lực, điều kiện odd-hole-free thì chưa thấy ở
  `n=5`.** Bỏ điều kiện đường cảm sinh chẵn (giữ các điều kiện còn lại,
  `k=1`): 1560/1620 ca phá cận 1. Bỏ điều kiện mỗi đỉnh `B` có kề trong `A`:
  mọi ca đều không phân hoạch được. Nhưng bỏ odd-hole-free tại `n=5` (odd
  hole duy nhất có thể là `C5`): 0/1020 ca phá cận — ở quy mô này phát biểu
  phân hoạch chưa cần tới giả thiết odd-hole-free.
- **Đồ thị ngẫu nhiên gần như không bao giờ có gap odd-hole-free:** `G(n,p)`,
  `n=8,10,12`, 200 mẫu mỗi ô: tỉ lệ odd-hole-free thấp nhất ở `p` trung gian
  (13/200 tại `n=12, p=0,5`), và gap > 0 chỉ xuất hiện 2 lần, cả hai ở
  `p=0,8` (phía đặc, kiểu antihole).
- **Tô màu tham lam vượt exact thường xuyên ngay cả khi `chi = omega`:**
  mẫu xác định 833 đồ thị odd-hole-free `n=6`, thứ tự tham lam tệ nhất trong
  10 thứ tự vượt `chi` exact 1 màu ở 386 ca, 2 màu ở 5 ca.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 17 test
python3 -m benchmarks.bench                # 10 bảng, ~169 giây (census n=7 chiếm chính)
```

## Giới hạn

Chỉ đọc abstract của bài báo; không tái lập chứng minh, cận doubly
exponential trước đó, hay cấu trúc cực trị của tác giả. Census dừng ở `n=7`
(2.097.152 đồ thị có nhãn); họ đồ thị lớn hơn chỉ kiểm chứng bằng cận
`chi` hai phía và kiểm tra odd hole bằng tập con, nên phép thế 42 đỉnh chưa
được kiểm odd-hole-free. Số phần phân hoạch tối thiểu exact chỉ tính cho
`|B|` nhỏ. Mọi khẳng định "không tồn tại" trong README đều kèm phạm vi đã
kiểm chứng.

## English summary

Exact small-graph lab for odd-hole-free graphs, inspired by the abstract of
arXiv:2612.39184 (chi <= 2^(4*omega*(log2 omega)^2) plus a partition
statement). Labelled census up to n=7: odd-hole-free forces chi = omega for
n <= 6, and at n=7 exactly 360 labelled graphs have a gap, all of them
C7 antiholes with (omega, chi) = (3, 4). Omega = 2 collapses to chi <= 2
(shortest odd cycle is induced), far below the bound's 256. Antiholes and
circular complete graphs K_{p/3} (odd-hole-free iff p >= 11 in the checked
range) give chi = omega + 1 families. The partition statement holds in all
exhaustive n=5 cases with at most 2 parts needed (bound 16 at k=2, tight
only at k=1); dropping the even-path condition breaks it in 1560/1620
k=1 cases, while dropping odd-hole-freeness breaks nothing at n=5.
Standard library only; 17 tests; 10 benchmark tables.
