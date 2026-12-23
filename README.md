# bipgirth-lab

Phòng thí nghiệm nhỏ kiểm chứng **girth có hướng trong đồ thị hai phía**:
đồ thị có hướng hai phía cấp `n`, bậc ra tối thiểu `d ≥ 1`, thì
`n ≥ g(D)·d` với `g(D)` là độ dài chu trình có hướng ngắn nhất — không cần
hai phần bằng nhau, và cận đạt được với mọi girth chẵn.

Nguồn cảm hứng: Jiangdong Ai, Gregory Gutin, Yiming Hao, Xiangzhou Liu,
*Directed girth in bipartite digraphs* (arXiv:2612.37087, nộp 22/12/2026).
Lab **chỉ đọc abstract**: không tái lập chứng minh của tác giả (phản ví dụ
có trọng số cấp tối thiểu, chiếu hai bước lên một phần, so sánh thặng dư/
thiếu hụt của các lớp khoảng cách). Lab dựng lại tường minh các đối tượng
và kiểm chứng cận, độ chặt và trường hợp đẳng thức bằng census toàn bộ,
branch-and-bound chính xác, xây dựng tường minh và tìm kiếm có seed.
Thư viện chuẩn Python thuần, không phụ thuộc ngoài.

## Chạy

```bash
python3 -m unittest discover -s tests   # 25 test
python3 -m benchmarks.bench             # 8 bảng số liệu
```

## Phát hiện chính (số liệu từ benchmark, seed cố định)

- **Census toàn bộ n ≤ 6** (mọi phân hoạch hai phía, mọi tập cung):
  0 vi phạm `n ≥ g·d`. Đẳng thức `n = g·d` chỉ xuất hiện khi hai phần
  **bằng nhau**: (2,2) có 3 đồ thị đẳng thức (2 chu trình 4 có hướng
  d=1, và K₂,₂ hai chiều d=2), (3,3) có 13 (12 chu trình 6 có hướng
  có nhãn d=1, và K₃,₃ hai chiều d=3). Phần lệch tốt nhất là (2,3)/(3,2)
  với `g·d/n = 0,8`. Slack `n − g·d` luôn cùng tính chẵn lẻ với `n`
  (vì `g·d` chẵn). Tại (3,3,d=2) mọi đồ thị đều có girth 2: cận cho
  `g ≤ 3` và girth hai phía chẵn nên `g = 2`.
- **Đẳng thức mọi girth chẵn**: blow-up chu trình có hướng `C_{2k}` với
  cụm cỡ `d` (cung đầy đủ từ cụm i sang cụm i+1) cho hai phần
  `(kd, kd)`, bậc ra đúng `d`, girth đúng `2k`, `n = g·d` — kiểm chứng
  lưới k=1..5, d=1..4. Lớp khoảng cách BFS từ một đỉnh là
  `[1, d, d, …, d, d−1]` (g−1 lớp cỡ d rồi lớp cuối d−1: tổng đúng gd).
- **d=1 phần lệch**: xây dựng chu trình qua phần nhỏ cho girth
  `2·min(a,b)`, slack `|a−b|`; cận định lý cho phép tới `2⌊n/2⌋` nên
  phần lệch là nơi cận lỏng nhất ở d=1.
- **So với đồ thị tổng quát** (census n ≤ 5, không nhất thiết hai phía):
  giả thuyết Caccetta–Häggkvist `g ≤ ⌈n/d⌉` đúng toàn bộ census;
  girth lẻ cho phép `g·d > n` (n=5: 24 đồ thị (d,g)=(2,3) chặt
  Caccetta–Häggkvist, `g·d/n = 6/5`) — tính hai phía giết đúng phần lẻ này.
- **Ngẫu nhiên bậc ra đúng d**: girth 2 gần như luôn (≥293/300 ở mọi cấu
  hình đo, kể cả (20,20,d=2) cận cho phép girth 20). Cận là hiện tượng
  cực trị cấu trúc, không phải điển hình.
- **Điều kiện cần đếm được** (lab tự suy ra, cài vào solver):
  girth ≥4 ép `d(a+b) ≤ ab` (cung A→B cấm cung ngược); girth ≥6 ép
  **mỗi phần ≥ 2d+1** qua phép chiếu hai bước lên một phần (bậc ra tối
  thiểu của phép chiếu ≥ d, không vòng lặp, không chu trình 2, nên số
  cung ≤ C(a,2)). Hệ quả: (4,9,d=2) slack 1 và (6,12,d=3) đẳng thức
  đều không thể có girth 6 dù `n ≥ 6d`.
- **Quyết định chính xác girth ≥6** (B&B MRV + forward checking, đối
  chiếu oracle liệt kê chu trình đơn): (6,6,d=2) tồn tại (blow-up);
  **(5,7,d=2) đẳng thức lệch phần không tồn tại** (69.948 nút B&B) —
  ở tham số này đẳng thức ép hai phần bằng nhau; (5,10) và (7,8)
  slack 3 tồn tại; (5,8) slack 1 và (8,10,d=3) đẳng thức lệch phần
  chưa quyết được trong giới hạn 200.000 nút (ghi rõ là chưa giải quyết,
  không phải chứng minh không tồn tại).
- **Annealing** (cực tiểu 100·c₂+10·c₄, c₂/c₄ = số chu trình 2/4 chính
  xác): (6,6,d=2) chỉ 3/10 restart chạm girth 6; (9,9,d=3) 0/10 dù
  blow-up tồn tại — cảnh quan phạt kẹt ở c₄=9; có slack thì chạm dễ
  ((10,10,d=2), (5,10), (7,8), (12,12,d=3) đều 10/10). Phần nhỏ
  (4,12,d=2) kẹt c₄=8 mọi restart, khớp điều kiện cần phần ≥2d+1.
- **Phép chiếu hai bước**: girth của D bằng đúng hai lần girth của phép
  chiếu (vòng lặp chiếu = chu trình 2); bậc ra phép chiếu ngẫu nhiên
  trung bình 3,36–6,94 so `d²`=4–9 (va chạm), còn blow-up đẳng thức
  có bậc ra phép chiếu đúng `d` mọi đỉnh (va chạm tối đa có cấu trúc).

## Cấu trúc

- `bipgirth/core.py` — girth BFS + oracle liệt kê chu trình đơn, census
  hai phía/tổng quát, blow-up, xây dựng d=1, phép chiếu hai bước, lớp
  khoảng cách, đếm chu trình 2/4 chính xác, annealing có seed, điều
  kiện cần đếm, B&B MRV quyết định tồn tại girth ≥ G.
- `tests/test_bipgirth.py` — 25 test unittest (girth đối chiếu oracle
  ngẫu nhiên, census (2,2)/(3,3) đếm tay được, đẳng thức blow-up,
  phép chiếu, solver chính xác, điều kiện cần).
- `benchmarks/bench.py` — 8 bảng: census hai phía, đẳng thức blow-up,
  d=1 lệch phần, census tổng quát, ngẫu nhiên, annealing, quyết định
  chính xác, phép chiếu/lớp khoảng cách.

## Giới hạn

Chỉ đọc abstract của bài báo; chứng minh, phân loại trường hợp đẳng thức
tổng quát và hệ quả Seymour–Spirkl của tác giả chưa được tái lập. Census
dừng ở n≤6 (hai phía) và n≤5 (tổng quát); B&B chưa quyết được (5,8,d=2)
và (8,10,d=3) ở giới hạn nút đã đặt; annealing là tìm kiếm heuristic,
không chạm được không có nghĩa là không tồn tại.

## English summary

Exact small-case laboratory for directed girth in bipartite digraphs,
motivated by Ai–Gutin–Hao–Liu (arXiv:2612.37087, abstract only): every
bipartite digraph of order n with minimum out-degree d ≥ 1 satisfies
n ≥ g(D)·d, sharp for every even girth. Census of all bipartite digraphs
with n ≤ 6 shows no violation and equality only for balanced parts;
blow-ups of directed even cycles attain equality for all even girths;
counting obstructions (girth ≥ 4 forces d(a+b) ≤ ab, girth ≥ 6 forces
both parts ≥ 2d+1 via the two-step projection) plus MRV branch-and-bound
prove the unbalanced equality case (5,7,d=2) has no girth-6 example,
while (5,8,d=2) and (8,10,d=3) remain unresolved at the stated node
limit. Pure Python standard library; 25 unit tests and 8 benchmark
tables.
