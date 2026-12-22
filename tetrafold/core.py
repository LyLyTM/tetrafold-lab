"""Gấp protein trên lưới tứ diện (diamond lattice): liệt kê chính xác,
proxy cổ điển cho thuật toán quantum-walk hai giai đoạn (neo khả thi +
mixer trong không gian khả thi).

Mô hình tái dựng tường minh từ abstract arXiv:2612.34632 (chỉ đọc
abstract, chưa đọc toàn văn):

- Lưới tứ diện = lưới kim cương: 4 vector kề
  (1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1); bước lẻ dùng vector âm.
  Một cấu hình n residue mã hoá bằng n-1 lựa chọn hướng d_i trong
  {0,1,2,3}; vị trí tích luỹ. Tự tránh (SAW) = mọi vị trí phân biệt.
  Chọn lại cùng chỉ số hướng ở bước kế tiếp là quay lui (va chạm).
- Năng lượng HP: E = -(số tiếp xúc H-H không kề theo chuỗi mà hai
  residue là kề lưới, |p_i-p_j|^2 = 3, |i-j| > 1).
- Proxy cổ điển của hai giai đoạn AQWOA:
  * "chuẩn" (standard): phân phối đều trên MỌI walk + mixer/thiên lệch
    năng lượng không ràng buộc;
  * "neo" (anchor): phân phối đều trên walk tự tránh (trạng thái neo
    lý tưởng hoá, khả thi 100%);
  * "mixer neo": cập nhật một vị trí hướng, đề xuất đều, chỉ chấp
    nhận nếu vẫn tự tránh (đối xứng, dừng đều trên SAW nếu liên thông);
  * thiên lệch Gibbs trọng số w^(số tiếp xúc H-H), w nguyên, tính
    chính xác bằng Fraction trên toàn bộ không gian trạng thái.
- Động học hữu hạn bước: quét Gibbs theo từng vị trí (float, ghi rõ),
  còn phân phối dừng và rò rỉ mixer tính chính xác (số nguyên/Fraction).

Thư viện chuẩn thuần.
"""

from collections import Counter, deque
from fractions import Fraction
from itertools import product

DIRS = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))


def positions(dirs):
    """Vị trí các residue cho dãy hướng dirs (dài n-1)."""
    pos = [(0, 0, 0)]
    x = y = z = 0
    for i, d in enumerate(dirs):
        s = 1 if i % 2 == 0 else -1
        dx, dy, dz = DIRS[d]
        x += s * dx
        y += s * dy
        z += s * dz
        pos.append((x, y, z))
    return pos


def is_saw(dirs):
    pos = positions(dirs)
    return len(set(pos)) == len(pos)


def contacts(dirs):
    """Các cặp (i, j), j-i>1, kề lưới (|p_i-p_j|^2 = 3)."""
    pos = positions(dirs)
    index = {}
    for i, p in enumerate(pos):
        index.setdefault(p, []).append(i)
    out = []
    for i, (x, y, z) in enumerate(pos):
        for dx, dy, dz in DIRS:
            for s in (1, -1):
                for j in index.get((x + s * dx, y + s * dy, z + s * dz), ()):
                    if j > i + 1:
                        out.append((i, j))
    return tuple(sorted(set(out)))


def hh_contacts(dirs, seq):
    """Số tiếp xúc H-H; seq là dãy 0/1 (1 = H)."""
    return sum(1 for i, j in contacts(dirs) if seq[i] and seq[j])


def encode(dirs):
    code = 0
    for d in dirs:
        code = code * 4 + d
    return code


def decode(code, m):
    ds = []
    for _ in range(m):
        ds.append(code % 4)
        code //= 4
    return tuple(reversed(ds))


def saw_list(n):
    """Mọi walk tự tránh n residue, dạng tuple hướng, DFS cắt tỉa."""
    out = []
    pos = [(0, 0, 0)]
    occ = {(0, 0, 0)}
    dirs = []

    def dfs(i):
        if i == n - 1:
            out.append(tuple(dirs))
            return
        s = 1 if i % 2 == 0 else -1
        x, y, z = pos[-1]
        for d, (dx, dy, dz) in enumerate(DIRS):
            p = (x + s * dx, y + s * dy, z + s * dz)
            if p not in occ:
                occ.add(p)
                pos.append(p)
                dirs.append(d)
                dfs(i + 1)
                dirs.pop()
                pos.pop()
                occ.remove(p)

    dfs(0)
    return out


def count_saw(n):
    """Đếm walk tự tránh n residue bằng DFS cắt tỉa (không lưu)."""
    cnt = 0
    pos = [(0, 0, 0)]
    occ = {(0, 0, 0)}

    def dfs(i):
        nonlocal cnt
        if i == n - 1:
            cnt += 1
            return
        s = 1 if i % 2 == 0 else -1
        x, y, z = pos[-1]
        for dx, dy, dz in DIRS:
            p = (x + s * dx, y + s * dy, z + s * dz)
            if p not in occ:
                occ.add(p)
                pos.append(p)
                dfs(i + 1)
                pos.pop()
                occ.remove(p)

    dfs(0)
    return cnt


def saw_fraction(n):
    return Fraction(count_saw(n), 4 ** (n - 1))


def all_walk_rows(n):
    """Mọi walk (kể cả không tự tránh): list (saw: bool, contacts: tuple)
    theo thứ tự mã hoá encode(). DFS chia sẻ tiền tố vị trí."""
    rows = []
    pos = [(0, 0, 0)]
    dirs = []

    def leaf():
        index = {}
        for i, p in enumerate(pos):
            index.setdefault(p, []).append(i)
        cs = set()
        for i, (x, y, z) in enumerate(pos):
            for dx, dy, dz in DIRS:
                for s in (1, -1):
                    for j in index.get((x + s * dx, y + s * dy, z + s * dz), ()):
                        if j > i + 1:
                            cs.add((i, j))
        rows.append((len(index) == n, tuple(sorted(cs))))

    def dfs(i):
        if i == n - 1:
            leaf()
            return
        s = 1 if i % 2 == 0 else -1
        x, y, z = pos[-1]
        for d, (dx, dy, dz) in enumerate(DIRS):
            pos.append((x + s * dx, y + s * dy, z + s * dz))
            dirs.append(d)
            dfs(i + 1)
            dirs.pop()
            pos.pop()

    dfs(0)
    return rows


def ground_stats(n, seq, saws=None, saw_contacts=None):
    """(tiếp xúc H-H tối đa trên SAW, số cấu hình nền, tổng SAW)."""
    if saws is None:
        saws = saw_list(n)
    if saw_contacts is None:
        saw_contacts = [contacts(d) for d in saws]
    best = -1
    deg = 0
    for cs, c in Counter(saw_contacts).items():
        e = sum(1 for i, j in cs if seq[i] and seq[j])
        if e > best:
            best, deg = e, c
        elif e == best:
            deg += c
    return best, deg, len(saws)


def _resample_step(vec, m, zero):
    """Một bước mixer không ràng buộc trên vector (nguyên hoặc float):
    chọn vị trí đều, lấy mẫu lại hướng đều. Dạng gộp nhóm: đích nhận
    tổng của 4 nguồn cùng nhóm chữ số tại vị trí được chọn."""
    N = len(vec)
    nv = [zero] * N
    for i in range(m):
        place = 4 ** (m - 1 - i)
        block = place * 4
        for start in range(0, N, block):
            for off in range(place):
                s = (vec[start + off] + vec[start + place + off]
                     + vec[start + 2 * place + off]
                     + vec[start + 3 * place + off])
                nv[start + off] += s
                nv[start + place + off] += s
                nv[start + 2 * place + off] += s
                nv[start + 3 * place + off] += s
    return nv


def leakage_exact(n, steps):
    """Khối lượng khả thi chính xác (Fraction) sau t bước mixer không
    ràng buộc (chọn vị trí đều, lấy mẫu lại hướng đều), xuất phát từ
    neo đều trên SAW. Lan truyền vector nguyên: mẫu số |SAW|*(4m)^t."""
    m = n - 1
    N = 4 ** m
    saws = saw_list(n)
    saw_codes = [encode(d) for d in saws]
    vec = [0] * N
    for c in saw_codes:
        vec[c] = 1
    out = [Fraction(1)]
    denom = len(saws)
    for _ in range(steps):
        vec = _resample_step(vec, m, 0)
        denom *= 4 * m
        out.append(Fraction(sum(vec[c] for c in saw_codes), denom))
    return out


def leakage_float(n, steps):
    """Như leakage_exact nhưng float, cho n lớn hơn."""
    m = n - 1
    N = 4 ** m
    saws = saw_list(n)
    saw_codes = [encode(d) for d in saws]
    dist = [0.0] * N
    for c in saw_codes:
        dist[c] = 1.0 / len(saws)
    out = [1.0]
    for _ in range(steps):
        dist = [x / (4 * m) for x in _resample_step(dist, m, 0.0)]
        out.append(sum(dist[c] for c in saw_codes))
    return out


def feasible_components(n):
    """Thành phần liên thông của đồ thị SAW dưới thay đổi một vị trí
    hướng (mixer neo). Trả (số thành phần, kích thước giảm dần, bậc
    trung bình, bậc min, bậc max)."""
    saws = saw_list(n)
    S = set(saws)
    seen = set()
    comps = []
    degrees = []
    for s0 in saws:
        deg = 0
        for i in range(n - 1):
            for d in range(4):
                if d != s0[i] and s0[:i] + (d,) + s0[i + 1:] in S:
                    deg += 1
        degrees.append(deg)
        if s0 in seen:
            continue
        size = 0
        queue = deque([s0])
        seen.add(s0)
        while queue:
            cur = queue.popleft()
            size += 1
            for i in range(n - 1):
                for d in range(4):
                    if d == cur[i]:
                        continue
                    nb = cur[:i] + (d,) + cur[i + 1:]
                    if nb in S and nb not in seen:
                        seen.add(nb)
                        queue.append(nb)
        comps.append(size)
    comps.sort(reverse=True)
    return len(comps), comps, sum(degrees) / len(degrees), min(degrees), max(degrees)


def gibbs_counter(n, seq, rows=None):
    """Counter (saw, số tiếp xúc H-H) trên mọi walk."""
    if rows is None:
        rows = all_walk_rows(n)
    cnt = Counter()
    for (saw, cs), c in Counter(rows).items():
        e = sum(1 for i, j in cs if seq[i] and seq[j])
        cnt[(saw, e)] += c
    return cnt


def gibbs_masses(cnt, w):
    """Khối lượng dừng Gibbs trọng số w^e chính xác (Fraction):
    (khả thi | mọi walk, nền | mọi walk, nền | chỉ SAW)."""
    gmax = max(e for (s, e) in cnt if s)
    tot_all = sum(c * w ** e for (s, e), c in cnt.items())
    tot_saw = sum(c * w ** e for (s, e), c in cnt.items() if s)
    feas = sum(c * w ** e for (s, e), c in cnt.items() if s)
    ground = cnt[(True, gmax)] * w ** gmax
    return (Fraction(feas, tot_all), Fraction(ground, tot_all),
            Fraction(ground, tot_saw))


def growth_distribution(n):
    """Phân phối sinh trưởng tuần tự (Rosenbluth không trọng số): mỗi
    bước chọn đều trong các hướng không va chạm; chết nếu không còn.
    Trả dict dirs -> Fraction xác suất, và xác suất chết (attrition)."""
    dist = {}
    dead = Fraction(0)
    pos = [(0, 0, 0)]
    occ = {(0, 0, 0)}
    dirs = []

    def dfs(i, p):
        nonlocal dead
        if i == n - 1:
            dist[tuple(dirs)] = p
            return
        s = 1 if i % 2 == 0 else -1
        x, y, z = pos[-1]
        options = []
        for d, (dx, dy, dz) in enumerate(DIRS):
            q = (x + s * dx, y + s * dy, z + s * dz)
            if q not in occ:
                options.append((d, q))
        if not options:
            dead += p
            return
        share = p / len(options)
        for d, q in options:
            occ.add(q)
            pos.append(q)
            dirs.append(d)
            dfs(i + 1, share)
            dirs.pop()
            pos.pop()
            occ.remove(q)

    dfs(0, Fraction(1))
    return dist, dead


def gibbs_sweep_dynamics(n, seq, w, sweeps, start, feasible_only):
    """Động học quét Gibbs theo vị trí (float). start: 'uniform' (đều
    mọi walk) hoặc 'anchor' (đều trên SAW). feasible_only: cập nhật
    Gibbs giới hạn trong các hướng giữ tự tránh (trạng thái không khả
    thi giữ nguyên khối lượng). Trả list (khả thi, nền) sau mỗi quét,
    gồm thời điểm 0."""
    m = n - 1
    N = 4 ** m
    rows = all_walk_rows(n)
    energy = []
    saw_flag = []
    for saw, cs in rows:
        energy.append(sum(1 for i, j in cs if seq[i] and seq[j]))
        saw_flag.append(saw)
    gmax = max(e for e, s in zip(energy, saw_flag) if s)
    weight = [float(w) ** e for e in energy]
    dist = [0.0] * N
    if start == "uniform":
        dist = [1.0 / N] * N
    elif start == "anchor":
        codes = [c for c in range(N) if saw_flag[c]]
        for c in codes:
            dist[c] = 1.0 / len(codes)
    else:
        raise ValueError(start)
    digits = [decode(c, m) for c in range(N)]

    def masses():
        feas = sum(dist[c] for c in range(N) if saw_flag[c])
        ground = sum(dist[c] for c in range(N)
                     if saw_flag[c] and energy[c] == gmax)
        return feas, ground

    out = [masses()]
    for _ in range(sweeps):
        for i in range(m):
            place = 4 ** (m - 1 - i)
            nd = [0.0] * N
            for code in range(N):
                p = dist[code]
                if p == 0.0:
                    continue
                if feasible_only and not saw_flag[code]:
                    nd[code] += p
                    continue
                base = code - digits[code][i] * place
                cands = [base + d * place for d in range(4)]
                if feasible_only:
                    cands = [c for c in cands if saw_flag[c]]
                tot = sum(weight[c] for c in cands)
                for c in cands:
                    nd[c] += p * weight[c] / tot
            dist = nd
        out.append(masses())
    return out
