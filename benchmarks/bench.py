"""Benchmark 8 bảng cho tetrafold-lab. Chạy: python3 -m benchmarks.bench
Số nguyên/Fraction chính xác trừ động học quét Gibbs và rò rỉ n=10
(float, ghi rõ). Chuỗi HP ngẫu nhiên ghi rõ seed."""

import random
import time
from collections import Counter
from fractions import Fraction

from tetrafold.core import (
    contacts, saw_list, count_saw, saw_fraction, all_walk_rows,
    ground_stats, leakage_exact, leakage_float, feasible_components,
    gibbs_counter, gibbs_masses, growth_distribution,
    gibbs_sweep_dynamics,
)


def table1():
    print("== Bảng 1: tỉ lệ tự tránh theo độ dài chuỗi ==")
    print("n  SAW  tổng walk  tỉ lệ %  kỳ vọng lần thử rejection")
    for n in range(5, 16):
        c = count_saw(n)
        tot = 4 ** (n - 1)
        print(f"{n}  {c}  {tot}  {100*c/tot:.3f}  {tot/c:.2f}")


def table2():
    print("\n== Bảng 2: xác suất trạng thái nền, đều-mọi-walk so neo SAW "
          "(300 chuỗi HP, seed 7) ==")
    print("n  tiếp xúc nền TB  suy biến nền TB  P(nền|đều)%  P(nền|neo)%  tỉ lệ")
    rng = random.Random(7)
    for n in range(6, 12):
        saws = saw_list(n)
        sc = [contacts(d) for d in saws]
        seqs = [tuple(1 if rng.random() < 0.5 else 0 for _ in range(n))
                for _ in range(300)]
        bests = degs = 0
        p_uni = p_anchor = Fraction(0)
        for seq in seqs:
            best, deg, total = ground_stats(n, seq, saws, sc)
            bests += best
            degs += deg
            p_uni += Fraction(deg, 4 ** (n - 1))
            p_anchor += Fraction(deg, total)
        p_uni /= 300
        p_anchor /= 300
        print(f"{n}  {bests/300:.3f}  {degs/300:.1f}  "
              f"{100*float(p_uni):.4f}  {100*float(p_anchor):.3f}  "
              f"{float(p_anchor/p_uni):.1f}x")


def table3():
    print("\n== Bảng 3: rò rỉ khả thi của mixer không ràng buộc từ neo "
          "(chọn vị trí đều, lấy mẫu lại hướng đều) ==")
    print("bước  n=8 (chính xác)  n=9 (chính xác)  n=10 (float)")
    l8 = leakage_exact(8, 16)
    l9 = leakage_exact(9, 16)
    l10 = leakage_float(10, 16)
    for t in range(17):
        print(f"{t}  {float(l8[t]):.4f}  {float(l9[t]):.4f}  {l10[t]:.4f}")
    print("giới hạn dừng = tỉ lệ SAW:",
          [f"{float(saw_fraction(n)):.4f}" for n in (8, 9, 10)])


def table4():
    print("\n== Bảng 4: đồ thị SAW dưới thay đổi một vị trí hướng "
          "(mixer neo có tới được mọi cấu hình khả thi?) ==")
    print("n  SAW  thành phần  lớn nhất %  bậc TB  bậc min  bậc max")
    for n in range(7, 12):
        ncomp, comps, avg, dmin, dmax = feasible_components(n)
        total = count_saw(n)
        print(f"{n}  {total}  {ncomp}  {100*comps[0]/total:.2f}  "
              f"{avg:.2f}  {dmin}  {dmax}")


def table5():
    print("\n== Bảng 5: phân phối dừng Gibbs w^(tiếp xúc H-H), 50 chuỗi "
          "HP seed 3, chính xác Fraction ==")
    for n in (10, 11):
        rows = all_walk_rows(n)
        rng = random.Random(3)
        seqs = [tuple(1 if rng.random() < 0.5 else 0 for _ in range(n))
                for _ in range(50)]
        counters = [gibbs_counter(n, s, rows) for s in seqs]
        print(f"-- n={n}: w  khả thi|mọi-walk %  nền|mọi-walk %  nền|chỉ-SAW %")
        for w in (1, 2, 3, 5, 10, 30, 100):
            fa = ga = gs = Fraction(0)
            for cnt in counters:
                f, g, s = gibbs_masses(cnt, w)
                fa += f
                ga += g
                gs += s
            print(f"   {w}  {100*float(fa/50):.3f}  {100*float(ga/50):.3f}  "
                  f"{100*float(gs/50):.3f}")


def table6():
    print("\n== Bảng 6: động học quét Gibbs w=5, n=9 (float), chuỗi cố định "
          "có nền 2 tiếp xúc ==")
    n = 9
    rng = random.Random(11)
    saws = saw_list(n)
    sc = [contacts(d) for d in saws]
    seq = None
    while seq is None:
        cand = tuple(1 if rng.random() < 0.5 else 0 for _ in range(n))
        if ground_stats(n, cand, saws, sc)[0] == 2:
            seq = cand
    print("chuỗi H=1:", seq)
    runs = {
        "chuẩn: đều + mixer tự do": ("uniform", False),
        "neo + mixer tự do (ablation)": ("anchor", False),
        "neo + mixer khả thi (hai giai đoạn)": ("anchor", True),
        "đều + mixer khả thi": ("uniform", True),
    }
    results = {name: gibbs_sweep_dynamics(n, seq, 5, 10, start, feas)
               for name, (start, feas) in runs.items()}
    print("quét  " + "  ".join(f"{name}: khả thi/nền" for name in runs))
    for t in range(11):
        cells = "  ".join(f"{results[name][t][0]:.4f}/{results[name][t][1]:.4f}"
                          for name in runs)
        print(f"{t}  {cells}")


def table7():
    print("\n== Bảng 7: chuẩn bị neo cổ điển: sinh trưởng tuần tự so đều "
          "trên SAW (chính xác) ==")
    print("n  chết %  TV(sinh trưởng có điều kiện, đều)  ESS tương đối  "
          "p_max/p_min  rejection kỳ vọng")
    for n in range(8, 13):
        dist, dead = growth_distribution(n)
        cond = {d: p / (1 - dead) for d, p in dist.items()}
        uniform = Fraction(1, len(cond))
        tv = sum(abs(p - uniform) for p in cond.values()) / 2
        ess = 1 / (len(cond) * sum(p * p for p in cond.values()))
        ratio = max(cond.values()) / min(cond.values())
        print(f"{n}  {100*float(dead):.3f}  {float(tv):.4f}  "
              f"{float(ess):.4f}  {float(ratio):.1f}  "
              f"{float(1/saw_fraction(n)):.2f}")


def table8():
    print("\n== Bảng 8: cảnh quan tiếp xúc n=11, SAW so mọi walk; suy biến "
          "nền theo số H ==")
    rows = all_walk_rows(11)
    saw_c = Counter(len(cs) for s, cs in rows if s)
    all_c = Counter(len(cs) for s, cs in rows)
    print("tiếp xúc  SAW %  mọi walk %")
    for k in sorted(set(saw_c) | set(all_c)):
        print(f"{k}  {100*saw_c[k]/sum(saw_c.values()):.3f}  "
              f"{100*all_c[k]/sum(all_c.values()):.3f}")
    saws = saw_list(11)
    sc = [contacts(d) for d in saws]
    rng = random.Random(5)
    print("số H  tiếp xúc nền TB  suy biến nền TB  P(nền|neo)% (100 chuỗi mỗi mức)")
    for h in (3, 5, 6, 8, 11):
        bests = degs = 0
        p = Fraction(0)
        for _ in range(100):
            idx = set(rng.sample(range(11), h))
            seq = tuple(1 if i in idx else 0 for i in range(11))
            best, deg, total = ground_stats(11, seq, saws, sc)
            bests += best
            degs += deg
            p += Fraction(deg, total)
        print(f"{h}  {bests/100:.3f}  {degs/100:.1f}  {100*float(p/100):.3f}")


if __name__ == "__main__":
    t0 = time.time()
    for fn in (table1, table2, table3, table4, table5, table6, table7,
               table8):
        fn()
    print(f"\nTổng thời gian benchmark: {time.time()-t0:.1f} giây")
