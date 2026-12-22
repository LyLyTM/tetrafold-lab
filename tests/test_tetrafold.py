import random
import unittest
from fractions import Fraction
from itertools import product

from tetrafold.core import (
    DIRS, positions, is_saw, contacts, hh_contacts, encode, decode,
    saw_list, count_saw, saw_fraction, all_walk_rows, ground_stats,
    leakage_exact, leakage_float, feasible_components, gibbs_counter,
    gibbs_masses, growth_distribution, gibbs_sweep_dynamics,
)


class TestLattice(unittest.TestCase):
    def test_positions_first_step(self):
        self.assertEqual(positions((0,)), [(0, 0, 0), (1, 1, 1)])
        self.assertEqual(positions((1,)), [(0, 0, 0), (1, -1, -1)])

    def test_backtrack_is_collision(self):
        # cùng chỉ số hướng hai bước liên tiếp = quay lui
        for d in range(4):
            self.assertFalse(is_saw((d, d)))
            self.assertEqual(positions((d, d))[2], (0, 0, 0))

    def test_step_length_squared_3(self):
        for dirs in product(range(4), repeat=5):
            pos = positions(dirs)
            for a, b in zip(pos, pos[1:]):
                self.assertEqual(sum((a[k] - b[k]) ** 2 for k in range(3)), 3)

    def test_encode_decode_roundtrip(self):
        for dirs in product(range(4), repeat=6):
            self.assertEqual(decode(encode(dirs), 6), dirs)

    def test_contacts_are_nonadjacent_neighbours(self):
        for dirs in saw_list(9):
            pos = positions(dirs)
            for i, j in contacts(dirs):
                self.assertGreater(j, i + 1)
                self.assertEqual(
                    sum((pos[i][k] - pos[j][k]) ** 2 for k in range(3)), 3)

    def test_contacts_bruteforce(self):
        rng = random.Random(1)
        for _ in range(200):
            dirs = tuple(rng.randrange(4) for _ in range(9))
            pos = positions(dirs)
            brute = tuple(
                (i, j) for i in range(10) for j in range(i + 2, 10)
                if sum((pos[i][k] - pos[j][k]) ** 2 for k in range(3)) == 3)
            self.assertEqual(contacts(dirs), brute)


class TestEnumeration(unittest.TestCase):
    def test_saw_counts(self):
        expected = {5: 108, 6: 324, 7: 948, 8: 2796, 9: 8196,
                    10: 24060, 11: 70188}
        for n, c in expected.items():
            self.assertEqual(count_saw(n), c)
            self.assertEqual(len(saw_list(n)), c)

    def test_saw_fraction_below_5pct_at_13(self):
        # abstract: tỉ lệ tự tránh dưới 5% ở 13 residue
        self.assertEqual(count_saw(13), 597996)
        self.assertLess(saw_fraction(13), Fraction(1, 20))
        self.assertGreater(saw_fraction(12), Fraction(1, 25))

    def test_saw_fraction_decreasing(self):
        fr = [saw_fraction(n) for n in range(5, 13)]
        self.assertTrue(all(a > b for a, b in zip(fr, fr[1:])))

    def test_all_walk_rows_match_bruteforce(self):
        n = 8
        rows = all_walk_rows(n)
        self.assertEqual(len(rows), 4 ** (n - 1))
        for code, (saw, cs) in enumerate(rows):
            dirs = decode(code, n - 1)
            self.assertEqual(saw, is_saw(dirs))
            self.assertEqual(cs, contacts(dirs))
        self.assertEqual(sum(1 for s, _ in rows if s), count_saw(n))

    def test_ground_stats_bruteforce(self):
        n = 9
        seq = (1, 0, 1, 1, 0, 0, 1, 0, 1)
        best, deg, total = ground_stats(n, seq)
        es = [hh_contacts(d, seq) for d in saw_list(n)]
        self.assertEqual(best, max(es))
        self.assertEqual(deg, es.count(max(es)))
        self.assertEqual(total, len(es))

    def test_max_contacts_small(self):
        # lưới kim cương thưa: n=11 tối đa 2 tiếp xúc không kề chuỗi
        self.assertEqual(max(len(contacts(d)) for d in saw_list(11)), 2)


class TestMixers(unittest.TestCase):
    def test_leakage_exact_starts_1_decays_to_fraction(self):
        out = leakage_exact(8, 30)
        self.assertEqual(out[0], Fraction(1))
        self.assertTrue(all(isinstance(x, Fraction) for x in out))
        self.assertTrue(all(a >= b for a, b in zip(out, out[1:])))
        self.assertAlmostEqual(float(out[-1]), float(saw_fraction(8)),
                               places=3)

    def test_leakage_float_matches_exact(self):
        exact = leakage_exact(8, 8)
        approx = leakage_float(8, 8)
        for a, b in zip(exact, approx):
            self.assertAlmostEqual(float(a), b, places=12)

    def test_feasible_graph_connected(self):
        for n in (7, 8, 9):
            ncomp, comps, avg_deg, dmin, dmax = feasible_components(n)
            self.assertEqual(ncomp, 1)
            self.assertEqual(comps[0], count_saw(n))
            self.assertGreater(dmin, 0)

    def test_gibbs_w1_recovers_uniform(self):
        n = 9
        seq = (1, 1, 0, 1, 0, 1, 0, 0, 1)
        cnt = gibbs_counter(n, seq)
        feas, ground_all, ground_saw = gibbs_masses(cnt, 1)
        self.assertEqual(feas, saw_fraction(n))
        best, deg, total = ground_stats(n, seq)
        self.assertEqual(ground_saw, Fraction(deg, total))
        self.assertEqual(ground_all, Fraction(deg, 4 ** (n - 1)))

    def test_gibbs_energy_bias_hurts_unrestricted(self):
        # thiên lệch năng lượng không ràng buộc ĐẨY khối lượng ra khỏi
        # vùng khả thi: walk va chạm tạo thêm tiếp xúc
        n = 10
        rng = random.Random(3)
        rows = all_walk_rows(n)
        feas = {w: Fraction(0) for w in (1, 5, 30)}
        ground_saw = {w: Fraction(0) for w in (1, 5, 30)}
        for _ in range(20):
            seq = tuple(1 if rng.random() < 0.5 else 0 for _ in range(n))
            cnt = gibbs_counter(n, seq, rows)
            for w in feas:
                f, _, g = gibbs_masses(cnt, w)
                feas[w] += f
                ground_saw[w] += g
        self.assertGreater(feas[1], feas[5])
        self.assertGreater(feas[5], feas[30])
        self.assertLess(ground_saw[1], ground_saw[30])

    def test_dynamics_feasible_mixer_keeps_feasibility(self):
        n = 9
        seq = (1, 0, 1, 1, 0, 1, 0, 1, 1)
        out = gibbs_sweep_dynamics(n, seq, 5, 6, "anchor", True)
        for feas, ground in out:
            self.assertAlmostEqual(feas, 1.0, places=9)
        self.assertGreater(out[-1][1], out[0][1])

    def test_dynamics_standard_loses_feasibility(self):
        n = 9
        seq = (1, 0, 1, 1, 0, 1, 0, 1, 1)
        out = gibbs_sweep_dynamics(n, seq, 5, 6, "uniform", False)
        self.assertAlmostEqual(out[0][0], float(saw_fraction(n)), places=9)
        self.assertLess(out[-1][0], out[0][0])


class TestAnchorPreparation(unittest.TestCase):
    def test_growth_distribution_sums_with_dead(self):
        dist, dead = growth_distribution(9)
        self.assertEqual(sum(dist.values()) + dead, Fraction(1))
        self.assertEqual(set(dist), set(saw_list(9)))

    def test_growth_not_uniform(self):
        dist, dead = growth_distribution(9)
        probs = list(dist.values())
        self.assertGreater(max(probs), min(probs))
        # ESS tương đối < 1: sinh trưởng lệch khỏi đều trên SAW
        cond = [p / (1 - dead) for p in probs]
        ess = 1 / (len(cond) * sum(p * p for p in cond))
        self.assertLess(ess, 1)

    def test_rejection_expected_trials(self):
        # kỳ vọng số lần thử lấy mẫu đều mọi walk để được một SAW
        self.assertEqual(1 / saw_fraction(11), Fraction(4 ** 10, 70188))
        self.assertGreater(1 / saw_fraction(13), 28)


if __name__ == "__main__":
    unittest.main()
