import itertools
import random
import unittest

from oddhole.core import (
    adj_from_mask, alpha, alpha_bb, blow_up, census, chi,
    chi_bounds, chi_via_independent_sets, circular_complete, complement,
    complete, complete_multipartite, cycle, disjoint_union, greedy_chi,
    has_odd_hole, holes_of_length, induced, is_good_set, is_odd_hole_free,
    is_perfect_bruteforce, join, k_colorable, log2_chi_bound,
    min_partition, mycielski, odd_holes, omega, omega_bb, partition_bound,
    partition_hypotheses, path, petersen, random_graph, substitute,
)


class TestHoles(unittest.TestCase):
    def test_cycles(self):
        self.assertFalse(is_odd_hole_free(cycle(5)))
        self.assertTrue(is_odd_hole_free(cycle(6)))
        self.assertFalse(is_odd_hole_free(cycle(7)))
        self.assertTrue(is_odd_hole_free(cycle(8)))
        self.assertEqual(len(holes_of_length(cycle(6), 6)), 1)

    def test_chord_kills_hole(self):
        # C6 plus a long chord: still no odd hole; C5 plus chord has triangle
        g = cycle(6)
        adj = list(g)
        adj[0] |= 1 << 3
        adj[3] |= 1 << 0
        self.assertTrue(is_odd_hole_free(tuple(adj)))

    def test_petersen_and_grotzsch_have_odd_holes(self):
        self.assertTrue(has_odd_hole(petersen()))
        self.assertTrue(has_odd_hole(mycielski(cycle(5))))

    def test_antiholes_are_odd_hole_free(self):
        for n in (7, 9, 11):
            self.assertTrue(is_odd_hole_free(complement(cycle(n))))


class TestChiOmega(unittest.TestCase):
    def test_known_values(self):
        cases = [
            (complete(5), 5, 5),
            (cycle(6), 2, 2),
            (complement(cycle(7)), 3, 4),
            (complement(cycle(9)), 4, 5),
            (petersen(), 2, 3),
            (mycielski(cycle(5)), 2, 4),
            (complete_multipartite([2, 2, 2]), 3, 3),
            (circular_complete(11, 3), 3, 4),
            (circular_complete(13, 3), 4, 5),
        ]
        for g, om, c in cases:
            self.assertEqual(omega(g), om)
            self.assertEqual(chi(g), c)

    def test_chi_cross_check_random(self):
        rng = random.Random(11)
        for n in range(2, 10):
            for _ in range(25):
                g = random_graph(n, rng.choice([0.2, 0.5, 0.8]), rng)
                self.assertEqual(chi(g), chi_via_independent_sets(g))
                self.assertEqual(omega_bb(g), omega(g))
                self.assertEqual(alpha_bb(g), alpha(g))
                lo, hi = chi_bounds(g)
                self.assertLessEqual(lo, chi(g))
                self.assertLessEqual(chi(g), hi)

    def test_omega_two_collapses(self):
        # Triangle-free + odd-hole-free => bipartite => chi <= 2.
        rng = random.Random(3)
        checked = 0
        for _ in range(400):
            g = random_graph(9, 0.35, rng)
            if omega(g) <= 2 and is_odd_hole_free(g):
                self.assertLessEqual(chi(g), 2)
                checked += 1
        self.assertGreater(checked, 20)

    def test_greedy_can_overshoot(self):
        # Crown graph K_{4,4} minus matching: bipartite, greedy order bad.
        g = complete_multipartite([4, 4])
        adj = list(g)
        for i in range(4):
            adj[i] &= ~(1 << (4 + i))
            adj[4 + i] &= ~(1 << i)
        g = tuple(adj)
        self.assertEqual(chi(g), 2)
        order = [0, 4, 1, 5, 2, 6, 3, 7]
        self.assertEqual(greedy_chi(g, order), 4)

    def test_perfectness(self):
        self.assertTrue(is_perfect_bruteforce(cycle(6)))
        self.assertTrue(is_perfect_bruteforce(complete_multipartite([2, 3])))
        # antihole C7: odd-hole-free but imperfect (chi 4 > omega 3)
        self.assertFalse(is_perfect_bruteforce(complement(cycle(7))))
        self.assertFalse(is_perfect_bruteforce(cycle(5)))


class TestFamilies(unittest.TestCase):
    def test_circular_complete_threshold(self):
        for p in range(7, 11):
            self.assertFalse(is_odd_hole_free(circular_complete(p, 3)))
        for p in range(11, 18):
            g = circular_complete(p, 3)
            self.assertTrue(is_odd_hole_free(g))
            lo, hi = chi_bounds(g)
            self.assertEqual(lo, hi)

    def test_blow_up_join_union_substitute(self):
        ah = complement(cycle(7))
        g = blow_up(ah, [2] * 7)
        self.assertTrue(is_odd_hole_free(g))
        self.assertEqual(omega_bb(g), 3)
        self.assertEqual(chi_bounds(g), (4, 4))
        self.assertTrue(is_odd_hole_free(join(cycle(6), cycle(6))))
        self.assertTrue(is_odd_hole_free(disjoint_union(ah, cycle(6))))
        s = substitute(ah, cycle(6))
        self.assertEqual(len(s), 42)
        self.assertEqual(omega_bb(s), 6)
        self.assertEqual(alpha_bb(s), 6)


class TestCensus(unittest.TestCase):
    def test_census_small(self):
        r5 = census(5)
        self.assertEqual(r5["total"], 1024)
        self.assertEqual(sum(r5["odd_hole_free"].values()), 1012)
        # n <= 6: odd-hole-free forces chi == omega
        r6 = census(6)
        self.assertEqual(sum(r6["odd_hole_free"].values()), 30824)
        for (om, c) in r6["odd_hole_free"]:
            self.assertEqual(om, c)
        # but general graphs on 5 vertices already have a gap (C5)
        self.assertGreater(r5["all"][(2, 3)], 0)

    def test_mask_roundtrip(self):
        g = adj_from_mask(5, 0b1010101010)
        self.assertEqual(len(g), 5)
        for i in range(5):
            for j in range(5):
                self.assertEqual(bool(g[i] >> j & 1), bool(g[j] >> i & 1))


class TestPartition(unittest.TestCase):
    def test_bounds(self):
        self.assertEqual(partition_bound(1), 1.0)
        self.assertEqual(partition_bound(2), 16.0)
        self.assertAlmostEqual(log2_chi_bound(2), 8.0)
        self.assertEqual(log2_chi_bound(1), 0.0)

    def test_k1_full_hypotheses_one_part(self):
        # A independent, every b adjacent to A, even induced paths,
        # odd-hole-free: B itself must be good (bound is 1).
        rng = random.Random(7)
        checked = 0
        for mask in range(1 << 10):
            g = adj_from_mask(5, mask)
            if not is_odd_hole_free(g):
                continue
            for code in range(3 ** 5):
                A, B, c = [], [], code
                for v in range(5):
                    r, c = c % 3, c // 3
                    if r == 1:
                        A.append(v)
                    elif r == 2:
                        B.append(v)
                if not A or not B:
                    continue
                h = partition_hypotheses(g, A, B)
                if (h["k"] == 1 and h["every_b_has_neighbor_in_A"]
                        and h["even_induced_paths"]):
                    self.assertEqual(min_partition(g, A, B), 1)
                    checked += 1
        self.assertGreater(checked, 1000)

    def test_parity_condition_is_load_bearing(self):
        # Drop the even-path condition (k=1): failures exist already n=5.
        failures = 0
        for mask in range(1 << 10):
            g = adj_from_mask(5, mask)
            if not is_odd_hole_free(g):
                continue
            for A in itertools.combinations(range(5), 2):
                B = [v for v in range(5) if v not in A]
                h = partition_hypotheses(g, A, B)
                if (h["k"] == 1 and h["every_b_has_neighbor_in_A"]
                        and not h["even_induced_paths"]
                        and min_partition(g, A, B) > 1):
                    failures += 1
        self.assertGreater(failures, 0)

    def test_good_set_and_min_partition(self):
        # A = {0,1} edge, B = {2,3} edge; 2 adjacent only 0, 3 only 1:
        # clique {2,3} has no common neighbor in A, so need 2 parts.
        g = adj_from_mask(4, 0)
        edges = [(0, 1), (2, 3), (0, 2), (1, 3)]
        adj = [0] * 4
        for i, j in edges:
            adj[i] |= 1 << j
            adj[j] |= 1 << i
        g = tuple(adj)
        self.assertFalse(is_good_set(g, [0, 1], [2, 3]))
        self.assertEqual(min_partition(g, [0, 1], [2, 3]), 2)
        # singleton without neighbor in A: no partition
        self.assertIsNone(min_partition(path(3), [0], [2]))


if __name__ == "__main__":
    unittest.main()
