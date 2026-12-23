import random
import unittest
from collections import Counter

from bipgirth.core import (
    anneal_max_girth,
    blowup_cycle,
    bound_girth,
    census_bipartite,
    census_general,
    cycle_through_parts,
    distance_layers,
    exists_girth_at_least,
    girth,
    girth_oracle,
    is_bipartite_arcset,
    make_bipartite,
    max_girth_exact,
    min_out_degree,
    necessary_condition_violations,
    projection,
    random_regular,
    short_cycle_counts,
)


class TestGirth(unittest.TestCase):
    def test_two_cycle(self):
        out = make_bipartite(1, 1, [[0]], [[0]])
        self.assertEqual(girth(out), 2)
        self.assertEqual(girth_oracle(out), 2)

    def test_directed_cycle_4_and_6(self):
        out = make_bipartite(2, 2, [[0], [1]], [[1], [0]])
        self.assertEqual(girth(out), 4)
        a, b, oA, oB = blowup_cycle(3, 1)
        self.assertEqual(girth(make_bipartite(a, b, oA, oB)), 6)

    def test_acyclic_is_none(self):
        out = make_bipartite(2, 2, [[0, 1], [0]], [[], []])
        self.assertIsNone(girth(out))
        self.assertIsNone(girth_oracle(out))

    def test_girth_matches_oracle_random_bipartite(self):
        rng = random.Random(42)
        for a, b in [(2, 3), (3, 3), (4, 3), (3, 5)]:
            for _ in range(60):
                oA = [[j for j in range(b) if rng.random() < 0.4]
                      for _ in range(a)]
                oB = [[i for i in range(a) if rng.random() < 0.4]
                      for _ in range(b)]
                out = make_bipartite(a, b, oA, oB)
                self.assertEqual(girth(out), girth_oracle(out))

    def test_girth_matches_oracle_random_general(self):
        rng = random.Random(7)
        for n in (4, 5, 6):
            for _ in range(60):
                out = [0] * n
                for i in range(n):
                    for j in range(n):
                        if i != j and rng.random() < 0.35:
                            out[i] |= 1 << j
                self.assertEqual(girth(out), girth_oracle(out))

    def test_bipartite_girth_always_even(self):
        rng = random.Random(3)
        for _ in range(100):
            oA, oB = random_regular(4, 5, 2, rng)
            g = girth(make_bipartite(4, 5, oA, oB))
            self.assertEqual(g % 2, 0)


class TestConstructions(unittest.TestCase):
    def test_blowup_equality_grid(self):
        for k in range(1, 6):
            for d in range(1, 5):
                a, b, oA, oB = blowup_cycle(k, d)
                out = make_bipartite(a, b, oA, oB)
                self.assertEqual((a, b), (k * d, k * d))
                self.assertEqual(min_out_degree(out), d)
                self.assertEqual(girth(out), 2 * k)
                self.assertEqual(a + b, girth(out) * d)  # equality n = g*d
                self.assertTrue(is_bipartite_arcset(a, b, out))

    def test_cycle_through_parts_d1(self):
        for a, b in [(1, 5), (2, 5), (3, 3), (5, 2), (4, 7), (7, 4)]:
            oA, oB = cycle_through_parts(a, b)
            out = make_bipartite(a, b, oA, oB)
            self.assertEqual(min_out_degree(out), 1)
            self.assertEqual(girth(out), 2 * min(a, b))

    def test_bound_girth_parity(self):
        self.assertEqual(bound_girth(12, 2), 6)
        self.assertEqual(bound_girth(11, 2), 4)   # g even, g <= 5.5
        self.assertEqual(bound_girth(10, 3), 2)   # g <= 10/3 forces g=2
        self.assertEqual(bound_girth(18, 3), 6)


class TestCensus(unittest.TestCase):
    def test_census_2_2(self):
        r = census_bipartite(2, 2)
        self.assertEqual(r["feasible"], 81)
        self.assertEqual(r["violations"], 0)
        self.assertEqual(r["equality"], Counter({(1, 4): 2, (2, 2): 1}))
        self.assertEqual(r["max_ratio"], (4, 4))

    def test_census_3_3(self):
        r = census_bipartite(3, 3)
        self.assertEqual(r["feasible"], 117649)
        self.assertEqual(r["violations"], 0)
        # equality: 12 labelled directed 6-cycles (d=1) + K_{3,3} both ways
        self.assertEqual(r["equality"], Counter({(1, 6): 12, (3, 2): 1}))
        # d=2 forces g=2 because the bound gives g <= 3 and g is even
        self.assertEqual(r["dg"][(2, 2)], 4095)
        self.assertNotIn((2, 4), r["dg"])

    def test_census_unbalanced_no_equality(self):
        for a, b in [(1, 2), (1, 3), (2, 3), (2, 4), (1, 5)]:
            r = census_bipartite(a, b)
            self.assertEqual(r["violations"], 0)
            self.assertEqual(sum(r["equality"].values()), 0)
            # slack has the parity of n because g*d is even
            for s in r["slack"]:
                self.assertEqual(s % 2, (a + b) % 2)

    def test_census_general_small(self):
        r = census_general(3)
        self.assertEqual(r["ch_violations"], 0)
        self.assertEqual(r["equality"], Counter({(1, 3): 2}))
        # odd girth allows g*d > n: the 3-cycle has g*d/n = 4/3 here via
        # (d,g)=(1,3) n=3 equality, and max ratio exceeds 1 at n=4
        r4 = census_general(4)
        self.assertEqual(r4["ch_violations"], 0)
        num, den = r4["max_ratio"]
        self.assertGreater(num, den)


class TestProjectionAndLayers(unittest.TestCase):
    def test_projection_girth_is_half(self):
        rng = random.Random(11)
        for _ in range(50):
            a, b, d = 5, 6, 2
            oA, oB = random_regular(a, b, d, rng)
            out = make_bipartite(a, b, oA, oB)
            proj = projection(a, b, out)
            # projection girth with loops counting as 1
            if any(i in proj[i] for i in range(a)):
                pg = 1
            else:
                pout = [sum(1 << x for x in proj[i]) for i in range(a)]
                pg = girth(pout)
            self.assertEqual(girth(out), 2 * pg)

    def test_projection_blowup_is_blowup(self):
        a, b, oA, oB = blowup_cycle(3, 2)
        out = make_bipartite(a, b, oA, oB)
        proj = projection(a, b, out)
        # every A-vertex projects onto exactly the next A-cluster (size d)
        self.assertTrue(all(len(s) == 2 for s in proj))
        self.assertTrue(all(i not in proj[i] for i in range(a)))

    def test_distance_layers_blowup(self):
        a, b, oA, oB = blowup_cycle(3, 2)
        out = make_bipartite(a, b, oA, oB)
        self.assertEqual(distance_layers(out, 0), [1, 2, 2, 2, 2, 2, 1])
        a, b, oA, oB = blowup_cycle(4, 3)
        out = make_bipartite(a, b, oA, oB)
        self.assertEqual(distance_layers(out, 0),
                         [1, 3, 3, 3, 3, 3, 3, 3, 2])


class TestShortCycleCounts(unittest.TestCase):
    def test_counts_vs_bruteforce(self):
        rng = random.Random(5)
        for _ in range(40):
            a, b, d = 4, 5, 2
            oA, oB = random_regular(a, b, d, rng)
            c2, c4 = short_cycle_counts(a, b, oA, oB)
            setA = [set(s) for s in oA]
            setB = [set(s) for s in oB]
            brute2 = sum(1 for i in range(a) for j in range(b)
                         if j in setA[i] and i in setB[j])
            brute4 = 0
            for i in range(a):
                for i2 in range(a):
                    if i2 == i:
                        continue
                    for j in range(b):
                        for j2 in range(b):
                            if (j in setA[i] and i2 in setB[j]
                                    and j2 in setA[i2] and i in setB[j2]):
                                brute4 += 1
            # each 4-cycle counted twice in brute4 (two starting A-vertices
            # give the same cyclic order only when i,i2 swap roles: the
            # cycle i-j-i2-j2-i is also enumerated as i2-j2-i-j-i2)
            self.assertEqual(c2, brute2)
            self.assertEqual(2 * c4, brute4)

    def test_blowup_has_no_short_cycles(self):
        a, b, oA, oB = blowup_cycle(3, 3)
        self.assertEqual(short_cycle_counts(a, b, oA, oB), (0, 0))


class TestExactSolver(unittest.TestCase):
    def test_equality_balanced_exists(self):
        result, _ = exists_girth_at_least(6, 6, 2, 6)
        self.assertTrue(result)

    def test_equality_unbalanced_impossible(self):
        # n = 12 = 6*2 but parts (5,7) and (4,8): no girth-6 example,
        # so at these parameters equality forces balanced parts.
        for a, b in [(5, 7), (4, 8)]:
            result, _ = exists_girth_at_least(a, b, 2, 6)
            self.assertFalse(result)

    def test_bound_is_tight_small(self):
        # (3,3,d=2): bound g<=2, and g=2 is attained
        g, _ = max_girth_exact(3, 3, 2)
        self.assertEqual(g, 2)
        # (2,4,d=1): girth 4 = 2*min(a,b), bound allows 8
        g, _ = max_girth_exact(2, 4, 1)
        self.assertEqual(g, 4)

    def test_necessary_conditions(self):
        # (3,3,d=2): d(a+b)=12 > ab=9 forces a 2-cycle (census agrees)
        self.assertTrue(necessary_condition_violations(3, 3, 2, 4))
        # projection counting: girth 6 needs both parts >= 2d+1
        self.assertTrue(necessary_condition_violations(4, 9, 2, 6))
        self.assertTrue(necessary_condition_violations(6, 12, 3, 6))
        self.assertEqual(necessary_condition_violations(6, 6, 2, 6), [])
        self.assertEqual(necessary_condition_violations(5, 7, 2, 6), [])
        # solver uses the obstruction as an exact proof with 0 nodes
        self.assertEqual(exists_girth_at_least(6, 12, 3, 6), (False, 0))
        self.assertEqual(exists_girth_at_least(4, 9, 2, 6), (False, 0))

    def test_node_limit_returns_none(self):
        result, _ = exists_girth_at_least(6, 6, 2, 6, node_limit=1)
        self.assertIsNone(result)


class TestAnnealing(unittest.TestCase):
    def test_anneal_finds_girth6_when_slack(self):
        # n=20, d=2: bound g<=10; annealing reliably kills 2- and 4-cycles
        g, c2, c4, _, _ = anneal_max_girth(10, 10, 2, random.Random(500))
        self.assertEqual((c2, c4), (0, 0))
        self.assertGreaterEqual(g, 6)

    def test_anneal_never_beats_bound(self):
        for a, b, d in [(5, 7, 2), (6, 6, 2), (9, 9, 3)]:
            g, _, _, _, _ = anneal_max_girth(a, b, d, random.Random(1),
                                             iters=2000)
            self.assertLessEqual(g, bound_girth(a + b, d))


if __name__ == "__main__":
    unittest.main()
