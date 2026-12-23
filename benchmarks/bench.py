"""Benchmark tables for bipgirth-lab.  Run: python3 -m benchmarks.bench

All randomness is seeded; exact tables are exhaustive.  The theorem
under study (Ai-Gutin-Hao-Liu, arXiv:2612.37087, abstract only): a
bipartite digraph of order n with minimum out-degree d >= 1 satisfies
n >= g(D) * d, sharp for every even girth g(D).
"""

import random
import time
from collections import Counter
from fractions import Fraction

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
    make_bipartite,
    min_out_degree,
    projection,
    random_regular,
)


def table1_census_bipartite():
    print("== Table 1: census of ALL bipartite digraphs, n <= 6 ==")
    print("parts  feasible  violations  max g*d/n  equality(d,g):count  slack dist")
    for n in range(2, 7):
        for a in range(1, n):
            b = n - a
            r = census_bipartite(a, b)
            num, den = r["max_ratio"]
            eq = dict(sorted(r["equality"].items())) or "-"
            slack = dict(sorted(r["slack"].items()))
            print(f"({a},{b})  {r['feasible']:>8}  {r['violations']:>10}  "
                  f"{num}/{den}={num/den:.3f}  {eq}  {slack}")


def table2_equality_constructions():
    print("\n== Table 2: blow-up of directed 2k-cycle, cluster size d "
          "(equality n = g*d) ==")
    print("k  d  parts    n   min-out  girth  n-g*d")
    for k in range(1, 6):
        for d in range(1, 5):
            a, b, oA, oB = blowup_cycle(k, d)
            out = make_bipartite(a, b, oA, oB)
            g = girth(out)
            print(f"{k}  {d}  ({a},{b})  {a+b:>3}  {min_out_degree(out):>7}  "
                  f"{g:>5}  {a+b-g*d:>5}")


def table3_d1_unbalanced():
    print("\n== Table 3: d=1, unbalanced parts: girth 2*min(a,b) construction "
          "vs bound ==")
    print("parts    n  girth  bound_g  slack n-g")
    for a, b in [(1, 5), (2, 5), (3, 7), (4, 7), (5, 5), (7, 4), (2, 10)]:
        oA, oB = cycle_through_parts(a, b)
        out = make_bipartite(a, b, oA, oB)
        g = girth(out)
        print(f"({a},{b})  {a+b:>3}  {g:>5}  {bound_girth(a+b, 1):>7}  "
              f"{a+b-g:>9}")


def table4_general_vs_bipartite():
    print("\n== Table 4: census of ALL loopless digraphs (not necessarily "
          "bipartite), n <= 5 ==")
    print("n  feasible  CH violations g>ceil(n/d)  max g*d/n  equality(d,g)  "
          "CH-tight g=ceil(n/d) (d,g)  (d,g) counts with g odd")
    for n in range(2, 6):
        r = census_general(n)
        num, den = r["max_ratio"]
        odd = {k: v for k, v in sorted(r["dg"].items()) if k[1] % 2 == 1}
        print(f"{n}  {r['feasible']:>8}  {r['ch_violations']:>24}  "
              f"{num}/{den}={num/den:.3f}  {dict(sorted(r['equality'].items()))}  "
              f"{dict(sorted(r['ch_tight'].items()))}  {odd}")


def table5_random_regular():
    print("\n== Table 5: seeded random out-degree-exactly-d bipartite "
          "digraphs, girth distribution (300 samples) ==")
    print("parts    d  bound_g  girth distribution")
    rng = random.Random(1)
    for a, b, d in [(6, 6, 2), (5, 7, 2), (10, 10, 2), (10, 10, 3),
                    (9, 9, 3), (15, 15, 3), (20, 20, 2), (20, 20, 5),
                    (7, 14, 2), (12, 12, 3)]:
        dist = Counter()
        for _ in range(300):
            oA, oB = random_regular(a, b, d, rng)
            dist[girth(make_bipartite(a, b, oA, oB))] += 1
        print(f"({a},{b})  {d}  {bound_girth(a+b, d):>7}  "
              f"{dict(sorted(dist.items()))}")


def table6_annealing():
    print("\n== Table 6: simulated annealing (minimise 100*c2+10*c4), "
          "10 restarts x 8000 iters ==")
    print("parts    d  n  bound_g  girth over restarts  best (c2,c4)")
    for a, b, d in [(6, 6, 2), (5, 7, 2), (4, 8, 2), (4, 12, 2), (9, 9, 3),
                    (8, 10, 3), (10, 10, 2), (5, 10, 2), (7, 8, 2),
                    (12, 12, 3)]:
        dist = Counter()
        best = None
        for s in range(10):
            g, c2, c4, _, _ = anneal_max_girth(a, b, d,
                                               random.Random(500 + s))
            dist[g] += 1
            if best is None or (c2, c4) < best:
                best = (c2, c4)
        print(f"({a},{b})  {d}  {a+b:>2}  {bound_girth(a+b, d):>7}  "
              f"{dict(sorted(dist.items()))}  {best}")


def table7_exact_decisions():
    print("\n== Table 7: exact decisions, does girth >= G exist? "
          "(counting obstructions first, then branch-and-bound, "
          "node limit 200000) ==")
    print("parts    d  G  n-G*d  exists  nodes")
    cases = [
        (6, 6, 2, 6),    # equality, balanced: blow-up exists
        (5, 7, 2, 6),    # equality, unbalanced: exact B&B says no
        (4, 8, 2, 6),    # equality, unbalanced: projection counting
        (4, 9, 2, 6),    # slack 1: projection counting (a < 2d+1)
        (5, 8, 2, 6),    # slack 1, unbalanced: unresolved at limit
        (5, 10, 2, 6),   # slack 3: exists
        (7, 8, 2, 6),    # slack 3: exists
        (6, 12, 3, 6),   # equality d=3: projection counting (a < 2d+1)
        (8, 10, 3, 6),   # equality d=3 unbalanced: unresolved at limit
    ]
    for a, b, d, G in cases:
        result, nodes = exists_girth_at_least(a, b, d, G,
                                              node_limit=200_000)
        print(f"({a},{b})  {d}  {G}  {a+b-G*d:>5}  {str(result):>6}  {nodes}")


def table8_projection_layers():
    print("\n== Table 8: two-step projection onto A and BFS distance layers ==")
    print("random regular (200 samples): min projection out-degree dist, "
          "mean projection out-degree vs d^2")
    rng = random.Random(7)
    for a, b, d in [(6, 6, 2), (9, 9, 3), (12, 12, 2), (12, 12, 3)]:
        mins = Counter()
        total = Fraction(0)
        for _ in range(200):
            oA, oB = random_regular(a, b, d, rng)
            proj = projection(a, b, make_bipartite(a, b, oA, oB))
            mins[min(len(s) for s in proj)] += 1
            total += Fraction(sum(len(s) for s in proj), a)
        print(f"({a},{b},d={d})  min-dist={dict(sorted(mins.items()))}  "
              f"mean={float(total/200):.2f}  d^2={d*d}")
    print("blow-up equality cases: projection out-degrees, layers from vertex 0")
    for k, d in [(3, 2), (3, 3), (4, 2), (4, 3)]:
        a, b, oA, oB = blowup_cycle(k, d)
        out = make_bipartite(a, b, oA, oB)
        proj = projection(a, b, out)
        print(f"k={k},d={d} parts=({a},{b}) proj-out-degs="
              f"{sorted(set(len(s) for s in proj))} loops="
              f"{sum(1 for i in range(a) if i in proj[i])} "
              f"layers={distance_layers(out, 0)}")


def main():
    t0 = time.time()
    table1_census_bipartite()
    table2_equality_constructions()
    table3_d1_unbalanced()
    table4_general_vs_bipartite()
    table5_random_regular()
    table6_annealing()
    table7_exact_decisions()
    table8_projection_layers()
    print(f"\ntotal benchmark time: {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
