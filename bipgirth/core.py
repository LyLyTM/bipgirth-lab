"""Directed girth in bipartite digraphs: exact small-case laboratory.

Motivated by Ai, Gutin, Hao & Liu, "Directed girth in bipartite digraphs"
(arXiv:2612.37087, submitted 22 Dec 2026).  Only the abstract was read: it
states that every bipartite digraph D of order n with minimum out-degree
d >= 1 satisfies n >= g(D) * d, where g(D) is the length of a shortest
directed cycle, with no assumption on the part sizes, and that the bound
is attained for every even value of g(D).  This lab does NOT reproduce the
authors' proof (weighted minimal counterexample, two-step projection,
distance-layer surplus/deficit comparison).  Instead it rebuilds the
objects explicitly and checks the bound, its sharpness and its equality
cases by census, exact branch-and-bound, constructions and seeded search.

Representation: a digraph on n vertices is a list ``out`` of bitmasks,
``out[u]`` having bit v set iff arc u -> v exists.  A bipartite digraph
with parts A (size a) and B (size b) uses vertices 0..a-1 for A and
a..a+b-1 for B; arcs only go between the parts.  The pair-of-lists form
``(outA, outB)`` stores, for each a-vertex, the list of B-indices it
points to, and symmetrically for B.
"""

import math
import random
from collections import Counter
from itertools import combinations


# --------------------------------------------------------------------------
# Basic digraph utilities
# --------------------------------------------------------------------------

def bits(mask):
    """Yield indices of set bits in mask."""
    while mask:
        lsb = mask & -mask
        yield lsb.bit_length() - 1
        mask ^= lsb


def out_degrees(out):
    return [bin(m).count("1") for m in out]


def min_out_degree(out):
    return min(out_degrees(out)) if out else 0


def girth(out):
    """Length of a shortest directed cycle, or None if acyclic.

    BFS from each start vertex s; an arc u -> s closing a BFS layer of
    depth dist(u) gives a directed cycle of length dist(u) + 1 through s,
    and the first time BFS reaches such an arc the cycle is shortest
    through s (BFS explores in increasing distance from s).
    """
    n = len(out)
    best = None
    for s in range(n):
        seen = {s}
        layer = [s]
        dist = 0
        while layer:
            dist += 1
            if best is not None and dist >= best:
                break
            nxt = []
            for u in layer:
                for v in bits(out[u]):
                    if v == s:
                        if dist >= 2 and (best is None or dist < best):
                            best = dist
                    elif v not in seen:
                        seen.add(v)
                        nxt.append(v)
            layer = nxt
    return best


def girth_oracle(out):
    """Shortest directed cycle by explicit simple-cycle enumeration.

    Independent oracle for tests: DFS simple paths from each start s,
    recording the length whenever an arc returns to s.
    """
    n = len(out)
    best = None
    for s in range(n):
        stack = [(s, 1 << s, 0)]
        while stack:
            u, visited, length = stack.pop()
            for v in bits(out[u]):
                if v == s:
                    if length + 1 >= 2 and (best is None or length + 1 < best):
                        best = length + 1
                elif not (visited >> v) & 1:
                    if best is None or length + 2 < best:
                        stack.append((v, visited | (1 << v), length + 1))
    return best


def bound_girth(n, d):
    """Largest even g allowed by n >= g*d (bipartite girth is even)."""
    if d <= 0:
        return None
    return 2 * (n // (2 * d))


# --------------------------------------------------------------------------
# Bipartite representation helpers
# --------------------------------------------------------------------------

def make_bipartite(a, b, outA, outB):
    """Convert (outA, outB) index lists to bitmask adjacency on a+b vertices."""
    out = [0] * (a + b)
    for i, targets in enumerate(outA):
        mask = 0
        for j in targets:
            mask |= 1 << (a + j)
        out[i] = mask
    for j, targets in enumerate(outB):
        mask = 0
        for i in targets:
            mask |= 1 << i
        out[a + j] = mask
    return out


def is_bipartite_arcset(a, b, out):
    a_mask = (1 << a) - 1
    b_mask = ((1 << b) - 1) << a
    for i in range(a):
        if out[i] & ~b_mask:
            return False
    for j in range(b):
        if out[a + j] & ~a_mask:
            return False
    return True


def random_regular(a, b, d, rng):
    """Seeded random bipartite digraph with every out-degree exactly d."""
    outA = [rng.sample(range(b), d) for _ in range(a)]
    outB = [rng.sample(range(a), d) for _ in range(b)]
    return outA, outB


def blowup_cycle(k, d):
    """Blow-up of the directed 2k-cycle with clusters of size d.

    Positions 0..2k-1 around a directed cycle, each replaced by d
    independent vertices, with complete bipartite arcs from cluster i to
    cluster i+1 (mod 2k).  Even positions form part A, odd positions
    part B, so |A| = |B| = k*d, n = 2*k*d, every out-degree is d and
    every directed cycle winds around the position cycle, hence the
    girth is exactly 2k: equality n = g*d for every even g = 2k.
    Returns (a, b, outA, outB).
    """
    a = b = k * d

    def aid(pos, i):
        return (pos // 2) * d + i

    def bid(pos, i):
        return ((pos - 1) // 2) * d + i

    outA = [[] for _ in range(a)]
    outB = [[] for _ in range(b)]
    for pos in range(2 * k):
        nxt = (pos + 1) % (2 * k)
        for i in range(d):
            if pos % 2 == 0:
                outA[aid(pos, i)] = [bid(nxt, j) for j in range(d)]
            else:
                outB[bid(pos, i)] = [aid(nxt, j) for j in range(d)]
    return a, b, outA, outB


def cycle_through_parts(a, b):
    """d=1 construction attaining girth 2*min(a,b) for any part sizes.

    A directed cycle uses all of the smaller part and equally many
    vertices of the larger part; leftover larger-part vertices point to
    the A-vertex just before their entry point so no shorter cycle is
    created.  Returns (outA, outB) with every out-degree exactly 1.
    """
    if a <= b:
        outA = [[i] for i in range(a)]
        outB = [[(j + 1) % a] for j in range(a)] + [[0] for _ in range(b - a)]
        # leftover b_j (j>=a) -> a_0; incoming arcs to b_j come only from
        # a_{j} none, so they lie on no cycle shorter than the main one
        # only if no a points to them: outA points to b_0..b_{a-1} only.
        return outA, outB
    outB = [[j] for j in range(b)]
    outA = [[(i + 1) % b] for i in range(b)] + [[0] for _ in range(a - b)]
    return outA, outB


# --------------------------------------------------------------------------
# Census
# --------------------------------------------------------------------------

def census_bipartite(a, b):
    """Enumerate ALL bipartite digraphs with parts (a, b) (2ab possible arcs).

    Only digraphs with minimum out-degree d >= 1 are feasible (a directed
    cycle then exists).  Returns dict with feasible count, violations of
    n >= g*d, max ratio g*d/n as a Fraction-like pair, (d, g) counter,
    slack n-g*d counter and equality (d, g) counter.
    """
    n = a + b
    arcs = [(i, a + j) for i in range(a) for j in range(b)]
    arcs += [(a + j, i) for j in range(b) for i in range(a)]
    m = len(arcs)
    feasible = 0
    violations = 0
    dg = Counter()
    slack = Counter()
    equality = Counter()
    max_ratio_num, max_ratio_den = 0, 1
    for mask in range(1 << m):
        out = [0] * n
        mm = mask
        idx = 0
        while mm:
            if mm & 1:
                u, v = arcs[idx]
                out[u] |= 1 << v
            idx += 1
            mm >>= 1
        d = min_out_degree(out)
        if d == 0:
            continue
        feasible += 1
        g = girth(out)
        assert g is not None and g % 2 == 0
        if g * d > n:
            violations += 1
        dg[(d, g)] += 1
        slack[n - g * d] += 1
        if n == g * d:
            equality[(d, g)] += 1
        if g * d * max_ratio_den > max_ratio_num * n:
            max_ratio_num, max_ratio_den = g * d, n
    return {
        "a": a, "b": b, "n": n, "feasible": feasible,
        "violations": violations, "dg": dg, "slack": slack,
        "equality": equality,
        "max_ratio": (max_ratio_num, max_ratio_den),
    }


def census_general(n):
    """Enumerate ALL loopless digraphs on n labelled vertices.

    For comparison with the bipartite theorem: the Caccetta-Haggkvist
    conjecture predicts g <= ceil(n/d) in general, which allows
    g*d > n when g is odd.  Returns feasible count, CH violations,
    (d, g) counter, equality n=g*d counter, max g*d/n.
    """
    arcs = [(i, j) for i in range(n) for j in range(n) if i != j]
    m = len(arcs)
    feasible = 0
    ch_violations = 0
    dg = Counter()
    equality = Counter()
    ch_tight = Counter()
    max_ratio_num, max_ratio_den = 0, 1
    for mask in range(1 << m):
        out = [0] * n
        mm = mask
        idx = 0
        while mm:
            if mm & 1:
                u, v = arcs[idx]
                out[u] |= 1 << v
            idx += 1
            mm >>= 1
        d = min_out_degree(out)
        if d == 0:
            continue
        feasible += 1
        g = girth(out)
        assert g is not None
        if g > -(-n // d):
            ch_violations += 1
        if g == -(-n // d):
            ch_tight[(d, g)] += 1
        dg[(d, g)] += 1
        if n == g * d:
            equality[(d, g)] += 1
        if g * d * max_ratio_den > max_ratio_num * n:
            max_ratio_num, max_ratio_den = g * d, n
    return {
        "n": n, "feasible": feasible, "ch_violations": ch_violations,
        "dg": dg, "equality": equality, "ch_tight": ch_tight,
        "max_ratio": (max_ratio_num, max_ratio_den),
    }


# --------------------------------------------------------------------------
# Two-step projection and distance layers (the abstract's proof ingredients)
# --------------------------------------------------------------------------

def projection(a, b, out):
    """Two-step projection onto part A: i -> i' iff i -> j -> i' for some j.

    Returns list of sets.  A loop i -> i in the projection is a directed
    2-cycle in D; a directed cycle of length L in the projection lifts
    to a closed walk of length 2L in D, and the girth of D is twice the
    girth of the projection (loops counting as length 1).
    """
    proj = []
    for i in range(a):
        targets = set()
        for w in bits(out[i]):
            for x in bits(out[w]):
                targets.add(x)
        proj.append(targets)
    return proj


def projection_multiplicity(a, b, outA, outB):
    """m[i][i'] = number of B-vertices j with i -> j -> i'."""
    m = [[0] * a for _ in range(a)]
    for i in range(a):
        for j in outA[i]:
            for i2 in outB[j]:
                m[i][i2] += 1
    return m


def distance_layers(out, s):
    """Sizes of BFS distance layers from s (layer 0 is [s] itself)."""
    seen = {s}
    layer = [s]
    sizes = [1]
    while layer:
        nxt = []
        for u in layer:
            for v in bits(out[u]):
                if v not in seen:
                    seen.add(v)
                    nxt.append(v)
        if nxt:
            sizes.append(len(nxt))
        layer = nxt
    return sizes


# --------------------------------------------------------------------------
# Short-cycle counts and seeded annealing search
# --------------------------------------------------------------------------

def short_cycle_counts(a, b, outA, outB):
    """Exact numbers of directed 2-cycles and 4-cycles.

    2-cycles: pairs (i, j) with i -> j and j -> i.
    4-cycles: i -> j -> i' -> j' -> i with i != i'; via projection
    multiplicities m, the count is sum_{i<i'} m[i][i'] * m[i'][i]
    (each 4-cycle is counted once: its two A-vertices are i, i' and
    the two B-vertices are chosen by the two multiplicity factors).
    """
    setB = [set(s) for s in outB]
    c2 = sum(1 for i in range(a) for j in outA[i] if i in setB[j])
    m = projection_multiplicity(a, b, outA, outB)
    c4 = sum(m[i][i2] * m[i2][i] for i in range(a) for i2 in range(i + 1, a))
    return c2, c4


def anneal_max_girth(a, b, d, rng, iters=8000):
    """Seeded simulated annealing: minimise 100*c2 + 10*c4 over exact
    out-degree-d bipartite digraphs by single-arc swaps.

    Returns (girth, c2, c4, outA, outB) of the best state seen.  Girth
    >= 6 iff the penalty reaches 0; failure to reach 0 is NOT a proof
    of impossibility (that is what the exact solver below is for).
    """
    outA, outB = random_regular(a, b, d, rng)

    def penalty(oA, oB):
        c2, c4 = short_cycle_counts(a, b, oA, oB)
        return 100 * c2 + 10 * c4

    cur = penalty(outA, outB)
    best = (cur, [s[:] for s in outA], [s[:] for s in outB])
    for it in range(iters):
        if cur == 0:
            break
        temp = 2.0 * (1 - it / iters) + 0.01
        if rng.random() < 0.5:
            i = rng.randrange(a)
            cand = [x for x in range(b) if x not in outA[i]]
            if not cand:
                continue
            old = outA[i][:]
            outA[i][rng.randrange(d)] = rng.choice(cand)
            new = penalty(outA, outB)
            if new <= cur or rng.random() < math.exp(-(new - cur) / temp):
                cur = new
            else:
                outA[i] = old
        else:
            j = rng.randrange(b)
            cand = [x for x in range(a) if x not in outB[j]]
            if not cand:
                continue
            old = outB[j][:]
            outB[j][rng.randrange(d)] = rng.choice(cand)
            new = penalty(outA, outB)
            if new <= cur or rng.random() < math.exp(-(new - cur) / temp):
                cur = new
            else:
                outB[j] = old
        if cur < best[0]:
            best = (cur, [s[:] for s in outA], [s[:] for s in outB])
    _, bA, bB = best
    out = make_bipartite(a, b, bA, bB)
    c2, c4 = short_cycle_counts(a, b, bA, bB)
    return girth(out), c2, c4, bA, bB


# --------------------------------------------------------------------------
# Necessary conditions from counting (projection argument)
# --------------------------------------------------------------------------

def necessary_condition_violations(a, b, d, G):
    """Counting obstructions to girth >= G with parts (a, b), out-degree d.

    Returns a list of violated necessary conditions (empty = no
    obstruction found by these arguments; not a guarantee of existence).

    * Theorem bound: G <= 2*floor((a+b)/(2d)) since girth is even.
    * G >= 4 (no directed 2-cycles): the a*d arcs A->B forbid the
      reverse arcs, so B->A arcs number at most a*b - a*d, but at
      least b*d are needed: d*(a+b) <= a*b.  E.g. (3,3,d=2) forces
      girth 2, matching the census.
    * G >= 6: the two-step projection onto A has minimum out-degree
      at least d (the out-neighbourhood of one B-vertex already has
      d vertices), no loops (that is a 2-cycle in D) and no directed
      2-cycles (that lifts to a 2- or 4-cycle in D).  Hence its arcs
      number at most C(a,2) while at least a*d are needed, so
      a >= 2d+1; symmetrically b >= 2d+1.  E.g. (6,12,d=3) and
      (4,9,d=2) cannot have girth 6 although n >= 6d holds.
    """
    violations = []
    if G > bound_girth(a + b, d):
        violations.append("theorem bound n >= G*d with G even")
    if G >= 4 and d * (a + b) > a * b:
        violations.append("no-2-cycle counting d*(a+b) <= a*b")
    if G >= 6 and (a < 2 * d + 1 or b < 2 * d + 1):
        violations.append("projection counting min(a,b) >= 2d+1")
    return violations


# --------------------------------------------------------------------------
# Exact branch-and-bound: does girth >= G exist with parts (a, b), out-deg d?
# --------------------------------------------------------------------------

def exists_girth_at_least(a, b, d, G, node_limit=2_000_000):
    """Decide exactly whether a bipartite digraph with parts (a, b),
    every out-degree exactly d, and girth >= G exists.

    Exact out-degree d is without loss of generality for min out-degree
    >= d: deleting arcs cannot create shorter cycles.

    Backtracking over out-neighbourhoods with MRV (minimum remaining
    values) vertex choice and forward checking: a candidate out-set for
    v is feasible iff no arc v -> w closes a directed cycle of length
    < G through already-assigned arcs (checked against the all-pairs
    BFS distance matrix of the partial digraph).  The first A-vertex's
    out-set is fixed to {0..d-1} by B-permutation symmetry.

    Returns (result, nodes) where result is True/False, or None if the
    node limit was exceeded (unresolved, not a proof either way).
    Counting obstructions (see necessary_condition_violations) are
    checked first and return (False, 0).
    """
    if necessary_condition_violations(a, b, d, G):
        return False, 0
    n = a + b
    out = [None] * n
    choices = {}
    for v in range(n):
        opp = list(range(a, n)) if v < a else list(range(a))
        choices[v] = [sum(1 << x for x in c) for c in combinations(opp, d)]
    choices[0] = [sum(1 << (a + j) for j in range(d))]
    nodes = [0]

    def dist_matrix():
        D = [[None] * n for _ in range(n)]
        for s in range(n):
            D[s][s] = 0
            seen = {s}
            layer = [s]
            dist = 0
            while layer and dist < G - 1:
                dist += 1
                nxt = []
                for u in layer:
                    if out[u] is None:
                        continue
                    for w in bits(out[u]):
                        if w not in seen:
                            seen.add(w)
                            D[s][w] = dist
                            nxt.append(w)
                layer = nxt
        return D

    def feasible_sets(v, D):
        res = []
        for mask in choices[v]:
            ok = True
            for w in bits(mask):
                if D[w][v] is not None and D[w][v] + 1 < G:
                    ok = False
                    break
            if ok:
                res.append(mask)
        return res

    def dfs(assigned):
        if assigned == n:
            return True
        nodes[0] += 1
        if nodes[0] > node_limit:
            raise TimeoutError
        D = dist_matrix()
        best_v, best_sets = None, None
        for v in range(n):
            if out[v] is not None:
                continue
            fs = feasible_sets(v, D)
            if not fs:
                return False
            if best_sets is None or len(fs) < len(best_sets):
                best_v, best_sets = v, fs
                if len(fs) == 1:
                    break
        v = best_v
        for mask in best_sets:
            out[v] = mask
            if dfs(assigned + 1):
                return True
            out[v] = None
        return False

    try:
        result = dfs(0)
    except TimeoutError:
        return None, nodes[0]
    return result, nodes[0]


def max_girth_exact(a, b, d, node_limit=2_000_000):
    """Exact maximum girth over out-degree-exactly-d bipartite digraphs
    with parts (a, b), descending from the theorem bound.  Returns
    (girth_or_None_if_unresolved, total_nodes)."""
    total_nodes = 0
    g = bound_girth(a + b, d)
    while g is not None and g >= 2:
        result, nodes = exists_girth_at_least(a, b, d, g, node_limit)
        total_nodes += nodes
        if result is None:
            return None, total_nodes
        if result:
            return g, total_nodes
        g -= 2
    return None, total_nodes
