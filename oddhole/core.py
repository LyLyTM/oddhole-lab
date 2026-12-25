"""Exact small-graph lab for odd-hole-free graphs: chi versus omega.

Inspired by the abstract of arXiv:2612.39184 (Chen, Hu, Wu, Xu, submitted
23 Dec 2026), which claims every odd-hole-free graph satisfies
chi <= 2^(4*omega*(log2 omega)^2) and a partition statement for a pair of
disjoint vertex sets A, B.  This lab read only the abstract; it does not
reproduce the authors' proof.  Every definition below is the standard one
stated in the abstract, and every number the lab reports is computed
exactly (labelled census, backtracking, subset DP) with the Python
standard library only.

A graph is a tuple of adjacency bitmasks: adj[v] has bit u set iff u-v is
an edge.  A hole is an induced cycle of length >= 4; a graph is
odd-hole-free if it has no hole of odd length (5, 7, 9, ...).
"""

from __future__ import annotations

import itertools
import math
import random
from collections import Counter
from functools import lru_cache


# --------------------------------------------------------------------------
# Constructors
# --------------------------------------------------------------------------

def from_edges(n, edges):
    adj = [0] * n
    for i, j in edges:
        if i == j:
            raise ValueError("loop")
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    return tuple(adj)


def edges_of(adj):
    n = len(adj)
    return [(i, j) for i in range(n) for j in range(i + 1, n) if adj[i] >> j & 1]


def complete(n):
    full = (1 << n) - 1
    return tuple(full ^ (1 << i) for i in range(n))


def empty(n):
    return tuple(0 for _ in range(n))


def cycle(n):
    return from_edges(n, [(i, (i + 1) % n) for i in range(n)])


def path(n):
    return from_edges(n, [(i, i + 1) for i in range(n - 1)])


def complement(adj):
    n = len(adj)
    full = (1 << n) - 1
    return tuple((full ^ (1 << i)) & ~adj[i] for i in range(n))


def complete_multipartite(parts):
    n = sum(parts)
    part_of = []
    for p, size in enumerate(parts):
        part_of += [p] * size
    return from_edges(
        n, [(i, j) for i in range(n) for j in range(i + 1, n)
            if part_of[i] != part_of[j]])


def circulant(n, jumps):
    edges = set()
    for i in range(n):
        for d in jumps:
            j = (i + d) % n
            if i != j:
                edges.add((min(i, j), max(i, j)))
    return from_edges(n, sorted(edges))


def circular_complete(p, q):
    """K_{p/q}: vertices Z_p, adjacent iff circular distance >= q."""
    edges = []
    for i in range(p):
        for j in range(i + 1, p):
            d = min(j - i, p - (j - i))
            if d >= q:
                edges.append((i, j))
    return from_edges(p, edges)


def petersen():
    edges = ([(i, (i + 1) % 5) for i in range(5)]
             + [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
             + [(i, 5 + i) for i in range(5)])
    return from_edges(10, edges)


def mycielski(adj):
    """Mycielskian: chi increases by 1, omega unchanged (for omega >= 2)."""
    n = len(adj)
    edges = list(edges_of(adj))
    for i in range(n):
        for j in range(n):
            if adj[i] >> j & 1:
                edges.append((n + i, j))
    for i in range(n):
        edges.append((n + i, 2 * n))
    return from_edges(2 * n + 1, edges)


def join(g, h):
    n, m = len(g), len(h)
    edges = list(edges_of(g)) + [(n + i, n + j) for i, j in edges_of(h)]
    edges += [(i, n + j) for i in range(n) for j in range(m)]
    return from_edges(n + m, edges)


def disjoint_union(g, h):
    n = len(g)
    edges = list(edges_of(g)) + [(n + i, n + j) for i, j in edges_of(h)]
    return from_edges(n + len(h), edges)


def blow_up(adj, sizes):
    """Replace vertex i by an independent set of sizes[i] true twins."""
    n = len(adj)
    offset = []
    s = 0
    for size in sizes:
        offset.append(s)
        s += size
    edges = []
    for i, j in edges_of(adj):
        for a in range(sizes[i]):
            for b in range(sizes[j]):
                edges.append((offset[i] + a, offset[j] + b))
    return from_edges(s, edges)


def induced(adj, verts):
    verts = list(verts)
    pos = {v: i for i, v in enumerate(verts)}
    edges = [(pos[i], pos[j]) for i, j in edges_of(adj)
             if i in pos and j in pos]
    return from_edges(len(verts), edges)


def random_graph(n, p, rng):
    return from_edges(n, [(i, j) for i in range(n) for j in range(i + 1, n)
                          if rng.random() < p])


# --------------------------------------------------------------------------
# Holes
# --------------------------------------------------------------------------

def _is_induced_cycle(adj, verts):
    sm = 0
    for v in verts:
        sm |= 1 << v
    for v in verts:
        if bin(adj[v] & sm).count("1") != 2:
            return False
    seen = 1 << verts[0]
    frontier = seen
    while frontier:
        nxt = 0
        f = frontier
        while f:
            v = (f & -f).bit_length() - 1
            f &= f - 1
            nxt |= adj[v] & sm
        nxt &= ~seen
        seen |= nxt
        frontier = nxt
    return seen == sm


def holes_of_length(adj, length):
    """All vertex subsets inducing a cycle of the given length."""
    n = len(adj)
    if length > n or length < 4:
        return []
    return [S for S in itertools.combinations(range(n), length)
            if _is_induced_cycle(adj, S)]


def odd_holes(adj):
    out = []
    for length in range(5, len(adj) + 1, 2):
        out += holes_of_length(adj, length)
    return out


def has_odd_hole(adj):
    for length in range(5, len(adj) + 1, 2):
        if holes_of_length(adj, length):
            return True
    return False


def is_odd_hole_free(adj):
    return not has_odd_hole(adj)


def odd_antiholes(adj):
    """Subsets whose complement induces an odd cycle (length >= 5)."""
    return odd_holes(complement(adj))


# --------------------------------------------------------------------------
# omega, alpha, chi (exact)
# --------------------------------------------------------------------------

def _is_clique(adj, verts):
    return all(adj[a] >> b & 1 for a, b in itertools.combinations(verts, 2))


def _is_independent(adj, verts):
    return all(not (adj[a] >> b & 1)
               for a, b in itertools.combinations(verts, 2))


def max_clique(adj):
    n = len(adj)
    for k in range(n, 0, -1):
        for S in itertools.combinations(range(n), k):
            if _is_clique(adj, S):
                return S
    return ()


def omega(adj):
    return len(max_clique(adj)) if adj else 0


def max_independent(adj):
    n = len(adj)
    for k in range(n, 0, -1):
        for S in itertools.combinations(range(n), k):
            if _is_independent(adj, S):
                return S
    return ()


def alpha(adj):
    return len(max_independent(adj)) if adj else 0


def k_colorable(adj, k):
    """Exact DSATUR backtracking."""
    n = len(adj)
    if n == 0:
        return True
    if k <= 0:
        return False
    color = [-1] * n
    nbrs = [[u for u in range(n) if adj[v] >> u & 1] for v in range(n)]

    def rec(colored):
        if colored == n:
            return True
        best, best_sat, best_deg = -1, -1, -1
        for v in range(n):
            if color[v] < 0:
                sat = len({color[u] for u in nbrs[v] if color[u] >= 0})
                if (sat, len(nbrs[v])) > (best_sat, best_deg):
                    best, best_sat, best_deg = v, sat, len(nbrs[v])
        v = best
        used = {color[u] for u in nbrs[v] if color[u] >= 0}
        for c in range(k):
            if c not in used:
                color[v] = c
                if rec(colored + 1):
                    return True
                color[v] = -1
        return False

    return rec(0)


def chi(adj):
    if not adj:
        return 0
    for k in range(max(omega(adj), 1), len(adj) + 1):
        if k_colorable(adj, k):
            return k
    return len(adj)


def chi_via_independent_sets(adj):
    """Independent cross-check: DP over subsets, chi = min partition into
    independent sets.  Only for small n."""
    n = len(adj)
    indep = [S for S in range(1 << n)
             if _is_independent(adj, [v for v in range(n) if S >> v & 1])]

    @lru_cache(maxsize=None)
    def rec(S):
        if S == 0:
            return 0
        v = (S & -S).bit_length() - 1
        return 1 + min(rec(S & ~T) for T in indep
                       if T >> v & 1 and T & ~S == 0)

    return rec((1 << n) - 1)


def greedy_chi(adj, order):
    color = {}
    for v in order:
        used = {color[u] for u in color if adj[v] >> u & 1}
        c = 0
        while c in used:
            c += 1
        color[v] = c
    return max(color.values()) + 1 if color else 0


def is_perfect_bruteforce(adj):
    """chi == omega on every induced subgraph (small n only)."""
    n = len(adj)
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            sub = induced(adj, S)
            if chi(sub) != omega(sub):
                return False
    return True


# --------------------------------------------------------------------------
# The abstract's bounds (claims of the authors, not reproduced here)
# --------------------------------------------------------------------------

def log2_chi_bound(w):
    """log2 of 2^(4 w (log2 w)^2); 0 for w <= 1."""
    if w <= 1:
        return 0.0
    return 4.0 * w * (math.log2(w) ** 2)


def partition_bound(k):
    """k^(2 log2 k + 2); exactly 1 for k = 1, 16 for k = 2."""
    if k <= 1:
        return 1.0
    return k ** (2.0 * math.log2(k) + 2.0)


# --------------------------------------------------------------------------
# Partition statement: hypotheses and exact minimum partition
# --------------------------------------------------------------------------

def _induced_paths_violating_parity(adj, A, B):
    """Induced paths with distinct nonadjacent ends in A, all internal
    vertices in B, and odd length (number of edges).  Returns list of
    vertex tuples.  Internal vertices: at least one (a path whose ends
    are joined by a single edge has adjacent ends and is excluded by the
    statement; a length-1 path is the only internal-free case)."""
    A, B = set(A), set(B)
    bad = []

    def dfs(path, visited):
        last = path[-1]
        # try to close at an A vertex
        if len(path) >= 2:  # at least one internal B vertex so far
            for a in A:
                if a in visited or a == path[0]:
                    continue
                if not (adj[last] >> a & 1):
                    continue
                # induced: a adjacent to no earlier path vertex except last,
                # and ends nonadjacent
                if adj[a] >> path[0] & 1:
                    continue
                if any(adj[a] >> x & 1 for x in path[:-1]):
                    continue
                if len(path) % 2 == 1:  # edges = len(path); odd?
                    # path vertices: a0, b1..bm, a  -> edges m+1 = len(path)
                    bad.append(tuple(path) + (a,))
        for b in B:
            if b in visited or not (adj[last] >> b & 1):
                continue
            # induced: b adjacent to no earlier vertex except last
            if any(adj[b] >> x & 1 for x in path[:-1]):
                continue
            dfs(path + [b], visited | {b})

    for a0 in A:
        for b in B:
            if adj[a0] >> b & 1:
                dfs([a0, b], {a0, b})
    return bad


def partition_hypotheses(adj, A, B):
    A, B = tuple(A), tuple(B)
    return {
        "disjoint": not (set(A) & set(B)),
        "every_b_has_neighbor_in_A": all(
            any(adj[b] >> a & 1 for a in A) for b in B),
        "even_induced_paths": not _induced_paths_violating_parity(adj, A, B),
        "k": omega(induced(adj, A)) if A else 0,
    }


def is_good_set(adj, A, S):
    """Every nonempty clique in S has a common neighbor in A."""
    S = tuple(S)
    for r in range(1, len(S) + 1):
        for C in itertools.combinations(S, r):
            if _is_clique(adj, C):
                if not any(all(adj[a] >> c & 1 for c in C) for a in A):
                    return False
    return True


def min_partition(adj, A, B):
    """Exact minimum number of good sets partitioning B (subset DP).
    Returns None if some singleton {b} is not good (b has no neighbor
    in A), so no such partition exists."""
    B = tuple(B)
    m = len(B)
    if m == 0:
        return 0
    good = []
    for mask in range(1 << m):
        S = [B[i] for i in range(m) if mask >> i & 1]
        if is_good_set(adj, A, S):
            good.append(mask)
    INF = float("inf")
    dp = [INF] * (1 << m)
    dp[0] = 0
    for mask in range(1 << m):
        if dp[mask] == INF:
            continue
        rest = ((1 << m) - 1) & ~mask
        for g in good:
            if g and g & ~rest == 0:
                if dp[mask | g] > dp[mask] + 1:
                    dp[mask | g] = dp[mask] + 1
    ans = dp[(1 << m) - 1]
    return None if ans == INF else ans


# --------------------------------------------------------------------------
# Labelled census via edge masks (n <= 7)
# --------------------------------------------------------------------------

def _pairs(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def adj_from_mask(n, mask):
    adj = [0] * n
    for idx, (i, j) in enumerate(_pairs(n)):
        if mask >> idx & 1:
            adj[i] |= 1 << j
            adj[j] |= 1 << i
    return tuple(adj)


class _MaskCensus:
    """Precomputed subset data for fast exact census on n <= 7 vertices."""

    def __init__(self, n):
        self.n = n
        self.pairs = _pairs(n)
        self.pidx = {p: k for k, p in enumerate(self.pairs)}
        self.internal = [0] * (1 << n)
        for S in range(1 << n):
            m = 0
            for k, (i, j) in enumerate(self.pairs):
                if S >> i & 1 and S >> j & 1:
                    m |= 1 << k
            self.internal[S] = m
        # induced-cycle edge masks per vertex subset of odd size >= 5
        self.odd_cycle_masks = {}
        for size in range(5, n + 1, 2):
            for S in itertools.combinations(range(n), size):
                masks = set()
                for perm in itertools.permutations(S):
                    if perm[0] != S[0] or perm[1] > perm[-1]:
                        continue
                    m = 0
                    for a, b in zip(perm, perm[1:] + perm[:1]):
                        m |= 1 << self.pidx[(min(a, b), max(a, b))]
                    masks.add(m)
                self.odd_cycle_masks[sum(1 << v for v in S)] = masks
        self.subsets_by_size = {
            k: [sum(1 << v for v in S)
                for S in itertools.combinations(range(n), k)]
            for k in range(n + 1)}

    def has_odd_hole(self, mask):
        for S, masks in self.odd_cycle_masks.items():
            if mask & self.internal[S] in masks:
                return True
        return False

    def omega(self, mask):
        for k in range(self.n, 0, -1):
            for S in self.subsets_by_size[k]:
                im = self.internal[S]
                if mask & im == im:
                    return k
        return 0

    def alpha(self, mask):
        for k in range(self.n, 0, -1):
            for S in self.subsets_by_size[k]:
                if mask & self.internal[S] == 0:
                    return k
        return 0

    def k_colorable(self, mask, k):
        n = self.n
        indep_by_v = [[] for _ in range(n)]
        for S in range(1, 1 << n):
            if mask & self.internal[S] == 0:
                for v in range(n):
                    if S >> v & 1:
                        indep_by_v[v].append(S)

        @lru_cache(maxsize=None)
        def rec(S, kk):
            if S == 0:
                return True
            if kk == 0:
                return False
            v = (S & -S).bit_length() - 1
            for T in indep_by_v[v]:
                if T & ~S == 0 and rec(S & ~T, kk - 1):
                    return True
            return False

        return rec((1 << n) - 1, k)

    def chi(self, mask, om=None):
        if om is None:
            om = self.omega(mask)
        for k in range(max(om, 1), self.n + 1):
            if self.k_colorable(mask, k):
                return k
        return self.n


def census(n):
    """Labelled census of all graphs on n vertices (n <= 7).

    Returns dict with counters keyed by (omega, chi) for odd-hole-free
    graphs and for all graphs, plus totals."""
    mc = _MaskCensus(n)
    total = 1 << len(mc.pairs)
    ohf = Counter()
    allg = Counter()
    gap_examples = {}
    for mask in range(total):
        om = mc.omega(mask)
        c = mc.chi(mask, om)
        allg[(om, c)] += 1
        if not mc.has_odd_hole(mask):
            ohf[(om, c)] += 1
            if c > om and (om, c) not in gap_examples:
                gap_examples[(om, c)] = mask
    return {"n": n, "total": total, "odd_hole_free": ohf, "all": allg,
            "gap_examples": gap_examples}


def census_odd_hole_free_count(n):
    mc = _MaskCensus(n)
    total = 1 << len(mc.pairs)
    return sum(1 for mask in range(total) if not mc.has_odd_hole(mask)), total


# --------------------------------------------------------------------------
# Local search for extremal examples (heuristic, results verified exact)
# --------------------------------------------------------------------------

def violation_count(adj, forbid_triangles=True):
    """Number of induced odd holes plus (optionally) triangles."""
    v = len(odd_holes(adj))
    if forbid_triangles:
        n = len(adj)
        v += sum(1 for S in itertools.combinations(range(n), 3)
                 if _is_clique(adj, S))
    return v


def local_search_omega2_chi4(n, iters, seed, start=None):
    """Hill-climbing with random restarts of the temperature: flip one
    edge at a time, keep chi >= 4 as a hard constraint, minimise
    triangles + induced odd holes.  Returns (best_adj, best_violations,
    flips_tried).  Any returned graph with 0 violations is an exact
    odd-hole-free triangle-free 4-chromatic graph (verified by caller);
    failure to reach 0 proves nothing."""
    rng = random.Random(seed)
    if start is None:
        start = mycielski(cycle(5)) if n == 11 else random_graph(n, 0.35, rng)
    adj = [row for row in start]
    assert len(adj) == n

    def snapshot():
        return tuple(adj)

    cur_v = violation_count(snapshot())
    best, best_v = snapshot(), cur_v
    pairs = _pairs(n)
    for it in range(iters):
        if best_v == 0:
            break
        i, j = pairs[rng.randrange(len(pairs))]
        adj[i] ^= 1 << j
        adj[j] ^= 1 << i
        cand = snapshot()
        v = violation_count(cand)
        # hard constraint: stay 4-chromatic (not 3-colourable)
        if v <= cur_v + (1 if rng.random() < 0.02 else 0) \
                and not k_colorable(cand, 3):
            cur_v = v
            if v < best_v:
                best, best_v = cand, v
        else:
            adj[i] ^= 1 << j
            adj[j] ^= 1 << i
    return best, best_v, iters


def max_clique_bb(adj):
    """Tomita-style branch and bound max clique (for larger sparse graphs
    where subset enumeration is infeasible).  Returns a max clique tuple."""
    n = len(adj)
    best = []

    def color_sort(P):
        # greedy coloring of P; returns (order, color bounds)
        order, bounds = [], []
        uncolored = list(P)
        color = 0
        while uncolored:
            color += 1
            avail = []
            for v in uncolored:
                if all(not (adj[v] >> u & 1) for u in avail):
                    avail.append(v)
            for v in avail:
                order.append(v)
                bounds.append(color)
                uncolored.remove(v)
        return order, bounds

    def expand(clique, P):
        order, bounds = color_sort(P)
        for idx in range(len(order) - 1, -1, -1):
            if len(clique) + bounds[idx] <= len(best):
                return
            v = order[idx]
            new_P = [u for u in order[:idx] if adj[v] >> u & 1]
            clique.append(v)
            if new_P:
                expand(clique, new_P)
            elif len(clique) > len(best):
                best.clear()
                best.extend(clique)
            clique.pop()

    expand([], list(range(n)))
    return tuple(sorted(best))


def omega_bb(adj):
    return len(max_clique_bb(adj)) if adj else 0


def alpha_bb(adj):
    return omega_bb(complement(adj)) if adj else 0


def is_proper_coloring(adj, coloring):
    return all(coloring[i] != coloring[j] for i, j in edges_of(adj))


def chi_bounds(adj):
    """(lower, upper) bounds on chi: lower = max(omega, ceil(n/alpha))
    via branch-and-bound clique numbers; upper = best greedy colouring
    over a few deterministic orders.  Equal bounds certify chi exactly."""
    n = len(adj)
    if n == 0:
        return (0, 0)
    om = omega_bb(adj)
    al = alpha_bb(adj)
    lower = max(om, -(-n // al))
    orders = [list(range(n)), list(reversed(range(n))),
              sorted(range(n), key=lambda v: -bin(adj[v]).count("1"))]
    upper = min(greedy_chi(adj, o) for o in orders)
    return (lower, upper)


def substitute(base, fiber):
    """Lexicographic substitution: replace each vertex of base by a copy
    of fiber; copies of adjacent base vertices are joined completely."""
    n, m = len(base), len(fiber)
    edges = []
    for i in range(n):
        for a, b in edges_of(fiber):
            edges.append((i * m + a, i * m + b))
    for i, j in edges_of(base):
        for a in range(m):
            for b in range(m):
                edges.append((i * m + a, j * m + b))
    return from_edges(n * m, edges)
