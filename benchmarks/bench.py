"""Benchmark tables for oddhole-lab (exact, deterministic seeds).

Run: python3 -m benchmarks.bench
"""

import itertools
import random
import time
from collections import Counter

from oddhole.core import (
    adj_from_mask, blow_up, census, chi, chi_bounds, circular_complete,
    complement, complete, complete_multipartite, cycle, disjoint_union,
    greedy_chi, is_odd_hole_free, join, log2_chi_bound, min_partition,
    mycielski, odd_holes, omega, omega_bb, partition_bound,
    partition_hypotheses, petersen, random_graph, substitute,
)


def table1_census():
    print("== 1. Labelled census n=1..7: odd-hole-free (omega, chi) ==")
    results = {}
    for n in range(1, 8):
        t = time.time()
        r = census(n)
        results[n] = r
        ohf = sum(r["odd_hole_free"].values())
        max_chi = {}
        for (om, c), cnt in r["odd_hole_free"].items():
            max_chi[om] = max(max_chi.get(om, 0), c)
        print(f"n={n} total={r['total']} ohf={ohf} "
              f"({ohf / r['total']:.4f}) max_chi_by_omega={dict(sorted(max_chi.items()))} "
              f"[{time.time() - t:.1f}s]")
        print("   ", dict(sorted(r["odd_hole_free"].items())))
    return results


def table2_gap(results):
    print("== 2. chi-omega gap: all graphs vs odd-hole-free (n=7) ==")
    r = results[7]
    for name in ("all", "odd_hole_free"):
        gaps = Counter()
        for (om, c), cnt in r[name].items():
            gaps[c - om] += cnt
        print(name, dict(sorted(gaps.items())))
    gap = r["odd_hole_free"].get((3, 4), 0)
    print(f"ohf gap graphs at n=7: (omega,chi)=(3,4) count={gap} "
          f"(labelled antiholes C7 would be 7!/(2*7)=360)")
    mask = r["gap_examples"].get((3, 4))
    if mask is not None:
        g = adj_from_mask(7, mask)
        print("first gap example mask", mask, "complement is C7:",
              len(odd_holes(complement(g))) == 1
              and omega(complement(g)) == 2)


def table3_antiholes_circular():
    print("== 3. Antiholes and K_{p/3} (chi certified by bounds) ==")
    for n in (5, 7, 9, 11, 13, 15, 17):
        g = complement(cycle(n))
        print(f"antihole C{n}: omega={omega_bb(g)} chi_bounds={chi_bounds(g)} "
              f"ohf={is_odd_hole_free(g)}")
    for p in range(7, 21):
        g = circular_complete(p, 3)
        print(f"K_{p}/3: omega={omega_bb(g)} chi_bounds={chi_bounds(g)} "
              f"ohf={is_odd_hole_free(g)}")


def table4_circular_grid():
    print("== 4. Circular complete K_{p/q} grid p<=15: ohf / chi-omega ==")
    for p in range(5, 16):
        row = []
        for q in range(2, p // 2 + 1):
            g = circular_complete(p, q)
            lo, hi = chi_bounds(g)
            gap = lo - omega_bb(g) if lo == hi else None
            row.append(f"q{q}:{'Y' if is_odd_hole_free(g) else '.'}"
                       f"{gap if gap is not None else '?'}")
        print(f"p={p:2d}", " ".join(row))


def table5_families():
    print("== 5. Families: gap without odd-hole-freeness vs constructions ==")
    ah = complement(cycle(7))
    fams = [
        ("Petersen", petersen()),
        ("Grotzsch Mycielski(C5)", mycielski(cycle(5))),
        ("blow_up(antihole7, 2x7)", blow_up(ah, [2] * 7)),
        ("join(C6,C6)", join(cycle(6), cycle(6))),
        ("join(antihole7,K2)", join(ah, complete(2))),
        ("union(antihole7,C6)", disjoint_union(ah, cycle(6))),
        ("K_{2,2,2,2}", complete_multipartite([2, 2, 2, 2])),
        ("substitute(antihole7,C6)", substitute(ah, cycle(6))),
        ("substitute(C6,antihole7)", substitute(cycle(6), ah)),
        ("substitute(antihole7,K2)", substitute(ah, complete(2))),
    ]
    for name, g in fams:
        oh = len(odd_holes(g)) if len(g) <= 16 else None
        print(f"{name}: n={len(g)} omega={omega_bb(g)} "
              f"chi_bounds={chi_bounds(g)} ohf={is_odd_hole_free(g) if len(g) <= 16 else 'unchecked'} "
              f"odd_holes={oh}")


def table6_omega2():
    print("== 6. omega<=2 collapse: triangle-free + ohf => chi<=2 ==")
    rng = random.Random(20261225)
    checked = violations = 0
    for _ in range(3000):
        g = random_graph(11, rng.choice([0.2, 0.3, 0.4]), rng)
        if omega(g) <= 2 and is_odd_hole_free(g):
            checked += 1
            if chi(g) > 2:
                violations += 1
    print(f"random n=11 triangle-free ohf graphs checked={checked} "
          f"chi>2 violations={violations}")
    print("reason: a non-bipartite graph has a shortest odd cycle, which is "
          "induced; length 3 is a triangle, length>=5 is an odd hole.")


def table7_partition_census():
    print("== 7. Partition statement: exhaustive n=5, all disjoint A,B ==")
    stats = Counter()
    for mask in range(1 << 10):
        g = adj_from_mask(5, mask)
        ohf = is_odd_hole_free(g)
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
            k = h["k"]
            mp = min_partition(g, A, B)
            bound = partition_bound(k)
            if ohf and h["every_b_has_neighbor_in_A"] and h["even_induced_paths"]:
                stats[("full", k, mp)] += 1
                assert mp is not None and mp <= bound
            elif ohf and h["every_b_has_neighbor_in_A"]:
                stats[("drop_parity_fail", k)] += int(mp is not None and mp > bound)
                stats[("drop_parity_total", k)] += 1
            elif ohf and h["even_induced_paths"]:
                stats[("drop_neighbor_fail", k)] += int(mp is None or mp > bound)
                stats[("drop_neighbor_total", k)] += 1
            elif h["every_b_has_neighbor_in_A"] and h["even_induced_paths"]:
                stats[("drop_ohf_fail", k)] += int(mp is not None and mp > bound)
                stats[("drop_ohf_total", k)] += 1
    for key in sorted(stats, key=str):
        print(key, stats[key])


def table8_partition_random():
    print("== 8. Partition: random ohf graphs n=12, |A|=4, |B|=8 ==")
    rng = random.Random(3)
    found = Counter()
    trials = full = 0
    for _ in range(6000):
        g = random_graph(12, rng.choice([0.25, 0.4, 0.55, 0.7]), rng)
        if not is_odd_hole_free(g):
            continue
        verts = list(range(12))
        rng.shuffle(verts)
        A, B = verts[:4], verts[4:]
        h = partition_hypotheses(g, A, B)
        trials += 1
        if h["every_b_has_neighbor_in_A"] and h["even_induced_paths"]:
            full += 1
            mp = min_partition(g, A, B)
            assert mp <= partition_bound(h["k"])
            found[(h["k"], mp)] += 1
    print(f"ohf trials={trials} full-hypotheses={full} "
          f"(k, min_partition)={dict(sorted(found.items()))}")
    for k in range(1, 6):
        print(f"k={k} partition bound={partition_bound(k):.1f}")


def table9_random():
    print("== 9. Random G(n,p): ohf proportion and chi-omega gap ==")
    rng = random.Random(42)
    for n in (8, 10, 12):
        for p in (0.2, 0.35, 0.5, 0.65, 0.8):
            ohf = 0
            gaps = []
            samples = 200
            for _ in range(samples):
                g = random_graph(n, p, rng)
                if is_odd_hole_free(g):
                    ohf += 1
                    gaps.append(chi(g) - omega(g))
            print(f"n={n} p={p}: ohf {ohf}/{samples} "
                  f"max_gap={max(gaps) if gaps else None} "
                  f"gap>0 count={sum(1 for x in gaps if x > 0)}")


def table10_greedy_bound():
    print("== 10. Greedy vs exact chi; bound slack by omega ==")
    rng = random.Random(9)
    over = Counter()
    total = 0
    for mask in range(0, 1 << 15, 37):  # deterministic stride sample, n=6
        g = adj_from_mask(6, mask)
        if not is_odd_hole_free(g):
            continue
        total += 1
        orders = [list(range(6)), list(reversed(range(6)))]
        for _ in range(8):
            o = list(range(6))
            rng.shuffle(o)
            orders.append(o)
        worst = max(greedy_chi(g, o) for o in orders)
        over[worst - chi(g)] += 1
    print(f"n=6 ohf sample={total} worst-greedy overshoot "
          f"{dict(sorted(over.items()))}")
    # max chi found in this lab per omega (antiholes / K_{p/3} / census)
    found = {1: 1, 2: 2, 3: 4, 4: 5, 5: 6, 6: 7, 7: 8, 8: 9}
    for w in range(1, 9):
        print(f"omega={w}: log2 bound={log2_chi_bound(w):.2f} "
              f"(bound={2 ** log2_chi_bound(w):.3g}) max chi found={found[w]}")


def main():
    t0 = time.time()
    results = table1_census()
    table2_gap(results)
    table3_antiholes_circular()
    table4_circular_grid()
    table5_families()
    table6_omega2()
    table7_partition_census()
    table8_partition_random()
    table9_random()
    table10_greedy_bound()
    print(f"total {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
