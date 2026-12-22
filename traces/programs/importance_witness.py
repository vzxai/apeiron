"""Finite checks for encounter-produced separating witnesses over F_2.
No external dependencies. A covector and a vector are encoded as bit masks.
"""
from itertools import combinations
from math import comb


def dot(x, y):
    return (x & y).bit_count() & 1


def subspaces(m):
    levels = [{frozenset([0])}]
    for _ in range(m):
        levels.append({W | frozenset(w ^ v for w in W)
                       for W in levels[-1] for v in range(1, 1 << m)
                       if v not in W})
    return levels


def check(m):
    vs = tuple(range(1, 1 << m))
    levels = subspaces(m)
    total_pairs = total_triples = total_zero = 0
    print(f'm={m}')
    for r in range(1, m + 1):
        ds = [tuple(sorted(D - {0})) for D in levels[r]]
        # Each nonzero mask gives the directions in D at which omega is 1.
        masks = [tuple(sum(dot(a, v) << j for j, v in enumerate(D))
                       for a in range(1 << m)) for D in ds]
        # Under a positive conflict flag, zero restrictions are excluded.
        def compatible(F):
            for row in masks:
                nonzero = [row[a] for a in F if row[a]]
                if not nonzero:
                    continue
                common = nonzero[0]
                for q in nonzero[1:]:
                    common &= q
                if not common:
                    return False
            return True
        pairs = sum(compatible(F) for F in combinations(vs, 2))
        triples = sum(compatible(F) for F in combinations(vs, 3))
        assert pairs == comb(len(vs), 2)
        if r == 1:
            assert triples == comb(len(vs), 3)
            assert compatible(vs)
        elif r < m:
            assert triples == 0
        else:
            # At r=m, a record indexed by the first nonzero basis evaluation
            # partitions all nonzero covectors into m valid groups.
            groups = [[a for a in vs if (a & -a) == (1 << i)] for i in range(m)]
            assert all(compatible(F) for F in groups)
            # A set of fewer than m candidate witness directions cannot cover
            # all nonzero covectors. Check every candidate set of size m-1.
            for candidates in combinations(vs, m-1):
                assert any(not any(dot(a, v) for v in candidates) for a in vs)
        # If conflict flag is not supplied, check that distinct covectors
        # have differing zero/nonzero signatures for some proper r-subspace.
        zero_signatures = {tuple(bool(row[a]) for row in masks) for a in range(1 << m)}
        if r < m:
            assert len(zero_signatures) == 1 << m
        else:
            assert len(zero_signatures) == 2
        total_pairs += comb(len(vs), 2)
        total_triples += comb(len(vs), 3)
        total_zero += 1 << m
        print(f' r={r}: subspaces={len(ds)}, compatible pairs={pairs}, compatible triples={triples}, flag signatures={len(zero_signatures)}')
    return total_pairs, total_triples, total_zero


if __name__ == '__main__':
    totals = [0, 0, 0]
    for m in range(2, 6):
        for i, v in enumerate(check(m)):
            totals[i] += v
    print('Pair, triple, flag signature cases:', *totals)
