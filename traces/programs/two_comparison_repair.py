"""Exact two-query randomized repair frontier for h=2 and c=2*t-1.

No dependencies. All lower-bound arithmetic is integer; upper-bound checks
use all binary two-planes for t=2,...,5. A plane is its nonzero points.
Integer vector encoding: first two bits are complement coordinates, remaining
bits are repair-kernel coordinates. A query is a membership comparison.
"""
from itertools import combinations
from fractions import Fraction

B4 = frozenset((4, 8, 12))
W0 = frozenset((1, 2, 3))
CASES = {
    1: (frozenset((2, 5, 7)), [
        ((2, 4, 6), 1), ((1, 8, 9), 2), ((2, 8, 10), 1),
        ((3, 8, 11), 2), ((5, 9, 12), 2), ((7, 11, 12), 2),
        ((4, 9, 13), 1), ((2, 12, 14), 1)]),
    2: (frozenset((5, 10, 15)), [
        ((2, 4, 6), 1), ((3, 4, 7), 1), ((1, 8, 9), 1),
        ((5, 9, 12), 1), ((4, 10, 14), 1), ((7, 8, 15), 1)])
}

def planes(n):
    return {frozenset((u, v, u ^ v)) for u, v in combinations(range(1, 1 << n), 2)}

def branch_cost(good, bad):
    if not good:
        return 0
    # 0 represents a constant-negative dummy query (or no second query).
    return min(sum(w for W, w in bad if (v in W) in {v in G for G in good})
               for v in range(16))

def lower_bound():
    print('First query: minimal accepting bad weight, rank 1 / rank 2')
    rows = []
    for rank, (W1, weighted) in CASES.items():
        good = (W0, W1)
        bad = [(frozenset(W), w) for W, w in weighted]
        assert all(W in planes(4) and W & B4 for W, _ in bad)
        total = sum(w for _, w in bad)
        costs = []
        for v in range(16):
            cost = sum(branch_cost([G for G in good if (v in G) == a],
                                   [(W, w) for W, w in bad if (v in W) == a])
                       for a in (False, True))
            costs.append(cost)
        assert Fraction(min(costs), total) == Fraction(1, 6)
        rows.append(costs)
        print('rank', rank, 'total weight', total, 'minimum', min(costs))
    for v, (a, b) in enumerate(zip(*rows)):
        print(v, a, b)

def lift(u, rank2):
    return u ^ (u << 2) if rank2 else u

def accepts(W, first, u):
    """Two comparisons. first chooses which graph map is tested first."""
    v = lift(u, first)
    if v in W:
        # Any different nonzero projected vector supplies a second basis vector.
        j = next(j for j in (1, 2, 3) if j != u)
        return lift(j, first) in W
    return lift(u, not first) in W

def upper_bound():
    print('t, valid planes, invalid planes, randomized outcomes checked, max error')
    for t in range(2, 6):
        B = frozenset(range(4, 1 << (2 + t), 4))
        W1 = frozenset(lift(u, True) for u in (1, 2, 3))
        valid = bad = checks = worst = 0
        for W in planes(2 + t):
            if W & B:
                bad += 1
                s = sum(accepts(W, f, u) for f in (False, True) for u in (1, 2, 3))
                assert s <= 1
                worst = max(worst, s)
                checks += 6
            else:
                valid += 1
                if W in (W0, W1):
                    assert all(accepts(W, f, u) for f in (False, True) for u in (1, 2, 3))
                    checks += 6
        assert valid == 2 ** (2*t) and worst == 1
        # Every graph map F pairs with F+D, D(u)=u<<2.
        # F is encoded as two t-bit images, for u=1 and u=2.
        D = 1 | (2 << t)
        pairs = {tuple(sorted((F, F ^ D))) for F in range(1 << (2*t))}
        assert len(pairs) == 2 ** (2*t-1)
        assert len({F for pair in pairs for F in pair}) == valid
        print(t, valid, bad, checks, Fraction(worst, 6))

if __name__ == '__main__':
    lower_bound()
    upper_bound()
    print('All exact assertions passed.')
