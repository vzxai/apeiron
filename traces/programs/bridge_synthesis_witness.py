"""Finite mathematical checks for temporary-coordinate synthesis.
No runtime or application dependencies; Python standard library only.
"""
from collections import Counter, defaultdict, deque
from itertools import combinations, permutations
import random


def pair_matching(coords, omit, states):
    fibers = defaultdict(list)
    for x in states:
        fibers[tuple((f >> x) & 1 for k, f in enumerate(coords) if k != omit)].append(x)
    assert all(len(v) == 2 for v in fibers.values())
    return {u: v for p in fibers.values() for u, v in (p, p[::-1])}


def bridge(A, B, states):
    ma, mb = pair_matching(A, 0, states), pair_matching(B, 0, states)
    h = {}
    for x in states:
        if x in h:
            continue
        h[x] = 0
        todo = [x]
        while todo:
            u = todo.pop()
            for v in (ma[u], mb[u]):
                if v not in h:
                    h[v] = 1-h[u]
                    todo.append(v)
                else:
                    assert h[v] != h[u]
    return sum(b << x for x, b in h.items())


def synth(A, B, states):
    """Fixed replacement schedule 0,1,...,r-1,...,1,0; tables restricted to states."""
    r = len(A)
    mask = sum(1 << x for x in states)
    A, B = tuple(a & mask for a in A), tuple(b & mask for b in B)
    if r == 1:
        return [A, B]
    h = bridge(A, B, states)
    zero = [x for x in states if not ((h >> x) & 1)]
    one = [x for x in states if (h >> x) & 1]
    z = synth(A[1:], B[1:], zero)
    o = synth(A[1:], B[1:], one)
    assert len(z) == len(o)
    return [A] + [(h,) + tuple(a | b for a, b in zip(zz, oo)) for zz, oo in zip(z, o)] + [B]


def coords(p, r):
    return tuple(sum(((y >> i) & 1) << x for x, y in enumerate(p)) for i in range(r))


def check(p, r):
    n = 1 << r
    A, B = coords(range(n), r), coords(p, r)
    seq = synth(A, B, list(range(n)))
    assert len(seq) == 2*r and seq[0] == A and seq[-1] == B
    for rep in seq:
        assert len({tuple((f >> x) & 1 for f in rep) for x in range(n)}) == n
    for a, b in zip(seq, seq[1:]):
        assert sum(x != y for x, y in zip(a, b)) <= 1
    return seq


def exact_three_bit_distances():
    r, n = 3, 8
    fs = [sum(1 << x for x in s) for s in combinations(range(n), n//2)]
    reps, by_pair = [], defaultdict(list)
    for rep in combinations(fs, 3):
        if len({tuple((f >> x) & 1 for f in rep) for x in range(n)}) != n:
            continue
        i = len(reps)
        reps.append(rep)
        for p in combinations(rep, 2):
            by_pair[p].append(i)
    index = {s: i for i, s in enumerate(reps)}
    start = tuple(sorted(coords(range(n), r)))
    dist = {index[start]: 0}
    queue = deque(dist)
    while queue:
        i = queue.popleft()
        for p in combinations(reps[i], 2):
            for j in by_pair[p]:
                if j not in dist:
                    dist[j] = dist[i]+1
                    queue.append(j)
    assert len(dist) == len(reps) == 6720
    p = list(range(n)); p[0], p[-1] = p[-1], p[0]
    assert dist[index[tuple(sorted(coords(p, r)))]] == 5
    assert max(dist.values()) == 5
    return sorted(Counter(dist.values()).items())


if __name__ == '__main__':
    for r in (1, 2, 3):
        count = 0
        for p in permutations(range(1 << r)):
            check(p, r)
            count += 1
        print('exhaustive dimension', r, 'permutations', count, flush=True)
    rng = random.Random(1907)
    for r in (4, 5, 6, 7, 8):
        for _ in range(100):
            p = list(range(1 << r)); rng.shuffle(p); check(p, r)
        # Verify the all-cross-correlation obstruction for the endpoint transposition.
        n = 1 << r
        p = list(range(n)); p[0], p[-1] = p[-1], p[0]
        for i in range(r):
            for j in range(r):
                v = sum((-1)**(((x >> i) ^ (p[x] >> j)) & 1) for x in range(n))
                assert v == n*(i == j)-4 and v != 0
        check(p, r)
        print('sampled dimension', r, '100 permutations plus endpoint swap', flush=True)
    print('three-bit exact replacement distances:', exact_three_bit_distances(), flush=True)
