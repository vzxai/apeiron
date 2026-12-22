"""Exact unordered-basis BFS; finite checks of forest endpoint metric and noisy objectives.
Requires NumPy for vectorized exact integer scores. No external data.
"""
from collections import deque
from itertools import combinations
import numpy as np


def bfs(t, allowed=lambda x: True):
    root = tuple(1 << i for i in range(t))
    distances = {root: 0}
    parents = {}
    queue = deque([root])
    while queue:
        B = queue.popleft()
        for x in B:
            for y in B:
                if x == y:
                    continue
                z = x ^ y
                if not allowed(z):
                    continue
                C = tuple(sorted((set(B) - {x}) | {z}))
                if C not in distances:
                    distances[C] = distances[B] + 1
                    parents[C] = (B, x, y)
                    queue.append(C)
    return distances, parents


def odd(x, mask):
    return (x & mask).bit_count() % 2


def atom(x, mask):
    return bool(odd(x, mask) or x.bit_count() == 1 or
                (x.bit_count() == 2 and x & mask == x))


def forest_formula(B, mask):
    v, = [x for x in B if odd(x, mask)]
    edges = [x for x in B if not odd(x, mask) and x.bit_count() == 2]
    best = len(edges) + 1
    for sub in range(1 << len(edges)):
        x = v & mask
        for i, e in enumerate(edges):
            if sub >> i & 1:
                x ^= e
        if x.bit_count() == 1:
            best = min(best, sub.bit_count())
    assert best <= len(edges)
    return mask.bit_count()-1 + best + (v & ~mask).bit_count()


def score_weights(rho, mask):
    # rho contains integer numerators over 10. Scale scores by 10**t.
    t, batch = rho.shape
    return np.array([(-1)**odd(x, mask) * 10**(t-x.bit_count()) *
                     np.prod(rho[[j for j in range(t) if x >> j & 1]], axis=0,
                             dtype=np.int64) for x in range(1 << t)])


def main():
    rng = np.random.default_rng(20261219)
    states = endpoints = detours = configs = comparisons = two_neg_checks = 0
    for t in (2, 3, 4, 5):
        d, par = bfs(t)
        states += len(d)
        arr = np.array(list(d), dtype=np.int64)
        ds = np.array(list(d.values()))
        for n in range(1, t+1):
            mask = (1 << n)-1
            f, fp = bfs(t, lambda x: atom(x, mask))
            fd = np.array([f.get(B, 999) for B in d])
            valid = np.array([all(atom(x, mask) for x in B) for B in d])
            one = np.array([valid[i] and sum(odd(x, mask) for x in B) == 1
                            for i, B in enumerate(d)])
            for i in np.flatnonzero(one):
                assert ds[i] == fd[i] == forest_formula(tuple(map(int, arr[i])), mask)
                endpoints += 1
            detours += int(np.sum(valid & (fd > ds)))
            # Full objective comparisons in dimension 5: 1000 reliabilities per mask.
            # Smaller dimensions verify the endpoint metric, without random objective search.
            if t != 5:
                continue
            for _ in range(25):
                rho = rng.integers(0, 11, size=(t, 40), dtype=np.int64)
                score = score_weights(rho, mask)[arr].sum(axis=1)
                configs += rho.shape[1]
                for P in range(int(ds.max())+1):
                    a = score[ds <= P].max(axis=0)
                    b = score[fd <= P].max(axis=0)
                    assert np.array_equal(a, b), ('forest gap', n, P, rho[:, a>b])
                    comparisons += len(a)
                    if P >= n-1:
                        c = score[one & (ds <= P)].max(axis=0)
                        assert np.array_equal(a, c), ('one-odd gap', n, P)
                        comparisons += len(a)
                    if n == 2 and P >= 1:
                        neg = np.sort(rho[:2], axis=0)
                        pos = np.sort(rho[2:], axis=0)
                        j = min(P-1, t-2)
                        predicted = (pos.sum(axis=0)*10**(t-1) +
                                     neg[0]*neg[1]*10**(t-2) -
                                     neg[0]*np.prod(pos[:j], axis=0, dtype=np.int64)*10**(t-j-1))
                        assert np.array_equal(a, predicted)
                        two_neg_checks += len(a)
            print('t,n', t,n,'restricted states',len(f),'one-odd endpoints',int(one.sum()),flush=True)
        print('dimension',t,'full states',len(d),flush=True)
    # Explicit all-negative detour witness.
    B = (1,2,4,8,31)
    f, _ = bfs(5, lambda x: atom(x,31))
    assert d[B] == 4 and f[B] == 5
    print('detour witness',B,d[B],f[B])
    print('total full states',states,'one-odd endpoints',endpoints,'forest endpoint detours (over masks)',detours)
    print('reliability configurations',configs,'objective comparisons',comparisons,'two-negative formula comparisons',two_neg_checks)
    print('All assertions passed.')

if __name__ == '__main__':
    main()
