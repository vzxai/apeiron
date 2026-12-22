"""Finite checks of rank-one certificate transport over GF(2).

Rows and columns are bit masks, a matrix is a tuple of row masks.
No dependencies beyond the Python standard library.
"""
from collections import deque
from itertools import product
from random import Random


def dot(x, y):
    return (x & y).bit_count() & 1


def row(x, A):
    out = 0
    while x:
        i = (x & -x).bit_length() - 1
        out ^= A[i]
        x &= x - 1
    return out


def col(A, y):
    return sum(dot(a, y) << i for i, a in enumerate(A))


def edit(A, u, v):
    return tuple(a ^ (v if (u >> i) & 1 else 0) for i, a in enumerate(A))


def distances(start, ops, column=False):
    seen = {start: 0}
    q = deque([start])
    while q:
        x = q.popleft()
        for A in ops:
            y = col(A, x) if column else row(x, A)
            if y not in seen:
                seen[y] = seen[x] + 1
                q.append(y)
    return seen


def first_nonzero(dist, x):
    return min((d for y, d in dist.items() if dot(x, y)), default=None)


def first_difference(q0, o, old, new):
    # Direct exhaustive search of the paired state graph, independent of formula.
    initial = (q0, q0)
    seen = {initial}
    q = deque([(q0, q0, 0)])
    while q:
        x, y, d = q.popleft()
        if dot(x ^ y, o):
            return d
        for A, B in zip(old, new):
            pair = row(x, A), row(y, B)
            if pair not in seen:
                seen.add(pair)
                q.append((*pair, d + 1))
    return None


def span(states):
    S = {0}
    for x in states:
        if x not in S:
            S |= {x ^ y for y in S}
    return S


def check(ops, q0, o, edits):
    n = len(ops[0])
    forward = distances(q0, ops)
    backward = distances(o, ops, column=True)
    L = span(forward)
    K = {x for x in range(1 << n) if all(not dot(x, y) for y in backward)}
    zero = all(not dot(x, o) for x in forward)
    counts = [0, 0, 0, 0]  # edits, preserving, zero-source edits, zero-source preserving
    for b, u, v in edits:
        updated = list(ops)
        updated[b] = edit(ops[b], u, v)
        ell = first_nonzero(forward, u)
        m = first_nonzero(backward, v)
        predicted = None if ell is None or m is None else ell + 1 + m
        actual = first_difference(q0, o, ops, updated)
        assert actual == predicted, (ops, q0, o, b, u, v, actual, predicted)
        counts[0] += 1
        counts[1] += actual is None
        if zero:
            counts[2] += 1
            if actual is None:
                counts[3] += 1
                W = L if ell is None else K
                assert q0 in W and all(not dot(x, o) for x in W)
                assert all(row(x, A) in W for x in W for A in updated)
            else:
                assert actual <= n - 1
    return counts


def add(tot, val):
    for i, x in enumerate(val):
        tot[i] += x


def main():
    tot = [0] * 4
    n = 2
    matrices = list(product(range(1 << n), repeat=n))
    edits = list(product(range(2), range(1, 1 << n), range(1, 1 << n)))
    for ops in product(matrices, repeat=2):
        for q0, o in product(range(1, 1 << n), repeat=2):
            add(tot, check(ops, q0, o, edits))
    print('n=2, two symbols, exhaustive:', tot)
    tot = [0] * 4
    n = 3
    edits = list(product(range(1), range(1, 1 << n), range(1, 1 << n)))
    for A in product(range(1 << n), repeat=n):
        add(tot, check((A,), 1, 4, edits))
    print('n=3, unary, fixed q0=e0 and o=e2, exhaustive:', tot)
    tot = [0] * 4
    rng = Random(20261219)
    for _ in range(3000):
        n = rng.randrange(3, 7)
        ops = tuple(tuple(rng.randrange(1 << n) for _ in range(n)) for _ in range(2))
        q0, o, u, v = (rng.randrange(1, 1 << n) for _ in range(4))
        add(tot, check(ops, q0, o, [(rng.randrange(2), u, v)]))
    print('n=3..6, two symbols, sampled:', tot)
    # Rank-two obstruction: each unary system gives zero, their mixture does not.
    A = (2, 0, 0)
    B = (0, 4, 0)
    assert all(not dot(x, 4) for x in distances(1, (A,)))
    assert all(not dot(x, 4) for x in distances(1, (B,)))
    assert dot(row(row(1, A), B), 4)
    assert len(span(a ^ b for a, b in zip(A, B))) == 4
    print('rank-two obstruction verified')

if __name__ == '__main__':
    main()
