"""Finite binary-linear checks for generation-rank transport.
No external packages. Rows and columns are packed binary vectors.
"""
from collections import defaultdict
from itertools import product
from math import ceil, log2


def mul(x, D):
    y = 0
    for j, row in enumerate(D):
        if x >> j & 1:
            y ^= row
    return y


def span(xs):
    S = {0}
    for x in xs:
        if x not in S:
            S |= {s ^ x for s in S}
    return frozenset(S)


def orbit(x, ops):
    S = {0, x}
    queue = [x] if x else []
    for v in queue:
        for A in ops:
            w = mul(v, A)
            if w not in S:
                old = list(S)
                new = [a ^ w for a in old]
                S.update(new)
                queue.append(w)
    return frozenset(S)


def outer(u, v, h):
    return tuple(v if u >> i & 1 else 0 for i in range(h))


def xor(A, B):
    return tuple(x ^ y for x, y in zip(A, B))


def dim(S):
    return len(S).bit_length() - 1


def check(h):
    N = 1 << h
    xs = range(1, N)
    edits = [outer(u, v, h) for u in xs for v in xs]
    all_D = list(product(range(N), repeat=h))
    I = tuple(1 << i for i in range(h))
    classes = defaultdict(list)
    plane_classes = defaultdict(set)
    added_classes = defaultdict(set)
    replacement_classes = defaultdict(list)
    cyclic_added_classes = defaultdict(set)
    irreducible = []
    for D in all_D:
        closures = tuple(orbit(x, [D]) for x in xs)
        classes[closures].append(D)
        line_plane = tuple(dim(S) for S in closures) + tuple(
            dim(span(closures[i-1] | closures[j-1]))
            for i in xs for j in xs if i < j)
        plane_classes[line_plane].add(closures)
        base_suff = tuple(len(S) == N for S in closures)
        added = []
        replaced = []
        for E in edits:
            E_new = xor(D, E)
            for x in xs:
                added.append(len(orbit(x, [D, E])) == N)
                replaced.append(mul(x, E_new) in (0, x))
        added = tuple(added)
        replaced = tuple(replaced)
        added_classes[closures].add(added)
        replacement_classes[replaced].append(D)
        if any(base_suff):
            cyclic_added_classes[(base_suff, added)].add(closures)
        if all(base_suff):
            irreducible.append(D)
    assert all(len(v) == 1 for v in plane_classes.values())
    assert all(len(v) == 1 for v in added_classes.values())
    assert all(len(v) == 1 for v in cyclic_added_classes.values())
    assert all(len(v) == 2 and xor(v[0], v[1]) == I for v in replacement_classes.values())
    print(f'h={h}: {len(all_D)} matrices; {len(classes)} closure classes; '
          f'{len(replacement_classes)} replacement-response classes; '
          f'{len(irreducible)} irreducible matrices; '
          f'{len(irreducible)//2} irreducible replacement classes; '
          f'{len(cyclic_added_classes)} cyclic closure classes; '
          f'{len(all_D)*len(edits)*len(xs)} edit/start pairs')


def hidden_line_checks(h):
    # Algebra preserving the line <x>, generated explicitly by all its matrices.
    N = 1 << h
    all_D = list(product(range(N), repeat=h))
    for x in range(1, N):
        A = [D for D in all_D if mul(x, D) in (0, x)]
        for y in range(1, N):
            assert dim(orbit(y, A)) == (1 if x == y else h)
    print(f'h={h}: all {N-1} hidden-line algebras checked')


if __name__ == '__main__':
    for h in (1, 2, 3):
        check(h)
    hidden_line_checks(2)
    hidden_line_checks(3)
    D = (2, 4, 3)
    D2 = tuple(mul(x, D) for x in D)
    E = outer(1, 2, 3)
    assert all(len(orbit(x, [D])) == 8 and len(orbit(x, [D2])) == 8 for x in range(1, 8))
    assert dim(orbit(1, [xor(D, E)])) == 1
    assert dim(orbit(1, [xor(D2, E)])) == 3
    print('Three-dimensional replacement witness checked.')
