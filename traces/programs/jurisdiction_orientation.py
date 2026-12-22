"""Exact finite tests for orientation-sensitive jurisdictional memory.
Standard library only. Policies are bitsets of subsets of an n-element alphabet.
"""
from itertools import combinations
from random import Random


def policies(n):
    size = 1 << n
    result = []
    for p in range(1, 1 << size, 2):
        if all(not (p >> t & 1) or all(p >> (t ^ (1 << i)) & 1
               for i in range(n) if t >> i & 1) for t in range(size)):
            result.append(p)
    return result


def cuts(n):
    full = (1 << n) - 1
    return [(t, full ^ t) for t in range(1, full) if t < (full ^ t)]


def covered(p, pairs):
    return tuple(bool((p >> t | p >> u) & 1) for t, u in pairs)


def signature(p, pairs, masks):
    return tuple((bool((p >> t | p >> u) & 1),
                  (p >> t & 1) if any((r >> t & 1) and not (r >> u & 1) for r in masks) else -1,
                  (p >> u & 1) if any((r >> u & 1) and not (r >> t & 1) for r in masks) else -1)
                 for t, u in pairs)


def partition(values):
    ids = {}
    return tuple(ids.setdefault(v, len(ids)) for v in values)


def refine(ps, pairs, masks):
    # Independent Moore-machine partition refinement over every grant and
    # the specified restrictions. No orientation formula is used here.
    idx = {p: i for i, p in enumerate(ps)}
    dest = [tuple(idx[p | g] for g in ps) + tuple(idx[p & r] for r in masks)
            for p in ps]
    cls = partition(covered(p, pairs) for p in ps)
    while True:
        nxt = partition((cls[i], tuple(cls[j] for j in row))
                        for i, row in enumerate(dest))
        if nxt == cls:
            return cls
        cls = nxt


def test(n):
    ps = policies(n)
    pairs = cuts(n)
    rng = Random(20261217 + n)
    masks_cases = [(), tuple(ps)] + [(p,) for p in ps]
    # Exhaustive pairs for n<=3; deterministic samples for n=4.
    if n <= 3:
        masks_cases += list(combinations(ps, 2))
    else:
        masks_cases += [tuple(rng.sample(ps, k)) for k in (2, 3, 5, 10) for _ in range(12)]
    for masks in masks_cases:
        actual = refine(ps, pairs, masks)
        predicted = partition(signature(p, pairs, masks) for p in ps)
        assert actual == predicted
    base = len(set(refine(ps, pairs, ())))
    full = len(set(refine(ps, pairs, tuple(ps))))
    assert full == len(ps)-1
    # Coordinate exclusion restrictions recover every proper vocabulary.
    coordinate_masks = tuple(sum(1 << t for t in range(1 << n) if not (t >> i & 1)) for i in range(n))
    assert refine(ps, pairs, coordinate_masks) == refine(ps, pairs, tuple(ps))
    print(f'n={n}: policies={len(ps)}, base_classes={base}, full_classes={full}, restriction_families={len(masks_cases)}')
    return len(masks_cases)


def middle_witness(n):
    h = n//2
    full = (1 << n)-1
    middle = [(t, full ^ t) for t in range(1 << n) if t.bit_count()==h and t & 1]
    lower = sum(1 << t for t in range(1 << n) if t.bit_count()<h)
    restriction = lower | sum(1 << t for t, u in middle)
    outputs = set()
    for choice in range(1 << len(middle)):
        p = lower | sum(1 << (t if choice >> j & 1 else u) for j,(t,u) in enumerate(middle))
        assert all(covered(p, cuts(n)))
        output = covered(p & restriction, cuts(n))
        assert output not in outputs
        outputs.add(output)
    print(f'middle witness n={n}: {len(middle)} hidden bits, {len(outputs)} distinct outputs')
    return len(outputs)

if __name__ == '__main__':
    print('restriction families checked:', sum(test(n) for n in (2,3,4)))
    print('middle-layer policies checked:', sum(middle_witness(n) for n in (2,4,6)))
