"""Exact rational verification of compositional grouped correction spaces.

A leaf is a single encounter that obstructs. A tuple (h, children)
obstructs iff at least h children obstruct. Leaves must have distinct labels.
Matrices are generated from this rule, not from its minimal obstruction sets.
"""
from itertools import combinations
from math import comb
import sympy as s


def build(tree):
    if isinstance(tree, str):
        return s.zeros(1, 0), [tree]
    h, children = tree
    assert 1 <= h <= len(children)
    parts = [build(child) for child in children]
    assert len(set(sum([labels for _, labels in parts], []))) == sum(len(labels) for _, labels in parts)
    width = sum(A.cols for A, _ in parts) + h - 1
    rows, labels = [], []
    offset = 0
    for i, (A, names) in enumerate(parts, 1):
        for row, label in enumerate(names):
            r = [0] * width
            r[offset:offset+A.cols] = list(A.row(row))
            for j in range(1, h):
                r[width-h+1+j-1] = -i**j
            rows.append(r)
            labels.append(label)
        offset += A.cols
    return s.Matrix(len(rows), width, lambda i,j: rows[i][j]), labels


def response(tree, selected):
    if isinstance(tree, str):
        return tree in selected
    h, children = tree
    return sum(response(c, selected) for c in children) >= h


def subsets(items):
    for n in range(len(items)+1):
        yield from combinations(items, n)


def verify(A, labels, oracle):
    keys = list(dict.fromkeys(labels))
    failures = []
    count = 0
    for group in subsets(keys):
        selected = set(group)
        M = A.extract([i for i, label in enumerate(labels) if label in selected], range(A.cols))
        bad = M.rank() != M.row_join(s.ones(M.rows, 1)).rank()
        assert bad == oracle(selected), (selected, M, bad)
        count += 1
        if bad:
            failures.append(frozenset(selected))
    minimal = [S for S in failures if not any(T < S for T in failures)]
    return count, len(minimal), max(map(len, minimal), default=0)


def T(h, *children):
    return (h, children)


def run():
    examples = {
        'three disjoint pairs, OR': T(1,T(2,'a','b'),T(2,'c','d'),T(2,'e','f')),
        'three disjoint pairs, majority': T(2,T(2,'a','b'),T(2,'c','d'),T(2,'e','f')),
        'three disjoint pairs, AND': T(3,T(2,'a','b'),T(2,'c','d'),T(2,'e','f')),
        'majority of heterogeneous thresholds': T(2,T(2,'a','b','c'),T(2,'d','e','f'),T(2,'g','h')),
        'nested mixed thresholds': T(2,T(1,T(2,'a','b'),'c'),T(2,'d','e','f'),T(1,'g','h')),
        '4-of-8': T(4,*'abcdefgh'),
    }
    total=0
    for name, tree in examples.items():
        A, labels = build(tree)
        assert A.rank() == A.cols
        n, edges, max_edge = verify(A, labels, lambda S: response(tree,S))
        total += n
        print(f'{name}: encounters={len(labels)} dimension={A.rank()} minimal_edges={edges} max_edge={max_edge} checks={n}')
    # Overlapping example: translate affine flats by (2,2).
    A=s.Matrix([[-s.Rational(1,2),0],[-1,0],[0,-s.Rational(1,2)],[-s.Rational(1,2),0],[0,-s.Rational(1,2)],[-s.Rational(1,3),-s.Rational(1,3)]])
    labels=list('abbccd')
    edges=[set('ab'),set('bc'),set('cd')]
    n, e, mx=verify(A, labels, lambda S:any(H<=S for H in edges))
    assert A.rank()==2
    total += n
    print(f'overlapping path: encounters=4 dimension=2 minimal_edges={e} max_edge={mx} checks={n}')
    print(f'Total exact response checks: {total}')
    A,labels=build(examples['three disjoint pairs, majority'])
    print('Majority matrix (rows in order '+','.join(labels)+'):')
    print(A)

if __name__=='__main__':
    run()
