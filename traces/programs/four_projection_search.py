#!/usr/bin/env python3
"""Exact search for a connected binary image with a disconnected four-projection twin.
No dependencies. Coordinates (r,c), 4-neighbor connectivity, no periodic boundaries.
"""
from itertools import combinations
from collections import Counter
import argparse

STEPS = ((1,0),(-1,0),(0,1),(0,-1))
DIRECTIONS = ((1,0),(0,1),(1,1),(1,-1)) # line labels ar+bc

def normalize(cells):
    a=min(r for r,c in cells); b=min(c for r,c in cells)
    return frozenset((r-a,c-b) for r,c in cells)

def grow(shapes):
    out=set()
    for s in shapes:
        for r,c in s:
            for dr,dc in STEPS:
                q=(r+dr,c+dc)
                if q not in s:
                    out.add(normalize(s | {q}))
    return out

def projection(cells, directions=DIRECTIONS):
    return tuple(tuple(sorted(Counter(a*r+b*c for r,c in cells).items()))
                 for a,b in directions)

def components(cells):
    left=set(cells); parts=[]
    while left:
        q=left.pop(); part={q}; stack=[q]
        while stack:
            r,c=stack.pop()
            for dr,dc in STEPS:
                p=r+dr,c+dc
                if p in left:
                    left.remove(p); part.add(p); stack.append(p)
        parts.append(frozenset(part))
    return parts

def twins(cells, directions=DIRECTIONS):
    """Enumerate every binary image with these line sums, including the original.
    Row/column directions required; other integer line labels are configurable.
    """
    if (1,0) not in directions or (0,1) not in directions:
        raise ValueError('row and column line labels required')
    rows=Counter(r for r,c in cells); cols=sorted({c for r,c in cells})
    other=tuple(d for d in directions if d != (1,0))
    budgets=[Counter(a*r+b*c for r,c in cells) for a,b in other]
    options={}
    for r,n in rows.items():
        opts=[]
        for cc in combinations(cols,n):
            keys=[Counter(a*r+b*c for c in cc) for a,b in other]
            if all(all(v<=budget[k] for k,v in counts.items())
                   for budget,counts in zip(budgets,keys)):
                opts.append((cc,keys))
        options[r]=opts
    order=sorted(rows,key=lambda r:(len(options[r]),r))
    chosen=[]
    def visit(i):
        if i==len(order):
            assert all(not any(budget.values()) for budget in budgets)
            yield frozenset(chosen); return
        r=order[i]
        for cc,keys in options[r]:
            if not all(all(v<=budget[k] for k,v in counts.items())
                       for budget,counts in zip(budgets,keys)):
                continue
            for budget,counts in zip(budgets,keys): budget.subtract(counts)
            chosen.extend((r,c) for c in cc)
            yield from visit(i+1)
            del chosen[-len(cc):]
            for budget,counts in zip(budgets,keys): budget.update(counts)
    yield from visit(0)

def picture(cells,h=None,w=None):
    h=h if h is not None else max(r for r,c in cells)+1
    w=w if w is not None else max(c for r,c in cells)+1
    return '\n'.join(''.join('#' if (r,c) in cells else '.' for c in range(w)) for r in range(h))

def search(limit=12):
    shapes={frozenset({(0,0)})}
    for n in range(1,limit+1):
        ambiguous=0; pairs=0; witnesses=[]
        for s in sorted(shapes,key=lambda s:tuple(sorted(s))):
            has_twin=False
            for t in twins(s):
                if t==s: continue
                assert projection(s)==projection(t)
                has_twin=True
                k=len(components(t))
                if k>1:
                    pairs+=1; witnesses.append((s,t,k))
            ambiguous+=has_twin
        print(f'n={n} fixed_polyominoes={len(shapes)} ambiguous_connected={ambiguous} connected_disconnected_pairs={pairs}',flush=True)
        if witnesses:
            s,t,k=witnesses[0]
            print('first witness:');print(picture(s));print();print(picture(t));print('components:',k)
            print('coordinates:',sorted(s),sorted(t));print('projections:',projection(s))
            print('component counts among disconnected twins:',dict(sorted(Counter(k for s,t,k in witnesses).items())))
            return witnesses
        if n<limit: shapes=grow(shapes)
    return []

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--limit',type=int,default=12)
    args=ap.parse_args(); search(args.limit)
