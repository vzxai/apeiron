#!/usr/bin/env python3
"""Independent check: enumerate all binary row masks for each possible bounding box.
No connected-shape growth, no line-budget pruning, no imports from search implementation.
Enumerate by exact occupancy; boxes obey h+w<=n+1 if one image is connected.
"""
from itertools import combinations
from collections import defaultdict
import argparse

def signature(points,h,w):
    rows=[0]*h; cols=[0]*w; plus=[0]*(h+w-1); minus=[0]*(h+w-1)
    for r,c in points:
        rows[r]+=1;cols[c]+=1;plus[r+c]+=1;minus[r-c+w-1]+=1
    if 0 in rows or 0 in cols: return None
    return tuple(rows+cols+plus+minus)

def connected(points):
    rest=set(points); stack=[rest.pop()]
    while stack:
        r,c=stack.pop()
        for q in ((r+1,c),(r-1,c),(r,c+1),(r,c-1)):
            if q in rest: rest.remove(q);stack.append(q)
    return not rest

def verify(limit):
    for n in range(1,limit+1):
        count=0; ambiguous=0; pairs=0; total_connected=0
        for h in range(1,n+1):
            for w in range(h,n+2-h):
                if h*w<n: continue
                # Only h<=w, restore rotations for nonsquare rectangles.
                factor=1 if h==w else 2
                groups=defaultdict(list)
                for p in combinations(((r,c) for r in range(h) for c in range(w)),n):
                    key=signature(p,h,w)
                    if key is not None: groups[key].append(connected(p))
                for g in groups.values():
                    a=sum(g); b=len(g)-a
                    total_connected+=factor*a
                    if len(g)>1: ambiguous+=factor*a
                    pairs+=factor*a*b
                count+=len(groups)
        print(f'n={n} fixed_polyominoes={total_connected} ambiguous_connected={ambiguous} connected_disconnected_pairs={pairs}',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--limit',type=int,default=9);verify(p.parse_args().limit)
