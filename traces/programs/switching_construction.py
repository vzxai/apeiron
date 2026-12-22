#!/usr/bin/env python3
"""Build signed switching patterns for arbitrary integer projection labels.
Then find smallest common additions INSIDE the switching pattern's bounding box.
Uses only the standard library and four_projection_search.py.
"""
from collections import Counter
from itertools import combinations
from math import gcd
from four_projection_search import DIRECTIONS, components, picture, projection, search
import argparse

def multiply(p,q):
    out=Counter()
    for (r,c),v in p.items():
        for (a,b),w in q.items(): out[r+a,c+b]+=v*w
    return {k:v for k,v in out.items() if v}

def switch(directions):
    p={(0,0):1}
    for a,b in directions:
        g=gcd(a,b)
        if not g: raise ValueError('zero direction')
        r,c=b//g,-a//g
        u=(max(r,0),max(c,0)); v=(max(-r,0),max(-c,0))
        p=multiply(p,{u:1,v:-1})
    if not p or max(map(abs,p.values()))!=1:
        raise ValueError('product is not a nonzero binary switching pattern')
    r0=min(r for r,c in p); c0=min(c for r,c in p)
    return {(r-r0,c-c0):v for (r,c),v in p.items()}

def shared_additions(p,directions):
    positive={q for q,v in p.items() if v==1}; negative={q for q,v in p.items() if v==-1}
    assert projection(positive,directions)==projection(negative,directions)
    h=max(r for r,c in p)+1; w=max(c for r,c in p)+1
    zeros=sorted({(r,c) for r in range(h) for c in range(w)}-p.keys())
    print('signed support:',len(p),'bounding box:',(h,w),'available common cells:',len(zeros))
    for n in range(len(zeros)+1):
        found=[]
        for cc in combinations(zeros,n):
            a=positive|set(cc);b=negative|set(cc)
            ca,cb=len(components(a)),len(components(b))
            if min(ca,cb)==1 and max(ca,cb)>1:
                assert projection(a,directions)==projection(b,directions)
                found.append((a,b,ca,cb))
        if found:
            a,b,ca,cb=found[0]
            print('common cells:',n,'solutions:',len(found),'occupancy:',len(a))
            print(picture(a,h,w));print('components:',ca);print();print(picture(b,h,w));print('components:',cb)
            print('projections:',projection(a,directions));return found
    print('No witness within this signed support bounding box.');return []

def symmetry_orbit(s,t):
    candidates=[]
    for swap in (False,True):
        for a in (-1,1):
            for b in (-1,1):
                def transform(points):
                    return {(a*(c if swap else r),b*(r if swap else c)) for r,c in points}
                u,v=transform(s),transform(t)
                r0=min(r for r,c in u); c0=min(c for r,c in u)
                candidates.append(tuple(tuple(sorted((r-r0,c-c0) for r,c in q)) for q in (u,v)))
    return min(candidates)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--extra',nargs=2,type=int,action='append',default=None,metavar=('A','B'),help='additional line label ar+bc (default 1,2)')
    ap.add_argument('--classify',action='store_true',help='also repeat and classify the exact four-direction search')
    args=ap.parse_args()
    if args.classify:
        ws=search(9)
        print('symmetry orbits:',len({symmetry_orbit(s,t) for s,t,k in ws}))
        print('fifth projection separates all minimal pairs:',all(projection(s,((1,2),))!=projection(t,((1,2),)) for s,t,k in ws))
    directions=DIRECTIONS+tuple(map(tuple,args.extra or [(1,2)]))
    print('directions:',directions);shared_additions(switch(directions),directions)
