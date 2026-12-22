#!/usr/bin/env python3
"""Exact synthetic local-incidence checks; NOT a prime search or volume integration.
A threshold is represented lexicographically by (scale, offset/scale), i.e.
scale*(X+t), with X sufficiently large. Rational schedules are generated lazily.
The finite scale family needed for the proof is described in the accompanying text.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import floor
D=30
LO,HI=F(2,61),F(123,122)
I={2,5,12,14,22,24,25,26}; R=set(range(1,D+1))-I
shared={F(1,j) for j in I}; retained={F(1,j) for j in R}
BUFFER=20

def run(M):
    end=2*BUFFER+2*M+4
    stages=[BUFFER+2*i for i in range(M)]
    # Each non-shared scale has a threshold at every stage, with distinct
    # (deterministic) shifts in [stage,stage+1/8]. Shared scales have only endpoints.
    @lru_cache(None)
    def shift(r):
        return F((r.numerator*17+r.denominator*31)%127,1024)
    def inrange(r): return LO<r<HI
    def row(r,t):
        assert inrange(r)
        if r in shared:
            assert shift(r)<=t<end+shift(r)
            return (r,0)
        b=floor(t-shift(r)); assert 0<=b<end,(r,t,b)
        return (r,b)
    def gap(p):
        r,b=p
        return b+shift(r),(end if r in shared else b+1)+shift(r)
    def isdeleted(p): return p[0] in shared
    def selected(p): return p[0] in retained and p[1] in stages
    @lru_cache(None)
    def column(m):
        r,t=m
        return frozenset(row(r/k,t) for k in range(1,D+1) if inrange(r/k))
    @lru_cache(None)
    def incidents(p):
        r,b=p; left,right=gap(p); out=set()
        for l in range(1,D+1):
            m=l*r
            if not inrange(m): continue
            for k in range(1,D+1):
                u=m/k
                if not inrange(u): continue
                if u in shared: continue # no thresholds in interior controlled region
                z=shift(u)
                first=-floor(z-left) # ceil(left-z)
                for stage in range(first, floor(right-z)+1):
                    t=stage+z
                    if left<=t<right:
                        out.add((m,t))
        assert all(p in column(m) for m in out)
        return frozenset(out)
    total=0; maxS=0; maxG=0; maxdepth=0
    # Test first, middle, last replicas, all for small M.
    inds=range(M) if M<=3 else sorted({0,M//2,M-1})
    for i in inds:
        rr={(r,stages[i]) for r in retained}
        core=set(rr)
        touched=set().union(*(incidents(p) for p in rr))
        for m in touched:
            h=column(m)
            Wpart=all(isdeleted(p) or selected(p) for p in h)
            if Wpart:
                assert all(isdeleted(p) or p in rr for p in h)
                k=1/m[0]; assert k.denominator==1
                expected={(F(1,j),0 if j in I else stages[i]) for j in range(int(k),D+1,int(k))}
                assert h==expected
            else:
                assert any(not isdeleted(p) and p not in rr for p in h)
            core.update(p for p in h if not isdeleted(p))
        S=set(core); frontier=set(core); depth=0
        while frontier:
            new=set()
            for p in frontier:
                r,b=p; lft,rgt=gap(p)
                for l in range(2,D+1):
                    u=l*r
                    if not inrange(u) or u in shared: continue
                    z=shift(u); first=-floor(z-lft)
                    for stage in range(first,floor(rgt-z)+1):
                        if lft<=stage+z<rgt: new.add((u,stage))
            new-=S
            if not new: break
            S.update(new); frontier=new; depth+=1
            assert depth<=5
        # Audit all touching threshold columns and the triangular basis closure.
        allcols=set().union(*(incidents(p) for p in S))
        for m in allcols:
            r,t=m
            if r not in shared and (t-shift(r)).denominator==1:
                assert (r,int(t-shift(r))) in S
        maxS=max(maxS,len(S));maxG=max(maxG,len(allcols));maxdepth=max(maxdepth,depth)
        total+=len(allcols)
    print(f'M={M} tested={len(inds)} max_S={maxS} max_incident={maxG} depth={maxdepth} checks={total}',flush=True)

if __name__=='__main__':
    for M in (1,3,10,100): run(M)
