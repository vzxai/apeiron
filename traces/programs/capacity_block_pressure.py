#!/usr/bin/env python3
"""Exact checks for block factorization of projected capacity records.
Each event specifies eligible indices, observed indices, and integer costs.
No bounds are imposed on individual totals beyond the tested total count T.
Weights use Fraction; min-cost record enumeration is exact.
"""
from collections import defaultdict, Counter
from fractions import Fraction
from itertools import product
from math import comb
from random import Random


def increments(eligible, d, budget):
    for vals in product(range(budget+1), repeat=len(eligible)):
        if sum(vals) > budget:
            continue
        a = [0]*d
        for i,v in zip(eligible,vals):
            a[i] = v
        yield tuple(a)


def records(word,d,T):
    states = {((0,)*d, ()):0}
    for elig,obs,costs in word:
        new = {}
        for (a,r),cost in states.items():
            for e in increments(elig,d,T-sum(a)):
                b = tuple(x+y for x,y in zip(a,e))
                rr = r+((sum(b[i] for i in obs),) if obs is not None else ())
                key = (b,rr)
                val = cost+sum(e[i]*costs[i] for i in elig)
                if val < new.get(key,float('inf')):
                    new[key] = val
        states = new
    return states


def combine(wordblocks, maps, d,T):
    """Enumerate tuples of LOCAL DISTINCT records, not generating histories."""
    out = defaultdict(list)
    for items in product(*(m.items() for m in maps)):
        N = tuple(sum(item[0][0][i] for item in items) for i in range(d))
        if sum(N)>T: continue
        a=[0]*d; r=[]; cost=0
        for word,((b,rr),cc) in zip(wordblocks,items):
            it=iter(rr)
            for _,obs,_ in word:
                if obs is not None:
                    r.append(next(it)+sum(a[i] for i in obs))
            assert next(it,None) is None
            a=[x+y for x,y in zip(a,b)]
            cost+=cc
        out[(N,tuple(r))].append(cost)
    return out


def verify(word,split,d,T):
    blocks=[]; start=0
    for k in split:
        blocks.append(word[start:start+k]); start+=k
    assert start==len(word)
    direct=records(word,d,T)
    locals_=[records(w,d,T) for w in blocks]
    joined=combine(blocks,locals_,d,T)
    assert set(joined)==set(direct)
    B=len(blocks)
    counts=Counter(); weighted=defaultdict(Fraction)
    zd=defaultdict(Fraction)
    for key,costs in joined.items():
        N,_=key
        assert min(costs)==direct[key]
        bound=1
        for n in N: bound*=comb(n+B-1,B-1)
        assert 1<=len(costs)<=bound
        counts[N]+=len(costs)
        for c in costs: weighted[N]+=Fraction(1,2**c)
        zd[N]+=Fraction(1,2**direct[key])
    for N,z in zd.items():
        bound=1
        for n in N: bound*=comb(n+B-1,B-1)
        assert z<=weighted[N]<=bound*z
    return len(direct), sum(map(len,joined.values())), len(zd)


def main():
    rng=Random(1717)
    stats=[0,0,0]; cases=0
    # Include silent events and strict eligibility subsets, varying physical costs.
    for d in (1,2,3):
        for _ in range(18):
            length=rng.randrange(2,6); word=[]
            for __ in range(length):
                elig=tuple(i for i in range(d) if rng.randrange(2))
                obs=None if rng.randrange(4)==0 else tuple(i for i in range(d) if i in elig or rng.randrange(2))
                costs=tuple(rng.randrange(1,5) for i in range(d))
                word.append((elig,obs,costs))
            cut=rng.randrange(1,length)
            result=verify(word,[cut,length-cut],d,4)
            stats=[x+y for x,y in zip(stats,result)]; cases+=1
            result=verify(word,[1]*length,d,3)
            stats=[x+y for x,y in zip(stats,result)]; cases+=1
    # A deliberately collision-rich word: repeated pair/triple observations.
    d=3; word=[((0,1),(0,1),(1,2,3)),((0,1,2),(0,1,2),(2,3,1)),((0,2),(0,2),(3,1,2)),((1,),(1,),(1,2,3))]
    result=verify(word,[1,2,1],d,5)
    stats=[x+y for x,y in zip(stats,result)]; cases+=1
    print('block configurations:',cases)
    print('distinct global records:',stats[0])
    print('local record tuples:',stats[1])
    print('exact weighted total-vector comparisons:',stats[2])
    print('all assertions passed')

if __name__=='__main__': main()
