"""Finite checks of prime marking, divisor shells and balanced correction bounds.
These tests do not establish the asymptotic Fourier coefficient bound.
"""
from collections import Counter
from itertools import product
from fractions import Fraction
from math import factorial, pi, cos, sin
import random
from itertools import permutations, combinations_with_replacement
import heapq

def trees(s):
    if s==1:
        yield []; return
    for pr in product(range(s),repeat=s-2):
        deg=[1]*s
        for v in pr: deg[v]+=1
        h=[i for i,d in enumerate(deg) if d==1]; heapq.heapify(h)
        es=[]
        for v in pr:
            u=heapq.heappop(h); es.append((u,v)); deg[v]-=1
            if deg[v]==1: heapq.heappush(h,v)
        es.append(tuple(h)); yield es


def signature(order,labels):
    edges=tuple(sorted((u,v,k) for (u,v),k in zip(order,labels)))
    prec=tuple(sorted((u,v,w) for i,(u,v) in enumerate(order)
                      for j,(x,w) in enumerate(order)
                      if i<j and x==v and labels[i]==labels[j]))
    return edges,prec


def relabel(sig,p):
    es,pr=sig
    return (tuple(sorted((p[u],p[v],k) for u,v,k in es)),
            tuple(sorted((p[u],p[v],p[w]) for u,v,w in pr)))


def inventory(s,b,planted=False):
    profiles=set(); words=0
    for tree in trees(s):
        for dirs in product(range(2),repeat=s-1):
            es=[edge[::(-1 if d else 1)] for edge,d in zip(tree,dirs)]
            if planted: es.append((s,0))
            for order in permutations(es):
                for labels in combinations_with_replacement(range(b),len(es)):
                    if planted and labels[order.index((s,0))]!=0:continue
                    words+=1; profiles.add(signature(order,labels))
    if planted:
        ps=[(0,)+p+(s,) for p in permutations(range(1,s))]
        tally=Counter(sum(relabel(sig,p)==sig for p in ps) for sig in profiles)
        return words,len(profiles),{a:Fraction(v*a,factorial(s-1)) for a,v in tally.items()}
    ps=list(permutations(range(s)))
    tally=Counter(); identity_checks=0
    for sig in profiles:
        group=[p for p in ps if relabel(sig,p)==sig]
        a=len(group); tally[a]+=1
        # Identity as a polynomial in the stabilizer order, stronger than checking one exponent.
        v=Counter(sum(p[i]==i for p in group) for i in range(s))
        e=Counter(sum(p[i]==i and p[j]==j for p in group) for i,j,_ in sig[0])
        v.subtract(e); v[a]-=1
        assert all(k==0 for k in v.values()),(s,b,sig,v)
        identity_checks+=1
    return words,len(profiles),{a:Fraction(v*a,factorial(s)) for a,v in tally.items()},identity_checks




def val(a,p):
    k=0
    while a%p==0: a//=p; k+=1
    return k

def vec(a,ps): return tuple(val(a,p) for p in ps)

def main():
    phasechecks=0
    ps=(2,3,5,7,11,13,17,19)
    for i,p in enumerate(ps):
        assert tuple(x-y for x,y in zip(vec(factorial(p),ps),vec(factorial(p-1),ps)))==tuple(int(j==i) for j in range(len(ps)))
        phasechecks+=1
    # Exact divisor shells: enumerate actual small inventories, use rational intervals.
    invchecks=divchecks=0
    for b,limit in [(1,5),(2,4),(3,4)]:
        for s in range(1,limit+1):
            _,_,T,_=inventory(s,b)
            assert all(v.denominator==1 for v in T.values())
            invchecks+=1
            for q in range(1,81):
                for shift in (Fraction(-1,5),Fraction(0),Fraction(1,5),Fraction(1,2)):
                    x=q+shift; lo=x-Fraction(1,4); hi=x+Fraction(1,4)
                    brute=sum(int(cnt) for a,cnt in T.items() for r in range(1,82) if lo<=a*r<=hi)
                    ints=[k for k in range(1,82) if lo<=k<=hi]
                    assert len(ints)<=1
                    predicted=sum(int(cnt) for a,cnt in T.items() if ints and ints[0]%a==0)
                    assert brute==predicted
                    divchecks+=1
    # Exact integer-cost balanced zero-sum-free witnesses, monotone pairing.
    rng=random.Random(512); shellchecks=0; tiechecks=0
    for W in range(2,7):
        for _ in range(150):
            signs=[rng.choice((-1,1)) for _ in range(W+1)]
            caps=[rng.randrange(3) for _ in signs]
            # Costs are logarithms of rational primes, compare exact products.
            Q=[rng.choice((2,3,4,5,6,8,9)) for _ in signs]
            best={}
            for ys in product(*(range(cap+1) for cap in caps)):
                z=tuple(a*b for a,b in zip(ys,signs))
                if sum(z)!=0:continue
                D=sum(i*v for i,v in enumerate(z)); cost=Fraction(1)
                # Include a uniform positive factor per alteration to ensure strict costs.
                for q,v in zip(Q,z):cost*=Fraction(q)**v*10**abs(v)
                if D not in best or cost<best[D][0]:best[D]=(cost,z)
            for D,(cost,z) in best.items():
                if D==0:assert not any(z)
                else:assert sum(map(abs,z))<=2*max(abs(D),W+abs(D)-2)
                shellchecks+=1
    # Zero price: floor is feasible but need not be the unique optimum if both directions are allowed.
    # Under floor convention tied increments only deletions, a nonempty zero correction is impossible.
    print('prime factorial phase certificates',phasechecks)
    print('actual unrooted inventories',invchecks,'exact divisor interval checks',divchecks)
    print('balanced exact rational-cost optimal shell checks',shellchecks)
    print('all assertions passed')
if __name__=='__main__': main()
