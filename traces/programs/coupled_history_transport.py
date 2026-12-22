#!/usr/bin/env python3
"""Finite verification of reverse population kernels and parity transport."""
from collections import Counter, defaultdict, deque
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import factorial, prod, comb
import random

def rank(xs):
    piv={}
    for x in xs:
        while x:
            i=x.bit_length()-1
            if i in piv: x^=piv[i]
            else: piv[i]=x; break
    return len(piv)

def comps(n,k):
    if k==1: yield (n,); return
    for i in range(n+1):
        for z in comps(n-i,k-1): yield (i,)+z

def active(M,k):
    return tuple(sum(M[x] for x in range(a,len(M),1<<k)) for a in range(1<<k))

def omega(M,k):
    return prod(factorial(x) for x in active(M,k))//prod(factorial(x) for x in M)

def kernel(M,k,a,c):
    mask=(1<<k)-1
    rows=[x for x,n in enumerate(M) for _ in range(n)]
    out=Counter()
    for i,x in enumerate(rows):
        if x&mask!=a: continue
        for j,y in enumerate(rows):
            if i==j or y&mask!=c: continue
            N=list(M); N[y]-=1; N[x^y]+=1; out[tuple(N)]+=1
    D=sum(out.values())
    return {N:Fraction(v,D) for N,v in out.items()}

def reverse_checks():
    states=checks=normalizations=volume=0
    for d,k,t in [(2,1,3),(2,1,5),(3,1,4),(3,2,4),(3,2,5),(4,2,4)]:
        fibers=defaultdict(list)
        for M in comps(t,1<<d):
            if rank(i for i,n in enumerate(M) if n)==d: fibers[active(M,k)].append(M)
        Z=prod((1<<t)-(1<<j) for j in range(k,d))
        for m,ms in fibers.items():
            assert sum(omega(M,k) for M in ms)==Z; normalizations+=1
            states+=len(ms)
            for a,c in product(range(1<<k),repeat=2):
                if not(m[a] and m[c]>(a==c)): continue
                transitions={M:kernel(M,k,a,c) for M in ms}
                mp=active(next(iter(transitions[ms[0]])),k)
                rhs=Counter()
                for M,K in transitions.items():
                    for N,prob in K.items():
                        assert omega(M,k)*prob==omega(N,k)*kernel(N,k,a,a^c)[M]
                        rhs[N]+=omega(M,k)*prob; checks+=1
                assert set(rhs)==set(fibers[mp])
                assert all(rhs[N]==omega(N,k) for N in rhs)
                for subset in [ms[:1],ms[::2],ms]:
                    reach=set().union(*(transitions[M] for M in subset))
                    assert sum(omega(N,k) for N in reach)>=sum(omega(M,k) for M in subset)
                    volume+=1
    return states,checks,normalizations,volume

def distances(h,B):
    D={(0,0):0}; Q=deque([(0,0)])
    while Q:
        x,e=Q.popleft()
        for b in B:
            z=(x^b,e^1)
            if z not in D: D[z]=D[(x,e)]+1; Q.append(z)
    return D

def transport(src,dst,D):
    xs=[i for i,n in enumerate(src) for _ in range(n)]; inf=10**9
    @lru_cache(None)
    def f(i,remain,parity):
        if i==len(xs): return 0 if parity==0 else inf
        best=inf
        for y,n in enumerate(remain):
            if not n: continue
            rr=list(remain); rr[y]-=1; rr=tuple(rr)
            for e in (0,1):
                dd=D.get((xs[i]^y,e),inf)
                best=min(best,dd+f(i+1,rr,parity^e))
        return best
    return f(0,tuple(dst),0),f(0,tuple(dst),1)

def step(src,B):
    out=set()
    for x,n in enumerate(src):
        if n:
            for b in B:
                dst=list(src);dst[x]-=1;dst[x^b]+=1;out.add(tuple(dst))
    return out

def transport_checks():
    configs=queries=levels=parity_checks=0
    for h,n in [(1,3),(2,3),(3,2)]:
        K=1<<h
        Bs=[tuple(i for i in range(K) if mask>>i&1) for mask in range(1,1<<K)]
        if h==3: Bs=random.Random(42).sample(Bs,25)+[(1,2,4),(0,1,2,4),(1,2,3)]
        states=list(comps(n,K))
        for B in Bs:
            D=distances(h,B)
            for src in states:
                costs={dst:transport(src,dst,D) for dst in states}; configs+=1
                cur={src}
                for L in range(2*h*n+3):
                    assert cur=={dst for dst,cost in costs.items() if cost[L%2]<=L}
                    queries+=len(states);levels+=1
                    cur=set().union(*(step(st,B) for st in cur))
            if B==tuple(1<<i for i in range(h)):
                for parity in (0,1):
                    count=sum(sum(x[i] for i in range(K) if i.bit_count()%2)%2==parity for x in states)
                    signed=comb(n//2+K//2-1,K//2-1) if n%2==0 else 0
                    assert count==(comb(n+K-1,K-1)+(-1)**parity*signed)//2
                    parity_checks+=1
    return configs,queries,levels,parity_checks

def sync_checks():
    init=(1,1); K1=step(init,(1,)); assert K1=={(0,2),(2,0)}
    assert set().union(*(step(x,(1,)) for x in K1))=={init}
    checks=0
    for n in range(1,25):
        for k in range(n+1):
            cur={(n-k,k)}
            for L in range(2*n+3):
                assert cur=={(n-j,j) for j in range(max(0,k-L),min(n,k+L)+1) if (j-k-L)%2==0}
                checks+=1; cur=set().union(*(step(x,(1,)) for x in cur))
    return checks

if __name__=='__main__':
    print('joint states, reverse-edge checks, fiber normalizations, ambiguity volume checks:',reverse_checks(),flush=True)
    print('transport initial configurations, endpoint decisions, time layers, parity counts:',transport_checks(),flush=True)
    print('one-bit reachability checks:',sync_checks(),flush=True)
    print('all assertions passed')
