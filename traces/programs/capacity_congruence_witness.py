#!/usr/bin/env python3
"""Exact tests of two-band closure, subset-bound collisions and congruence holes.
Only selected prime events are used, not all intervening events.
Standard library, no floating-point arithmetic.
"""
from itertools import product
from collections import deque
from math import prod,isqrt


def step(S,N,E,D=None,r=None):
    out=set()
    for a in S:
        ranges=[range(a[i],N[i]+1) if i in E else (a[i],) for i in range(len(N))]
        for b in product(*ranges):
            if D is None or sum(b[i] for i in D)==r:out.add(b)
    return frozenset(out)


def bounds(S):
    d=len(next(iter(S)))
    return tuple((min(sum(a[i] for i in range(d) if m>>i&1) for a in S),
                  max(sum(a[i] for i in range(d) if m>>i&1) for a in S))
                 for m in range(1,1<<d))


def polygon(N,b):
    (lx,ux),(ly,uy),(ls,us)=b
    return frozenset((x,y) for x in range(N[0]+1) for y in range(N[1]+1)
                     if lx<=x<=ux and ly<=y<=uy and ls<=x+y<=us)


def polygon_update(N,b,E,D=None,r=None):
    (lx,ux),(ly,uy),(ls,us)=b
    if E=={0}:
        ly,uy=max(ly,ls-ux),min(uy,us-lx)
        ux,us=N[0],sum(N)
    elif E=={1}:
        lx,ux=max(lx,ls-uy),min(ux,us-ly)
        uy,us=N[1],sum(N)
    elif E=={0,1}:
        lx,ly=max(lx,ls-uy),max(ly,ls-ux)
        ux,uy,us=N[0],N[1],sum(N)
    if D=={0}:lx,ux=max(lx,r),min(ux,r)
    elif D=={1}:ly,uy=max(ly,r),min(uy,r)
    elif D=={0,1}:ls,us=max(ls,r),min(us,r)
    return ((lx,ux),(ly,uy),(ls,us))


def run(N,word,obs):
    S=frozenset([(0,)*len(N)])
    for E,r in zip(word,obs):S=step(S,N,E,E,r)
    return S


def isprime(n):
    if n<2:return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%p==0:return n==p
    d=n-1;k=0
    while d%2==0:d//=2;k+=1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a%n==0:continue
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(k-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True


def vp_fact(m,p):
    r=0
    while m:m//=p;r+=m
    return r


def actual_word(layers,active,K=35,J=259,Y=10**9):
    high=Y+Y//(20*J);prev=high+1;events=[]
    for j in layers:
        p=(prev-1)//j
        while not isprime(p):p-=1
        x=j*p
        assert Y<=x<=high and x<prev
        # Trial division is an independent exact prime certificate at these sizes.
        assert all(p%d for d in range(2,isqrt(p)+1))
        events.append((x,j,p));prev=x
    checks=0
    for x,j,p in events:
        for i in active:
            if j%i or j//i>K:continue
            m=x//i
            for z,k,q in events:
                assert vp_fact(m,q)==k//i-(k%i==0)+int(k%i==0 and x>=z)
                checks+=1
    return events,checks


def main():
    U={0,1};subs=[set(),{0},{1},U];checks=sets=0
    for N in product(range(5),repeat=2):
        start=frozenset([(0,0)]);todo=deque([start]);seen={start}
        while todo:
            S=todo.popleft();b=bounds(S);sets+=1
            assert polygon(N,b)==S
            for E in subs:
                for D in [None]+[D for D in subs[1:] if E<=D]:
                    rs=[None] if D is None else range(sum(N[i] for i in D)+1)
                    for r in rs:
                        T=step(S,N,E,D,r)
                        assert T==polygon(N,polygon_update(N,b,E,D,r));checks+=1
                        if T and T not in seen:seen.add(T);todo.append(T)
    print('two-band reachable sets (summed across totals)',sets,'transitions',checks)
    N=(1,1,1);word=[{0,1},{0,2},{0,1},{0}]
    A=run(N,word,[0,1,1,1]);B=run(N,word,[1,1,1,1])
    assert A==frozenset({(1,0,0),(1,0,1),(1,1,1)})
    assert B==frozenset({(1,0,0),(1,1,1)})
    assert bounds(A)==bounds(B)
    assert step(step(A,N,set(),{1},0),N,set(),{2},1)
    assert not step(step(B,N,set(),{1},0),N,set(),{2},1)
    print('three-band same-word subset-bound collision',sorted(A),sorted(B))
    count=0
    for r in range(2,6):
        for n in range(1,4):
            N=(n,)*(r+1)+(r*n,)
            pairs=[{0,i} for i in range(1,r+1)]
            word=pairs+[set(range(1,r+2))]+pairs+[set(range(r+1))]
            pre=[n]*r+[r*n];end=[(r+1)*n]
            A=run(N,word,pre+[n]*r+end)
            B=run(N,word,pre+[2*n]*r+end)
            assert A==frozenset((n,)*(r+1)+(r*j,) for j in range(n+1))
            assert B==frozenset((n,)*(r+1)+(j,) for j in range(r*n+1))
            assert bounds(A)==bounds(B)
            assert not step(A,N,set(),{r+1},1)
            assert step(B,N,set(),{r+1},1)
            count+=1
    print('congruence-family parameter pairs',count)
    total=0
    for layers,active in [([6,10,6,2,111,185,3],[2,3,5]),([6,10,105,6,10,30,259,7],[2,3,5,7])]:
        events,n=actual_word(layers,active);total+=n
        print('selected actual prime events:',events)
    print('exact Legendre identities',total)
    print('all assertions passed')

if __name__=='__main__':main()
