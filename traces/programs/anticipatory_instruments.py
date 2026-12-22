"""Verify block preparation over prime fields and small offline request DP.
No nonstandard dependencies. Run: python anticipatory_instruments.py
"""
from itertools import product
from collections import deque
from random import Random
from math import log

def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]

def rank(A,p):
    A=[list(row) for row in A]; r=0
    if not A:return 0
    for j in range(len(A[0])):
        i=next((i for i in range(r,len(A)) if A[i][j]),None)
        if i is None:continue
        A[r],A[i]=A[i],A[r]
        v=pow(A[r][j],-1,p); A[r]=[(x*v)%p for x in A[r]]
        for i in range(r+1,len(A)):
            v=A[i][j]
            if v:A[i]=[(x-v*y)%p for x,y in zip(A[i],A[r])]
        r+=1
        if r==len(A):break
    return r

def prepare(A,p,b):
    """Reduce determinant-one A to identity by additions, then reverse."""
    n=len(A); A=[row[:] for row in A]; ops=[]
    def add(i,j,a):
        a%=p
        if a:
            assert i!=j
            A[i]=[(x+a*y)%p for x,y in zip(A[i],A[j])]
            ops.append((i,j,a))
    def swap(i,j):
        if i!=j:
            add(i,j,1);add(j,i,-1);add(i,j,1)
    blocks=[(l,min(n,l+b)) for l in range(0,n,b)]
    for l,h in blocks:
        # Select independent patterns, using signed swaps.
        for j in range(l,h):
            i=next(i for i in range(j,n) if rank([row[l:h] for row in A[l:j]]+[A[i][l:h]],p)>j-l)
            swap(j,i)
        # Reduce pivot block to diagonal by ordinary elimination.
        for j in range(l,h):
            i=next(i for i in range(j,h) if A[i][j]);swap(j,i)
            for i in range(l,h):
                if i!=j:add(i,j,-A[i][j]*pow(A[j][j],-1,p))
        seen={}
        for i in range(h,n):
            pat=tuple(A[i][l:h])
            if not any(pat):continue
            if pat in seen:add(i,seen[pat],-1)
            else:seen[pat]=i
        for i in seen.values():
            for j in range(l,h):add(i,j,-A[i][j]*pow(A[j][j],-1,p))
    assert all(A[i][j]==0 for i in range(n) for j in range(i))
    for l,h in reversed(blocks):
        for j in range(h-1,l-1,-1):
            for i in range(l,j):add(i,j,-A[i][j]*pow(A[j][j],-1,p))
        seen={}
        for i in range(l-1,-1,-1):
            pat=tuple(A[i][l:h])
            if not any(pat):continue
            if pat in seen:add(i,seen[pat],-1)
            else:seen[pat]=i
        for i in seen.values():
            for j in range(l,h):add(i,j,-A[i][j]*pow(A[j][j],-1,p))
    assert all(A[i][j]==0 for i in range(n) for j in range(n) if i!=j)
    # diag(u,u^-1) = signed swap with parameter u times inverse signed swap.
    for i in range(n-1):
        j=n-1;u=pow(A[i][i],-1,p)
        if u!=1:
            # operations are left multiplications, so apply rightmost first
            add(i,j,-1);add(j,i,1);add(i,j,-1)
            add(i,j,u);add(j,i,-pow(u,-1,p));add(i,j,u)
    assert A==eye(n)
    return [(i,j,-a%p) for i,j,a in reversed(ops)]

def exercise(n,p,ops):
    A=eye(n)
    for i,j,a in ops:A[i]=[(x+a*y)%p for x,y in zip(A[i],A[j])]
    return A

def canon(v,p):
    a=pow(next(x for x in v if x),-1,p)
    return tuple(x*a%p for x in v)

def exact_offline(p,t,seq):
    # All ordered determinant-one bases, then shortest-path service DP.
    root=tuple(map(tuple,eye(t))); bases=[root]; ids={root:0}; adj=[]
    for B in bases:
        nbr=[]
        for i in range(t):
            for j in range(t):
                if i==j:continue
                for a in range(1,p):
                    C=list(B);C[i]=tuple((x+a*y)%p for x,y in zip(B[i],B[j]));C=tuple(C)
                    if C not in ids:ids[C]=len(bases);bases.append(C)
                    nbr.append(ids[C])
        adj.append(nbr)
    direct=[set(canon(v,p) for v in B) for B in bases]
    # Dijkstra via heap, multi-source each request.
    from heapq import heapify,heappop,heappush
    inf=10**9; dist=[inf]*len(bases);dist[0]=0
    online=0; B=root
    for req in seq:
        # shortest distance from every previously feasible state
        heap=[(d,i) for i,d in enumerate(dist) if d<inf];heapify(heap)
        while heap:
            d,i=heappop(heap)
            if d!=dist[i]:continue
            for j in adj[i]:
                if d+1<dist[j]:dist[j]=d+1;heappush(heap,(d+1,j))
        dist=[d if req in ds else inf for d,ds in zip(dist,direct)]
        # Greedy minimum-distance service, tie by basis enumeration order
        start=ids[B];q=deque([(start,0)]);seen={start}
        while q:
            i,d=q.popleft()
            if req in direct[i]:B=bases[i];online+=d;break
            for j in adj[i]:
                if j not in seen:seen.add(j);q.append((j,d+1))
    return min(dist),online,len(bases)

def main():
    rng=Random(20261219);cases=steps=0
    for p in (2,3,5,7):
        for n in (2,3,4,7,12,24,48):
            for b in sorted({1,2,max(1,int(log(n,p)/2)),min(n,4)}):
                for rep in range(4):
                    ops=[]
                    for _ in range(5*n*n):
                        i,j=rng.sample(range(n),2);ops.append((i,j,rng.randrange(1,p)))
                    A=exercise(n,p,ops);w=prepare(A,p,b)
                    assert exercise(n,p,w)==A
                    cases+=1;steps+=len(w)
    print('block cases',cases,'operations',steps)
    for p,t in ((2,3),(2,4),(3,2)):
        lines=sorted({canon(v,p) for v in product(range(p),repeat=t) if any(v)})
        for _ in range(3):
            seq=[rng.choice(lines) for _ in range(12)]
            opt,greedy,num=exact_offline(p,t,seq)
            assert opt<=greedy
            print('DP',p,t,'bases',num,'offline',opt,'greedy',greedy,'requests',seq)
if __name__=='__main__':main()
