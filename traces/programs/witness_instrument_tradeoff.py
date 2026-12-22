#!/usr/bin/env python3
"""Finite witnesses for reversible linear instrument preparation.
Standard library only. Run: python witness_instrument_tradeoff.py
BFS works on actual row spaces under elementary witness changes; constructive
checks exercise actual witness-row updates in reverse of the coefficient plan.
"""
from collections import deque
from itertools import combinations, product


def rref(rows, p, n):
    a = [list(row) for row in rows]
    k = 0
    for j in range(n):
        pivot = next((i for i in range(k, len(a)) if a[i][j] % p), None)
        if pivot is None:
            continue
        a[k], a[pivot] = a[pivot], a[k]
        q = pow(a[k][j] % p, -1, p)
        a[k] = [q*x % p for x in a[k]]
        for i in range(len(a)):
            if i != k and a[i][j]:
                q = a[i][j]
                a[i] = [(x-q*y) % p for x,y in zip(a[i], a[k])]
        k += 1
        if k == len(a):
            break
    return tuple(tuple(row) for row in a[:k])


def norm(v,p):
    u = next((x for x in v if x), 0)
    if not u:
        return None
    q = pow(u,-1,p)
    return tuple(x*q % p for x in v)


def features(R,p):
    cols = [norm(v,p) for v in zip(*R)]
    return sum(v is not None for v in cols), frozenset(v for v in cols if v is not None)


def equality_possible(dirs,t,m,p):
    if m >= len(dirs):
        return True
    for start in combinations(sorted(dirs), m):
        if len(rref(start,p,t)) != t:
            continue
        seen = set(start)
        while True:
            old = tuple(seen)
            for u,v in combinations(old,2):
                for a in range(1,p):
                    z = norm(tuple((x+a*y)%p for x,y in zip(u,v)),p)
                    if z in dirs:
                        seen.add(z)
            if len(seen) == len(old):
                break
        if seen == dirs:
            return True
    return False


def graph(p,n,t):
    root = tuple(tuple(int(i==j) for j in range(n)) for i in range(t))
    edges = [(i,j,a) for i in range(n) for j in range(n) if i!=j for a in range(1,p)]
    todo=deque([root]); adj={root:None}
    while todo:
        R=todo.popleft(); near=set()
        for i,j,a in edges:
            z=[list(row) for row in R]
            for row in z:
                row[j]=(row[j]+a*row[i])%p
            T=rref(z,p,n)
            if T not in adj:
                adj[T]=None; todo.append(T)
            near.add(T)
        adj[R]=near
    expected=1
    for i in range(t):
        expected*=p**(n-i)-1
    den=1
    for i in range(t): den*=p**(t-i)-1
    assert len(adj)==expected//den
    return adj


def bfs_tests():
    total=checks=sharp=0
    for p,nmax in [(2,6),(3,4),(5,3)]:
        for n in range(2,nmax+1):
            for t in range(1,n):
                adj=graph(p,n,t); total+=len(adj)
                feat={R:features(R,p) for R in adj}
                eq_cache={}
                for m in range(t,n+1):
                    dist={R:0 for R,(s,_) in feat.items() if s<=m}
                    todo=deque(dist)
                    while todo:
                        R=todo.popleft()
                        for T in adj[R]:
                            if T not in dist:
                                dist[T]=dist[R]+1; todo.append(T)
                    assert len(dist)==len(adj)
                    for R,(s,dirs) in feat.items():
                        if s<=m:
                            assert dist[R]==0
                        else:
                            lower=s-m+max(0,len(dirs)-m)
                            assert dist[R]>=lower
                            key=(dirs,m)
                            if key not in eq_cache:
                                eq_cache[key]=equality_possible(dirs,t,m,p)
                            assert (dist[R]==lower)==eq_cache[key], (p,n,t,m,R,dist[R],lower)
                            sharp+=dist[R]==lower
                        checks+=1
    print('BFS row spaces:',total,'budget-distance checks:',checks,'positive-bound equality cases:',sharp)
    return total,checks


def simplex(p,t,copies,m):
    dirs=sorted({norm(v,p) for v in product(range(p), repeat=t) if any(v)},
                key=lambda v:(sum(x!=0 for x in v),v))
    r=len(dirs)*copies
    cols=dirs*copies
    # Put the first m positions in the query population. If m is below the
    # number of projective directions, these contain a basis and are distinct.
    query=list(range(m)); current=[[0]*t for _ in range(r)]
    for j in query: current[j]=list(cols[j])
    rep={cols[j]:j for j in query}; ops=[]
    def add(i,j,a):
        assert i!=j and a%p
        current[j]=[(x+a*y)%p for x,y in zip(current[j],current[i])]
        ops.append((i,j,a))
    for j in range(m,r):
        v=cols[j]
        if v in rep:
            add(rep[v],j,1)
        else:
            k=max(i for i,x in enumerate(v) if x)
            u=list(v); u[k]=0; u=tuple(u)
            axis=tuple(int(i==k) for i in range(t))
            assert u in rep and axis in rep
            add(rep[u],j,1); add(rep[axis],j,v[k])
        rep[v]=j
    assert tuple(map(tuple,current))==tuple(cols)
    assert len(ops)==r-m+max(0,len(dirs)-m)
    # Independently execute the actual witness changes on the identity basis.
    W=[[int(i==j) for j in range(r)] for i in range(r)]
    for i,j,a in reversed(ops):
        W[i]=[(x+a*y)%p for x,y in zip(W[i],W[j])]
    # Required rows must be recovered using precisely the chosen query rows.
    for k in range(t):
        row=[sum(cols[j][k]*W[j][i] for j in query)%p for i in range(r)]
        assert row==[v[k] for v in cols]
    return len(ops)


def simplex_tests():
    cases=ops=0
    for p,maxt in [(2,5),(3,3),(5,3)]:
        for t in range(1,maxt+1):
            P=(p**t-1)//(p-1)
            for copies in (1,2,3):
                for m in range(t,P*copies+1):
                    ops+=simplex(p,t,copies,m); cases+=1
    print('Simplex preparation configurations:',cases,'actual witness modifications:',ops)
    return cases,ops


if __name__=='__main__':
    bfs_tests(); simplex_tests()
    print('All assertions passed.')
