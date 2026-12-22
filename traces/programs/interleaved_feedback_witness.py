"""Exact four-dimensional counterexample; standard-library only.
Columns are four-bit integers, low two bits active. No physical labels.
"""
from itertools import combinations, permutations
from functools import lru_cache
from collections import Counter

K=tuple(sorted([(1,4,10,13),(1,5,8,10),(1,5,10,12),(1,8,10,13),(4,5,10,13),(5,10,12,13)]))
X=frozenset([(1,4,7,10),(1,10,12,15),(4,5,7,10),(5,8,10,11),(8,10,11,13),(10,12,13,15)])
Y=frozenset([(1,7,8,10),(1,8,10,15),(4,10,11,13),(4,10,13,15),(5,7,10,12),(5,10,11,12)])
I=(1,2,4,8)

def xor_col(A,b):
    x=0
    for i in range(4):
        if b>>i&1:x^=A[i]
    return x

def mul(A,B):return tuple(xor_col(A,b) for b in B)
def inv(A):return tuple(next(i for i in range(16) if xor_col(A,i)==1<<j) for j in range(4))
def profile(c):return tuple(sorted(x&3 for x in c))
def aligned(c):return [p for p in permutations(c) if tuple(v&3 for v in p)==(0,1,1,2)]
def group_order(cs):
    L=[p for c in cs for p in aligned(c)]
    bi=inv(L[0]);gs=[mul(bi,b) for b in L]
    H={I};todo=[I]
    while todo:
        a=todo.pop()
        for g in gs:
            z=mul(a,g)
            if z not in H:H.add(z);todo.append(z)
    return len(H)

@lru_cache(None)
def succ(c,a):
    out=set()
    for i,x in enumerate(c):
        for j,y in enumerate(c):
            if i!=j and (x&3,y&3)==a:
                d=list(c);d[j]^=x;out.add(tuple(sorted(d)))
    return frozenset(out)

def actions(K):
    c=next(iter(K));p=profile(c)
    assert all(profile(d)==p for d in K)
    return sorted(set((a,b) for i,a in enumerate(p) for j,b in enumerate(p) if i!=j))

def image(K,a):return frozenset().union(*(succ(c,a) for c in K))

def sync(K,path):
    for a in path:K=image(K,a)
    return K

# Enumerate maximal synchronizable sets of a fixed finite fiber, through
# backwards universal preimages. Only small work bounds are used below.
def maximal(S):
    ans=[]
    for x in sorted(set(S),key=len,reverse=True):
        if x and not any(x<=y for y in ans):ans.append(x)
    return ans

@lru_cache(None)
def pure(K,w):
    ans=[frozenset([c]) for c in K]
    if w:
        for a in actions(K):
            L=image(K,a)
            for T in pure(L,w-1):
                ans.append(frozenset(c for c in K if succ(c,a)<=T))
    return tuple(maximal(ans))

def cover2(K,w):
    P=pure(K,w)
    return any(A|B==K for A in P for B in P)

def feasible1(K,w):
    if cover2(K,w):return True
    return w>0 and any(feasible1(image(K,a),w-1) for a in actions(K))

if __name__=='__main__':
    for c in K:
        assert len({xor_col(c,i) for i in range(16)})==16
        assert profile(c)==(0,1,1,2)
    K=frozenset(K)
    assert image(K,(2,1))==X|Y and not X&Y
    assert all(len(succ(c,(2,1))&X)==len(succ(c,(2,1))&Y)==1 for c in K)
    assert sync(X,[(1,0),(2,3)])==frozenset([(1,5,10,13)])
    assert sync(Y,[(3,0),(2,1)])==frozenset([(7,10,11,15)])
    g=Counter(group_order(cs) for cs in combinations(sorted(K),3))
    assert g=={12:2,24:18}
    # Max terminal active permutation group is 6. Every triple is impossible.
    # Independent exact bounded search for a one-bit protocol, all prefixes.
    for w in range(3):
        f=feasible1(K,w);print('one-bit feasibility, work',w,':',f);assert not f
    assert feasible1(K,3)
    print('one-bit feasibility, work 3: True')
    print('triple ambiguity group orders:',dict(sorted(g.items())))
    print('each initial state reaches both feedback classes: verified')
    print('class X path:',len(X),len(image(X,(1,0))),len(sync(X,[(1,0),(2,3)])))
    print('class Y path:',len(Y),len(image(Y,(3,0))),len(sync(Y,[(3,0),(2,1)])))
    print('pure preimage cache:',pure.cache_info())
    print('all assertions passed')
