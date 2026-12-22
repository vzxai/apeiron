"""Exact finite checks of independent execution and retained editability.
Matrices are tuples of binary column vectors. No third-party dependencies.
"""
from itertools import product
from collections import Counter
from math import prod

def apply(A, x):
    y = 0
    while x:
        b = x & -x
        y ^= A[b.bit_length()-1]
        x ^= b
    return y

def mul(A,B):
    return tuple(apply(A,x) for x in B)

def identity(m):
    return tuple(1<<i for i in range(m))

def group(m):
    def extend(cols, span):
        if len(cols)==m:
            yield tuple(cols)
            return
        for x in range(1,1<<m):
            if x not in span:
                yield from extend(cols+[x], span | {x^y for y in span})
    return list(extend([], {0}))

def inv(A):
    m=len(A)
    pre={apply(A,x):x for x in range(1<<m)}
    return tuple(pre[1<<i] for i in range(m))

def conj(T,A,Ti):
    return mul(mul(Ti,A),T)

def check(m):
    G=group(m); I=identity(m)
    expected=prod((1<<m)-(1<<i) for i in range(m))
    assert len(G)==expected
    # A rank-one transvection, regular unipotent U, and reversal J.
    A=list(I); A[1]^=1; A=tuple(A)
    U=tuple(x ^ (x>>1) for x in I)
    J=I[::-1]
    families=[(),(A,),(U,),(U,J)]
    results=[]
    for edits in families:
        centralizer=[D for D in G if all(mul(D,E)==mul(E,D) for E in edits)]
        signatures=Counter(tuple(conj(T,E,inv(T)) for E in edits) for T in G)
        assert len(signatures)*len(centralizer)==len(G)
        assert set(signatures.values())=={len(centralizer)}
        results.append((len(centralizer),len(signatures)))
    assert results[1][1]==((1<<m)-1)*((1<<(m-1))-1)
    assert results[2][0]==1<<(m-1)
    assert results[3]==(1,len(G))
    # Independently compare actual edited composite responses, for every pair
    # of inherited instruments, with the computed conjugacy signature.
    pairs=0
    if m<=3:
        classes=Counter()
        for T,S in product(G, repeat=2):
            R=mul(S,T)
            edited=mul(mul(S,A),T)
            assert edited==mul(R,conj(T,A,inv(T)))
            classes[(R,edited)]+=1
            pairs+=1
        assert len(classes)==len(G)*results[1][1]
        assert set(classes.values())=={results[1][0]}
    print(f'm={m}, |GL|={len(G)}, (centralizer size, edit signatures)={results}, complete factor pairs={pairs}')
    return len(G),pairs

if __name__=='__main__':
    totals=[check(m) for m in (2,3,4)]
    print('Total group elements:',sum(x for x,y in totals))
    print('Total complete factor pairs:',sum(y for x,y in totals))
