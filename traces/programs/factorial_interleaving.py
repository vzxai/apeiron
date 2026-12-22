"""Exact finite checks of the factorial feedback separation (binary square model).
Run: python factorial_interleaving.py
Columns are encoded as integers in terminal coordinates. The active map sends
all n moving coordinates to bit 0, n-1 anchor coordinates to separate bits,
and the extra tag to bit n.
"""
from itertools import permutations
from math import factorial
from collections import Counter
import random


def active(x,n):
    return ((x & ((1<<n)-1)).bit_count() & 1) | ((x>>n)<<1)


def rank(cols):
    piv={}
    for x in cols:
        while x:
            j=x.bit_length()-1
            if j in piv: x^=piv[j]
            else: piv[j]=x; break
    return len(piv)


def initial(p):
    n=len(p)
    cols=[1<<p[0]]
    for j in range(1,n):
        f=1<<(n+j-1)
        cols.extend((f,f^(1<<p[0])^(1<<p[j])))
    cols.append(1<<(2*n-1))
    return tuple(sorted(cols))


def standardized(p,j):
    n=len(p)
    cols=[1<<p[0]]
    for i in range(1,n):
        f=1<<(n+i-1)
        cols.extend((f, f^(1<<p[i]) if i<=j else f^(1<<p[0])^(1<<p[i])))
    cols.append(1<<(2*n-1))
    return tuple(sorted(cols))


def succ(B,a,c,n):
    result=set()
    for i,x in enumerate(B):
        if active(x,n)!=a: continue
        for j,y in enumerate(B):
            if i==j or active(y,n)!=c: continue
            C=list(B); C[j]^=x
            assert rank(C)==2*n
            result.add(tuple(sorted(C)))
    assert result
    return result


def one(B,a,c,n):
    out=succ(B,a,c,n)
    assert len(out)==1
    return next(iter(out))


def correction(B,j,n):
    a=1; b=1<<j; c=1<<n
    # Receiver pattern for the second member changes through the word.
    word=[(c,b^a),(b^a^c,b),(a^c,b^a^c),
          (b,a^c),(a,b),(a,b^a^c),(c,b^c)]
    for donor,recv in word:
        B=one(B,donor,recv,n)
    return B


def feedback(B,j,n):
    b=1<<j; f=1<<(n+j-1)
    u=[x for x in B if active(x,n)==b]
    assert len(u)==1
    return int(u[0]!=f)


def merge(B,n):
    for j in range(1,n):
        b=1<<j
        B=one(B,b,b^1,n)
    assert B==tuple(1<<i for i in range(2*n))
    return B


def transvection(v,j,n):
    # covector extracts the anchor f_j coefficient
    cols=[1<<i for i in range(2*n)]
    cols[n+j-1]^=v
    return cols


def apply(A,x):
    z=0
    while x:
        bit=x&-x; z^=A[bit.bit_length()-1]; x^=bit
    return z


def mul(A,B): return [apply(A,x) for x in B]


def diff_rank(A): return rank(x^(1<<i) for i,x in enumerate(A))


def certificate(p):
    n=len(p)
    j=next(j for j in range(1,n) if ((1<<p[0])^(1<<p[j])) != (1^(1<<j)))
    T=transvection(1^(1<<j),j,n)
    Q=transvection((1<<p[0])^(1<<p[j]),j,n)
    assert T!=Q and mul(T,Q)==mul(Q,T)
    assert diff_rank(T)==diff_rank(Q)==diff_rank(mul(T,Q))==1


def full_protocol(n,counts):
    ps=list(permutations(range(n)))
    K={initial(p) for p in ps}
    assert len(K)==factorial(n)
    assert all(rank(B)==2*n for B in K)
    assert all(Counter(active(x,n) for x in B)==Counter([1,1<<n]+[1<<j for j in range(1,n) for _ in range(2)]) for B in K)
    counts['initial instruments']+=len(K)
    for p in ps[1:]: certificate(p); counts['relative permutation certificates']+=1
    # Independent verification of each local split for every initial permutation.
    for p in ps:
        B=initial(p)
        for j in range(1,n):
            out=succ(B,1,1<<j,n); assert len(out)==2
            assert {feedback(C,j,n) for C in out}=={0,1}
            for C in out:
                if feedback(C,j,n): C=correction(C,j,n)
                assert C==standardized(p,j)
                counts['local hidden outcomes checked']+=1
            B=standardized(p,j)
        merge(B,n); counts['terminal basis checks']+=1
    # Entire uncertainty-set protocol, all feedback transcripts, for small n.
    if n<=5:
        branches=[K]
        for j in range(1,n):
            nxt=[]
            for states in branches:
                classes=[set(),set()]
                for B in states:
                    for C in succ(B,1,1<<j,n): classes[feedback(C,j,n)].add(C)
                assert all(len(U)==len(K) for U in classes)
                for b,U in enumerate(classes):
                    V={correction(C,j,n) for C in U} if b else U
                    assert V=={standardized(p,j) for p in ps}
                    nxt.append(V)
            branches=nxt
        for states in branches:
            assert {merge(B,n) for B in states}=={tuple(1<<i for i in range(2*n))}
            counts['complete feedback transcripts']+=1


def main():
    counts=Counter()
    for n in range(3,7): full_protocol(n,counts)
    rng=random.Random(42)
    for n in (8,12,20,32):
        for _ in range(12):
            p=list(range(n)); rng.shuffle(p)
            if p!=list(range(n)): certificate(p); counts['large relative certificates']+=1
            B=initial(p)
            for j in range(1,n):
                out=succ(B,1,1<<j,n)
                for C in out:
                    if feedback(C,j,n): C=correction(C,j,n)
                    assert C==standardized(p,j)
                    counts['large local hidden outcomes']+=1
                B=standardized(p,j)
            merge(B,n); counts['large terminal checks']+=1
    for k,v in counts.items(): print(f'{k}: {v}')
    print('all assertions passed')

if __name__=='__main__': main()
