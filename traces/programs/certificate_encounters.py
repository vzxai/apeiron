"""Finite checks of certificate gluing for binary row-state systems.
No external dependencies; no source/runtime modifications.
"""
from itertools import product
from random import Random

def mul(x, rows):
    y=0
    while x:
        bit=x & -x
        y ^= rows[bit.bit_length()-1]
        x ^= bit
    return y

def span(rows):
    S={0}
    for x in rows:
        if x not in S:
            S |= {y ^ x for y in S}
    return S

def basis(S):
    B=[]; W={0}
    for x in sorted(S):
        if x not in W:
            B.append(x); W |= {y ^ x for y in W}
    return B

def close(S, maps):
    S=set(S)
    while True:
        T=span(list(S)+[mul(x,M) for M in maps for x in basis(S)])
        if T==S: return S
        S=T

def direct(q,A,B):
    # independent enumeration of reachable individual states
    reach={q}; frontier=[q]
    while frontier:
        x=frontier.pop()
        for M in A+B:
            y=mul(x,M)
            if y not in reach:
                reach.add(y); frontier.append(y)
    return span(reach)

def glue(q,A,B):
    U=close(span([q]),A); V=close(span([q]),B)
    S=span(list(U)+list(V))
    d=len(basis(S)); rounds=0
    while True:
        T=span(list(close(S,A))+list(close(S,B)))
        if T==S: return U,V,S,d,rounds
        rounds+=1; S=T

def annih(S,o):
    return all((x&o).bit_count()%2==0 for x in S)

def check(q,A,B,n,counts):
    U,V,S,d,rounds=glue(q,A,B)
    assert S==direct(q,A,B)
    assert rounds <= n-d
    counts[0]+=1
    counts[1]+=rounds
    for o in range(1,1<<n):
        if annih(U,o) and annih(V,o):
            counts[2]+=1
            if not annih(S,o): counts[3]+=1
            else: counts[4]+=1

def main():
    counts=[0]*5
    n=2
    mats=list(product(range(1<<n),repeat=n))
    for A,B in product(mats,repeat=2):
        for q in range(1,1<<n):
            check(q,[A],[B],n,counts)
    print("exhaustive dimension 2:",counts)
    rng=Random(20261219)
    counts=[0]*5
    for n in (3,4,5,6):
        for _ in range(250):
            A=[tuple(rng.randrange(1<<n) for _ in range(n))]
            B=[tuple(rng.randrange(1<<n) for _ in range(n))]
            check(rng.randrange(1,1<<n),A,B,n,counts)
    print("sampled dimensions 3-6:",counts)
    cases=0
    for n in range(3,13):
        for d in range(2,n):
            A=[0]*n; B=[0]*n
            for i in range(n-1):
                # initial d-1 steps are a, then alternating b,a,...
                M=A if i<d-1 or (i-(d-1))%2==1 else B
                M[i]=1<<(i+1)
            U,V,S,dd,rounds=glue(1,[tuple(A)],[tuple(B)])
            assert dd==d and rounds==n-d
            assert annih(U,1<<(n-1)) and annih(V,1<<(n-1))
            assert not annih(S,1<<(n-1))
            cases+=1
    print("sharp alternating-chain cases:",cases)
if __name__=="__main__": main()
