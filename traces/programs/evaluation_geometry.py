"""Finite checks for s-wise evaluation independence and a threshold verifier.
Binary vectors use integer XOR. No external packages.
"""
from itertools import combinations, product
from collections import Counter
from fractions import Fraction
from random import Random

POLY={1:3,2:7,3:11,4:19,5:37,6:67}
def mul(a,b,n):
    z=0
    while b:
        if b&1: z^=a
        b>>=1; a<<=1
        if a>>n: a^=POLY[n]
    return z

def span(vs):
    s={0}
    for v in vs: s|={x^v for x in s}
    return s

def ev(f,u):
    z=0
    for i,v in enumerate(f):
        if u>>i&1: z^=v
    return z

def family(h,d,s):
    n=max(h,d); mask=(1<<d)-1
    out=set()
    # Evaluate linearized polynomials on the first h field basis vectors;
    # project onto the first d coordinates when h>d.
    table=[]
    for i in range(h):
        x=1<<i; row=[]
        for j in range(s):
            row.append([mul(a,x,n)&mask for a in range(1<<n)])
            x=mul(x,x,n)
        table.append(row)
    for coeff in product(range(1<<n),repeat=s):
        f=[]
        for row in table:
            z=0
            for j,a in enumerate(coeff): z^=row[j][a]
            f.append(z)
        out.add(tuple(f))
    return out

def check_independence(h,d,s):
    fs=family(h,d,s)
    assert len(fs)==1<<(s*max(h,d))
    cnt=0
    for us in combinations(range(1,1<<h),s):
        if len(span(us))!=1<<s: continue
        hist=Counter(tuple(ev(f,u) for u in us) for f in fs)
        assert len(hist)==1<<(d*s)
        assert set(hist.values())=={len(fs)//(1<<(d*s))}
        cnt+=1
    return len(fs),cnt

def transpose(f,h,d):
    return tuple(sum(((f[i]>>j)&1)<<i for i in range(h)) for j in range(d))

def check_transpose(h,d,s,fs):
    fs=[transpose(f,h,d) for f in fs]
    cnt=0
    for us in combinations(range(1,1<<d),s):
        if len(span(us))!=1<<s: continue
        hist=Counter(tuple(ev(f,u) for u in us) for f in fs)
        assert len(hist)==1<<(h*s)
        assert set(hist.values())=={len(fs)//(1<<(h*s))}
        cnt+=1
    return cnt

# Actual two-stage comparison protocol, averaging over random orderings
# exactly by enumerating first-hit positions. For any membership set,
# conditioned on hitting a fiber with a random permutation, first-hit
# position has the order-statistic distribution below. A third comparison
# checks the uniquely reconstructed graph outside span(u,v).
from math import comb

def first_hit(K,n):
    if not n: return [(None,Fraction(1))]
    return [(j,Fraction(comb(K-j,n-1),comb(K,n))) for j in range(1,K-n+2)]

def verify_probability(W,d,fs,lookup):
    K=1<<d; total=Fraction(0)
    # Ambient coordinate encoding: low three bits in C, high bits in B.
    lifts={u:[a for a in range(K) if (u|(a<<3)) in W] for u in range(1,8)}
    for u in range(1,8):
        A=lifts[u]
        if not A: continue
        for j,pj in first_hit(K,len(A)):
            if j>=K-1:
                total+=pj/7; continue
            for v in range(1,8):
                if v==u: continue
                D=lifts[v]
                if not D:
                    total+=pj/42; continue
                w=next(w for w in range(1,8) if w not in (u,v,u^v))
                for k,pk in first_hit(K,len(D)):
                    if j+k>=K:
                        total+=pj*pk/42; continue
                    for a in A:
                        for b in D:
                            f=lookup[u,v,a,b]
                            if (w|(ev(f,w)<<3)) in W:
                                total+=pj*pk/(42*len(A)*len(D))
    return total

def protocol_checks():
    h=d=3;t=6;K=1<<d
    fs=family(h,d,2)
    lookup={}
    for f in fs:
        for u in range(1,8):
            for v in range(1,8):
                if u==v: continue
                key=(u,v,ev(f,u),ev(f,v))
                assert key not in lookup
                lookup[key]=f
    for f in fs:
        W={u|(ev(f,u)<<3) for u in range(8)}
        assert verify_probability(W,d,fs,lookup)==1
    bound=Fraction(3,7)*(1-Fraction((K-1)*(K-2),6*K*K))
    rng=Random(20261218)
    spaces=set()
    # All seven projection planes, representative internal/external faults,
    # randomized graph lifts, and general random incompatible subspaces.
    planes={tuple(sorted(span((u,v)))) for u,v in combinations(range(1,8),2)}
    for U in planes:
        u,v=U[1:3]
        for l in [1,2,4,8,16,32,63]:
            for a,b in [(0,0),(1,2),(8,16),(7,31)]:
                spaces.add(frozenset(span((u|(a<<3),v|(b<<3),l<<3))))
    for _ in range(200):
        W=span(rng.sample(range(1,1<<(h+t)),3))
        if len(W)==8 and any(x and not x&7 for x in W): spaces.add(frozenset(W))
    mx=Fraction(0)
    for W in spaces:
        e=verify_probability(W,d,fs,lookup)
        assert e<=bound,(W,e,bound)
        mx=max(mx,e)
    assert mx==bound
    return len(fs),len(spaces),mx

if __name__=='__main__':
    for h,d,s in [(2,3,2),(3,2,2),(3,3,2),(3,3,3),(4,3,2),(3,4,2),(4,4,2),(5,3,2),(3,5,2),(4,4,3)]:
        count,cases=check_independence(h,d,s)
        tc=check_transpose(h,d,s,family(h,d,s))
        print('independence',h,d,s,'maps',count,'input sets',cases,'output sets',tc,flush=True)
    print('protocol: valid, incompatible, worst error',protocol_checks())
