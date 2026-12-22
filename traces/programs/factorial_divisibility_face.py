from bisect import bisect_right
from fractions import Fraction
from itertools import product
from math import isqrt, gcd, lcm


def primes(n):
    a = bytearray(b'\x01')*(n+1)
    a[:2] = b'\x00\x00'
    for p in range(2,isqrt(n)+1):
        if a[p]: a[p*p:n+1:p] = b'\x00'*((n-p*p)//p+1)
    return [i for i,x in enumerate(a) if x]


def mobius(n):
    mu=[0]*(n+1); mu[1]=1
    for k in range(1,n+1):
        for j in range(2*k,n+1,k): mu[j]-=mu[k]
    return mu


def check(Q,D,ps):
    a=Q; A=(D+1)*Q; m=D*Q+Q//2
    P=ps[bisect_right(ps,a-1):bisect_right(ps,A)]
    assert P[0]**2>A
    def pred(x):
        i=bisect_right(P,x)
        return P[i-1] if i else None
    target=[pred(m//k) for k in range(1,D+1)]
    assert len(set(target))==D and None not in target
    ix={p:k for k,p in enumerate(target,1)}
    def col(x):
        return [pred(x//l) for l in range(1,x//P[0]+1)]
    def ray(k): return tuple(range(k,D+1,k))
    events=sorted({k*p for p in P for k in range(1,A//p+1)})
    costs={}; count=0; sep_checks=0
    pairs=[(i,j,gcd(i,j),lcm(i,j)) for i in range(2,D+1) for j in range(i+1,D+1) if lcm(i,j)<=D and j%i]
    for x in events:
        h=col(x)
        outside=sum(p not in ix for p in h)
        H={ix[p] for p in h if p in ix}
        for i,j,g,l in pairs:
            assert (i in H)+(j in H)<=(g in H)+(l in H)+outside
            sep_checks+=1
        if outside: continue
        k=ix[h[0]]
        assert tuple(ix[p] for p in h)==ray(k), (Q,D,x,h,target)
        costs.setdefault(k,x)
        count+=1
    for k in range(1,D+1):
        assert tuple(ix[p] for p in col(m//k))==ray(k)
        assert costs[k]==max(l*target[k*l-1] for l in range(1,D//k+1))
    mu=mobius(D)
    checks=0
    for z in product(range(3),repeat=min(D,6)):
        z=(0,)+z+(0,)*(D-len(z))
        b=[0]+[sum(z[k] for k in range(1,j+1) if j%k==0) for j in range(1,D+1)]
        inv=[0]+[sum(mu[j//k]*b[k] for k in range(1,j+1) if j%k==0) for j in range(1,D+1)]
        assert tuple(inv)==z
        checks+=1
    w=[-mu[k]*Fraction(costs[k],costs[1]) for k in range(2,D+1)]
    factor=1+sum(max(0,-x) for x in w)+max(0,sum(w)-1)
    return len(events),count,checks,costs[1],factor,sep_checks

if __name__=='__main__':
    ps=primes(160000)
    total=[0,0,0,0]
    for Q in (1000,10000):
        for D in range(2,16):
            a,b,c,cost,f,sep=check(Q,D,ps)
            for i,x in enumerate((a,b,c,sep)): total[i]+=x
            if D in (2,3,4,5,6,10,15): print(Q,D,a,b,cost,str(f),float(f))
    print('TOTAL events, on-face events, inverse tests, separation inequalities:',total)
