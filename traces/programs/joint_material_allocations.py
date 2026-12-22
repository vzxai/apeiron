"""Exact checks for simultaneous material-allocation identities.
Standard library only. The mixed-volume checks use two-dimensional
Minkowski sums; factorial checks verify run grouping and affine ranks,
not full high-dimensional volume inequalities.
"""
from fractions import Fraction as F
from itertools import product
from bisect import bisect_right
from math import factorial, isqrt
from random import Random


def cross(o, a, b):
    return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])


def hull(points):
    p = sorted(set(points))
    if len(p) <= 1:
        return p
    lo, hi = [], []
    for q in p:
        while len(lo) >= 2 and cross(lo[-2], lo[-1], q) <= 0:
            lo.pop()
        lo.append(q)
    for q in reversed(p):
        while len(hi) >= 2 and cross(hi[-2], hi[-1], q) <= 0:
            hi.pop()
        hi.append(q)
    return lo[:-1]+hi[:-1]


def area(p):
    return abs(sum(a[0]*b[1]-a[1]*b[0] for a,b in zip(p,p[1:]+p[:1])))/F(2)


def scale(p, t):
    return [(t*x,t*y) for x,y in p]


def add(p, q):
    return hull([(x+u,y+v) for x,y in p for u,v in q])


def mix(p, q):
    return (area(add(p,q))-area(p)-area(q))/2


def exact_planar_checks():
    rng=Random(7619)
    total=0
    for P in [hull([(F(0),F(0)),(F(1),F(0)),(F(0),F(1))]),
              hull([(F(0),F(0)),(F(2),F(0)),(F(3),F(1)),(F(1),F(3)),(F(0),F(2))])]:
        V=area(P)
        for _ in range(60):
            def sample():
                weights=[rng.randrange(1,8) for _ in P]
                return tuple(sum(w*v[i] for w,v in zip(weights,P))/sum(weights) for i in range(2))
            Q1=hull([sample() for _ in range(rng.randrange(1,6))])
            Q2=hull([sample() for _ in range(rng.randrange(1,6))])
            coeff={(0,0):F(1),(1,0):mix(P,Q1)/V,(0,1):mix(P,Q2)/V,
                   (2,0):area(Q1)/V,(0,2):area(Q2)/V,(1,1):mix(Q1,Q2)/V}
            assert all(0<=c<=1 for c in coeff.values())
            for a,b in [(F(0),F(0)),(F(1,3),F(2,5)),(F(3),F(5,2)),(F(4,7),F(11,3))]:
                group=add(scale(Q1,a),scale(Q2,b))
                vals=[area(add(scale(P,t),group)) for t in (0,1,2)]
                c2=(vals[2]-2*vals[1]+vals[0])/2
                c1=vals[1]-vals[0]-c2
                c0=vals[0]
                laplace=(c0+c1+2*c2)/(2*V)
                predicted=sum(c*a**i*b**j/(factorial(i)*factorial(j)) for (i,j),c in coeff.items())
                assert laplace==predicted
                total+=1
    # Same-facet groups on the standard triangle: all degree-two terms vanish.
    P=hull([(F(0),F(0)),(F(1),F(0)),(F(0),F(1))]); Q=hull([(F(1),F(0)),(F(0),F(1))])
    assert mix(P,Q)==area(P) and area(Q)==0 and mix(Q,Q)==0
    return total


def primes(n):
    a=bytearray(b'\x01')*(n+1);a[:2]=b'\x00\x00'
    for i in range(2,isqrt(n)+1):
        if a[i]:a[i*i:n+1:i]=b'\x00'*(((n-i*i)//i)+1)
    return [i for i in range(2,n+1) if a[i]]


def rank_sparse(rows):
    basis={}
    for row in rows:
        x={i:F(v) for i,v in row.items() if v}
        while x:
            p=min(x)
            if p not in basis:
                a=x[p];basis[p]={i:v/a for i,v in x.items()};break
            a=x[p]
            for i,v in basis[p].items():
                x[i]=x.get(i,F(0))-a*v
                if not x[i]:del x[i]
    return len(basis)


def factorial_groups(Q,A,patterns):
    ps=[p for p in primes(A) if p>=Q];n=len(ps);D=A//ps[0]
    ms=sorted({k*p for p in ps for k in range(1,A//p+1)})
    cols=[]
    for m in ms:
        h={}
        for k in range(1,m//ps[0]+1):
            i=bisect_right(ps,m//k)-1
            h[i]=h.get(i,0)+1
        cols.append(h)
    rng=Random(Q+A);cases=0;checks=0;maxgroups=0;maxdim=0;maxratio=0
    for s in (1,2,4,8):
        for _ in range(patterns):
            I=set(rng.sample(range(n),s));runs=[];last=None
            for m,h in zip(ms,cols):
                signature=tuple((i,h[i]) for i in sorted(I & h.keys()))
                if signature!=last:
                    runs.append((signature,[]));last=signature
                runs[-1][1].append((m,h))
            assert len(runs)<=2*D*s+1
            k=0;dimensions=[]
            for signature,entries in runs:
                if not signature:continue
                k+=1
                # Rank of (projected unscaled integer column, material size)
                # equals affine dimension of normalized projected vertices + 1.
                rows=[]
                for m,h in entries:
                    assert tuple((i,h[i]) for i in sorted(I & h.keys()))==signature
                    row={i:v for i,v in h.items() if i not in I};row[n]=m
                    rows.append(row);checks+=1
                dim=rank_sparse(rows)-1
                assert 0<=dim<=len(entries)-1
                dimensions.append(dim)
            assert k<=2*D*s+1
            maxgroups=max(maxgroups,k);maxdim=max(maxdim,max(dimensions,default=0))
            maxratio=max(maxratio,F(k,s));cases+=1
    return n,len(ms),D,cases,checks,maxgroups,maxdim,maxratio

if __name__=='__main__':
    print('Exact planar Laplace/mixed-volume comparisons:',exact_planar_checks())
    for Q,A in [(100,650),(1000,6500),(10000,65000)]:
        print('Factorial range',Q,A, factorial_groups(Q,A,20))
    print('All assertions passed.')
