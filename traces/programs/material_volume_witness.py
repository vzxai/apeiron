from fractions import Fraction as F
from random import Random
from math import isqrt
from decimal import Decimal, localcontext


def primes(n):
    return [p for p in range(2,n+1) if all(p%d for d in range(2,isqrt(p)+1))]


def legendre(m,p):
    s=0
    while m:
        m//=p
        s+=m
    return s


def signed(m, ps):
    v=[legendre(m,p) for p in ps]
    b=[0]*len(ps)
    for i in range(len(ps)-1,-1,-1):
        b[i]=v[i]
        for k in range(i):
            v[k]-=b[i]*legendre(ps[i],ps[k])
    return tuple(b)


def floor(x):
    return x.numerator//x.denominator


def matvec(cols, x):
    return tuple(sum(a*b for a,b in zip(row,x)) for row in zip(*cols))


def rounding_checks(cols,costs, rng, count):
    n=len(cols[0]); g=len(cols)
    assert all(tuple(int(i==j) for i in range(n)) in cols for j in range(n))
    basis=[cols.index(tuple(int(i==j) for i in range(n))) for j in range(n)]
    shift=[sum(max(0,-c[i]) for c in cols) for i in range(n)]
    norm=sum(abs(x) for c in cols for x in c)
    for _ in range(count):
        u=[F(rng.randrange(100),rng.randrange(1,19)) for _ in cols]
        x=matvec(cols,u)
        uf=list(map(floor,u)); r=matvec(cols,uf)
        k=list(map(floor,x))
        repair=[k[i]+shift[i]-r[i] for i in range(n)]
        assert min(repair)>=0 and sum(repair)<=norm
        z=uf[:]
        for i,j in enumerate(basis): z[j]+=repair[i]
        assert matvec(cols,z)==tuple(k[i]+shift[i] for i in range(n))
        assert sum(c*a for c,a in zip(costs,z))<=sum(c*a for c,a in zip(costs,u))+max(costs)*norm
    return norm


def main():
    rng=Random(32026); checks=0; neg=0
    for lo,hi in [(5,14),(11,30),(23,100),(101,310),(211,800)]:
        ps=[p for p in primes(hi) if p>=lo]
        ms=sorted({k*p for p in ps for k in range(1,hi//p+1)})
        cols=[signed(m,ps) for m in ms]
        for m,col in zip(ms,cols):
            assert all(sum(b*legendre(p,q) for b,p in zip(col,ps))==legendre(m,q) for q in ps)
        neg+=sum(any(x<0 for x in c) for c in cols)
        norm=rounding_checks(cols, [F(m,lo) for m in ms],rng,100)
        checks+=100
        print('factorial',lo,hi,'dimension',len(ps),'generators',len(ms),'column l1 sum',norm)
    for _ in range(100):
        n=rng.randrange(1,7)
        cols=[tuple(int(i==j) for i in range(n)) for j in range(n)]
        cols += [tuple(rng.randrange(-3,4) for _ in range(n)) for _ in range(rng.randrange(1,10))]
        costs=[F(rng.randrange(1,20),rng.randrange(1,10)) for _ in cols]
        rounding_checks(cols,costs,rng,20); checks+=20
    print('exact rounding comparisons',checks,'factorial columns with negative entries',neg)
    # Independent enumeration of min material for (5!,7!,10!) projected to (5,7).
    assert [signed(m,[5,7]) for m in (5,7,10)]==[(1,0),(0,1),(1,1)]
    bound=80; records={}
    for k in range(bound//10+1):
        for a in range((bound-10*k)//5+1):
            for b in range((bound-10*k-5*a)//7+1):
                x=(a+k,b+k); c=5*a+7*b+10*k
                records[x]=min(records.get(x,bound+1),c)
    assert all(c==5*a+7*b-2*min(a,b) for (a,b),c in records.items())
    expected={(a,b) for a in range(bound//5+1) for b in range(bound//7+1) if 5*a+7*b-2*min(a,b)<=bound}
    assert records.keys()==expected
    volume2=F(1,5)*F(1,10)+F(1,10)*F(1,7)
    assert volume2==F(6,175)
    print('minimum-cost records checked',len(records),'2! volume',volume2)
    with localcontext() as ctx:
        ctx.prec=60
        for v in map(Decimal,['0.1','0.03','0.01','0.003','0.001']):
            q=(-v).exp()
            z=(1-q**12)/((1-q**5)*(1-q**7)*(1-q**10))
            I=(Decimal(6)/175)/(v*v)
            diff=(z/I).ln()
            assert -Decimal(10)*4*v<=diff<=Decimal(10)*2*v
            print('price',v,'v^2 Z',f'{v*v*z:.12f}','log(Z/I)',f'{diff:.12f}')

if __name__=='__main__': main()
