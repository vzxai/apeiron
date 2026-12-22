"""Exact numerical certificates and finite checks for factorial-product projections.
No external libraries. The asymptotic statements require the analytical proof.
"""
from fractions import Fraction
from math import log, sqrt, atan, exp, fsum, isqrt, factorial
from bisect import bisect_right


def primes(n):
    flags = bytearray(b'\x01') * (n + 1)
    flags[:2] = b'\x00\x00'
    for p in range(2, isqrt(n) + 1):
        if flags[p]:
            flags[p*p:n+1:p] = b'\x00' * ((n-p*p)//p + 1)
    return [p for p in range(2,n+1) if flags[p]]


def vp_fact(m,p):
    v=0
    while m:
        m//=p
        v+=m
    return v


def basis_coordinates(m, ps):
    v={p:vp_fact(m,p) for p in ps if p<=m}
    c={}
    for p in reversed(list(v)):
        k=v[p]
        if k:
            c[p]=k
            for q in v:
                if q>=p: break
                v[q]-=k*vp_fact(p,q)
    return c


def mixed_gaps(Q,ps):
    groups={}
    for p in ps[bisect_right(ps,Q-1):bisect_right(ps,11*Q//10)]:
        r=ps[bisect_right(ps,2*p)-1]
        q0=ps[bisect_right(ps,r//2)-1]
        if q0>=Q:
            groups.setdefault(r,(q0,p,r))
    return list(groups.values())


def certificate():
    # exp(-1/5) < 819/1000 by the first four terms of exp(1/5).
    r=Fraction(819,1000)
    assert r*sum((Fraction(1,5)**j/factorial(j) for j in range(4)),Fraction())>1
    # J = sum r^n/n * sum_{j|n}1/j, with a geometric upper bound for its tail.
    N=200
    d=[Fraction() for _ in range(N+1)]
    for j in range(1,N+1):
        for n in range(j,N+1,j):d[n]+=Fraction(1,j)
    J=sum((r**n*d[n]/n for n in range(1,N+1)),Fraction())+r**(N+1)/(1-r)
    assert J<Fraction(2158,1000)
    # log(88.5)<4.484, by a finite lower bound on the exponential.
    x=Fraction(4484,1000)
    assert sum((x**j/factorial(j) for j in range(30)),Fraction())>Fraction(177,2)
    # atan(x)<=x; C <= sqrt(4/7)*(3.5 + 2.158 + .2*4.484 + .8).
    upper=Fraction(7,2)+Fraction(2158,1000)+Fraction(1,5)*x+Fraction(4,5)
    assert Fraction(4,7)*upper**2<Fraction(556,100)**2
    a=.2; T=3.5
    Jf=fsum(exp(-a*k*j)/(k*j*j) for k in range(1,201) for j in range(1,201))
    C=sqrt(2/T)*(T+Jf+a*log(1+T/a**2)+4*sqrt(T)*atan(a/sqrt(T)))
    print('Certified C < 5.56; numerical expression:',C)
    print('J numerical:',Jf,'rational upper:',float(J))


def main():
    certificate()
    ps=primes(2_200_010)
    checks=0
    for Q in [40,100,200,500,1000]:
        gs=mixed_gaps(Q,ps)
        for q,p,r in gs:
            c=basis_coordinates(2*p,ps[:bisect_right(ps,2*p)])
            got={k:v for k,v in c.items() if k>=Q}
            assert got=={q:-1,p:1,r:1}, (Q,q,p,r,got)
            checks+=1
        picked=gs[::2]
        assert len({k for q,p,r in picked for k in [q,p]})==2*len(picked)
    print('Exact composite prime-basis certificates:',checks)
    print('Q  mixed gaps  mixed gaps*ln(Q)/Q')
    for Q in [1000,10000,100000,1000000]:
        g=len(mixed_gaps(Q,ps))
        print(Q,g,g*log(Q)/Q)
    # Verify event rounding preserves all large-prime coordinates for finite cases.
    checks=0
    for Q in [20,50,100]:
        hi=[p for p in ps if Q//5<p<=3*Q]
        ev=sorted({k*p for p in hi for k in range(1,3*Q//p+1)})
        for m in range(3*Q+1):
            j=bisect_right(ev,m)
            r=ev[j-1] if j else 0
            assert r<=m
            assert all(vp_fact(m,p)==vp_fact(r,p) for p in hi)
            checks+=1
    print('Exact event-rounding certificates:',checks)

if __name__=='__main__':main()
