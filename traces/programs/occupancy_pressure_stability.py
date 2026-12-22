"""Exact parity-binomial witness and high precision pressure diagnostic."""
from fractions import Fraction as F
from math import comb
from decimal import Decimal, localcontext


def pair(n, fixed_density=True):
    assert n >= 2
    a = F(1, 9*n-6) if fixed_density else F(1, 3*n)
    common = {0: F(2,3), 1: F(1,3)-a} if fixed_density else {0: 1-a}
    mu, nu = dict(common), dict(common)
    for j in range(n+1):
        (nu if j%2 else mu)[n+j] = a*F(comb(n,j),2**(n-1))
    return mu, nu, a


def moment(p, k):
    return sum(v*d**k for d,v in p.items())


def pgf(p, z):
    return sum(v*z**d for d,v in p.items())


def dec(q):
    return Decimal(q.numerator)/Decimal(q.denominator)


def pressure_difference(mu, nu, y):
    # Direct evaluation of the two pressure curves, not the derived transform.
    def pressure(p):
        return sum(dec(v)*(1+y*(1-(1+y)**(-d))).ln() for d,v in p.items())
    return abs(pressure(mu)-pressure(nu))


def main():
    checks=0
    for n in range(2,41):
        for fixed in (False, True):
            mu,nu,a=pair(n,fixed)
            assert all(v>=0 for p in (mu,nu) for v in p.values())
            assert moment(mu,0)==moment(nu,0)==1
            assert moment(mu,1)==moment(nu,1)==F(1,2)
            assert mu[0]==nu[0]
            assert sum(abs(mu.get(d,0)-nu.get(d,0)) for d in mu.keys()|nu.keys())==2*a
            for k in range(n):
                assert moment(mu,k)==moment(nu,k)
                checks+=1
            for z in (F(1,5),F(1,2),F(2,3),F(5,7),F(9,10)):
                assert pgf(mu,z)-pgf(nu,z)==2*a*(z*(1-z)/2)**n
                checks+=1
    print('Exact moment and PGF comparisons:',checks)
    print('Fixed occupied density 1/3; pressure sampled at y=j/100 for j=1..99')
    with localcontext() as ctx:
        ctx.prec=100
        for n in (2,4,8,16,32):
            mu,nu,a=pair(n)
            observed=max(pressure_difference(mu,nu,Decimal(j)/100) for j in range(1,100))
            bound=2*dec(a)*Decimal(2).ln()*Decimal(8)**(-n)
            assert observed<=bound
            print(f'n={n:2} TV={float(a):.9g} sampled_max={observed:.8E} analytical_bound={bound:.8E}')
    print('All assertions passed.')

if __name__=='__main__':
    main()
