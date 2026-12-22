from fractions import Fraction as F
from math import comb, exp, expm1, log, log1p, sqrt, pi
from random import Random

# Exact coefficients of -log(1-(1-z)z**d).
def coeff(n,d):
    return sum((F((-1)**(n-k*d)*comb(k,n-k*d),k)
                for k in range(1,n//d+1) if n-k*d<=k),F(0))

def invert(a):
    p=[]
    for n,an in enumerate(a,1):
        p.append(an-sum((coeff(n,d)*p[d-1] for d in range(1,n)),F(0)))
    return p

rng=Random(711)
checks=0
for D in range(1,31):
    for _ in range(20):
        weights=[rng.randrange(0,100) for _ in range(D+1)]
        if not sum(weights): weights[0]=1
        mu=[F(v,sum(weights)) for v in weights]
        a=[sum((mu[d]*coeff(n,d) for d in range(1,n+1)),F(0)) for n in range(1,D+1)]
        assert invert(a)==mu[1:]
        checks+=1
print('exact inversion checks',checks)

# Geometric occupancy law conditional on affine-linear HL.
def psi(x,D=30):
    y=exp(-x)
    l=log1p(y)
    return sum((2/3)*3.0**(-d)*log1p(-y*expm1(-d*l)) for d in range(1,D+1))

def integral(a,b,n):
    if n%2: n+=1
    h=(b-a)/n
    return 2*h/3*(psi(a)+psi(b)+4*sum(psi(a+i*h) for i in range(1,n,2))+2*sum(psi(a+i*h) for i in range(2,n,2)))

for n in (2000,8000,32000):
    I=integral(0,25,n)
    fraction=log(1.5)/log(3)
    gain=fraction*I
    A=pi*pi/6+gain
    print('grid',n,'I',I,'gain',gain,'A',A,'C',2*sqrt(2*A))
print('narrow band gain',integral(1,1.1,200))
print('analytic integral tail <=',0.5*exp(-50),'series tail <=',2*3.0**(-31))
