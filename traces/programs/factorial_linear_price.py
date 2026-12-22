from fractions import Fraction as F
from bisect import bisect_right
from math import isqrt
from collections import Counter

def primes(n):
    s=bytearray(b'\1')*(n+1);s[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if s[p]:s[p*p::p]=b'\0'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if s[p]]

def mu(n):
    ans=1;p=2
    while p*p<=n:
        if n%p==0:
            n//=p;ans=-ans
            if n%p==0:return 0
        p+=1
    return -ans if n>1 else ans

def profile(Q,D):
    A=F(2*D+1,2);M=int(A*Q)
    ps=[p for p in primes(M) if p>=Q]
    p0=ps[0]
    def h(m):
        return Counter(ps[bisect_right(ps,m//k)-1] for k in range(1,m//p0+1))
    w={}
    for p in ps:
        col=h(p);assert col.pop(p)==1
        w[p]=F(p,Q)-sum((v*w[q] for q,v in col.items()),F(0))
    sizes=sorted({k*p for p in ps for k in range(1,M//p+1)})
    errs=[]; negative=0; prime_checks=0
    for m in sizes:
        c=F(m,Q);cost=sum((v*w[p] for p,v in h(m).items()),F(0))
        if m in w:assert cost==c;prime_checks+=1
        if cost<=0:negative+=1
        errs.append(abs(cost-c))
    # Uniform cost estimate on explicitly nonexceptional sizes, using
    # a sharper depth-dependent threshold radius than the proof needs.
    G=max([b-a for a,b in zip(ps,ps[1:])]+[M-ps[-1],1])
    good=0;mx=F(0)
    # A gap displacement through any chain of divisions is <= 2G;
    # multiplying by the cumulative divisor costs <= 2DG.
    for m,err in zip(sizes,errs):
        if all(abs(m-k*p0)>2*D*G for k in range(1,D+1)):
            good+=1;mx=max(mx,err)
            assert sum((v*w[p] for p,v in h(m).items()),F(0))>0
    return len(ps),len(sizes),prime_checks,negative,good,float(mx),float(sum(errs,F(0))/len(errs))

if __name__=='__main__':
    for d in range(1,1001):
        assert sum((F(mu(k),k) for k in range(1,d+1)),F(0))!=0
    print('1000 nonzero Mobius sums checked')
    for D in (3,6,10):
        for Q in (1000,10000):
            print(D,Q,profile(Q,D))
    # Exact normalized volume of the sparse counterexample, from the
    # two simplex-fiber Laplace integrals. Check via independent rational
    # polytope slicing: int_0^.5 u^(r-1) u^2/2 + int_.5^1
    # u^(r-1) [u^2-(2u-1)^2]/2, multiplied by (r+2)!/(r-1)!.
    for r in range(1,101):
        # First u^2 contribution integrated over [0,1].
        vol=F(1,2*(r+2))
        # Subtract the squared lower bound on [.5,1].
        vol-=F(1,2)*(F(4,r+2)*(1-F(1,2)**(r+2))-F(4,r+1)*(1-F(1,2)**(r+1))+F(1,r)*(1-F(1,2)**r))
        assert vol*r*(r+1)*(r+2)==r-1+F(1,2)**r
    print('100 exact fiber-volume identities checked')
