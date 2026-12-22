"""Exact prime grid collisions and finite Mobius pressure checks."""
from math import log, isqrt, comb
from fractions import Fraction
from itertools import product
from functools import lru_cache

def sieve(n):
    s=bytearray(b'\x01')*(n+1); s[:2]=b'\x00\x00'
    for p in range(2,isqrt(n)+1):
        if s[p]: s[p*p:n+1:p]=b'\x00'*((n-p*p)//p+1)
    return s

def grid(Y, marks=(1,2,3,4)):
    end=11*Y//10; s=sieve(end)
    events=sorted((j*p,j) for j in marks for p in range((Y+j-1)//j,end//j+1) if s[p])
    E=len(events); H=log(Y)
    for h in (.125,.25,.5,1.):
        width=h*H; counts={}; left=0; pairs=0
        for i,(x,j) in enumerate(events):
            while x-events[left][0]>width: left+=1
            pairs+=i-left
            cell=int((x-Y)/width); counts[cell]=counts.get(cell,0)+1
        deleted=E-len(counts); inside=sum(n*(n-1)//2 for n in counts.values())
        assert deleted<=inside<=pairs
        print(Y,E,h,deleted,inside,pairs,format(deleted/E,'.6f'))

# Two active bands. Type 1 observes/increments band 1; type 2 both.
# Finite total cutoff T, integer costs (2,1), canonical weight 1/2.
@lru_cache(None)
def pressure(w,T=4):
    states={(0,0,())}
    for j in w:
        new=set()
        for a,b,r in states:
            for x in range(T-a-b+1):
                for y in range((T-a-b-x if j==2 else 0)+1):
                    new.add((a+x,b+y,r+((a+x if j==1 else a+x+b+y),)))
        states=new
    Z=sum((Fraction(1,2**(2*a+b)) for a,b,r in states),Fraction(0))
    return log(float(Z))

@lru_cache(None)
def mob(w):
    n=len(w)
    return sum((-1)**(n-mask.bit_count())*pressure(tuple(w[i] for i in range(n) if mask>>i&1)) for mask in range(1<<n))

def check():
    A=-2*log(1-0.5); count=0
    for n in range(1,9):
        for w in product((1,2),repeat=n):
            f=pressure(w); sums=[0.]*(n+1)
            assert f<=A*n+1e-12
            for mask in range(1<<n):
                k=mask.bit_count(); g=mob(tuple(w[i] for i in range(n) if mask>>i&1))
                if k: assert abs(g)<=A*k*2**(k-1)+1e-10
                sums[k]+=g
            assert abs(sum(sums)-f)<1e-8
            for r in range(n):
                bound=A*(r+1)*(1+3**r)*comb(n,r+1)
                assert abs(sum(sums[:r+1])-f)<=bound+1e-9
                count+=1
    print('Mobius truncation checks',count,'cached words',pressure.cache_info().currsize)

if __name__=='__main__':
    print('Y E h deleted inside_pairs close_pairs deleted_fraction')
    for Y in (100000,1000000,10000000): grid(Y)
    check()
