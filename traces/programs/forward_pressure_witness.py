"""Exact finite check of the four-band pressure example; numerical tail diagnostic."""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import lcm, exp, log1p

I = (18,20,12,45)
C = tuple(180//i for i in I)
K,P = 15,47
pairs = ((0,2),(0,3),(1,2))
assert C == (10,9,15,4) and C[0]+C[1]==C[2]+C[3]
assert all(180%i==0 and 180//i<=K for i in I)
for pair in pairs+((0,),):
    j=P*lcm(*(I[i] for i in pair))
    assert tuple(h for h,i in enumerate(I) if j%i==0)==pair
    assert not any(j%i==0 and j//i<=K for i in I)

BUDGET=42
hist=[]
for e in product(*(range(BUDGET//c+1) for c in C)):
    cost=sum(c*a for c,a in zip(C,e))
    if cost<=BUDGET:
        q=tuple(sum(e[i] for i in pair) for pair in pairs)
        hist.append((e,cost,q))
fib=defaultdict(list)
for e,c,q in hist: fib[q].append((e,c))
U=[0]*(BUDGET+1); V=U.copy()
for q,L in fib.items():
    assert len({c for _,c in L})==1
    ts=sorted(e[0] for e,_ in L)
    assert ts==list(range(ts[0],ts[-1]+1))
    cost=L[0][1]; U[cost]+=1; V[cost]+=len(L)-1

def mul(a,b):
    return [sum(a[i]*b[n-i] for i in range(n+1)) for n in range(BUDGET+1)]
def power(a,n):
    ans=[1]+[0]*BUDGET
    for _ in range(n): ans=mul(ans,a)
    return ans
def formula(n):
    return [a+n*b for a,b in zip(power(U,n),mul(power(U,n-1),V))]

def enumerate_records(n,block):
    records={}
    def go(t, cost, qs, totals, reads):
        if t==n:
            key=(qs,totals,reads)
            assert key not in records or records[key]==cost
            records[key]=cost; return
        for e,c,q in hist:
            if c+cost>BUDGET: continue
            new=tuple(a+b for a,b in zip(totals,e))
            extra=(new[0],) if (t+1)%block==0 else ()
            go(t+1,c+cost,qs+(q,),new,reads+extra)
    go(0,0,(),(0,0,0,0),())
    out=[0]*(BUDGET+1)
    for c in records.values():out[c]+=1
    return out,len(records)

for n,b in [(1,1),(2,2),(3,3),(4,2),(4,1)]:
    got,count=enumerate_records(n,b)
    assert got==power(formula(b),n//b)
    print(f'cycles={n}, block={b}, exact records={count}')

# Stable tail-gap evaluation at y=1/n and numerical integral via Simpson.
def difference(n,y):
    l=log1p(y)
    # log G_d = log(1+y) + log(1-y/(1+y)^(d+1))
    def r(d):return -log1p(-y*exp(-(d+1)*l))
    return (0.5*(r(n)+r(3*n))-r(2*n))/(6*(2*n-1))
for n in (8,32,128,512):
    steps=20000; upper=40.; h=upper/steps
    def f(t):
        return difference(n,t/n)/t if t and t<=n else 0.
    # Use domain [0,min(n,40)] for y<=1.
    upper=min(n,40); h=upper/steps
    integral=h/3*(f(0)+f(upper)+sum((4 if i%2 else 2)*f(i*h) for i in range(1,steps)))
    print(f'n={n}, n^2 pressure gap={n*n*difference(n,1/n):.9f}, n^2 integrated gap={n*n*integral:.9f}')
print('limits:',(exp(-1)+exp(-3)-2*exp(-2))/24,1/72)
