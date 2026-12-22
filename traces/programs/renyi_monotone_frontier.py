"""Finite checks for factorial-support encoding and the rare-prime gadget.
These do not prove the asymptotic entropy estimates.
"""
from math import factorial, log, comb, prod
from fractions import Fraction

def primes(n):
    return [p for p in range(2,n+1) if all(p%d for d in range(2,int(p**.5)+1))]

def partitions(n, lo=2):
    yield ()
    for m in range(lo,n+1):
        for rest in partitions(n-m,m):
            yield (m,)+rest

def val(a,p):
    k=0
    while a%p==0:
        a//=p; k+=1
    return k

def fmval(m,p):
    v=0
    while m:
        m//=p; v+=m
    return v

# Factorial partitions with total child material <= n.
# Count exact full support; check monotonicity and per-prime cost bounds.
checks=0
for n in (8,16,24,32,40):
    ps=primes(n); orders=set(); records=0
    for ms in partitions(n):
        a=prod(factorial(m) for m in ms)
        v=[sum(fmval(m,p) for m in ms) for p in ps]
        assert all(x>=y for x,y in zip(v,v[1:]))
        assert all((p-1)*k<=n for p,k in zip(ps,v))
        B=sum(log(factorial(m)) for m in ms)
        assert all(k*(p-1)*log(p)<=4*B+1e-10 for p,k in zip(ps,v))
        assert a==prod(p**k for p,k in zip(ps,v))
        orders.add(a); records+=1; checks+=1
    bound=1
    x=2
    while x<=n:
        d=sum(x<=p<2*x for p in ps)
        bound*=comb(d+n//(x-1),d)
        x*=2
    assert len(orders)<=bound
    print(f'n={n:2d} factorial partitions={records:6d} exact orders={len(orders):6d} dyadic bound={bound}')

# Independent binary selection of prime factorials; exact valuation recovery.
gadget_checks=0
for Q in (7,13,19,29,43):
    ps=primes(Q)
    orders={1}
    for p in ps:
        new={a*factorial(p) for a in orders}
        assert not orders.intersection(new)
        orders|=new
    assert len(orders)==2**len(ps)
    gadget_checks+=len(orders)
    print(f'Q={Q:2d} selectable orders={len(orders):6d} gadget vertices={sum(ps)+len(ps)+2}')

# Verify the Hölder bound for an exact finite distribution on a toy
# factorial-product support, using the minimum high-prime encoding cost.
# Here the cost is log of the smallest factorial product representing the tail.
ps=primes(18); P=5
weights={}; costs={}
for ms in partitions(18):
    a=prod(factorial(m) for m in ms)
    v=tuple(val(a,p) for p in ps if p>P)
    B=sum(log(factorial(m)) for m in ms if m>P)
    weights[v]=weights.get(v,Fraction(0))+Fraction(1,a)
    costs[v]=min(costs.get(v,float('inf')),B)
Z=sum(weights.values()); probs={v:float(w/Z) for v,w in weights.items()}
from math import exp
for q in (0.001,0.01,0.1,0.25,0.5,0.9):
    H=log(sum(p**q for p in probs.values()))/(1-q)
    T={v:costs[v]/8 for v in probs}
    rhs=q/(1-q)*log(sum(probs[v]*exp(T[v]) for v in probs))+log(sum(exp(-q*T[v]/(1-q)) for v in probs))
    assert H<=rhs+1e-10
print(f'partition checks={checks}; gadget orders checked={gadget_checks}; Holder checks=6; all passed')
