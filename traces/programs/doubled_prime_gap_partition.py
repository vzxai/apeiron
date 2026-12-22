"""Exact tests of the projected K=2 gap partition function.
Standard library only. All counts and prime-basis projections are integral.
"""
from itertools import product
from math import comb, factorial
from bisect import bisect_left, bisect_right


def mul(a,b,N):
    out=[0]*(N+1)
    for i,x in enumerate(a[:N+1]):
        if x:
            for j,z in enumerate(b[:N+1-i]):
                out[i+j]+=x*z
    return out


def formula(ds,N):
    D=sum(ds); g=len(ds)
    # product ((1+y)^(d+1)-y) / ((1-y)*(1-y^2)^(D+g))
    a=[1]
    for d in ds:
        b=[comb(d+1,i)-(i==1) for i in range(d+2)]
        a=mul(a,b,N)
    b=[sum(comb(D+g+j-1,j) for j in range(n//2+1)) for n in range(N+1)]
    return mul(a,b,N)


def generators(ds):
    D=sum(ds); g=len(ds); dim=1+D+g
    def unit(i):
        v=[0]*dim; v[i]=1; return v
    out=[(1,tuple(unit(i))) for i in range(D+1)]
    out += [(2,tuple(unit(D+1+i))) for i in range(g)]
    parent=0
    for i,d in enumerate(ds):
        for p in range(parent+1,parent+d+1):
            v=unit(D+1+i); v[p]=1; v[parent]=-1
            out.append((2,tuple(v)))
        parent+=d
    return out


def feasible(ds,v):
    D=sum(ds); starts=[]; at=1
    for d in ds:
        starts.append(at); at+=d
    cap=0
    for i in range(len(ds)-1,-1,-1):
        g=v[starts[i]:starts[i]+ds[i]]; x=v[D+1+i]
        if x<0 or any(z<0 for z in g[:-1]) or g[-1]+cap<0:
            return False
        cap=min(x,sum(g)+cap)
    return v[0]+cap>=0


def brute(ds,N):
    gens=generators(ds); dim=len(gens[0][1])
    levels=[set() for _ in range(N+1)]; levels[0].add((0,)*dim)
    for n in range(N+1):
        for w,g in gens:
            if n+w<=N:
                levels[n+w].update(tuple(a+b for a,b in zip(v,g)) for v in levels[n])
    for n,level in enumerate(levels):
        for v in level:
            assert feasible(ds,v)
            assert sum(v[:sum(ds)+1])+2*sum(v[sum(ds)+1:])==n
    return [len(level) for level in levels],sum(map(len,levels))


def primes_upto(n):
    s=bytearray(b'\x01')*(n+1);s[:2]=b'\x00\x00'
    for p in range(2,int(n**.5)+1):
        if s[p]:s[p*p:n+1:p]=b'\x00'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if s[p]]


def check_signatures(Q):
    ps=primes_upto(3*Q); R=int(.95*Q); hi=int(2.2*Q)
    band=ps[bisect_left(ps,R):bisect_right(ps,hi)]
    checks=0
    for p in ps[bisect_left(ps,Q):bisect_right(ps,int(1.05*Q))]:
        r=ps[bisect_left(ps,2*p)-1]
        q=ps[bisect_right(ps,r//2)-1]
        if q<R:continue
        # In this band prime squares exceed every factorial argument.
        assert R*R>2*p
        for a in band:
            assert (2*p)//a == r//a+p//a-q//a
            checks+=1
    return checks

if __name__=='__main__':
    total=0; cases=0
    for g in range(1,4):
        for ds in product(range(1,4),repeat=g):
            if sum(ds)>6:continue
            N=10
            actual,count=brute(ds,N)
            assert actual==formula(ds,N),(ds,actual,formula(ds,N))
            total+=count;cases+=1
    print('group patterns:',cases,'distinct graded vector checks:',total)
    for ds in [(1,1),(2,),(1,2),(3,)]:
        print(ds,formula(ds,10))
    print('prime valuation identity checks:',sum(check_signatures(Q) for Q in [1000,5000,10000]))
