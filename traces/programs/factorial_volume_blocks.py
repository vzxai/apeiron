"""Exact verification of factorial volume block support and projection fibers.
Standard library only. Does not compute high-dimensional volumes.
"""
from bisect import bisect_right
from fractions import Fraction as F
from math import isqrt, prod, factorial

def primes(n):
    s=bytearray(b'\1')*(n+1); s[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if s[p]: s[p*p:n+1:p]=b'\0'*((n-p*p)//p+1)
    return [i for i in range(n+1) if s[i]]

def valuation(m,p):
    v=0
    while m:
        m//=p; v+=m
    return v

def hcol(m,ps):
    v=[valuation(m,p) for p in ps]+[0]
    return tuple(a-b for a,b in zip(v,v[1:]))

def inverse_basis(ps):
    B=[hcol(p,ps) for p in ps]; n=len(ps)
    inv=[]
    for i in range(n):
        x=[0]*n
        for j in range(n-1,-1,-1):
            x[j]=int(i==j)-sum(B[k][j]*x[k] for k in range(j+1,n))
        assert all(sum(B[k][j]*x[k] for k in range(n))==int(i==j) for j in range(n))
        inv.append(x)
    return B, inv

def verify(intervals, block_size):
    # intervals: (lo, hi, cluster, common integer scale index)
    lo=min(t[0] for t in intervals); hi=max(t[1] for t in intervals)
    ps=[p for p in primes(hi) if p>=lo]; n=len(ps)
    assert lo*lo>hi
    def locate(x):
        ans=[t for t in intervals if t[0]<=x<t[1]]
        assert len(ans)<=1
        return ans[0] if ans else None
    # Exact half-open interval alignment: any threshold overlap is equality.
    for p0,p1,cl,j in intervals:
        for m0,m1,cm,i in intervals:
            for k in range(1,hi//lo+1):
                if max(k*p0,m0)<min(k*p1,m1):
                    assert (k*p0,k*p1)==(m0,m1) and cl==cm and j==k*i
    cols={m:hcol(m,ps) for m in sorted({p*k for p in ps for k in range(1,hi//p+1)})}
    # Check exact event-rounding difference formula.
    for m,h in cols.items():
        v=[0]*n
        for k in range(1,m//lo+1):
            j=bisect_right(ps,m//k)-1
            if j>=0:v[j]+=1
        assert tuple(v)==h
    # Drop generator types not inside a retained interval or anchored to an omitted prime.
    bad=[]; good={}
    for m in cols:
        p=[p for p in ps if m%p==0]
        assert len(p)==1
        ti=locate(m); tj=locate(p[0])
        if ti is None or tj is None:
            bad.append(m)
        else:
            assert ti[2]==tj[2] and ti[3]*m==tj[3]*p[0]
            good[m]=(ti[2],ti[3]*m)
    events={}
    for p in ps:
        t=locate(p)
        if t:events.setdefault(t[2],set()).add(t[3]*p)
    for cl,x in good.values():events.setdefault(cl,set()).add(x)
    block={(cl,x):i//block_size for cl,xx in events.items() for i,x in enumerate(sorted(xx))}
    bad_support={i for m in bad for i,v in enumerate(cols[m]) if v}
    rows={}
    for i,p in enumerate(ps[:-1]):
        t=locate(p); u=locate(ps[i+1])
        if t is None or t!=u or i in bad_support:continue
        cl=t[2]; j=t[3]; l=block[cl,j*p]; r=block[cl,j*ps[i+1]]
        if l==r:rows[i]=(cl,l)
    checks=0
    for m,col in cols.items():
        for i,bl in rows.items():
            if col[i]:
                assert m in good
                cl,x=good[m]
                assert bl==(cl,block[cl,x])
                checks+=1
    return n,len(cols),len(bad),len(rows),len(set(rows.values())),checks

if __name__=='__main__':
    # The exact same arithmetic ranges used in the proof, at two scales.
    for scale in (10,30,100):
        intervals=[(100*scale,108*scale,0,6),(200*scale,216*scale,0,3),(300*scale,324*scale,0,2),
                   (125*scale,130*scale,1,6),(250*scale,260*scale,1,3),(375*scale,390*scale,1,2)]
        for m in (8,16,32):print(scale,m,verify(intervals,m))
    ps=[p for p in primes(100) if p>=23]
    B,inv=inverse_basis(ps); n=len(ps)
    C=100*max(sum(abs(x) for x in u) for u in inv)
    # Exact endpoints whose difference is e_i/C; same projection on removing i.
    for i,u in enumerate(inv):
        pos=[max(x,0) for x in u];neg=[max(-x,0) for x in u]
        for a in (pos,neg):assert sum(p*x for p,x in zip(ps,a))<=C
        v=[sum(B[k][j]*(pos[k]-neg[k]) for k in range(n)) for j in range(n)]
        assert v==[int(i==j) for j in range(n)]
    print('basis-fiber endpoint checks:',n)
