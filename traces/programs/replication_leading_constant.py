"""Exact chamber and transverse Jacobian audit for the order-30 example."""
from fractions import Fraction as F
from math import prod
I=(2,5,12,14,22,24,25,26)
R=tuple(j for j in range(1,31) if j not in I)
N=(12,14,22,24,25,26,30)
T=tuple(j for j in range(1,31) if j not in N)
T0=tuple(j for j in T if j!=2)
P=(2,15,20); D=(4,5,6)
c={j:F(1,j) for j in range(1,31)}
def col(k,rows): return [F(int(j%k==0)) for j in rows]
def mat(ks,rows): return [list(r) for r in zip(*(col(k,rows) for k in ks))]
def solve(a,b):
    a=[list(map(F,r))+[F(v)] for r,v in zip(a,b)]; n=len(a); det=F(1)
    for j in range(n):
        k=next(k for k in range(j,n) if a[k][j])
        if k!=j: a[k],a[j]=a[j],a[k]; det=-det
        v=a[j][j];det*=v;a[j]=[x/v for x in a[j]]
        for k in range(n):
            if k!=j:
                v=a[k][j];a[k]=[x-v*y for x,y in zip(a[k],a[j])]
    return [r[-1] for r in a],det
lam,_=solve([col(k,R) for k in T0],[c[k] for k in T0])
sl={k:c[k]-sum(a*b for a,b in zip(lam,col(k,R))) for k in c}
assert tuple(k for k in c if sl[k]>0)==N and all(v>=0 for v in sl.values())
C=mat(T0,R)
a30,_=solve(C,col(30,R)); assert dict(zip(T0,a30))=={k:F({5:-1,10:1,15:1}.get(k,0)) for k in T0}
a2,_=solve(C,col(2,R)); assert dict(zip(T0,a2))=={k:F({4:1,5:1,6:1,15:-1,20:-1}.get(k,0)) for k in T0}
# Each of the three zero-30 chambers and two positive-30 chambers.
zt=F(0);zo=F(0)
for k in P:
    ks=tuple(j for j in T if j!=k);_,det=solve(mat(ks,R),[0]*22);assert abs(det)==1
    zt+=prod(1/c[j] for j in ks);print('tight chamber omitted',k,'det',det)
for k in (2,20):
    ks=tuple(j for j in T if j not in (k,5))+(30,);_,det=solve(mat(ks,R),[0]*22);assert abs(det)==1
    zo+=prod(1/c[j] for j in ks);print('outside chamber omitted',k,5,'det',det)
assert zo/zt==F(198,37)
mean=zt/(zt+zo)/sum(c[j] for j in D);assert mean==F(12,47)
# Check full fiber coordinate change (theta=x2, seven non-tight coefficients).
J=[]
for k in (2,)+N:
    a,_=solve(C,col(k,R));J.append([b-sum(col(t,I)[i]*v for t,v in zip(T0,a)) for i,b in enumerate(col(k,I))])
_,det=solve([list(r) for r in zip(*J)],[0]*8);assert abs(det)==1
lead=mean/prod(sl[k] for k in N)
# Independent exact interval checks on sampled rational retained coordinates.
import random
rng=random.Random(20261220); checks=0
for _ in range(2000):
    x={k:F(rng.randrange(11),rng.randrange(1,6)) for k in T+(30,)}
    z=[sum(x[k]*v for k,v in zip(x,row)) for row in mat(tuple(x),R)]
    w={k:x[k]+x[2]*a2[i]+x[30]*a30[i] for i,k in enumerate(T0)}
    assert [sum(w[k]*v for k,v in zip(T0,row)) for row in C]==z
    L=max(0,-w[20]);U=min(w[4],w[6]);u=max(0,L-w[5]);lo=max(L,u-w[15]);hi=min(U,w[5]+u)
    assert L<=U and w[5]+w[15]>=0 and u<=min(w[10],U+w[15]) and lo<=hi
    assert u<=x[30]
    if u>0: assert lo==hi
    for t in (lo,hi):
        xx={k:w[k]-t*a2[i]-u*a30[i] for i,k in enumerate(T0)};xx.update({2:t,30:u})
        assert all(v>=0 for v in xx.values())
        assert [sum(xx[k]*v for k,v in zip(xx,row)) for row in mat(tuple(xx),R)]==z
    checks+=1
print('outside/tight',zo/zt,'tight probability',zt/(zt+zo),'mean interval',mean,'Jacobian',det,'leading coefficient',lead,'checks',checks)
