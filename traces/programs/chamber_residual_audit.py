#!/usr/bin/env python3
"""Exact audit of the order-six divisibility replication example.
No numerical volume integration: chamber integrals use symbolic rational formulas.
"""
from fractions import Fraction as F
from itertools import product
from math import prod

def det(a):
    a = [list(map(F,row)) for row in a]
    ans=F(1)
    for j in range(len(a)):
        p=next((i for i in range(j,len(a)) if a[i][j]),None)
        if p is None: return F(0)
        if p!=j: a[j],a[p]=a[p],a[j]; ans=-ans
        v=a[j][j]; ans*=v
        for i in range(j+1,len(a)):
            t=a[i][j]/v
            for k in range(j,len(a)): a[i][k]-=t*a[j][k]
    return ans

def matvec(a,x): return tuple(sum(v*w for v,w in zip(row,x)) for row in a)
V=[[int(j%k==0) for k in range(1,7)] for j in range(1,7)]
A=V[1:]; b=V[0]; c=tuple(F(1,k) for k in range(1,7))
d=(1,-1,-1,0,-1,1)
assert det(V)==1 and matvec(A,d)==(0,)*5 and sum(x*y for x,y in zip(b,d))==1
alpha=sum(c[i]*d[i] for i in range(6) if d[i]>0)
beta=-sum(c[i]*d[i] for i in range(6) if d[i]<0)
kappa=alpha-beta
assert (alpha,beta,kappa)==(F(7,6),F(31,30),F(2,15))
# Each unit allocation is the only nonnegative allocation with its retained output:
# both signs of d have >=2 members. Thus every generator has zero projected saving.
assert sum(x>0 for x in d)>=2 and sum(x<0 for x in d)>=2
# Dual residual witness d: A d=0 and |d_j|<=1/c_j.
assert all(abs(x)<=1/w for x,w in zip(d,c))
assert sum(x*y for x,y in zip(b,d))==1==sum(abs(x)/w for x,w in zip(b,c))
volumes=[]
for omit in (0,5):
    keep=[j for j in range(6) if j!=omit]
    minor=[[row[j] for j in keep] for row in A]
    D=det(minor); assert abs(D)==1
    vol=abs(D)*prod(1/c[j] for j in keep)
    volumes.append(vol)
    print('omit',omit+1,'det',D,'canonical chamber volume',vol)
# Exact finite allocation tests: all feasible lifts have x+t*d,
# endpoint cost minimum and interval length agree with formulas.
count=0
for x in product(range(4),repeat=6):
    lo=max(-x[j] for j in (0,5)); hi=min(x[j] for j in (1,2,4))
    x0=tuple(xj+lo*dj for xj,dj in zip(x,d))
    assert min(x0)>=0 and (x0[0]==0 or x0[5]==0)
    assert hi-lo==min(x0[j] for j in (1,2,4))
    for t in range(lo,hi+1):
        xx=tuple(xj+t*dj for xj,dj in zip(x,d))
        assert min(xx)>=0 and matvec(A,xx)==matvec(A,x0)
        assert sum(cj*(a-z) for cj,a,z in zip(c,xx,x0))==kappa*(t-lo)
        count+=1
assert sum(volumes)==840
assert prod(1/w for w in c)==720
for M in (1,2,4,8,16,32):
    R=(1-(beta/alpha)**M)/kappa
    if M==1: assert R==F(720,840)
    print('M',M,'residual',M,'ratio',str(R) if M<=4 else '(exact rational evaluated)',float(R))
print('allocation checks:',count)
print('all assertions passed')
# General one-coordinate formula, M=1, independently from determinant and
# sum of chamber integrals. Test both slope orientations and neutral prices.
import random
rng=random.Random(20261220)
counts={'positive':0,'negative':0,'neutral':0}
for trial in range(301):
    cc=tuple(F(rng.randint(1,20),rng.randint(1,10)) for _ in range(6)) if trial else (F(1),F(1),F(1),F(1),F(1),F(2))
    slope=sum(x*y for x,y in zip(cc,d))
    counts['positive' if slope>0 else 'negative' if slope<0 else 'neutral']+=1
    dd=d if slope>=0 else tuple(-x for x in d)
    aa=sum(x*y for x,y in zip(dd,cc) if x>0)
    bb=-sum(x*y for x,y in zip(dd,cc) if x<0)
    chamber_sum=F(0)
    for omit in range(6):
        if dd[omit]<=0: continue
        keep=[j for j in range(6) if j!=omit]
        chamber_sum+=abs(det([[row[j] for j in keep] for row in A]))*prod(1/cc[j] for j in keep)
    exact_ratio=abs(det(V))*prod(1/w for w in cc)/chamber_sum
    formula=(1-bb/aa)/(aa-bb) if aa!=bb else 1/bb
    assert exact_ratio==formula==1/aa
print('additional rational-cost M=1 checks:',counts)
