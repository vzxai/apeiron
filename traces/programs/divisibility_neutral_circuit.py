"""Exact certificate of optimal neutral lifts in the D=30 divisibility cone.
No numerical optimization is used in the verification.
"""
from fractions import Fraction as F
from itertools import product

D=30
I=(2,5,12,14,22,24,25,26)
R=tuple(j for j in range(1,D+1) if j not in I)
base={4:F(1,5),6:F(1,5),10:F(1,12),15:F(1,10),20:F(1,20),30:F(-1,30)}
c=[F(1,k) for k in range(1,D+1)]
A=[[F(j%k==0) for k in range(1,D+1)] for j in R]
V=[[int(j%k==0) for k in range(1,D+1)] for j in range(1,D+1)]
d=[F({2:1,15:1,20:1,4:-1,5:-1,6:-1}.get(k,0)) for k in range(1,D+1)]

def dot(a,b): return sum((x*y for x,y in zip(a,b)), F(0))
def mul(M,x): return [dot(row,x) for row in M]
def rref(M,n):
    M=[list(map(F,row)) for row in M]; piv=[]; t=0
    for j in range(n):
        p=next((i for i in range(t,len(M)) if M[i][j]),None)
        if p is None: continue
        M[t],M[p]=M[p],M[t]; q=M[t][j]; M[t]=[a/q for a in M[t]]
        for i in range(len(M)):
            if i!=t and M[i][j]:
                q=M[i][j]; M[i]=[a-q*b for a,b in zip(M[i],M[t])]
        piv.append(j); t+=1
        if t==len(M): break
    return M,piv

def nullvec(M,n):
    B,p=rref(M,n)
    j=next((j for j in range(n) if j not in p),None)
    if j is None:return None
    x=[F(0)]*n; x[j]=F(1)
    for i,k in enumerate(p): x[k]=-B[i][j]
    return x

cols=list(map(list,zip(*A)))
lam=[base.get(j,F(0)) for j in R]
slack=[ck-dot(lam,col) for ck,col in zip(c,cols)]
assert all(x>=0 for x in slack)
assert [i+1 for i,x in enumerate(slack) if x==0]==[2,4,5,6,10,15,20]
assert not any(mul(A,d)) and dot(c,d)==0
h=mul(V,d)
assert tuple(j for j in range(1,D+1) if h[j-1])==I
assert sum(c[i-1] for i in [2,15,20])==F(37,60)
# Enlarge the dual's tight span without losing any original tight columns.
steps=0
while True:
    slack=[ck-dot(lam,col) for ck,col in zip(c,cols)]
    T=[i for i,x in enumerate(slack) if not x]
    v=nullvec([cols[i] for i in T],len(R))
    if v is None:break
    a=[dot(v,col) for col in cols]
    if not any(x>0 for x in a):v=[-x for x in v]; a=[-x for x in a]
    t=min(slack[i]/a[i] for i in range(D) if a[i]>0)
    assert t>0
    lam=[x+t*y for x,y in zip(lam,v)]
    assert all(ck-dot(lam,col)>=0 for ck,col in zip(c,cols))
    assert all(dot(lam,cols[i])==c[i] for i in T)
    steps+=1
assert len(rref([cols[i] for i in T],len(R))[1])==len(R)
assert all(i-1 in T for i in [2,4,5,6,10,15,20])
u=[F(int(i in T)) for i in range(D)]
z=mul(A,u)
for th in [F(-1),F(-1,2),F(0),F(1,2),F(1)]:
    x=[a+th*b for a,b in zip(u,d)]
    assert all(t>=0 for t in x)
    assert mul(A,x)==z and dot(c,x)==dot(lam,z)
print('D',D,'deleted',I,'retained rank',len(R))
print('dual extension steps',steps)
print('final tight generators',[i+1 for i in T])
print('exact dual',[(j,str(x)) for j,x in zip(R,lam)])
print('interior optimal record',list(map(str,z)))
print('optimal cost',dot(lam,z))
print('All exact assertions passed.')
