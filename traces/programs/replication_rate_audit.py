"""Exact audit of the order-30 material system; no volume sampling."""
from fractions import Fraction as F
from math import prod
import random
import sympy as sp

D=30
I=[2,5,12,14,22,24,25,26]
R=[j for j in range(1,D+1) if j not in I]
N=[12,14,22,24,25,26,30]
T=[j for j in range(1,D+1) if j not in N]
T0=[j for j in T if j!=2]
V=sp.Matrix(D,D,lambda i,j:int((i+1)%(j+1)==0))
A=V[[j-1 for j in R],:]; B=V[[j-1 for j in I],:]
c=sp.Matrix([sp.Rational(1,j) for j in range(1,D+1)])
def cols(M,J): return M[:,[j-1 for j in J]]
A0=cols(A,T0); B0=cols(B,T0); inv=A0.inv(); W=inv*A
lam=inv.T*sp.Matrix([c[j-1] for j in T0]); slack=c-A.T*lam
assert V.det()==1 and A0.det()==-1
assert [j for j in range(1,31) if slack[j-1]==0]==T
expected={12:sp.Rational(1,12),14:sp.Rational(1,28),22:sp.Rational(1,22),24:sp.Rational(1,24),25:sp.Rational(1,25),26:sp.Rational(1,26),30:sp.Rational(1,15)}
assert all(slack[k-1]==v for k,v in expected.items())
assert W[:,1]==sp.Matrix([int(j in [4,5,6])-int(j in [15,20]) for j in T0])
assert W[:,29]==sp.Matrix([int(j in [10,15])-int(j==5) for j in T0])
J=sp.Matrix.hstack(*[B[:,j-1]-B0*W[:,j-1] for j in [2]+N]); assert abs(J.det())==1
chambers=[[j for j in T if j!=k] for k in [2,15,20]]+[[j for j in T if j not in [k,5]]+[30] for k in [2,20]]
dets=[cols(A,C).det() for C in chambers]
assert all(abs(d)==1 for d in dets)
vols=[abs(d)*prod(C) for d,C in zip(dets,chambers)]
p=sp.Rational(sum(vols[:3]),sum(vols)); mean=p/sp.Rational(37,60); coeff=mean*prod(1/v for v in expected.values())
assert p==sp.Rational(37,235) and mean==sp.Rational(12,47) and coeff==sp.Rational(20756736000,47)
# Independently check all six omitted/dominated columns and the three optimality duals.
for j in [12,22,24,25,26]: assert A[:,j-1]==sp.zeros(22,1)
assert A[:,13]==A[:,27]
for C in chambers:
    dual=cols(A,C).T.inv()*sp.Matrix([c[j-1] for j in C]); ss=c-A.T*dual
    assert min(ss)>=0
# Sample rational feasible populations. Independently enumerate the vertices
# of each feasible two-dimensional allocation polygon.
from itertools import combinations
K=T+[30]
# A feasible optimum uses a vertex; enumerating 2D intersections suffices.
# inequalities in (t,u): x>=0, each affine expression.
rng=random.Random(620)
checks=0
for _ in range(3000):
    x={j:F(rng.randrange(0,80),rng.randrange(1,10)) for j in K}
    w={j:x.get(j,F(0)) for j in T0}
    t,u=x[2],x[30]
    for j in [4,5,6]: w[j]+=t
    for j in [15,20]: w[j]-=t
    w[5]-=u; w[10]+=u; w[15]+=u
    # inequalities a*t+b*u+c >=0
    cons=[(1,0,F(0)),(0,1,F(0)),(-1,0,w[4]),(-1,1,w[5]),(-1,0,w[6]),(0,-1,w[10]),(1,-1,w[15]),(1,0,w[20])]
    vv=[]
    for (a,b,c0),(aa,bb,cc) in combinations(cons,2):
        det=a*bb-aa*b
        if not det: continue
        tt=(-c0*bb+b*cc)/det; uu=(-a*cc+c0*aa)/det
        if all(a0*tt+b0*uu+c1>=0 for a0,b0,c1 in cons): vv.append((tt,uu))
    assert vv
    opt=min(uu for tt,uu in vv)
    pred=max(0,max(0,-w[20])-w[5]); assert opt==pred
    lo=max(0,-w[20],opt-w[15]); hi=min(w[4],w[6],w[5]+opt)
    assert lo==min(tt for tt,uu in vv if uu==opt) and hi==max(tt for tt,uu in vv if uu==opt)
    if opt>0: assert lo==hi
    checks+=1
print('basis determinant:',A0.det(),'fiber determinant:',J.det())
print('chamber determinants:',dets)
print('reduced costs:',expected)
print('probability:',p,'mean:',mean,'coefficient:',coeff)
print('allocation polygons checked:',checks)
# Exact transform calculation for the two-dimensional (u30 excess, x2) fiber.
f,g,j,i,s=map(F,['5/12','1/5','1/15','1/10','1/15'])
weights=[F(33,235),F(4,235),F(198,235)]
types=[(True,True),(True,False),(False,True)] # g and j present
av=[];bv=[];cv=[];zv=[]
for hasg,hasj in types:
    av.append(1-s*(g/(f+g) if hasg else 1)/(s+i+f))
    bv.append((i+j)/(i+j+s) if hasj else F(1))
    cv.append(1-s*(f/(s+i+j)-j/(s+i+f))/(f-j) if hasj else (i+f)/(i+f+s))
    left = (1/(s+i+j)-1/(s+i+f))/(f-j) if hasj else F(0)
    right = 1/((f+g)*(s+i+f)) if hasg else F(0)
    zv.append(i*(left+right))
a,b,cc,zeta=[sum(w*x for w,x in zip(weights,arr)) for arr in [av,bv,cv,zv]]
mu=F(12,47); G=prod([12,22,24,25,26])*28

def ratio(M):
    return G*(1-F(1,2)**M)*(M*mu/s+(1-a**M-b**M+cc**M)/s**2-M*zeta*cc**(M-1)/s)
assert ratio(1)==F(prod(range(1,31)),int(sum(vols)))
print('types (a,b,c,zeta):',list(zip(av,bv,cv,zv)))
print('mixture a,b,c,zeta:',a,b,cc,zeta)
print('R1 exact:',ratio(1),'leading:',G*mu/s,'constant term:',G/s**2)
for M in [1,2,4,8,16,32,64]: print('M',M,'R/M',float(ratio(M)/M),'R-linear',float(ratio(M)-M*G*mu/s))
# Independent exact polygon sums vs the analytic slice formula.
def hull(points):
    pts=sorted(set(points))
    if len(pts)<=1:return pts
    def cross(o,a,b):return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
    lo=[];hi=[]
    for p in pts:
        while len(lo)>=2 and cross(lo[-2],lo[-1],p)<=0:lo.pop()
        lo.append(p)
    for p in reversed(pts):
        while len(hi)>=2 and cross(hi[-2],hi[-1],p)<=0:hi.pop()
        hi.append(p)
    return lo[:-1]+hi[:-1]

def slice_width(poly,v):
    ys=[]
    for (a,b),(c,d) in zip(poly,poly[1:]+poly[:1]):
        if a==v:ys.append(b)
        if c==v:ys.append(d)
        if a!=c and min(a,c)<=v<=max(a,c):ys.append(b+(d-b)*(v-a)/(c-a))
    return max(ys)-min(ys)
count=0
for _ in range(1000):
    poly=[(F(0),F(0))]; W=Aa=Bb=Cc=F(0)
    for __ in range(rng.randrange(1,7)):
        F0,G0,J0,I0=[F(rng.randrange(1,70),rng.randrange(1,8)) for n in range(4)]
        typ=rng.randrange(3)
        if typ==1:J0=F(0)
        if typ==2:G0=F(0)
        cap=min(I0,F0+J0); aa=min(cap,max(0,F0-G0)); bb=min(cap,J0); ww=min(F0,G0)
        vs=sorted(set([F(0),cap,aa,bb]))
        loc=hull([(v,y) for v in vs for y in [max(0,v-J0),min(F0,G0+v)]])
        poly=hull([(a+v,b+y) for a,b in poly for v,y in loc]); W+=ww;Aa+=aa;Bb+=bb;Cc+=cap
    for v in set([0,Aa,Bb,Cc]+[Cc*F(jj,11) for jj in range(12)]):
        assert slice_width(poly,v)==W+min(v,Aa)-max(0,v-Bb)
        count+=1
print('independent Minkowski polygon slice checks:',count)
