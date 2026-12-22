from fractions import Fraction as F
from math import gcd

I = (2,5,12,14,22,24,25,26)
R = tuple(j for j in range(1,31) if j not in I)
T = (1,2,3,4,5,6,7,8,9,10,11,13,15,16,17,18,19,20,21,23,27,28,29)
N = tuple(j for j in range(1,31) if j not in T)

def col(k, rows):
    return tuple(int(j % k == 0) for j in rows)

def solve(A,b):
    n=len(A); a=[[F(x) for x in row]+[F(y)] for row,y in zip(A,b)]; det=F(1)
    for j in range(n):
        k=next(k for k in range(j,n) if a[k][j]);
        if k!=j: a[j],a[k]=a[k],a[j]; det=-det
        p=a[j][j]; det*=p; a[j]=[x/p for x in a[j]]
        for k in range(n):
            if k!=j and a[k][j]:
                v=a[k][j]; a[k]=[x-v*y for x,y in zip(a[k],a[j])]
    return tuple(row[-1] for row in a),det

T0=tuple(k for k in T if k!=2)
lambda_,det=solve([col(k,R) for k in T0],[F(1,k) for k in T0])
slacks={k:F(1,k)-sum(a*b for a,b in zip(lambda_,col(k,R))) for k in range(1,31)}
assert all(x>=0 for x in slacks.values())
assert tuple(k for k,v in slacks.items() if not v)==T
assert [slacks[k] for k in N]==[F(1,12),F(1,28),F(1,22),F(1,24),F(1,25),F(1,26),F(1,15)]
assert det==-1
plus=(2,15,20); minus=(4,5,6)
h=tuple(sum(j%k==0 for k in plus)-sum(j%k==0 for k in minus) for j in range(1,31))
assert tuple(j for j in range(1,31) if h[j-1])==I
assert sum(F(1,k) for k in plus)==sum(F(1,k) for k in minus)==F(37,60)
assert col(14,R)==col(28,R)
assert col(30,R)==tuple(int(j==30) for j in R)
assert all(not any(col(k,R)) for k in (12,22,24,25,26))
print('local certificate: det',det,'tight',len(T),'slacks',[str(slacks[k]) for k in N])

def check_embedding(scales,D):
    W=[set(b*k for k in range(1,31)) for b in scales]
    assert all(D//b==30 for b in scales)
    assert sum(map(len,W))==len(set().union(*W))
    Ibig=set(b*k for b in scales for k in I)
    outside=set(range(1,D+1))-set().union(*W)
    assert not (outside & Ibig)
    checks=0
    for k in range(1,D+1):
        supp=set(range(k,D+1,k))
        owners=[i for i,S in enumerate(W) if k in S]
        if owners:
            i=owners[0]; b=scales[i]; assert supp=={b*j for j in range(k//b,31,k//b)}
            assert not supp & outside
        else:
            assert k in outside and k in supp
            # Outside rows determine outside coefficients: column has its diagonal,
            # only larger row entries, and inside columns never enter outside rows.
            assert min(supp & outside)==k
        checks+=len(supp)
    directions=[]
    for b in scales:
        d={b*j:h[j-1] for j in I}; directions.append(d)
        assert set(d)<=Ibig and all(d.values())
        assert sum(F(1,b*k) for k in plus)==sum(F(1,b*k) for k in minus)
        # Reuse exact local dual scaled by 1/b; independent of outside variables.
        for k in range(1,31):
            assert F(1,b*k)-sum(a*bb/b for a,bb in zip(lambda_,col(k,R)))==slacks[k]/b
    assert sum(map(len,directions))==len(set().union(*(set(d) for d in directions)))
    print('D',D,'scales',scales,'deleted',len(Ibig),'outside',len(outside),'incidences',checks)

check_embedding((31,32),960)
for q in (1,2,3,5,10):
    scales=tuple(range(64*q,65*q))
    D=30*scales[-1]
    assert all(a*b//gcd(a,b)>D for i,a in enumerate(scales) for b in scales[i+1:])
    check_embedding(scales,D)
print('All exact assertions passed.')
