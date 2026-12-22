"""Exact checks of single-deletion observational compression.
Pulling triangulation reused from replication_recurrence_audit.py.
No external dependencies. All comparisons are rational.
"""
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from math import lcm


def det(a):
    a = [list(map(int, row)) for row in a]
    n = len(a)
    if n == 0: return 1
    sign, prev = 1, 1
    for k in range(n-1):
        pivot = next((i for i in range(k,n) if a[i][k]), None)
        if pivot is None: return 0
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            sign = -sign
        p = a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                num = a[i][j]*p-a[i][k]*a[k][j]
                assert num % prev == 0
                a[i][j] = num//prev
            a[i][k] = 0
        prev = p
    return sign*a[-1][-1]


def affine_axes(points):
    a = [[F(x-y) for x,y in zip(p,points[0])] for p in points[1:]]
    axes = []
    if not a: return axes
    for j in range(len(points[0])):
        k = len(axes)
        pivot = next((i for i in range(k,len(a)) if a[i][j]), None)
        if pivot is None: continue
        a[k],a[pivot] = a[pivot],a[k]
        p = a[k][j]
        a[k] = [x/p for x in a[k]]
        for i in range(k+1,len(a)):
            m = a[i][j]
            if m: a[i] = [x-m*y for x,y in zip(a[i],a[k])]
        axes.append(j)
        if len(axes)==len(a): break
    return axes


def normalized_volume(points):
    """Exact pulling triangulation by exhaustive supporting hyperplanes."""
    points = tuple(dict.fromkeys(tuple(map(F,p)) for p in points))
    scale = lcm(*(x.denominator for p in points for x in p))
    pts = tuple(tuple(int(x*scale) for x in p) for p in points)
    ambient = len(pts[0])
    assert len(affine_axes(pts)) == ambient
    @lru_cache(None)
    def triang(ids):
        axes = affine_axes([pts[i] for i in ids]); d = len(axes)
        if d==0: return ((ids[0],),)
        if len(ids)==d+1: return (ids,)
        coords = {i:tuple(pts[i][a] for a in axes) for i in ids}
        facets = set()
        for comb in combinations(ids,d):
            base = coords[comb[0]]
            rows = [[x-y for x,y in zip(coords[i],base)] for i in comb[1:]]
            normal = [(-1)**j*det([row[:j]+row[j+1:] for row in rows]) for j in range(d)]
            if not any(normal): continue
            vals = {i:sum(n*(x-y) for n,x,y in zip(normal,coords[i],base)) for i in ids}
            if min(vals.values()) < 0 < max(vals.values()): continue
            facets.add(tuple(i for i in ids if vals[i]==0))
        anchor = ids[0]
        out = tuple((anchor,)+simplex for face in sorted(facets) if anchor not in face for simplex in triang(face))
        assert out
        return out
    simplices=triang(tuple(range(len(pts))))
    total=0
    for simplex in simplices:
        assert len(simplex)==ambient+1
        p=pts[simplex[0]]
        v=abs(det([[x-y for x,y in zip(pts[i],p)] for i in simplex[1:]]))
        assert v>0
        total+=v
    return F(total,scale**ambient), len(simplices)


def vertices(A,B,c,M,project=False):
    r=len(A[0]); s=0 if project else len(B[0]); dim=r*M+s
    out=[(F(0),)*dim]
    for i in range(M):
        for a,b,price in zip(A,B,c):
            z=[F(0)]*dim
            z[i*r:(i+1)*r]=[F(x,price) for x in a]
            if s: z[-s:]=[F(x,price) for x in b]
            out.append(tuple(z))
    return out



def normal_form(mu, atoms):
    """Column arrays (A,B,c) from positive saturation weights."""
    mu=F(mu)
    atoms=sorted([(F(l),F(w)) for l,w in atoms],reverse=True)
    assert mu>=0 and all(0<=l<1 and w>0 for l,w in atoms)
    assert len({l for l,w in atoms})==len(atoms)
    A=[(1,)]; B=[(F(0),)]; c=[F(1)]
    if mu: A.append((1,)); B.append((mu,)); c.append(F(1))
    b=mu; e=F(0)
    for j,(l,w) in enumerate(atoms):
        price=1/sum(w for l,w in atoms[j:])
        if l==0:
            A.append((0,)); B.append((F(1),)); c.append(price)
        else:
            en=1/l-1
            b+=(en-e)/price; e=en
            A.append((1,)); B.append((b,)); c.append(1+e)
    return A,B,c

def predicted(mu, atoms, M):
    return mu*M+sum(w*(1-l**M) for l,w in atoms)

def solve(a,b):
    a=[list(map(F,row))+[F(v)] for row,v in zip(a,b)]
    n=len(a)
    for j in range(n):
        k=next(k for k in range(j,n) if a[k][j])
        a[j],a[k]=a[k],a[j]
        v=a[j][j]; a[j]=[x/v for x in a[j]]
        for k in range(n):
            if k!=j:
                v=a[k][j]; a[k]=[x-v*y for x,y in zip(a[k],a[j])]
    return [row[-1] for row in a]

def recover_known_rank(values,k):
    d=[b-a for a,b in zip(values,values[1:])]
    return solve([[d[i+j] for j in range(k)] for i in range(k)],[-d[i+k] for i in range(k)])+[F(1)]

def main():
    atoms=[(F(6,7),F(4,3)),(F(3,7),F(2,3))]
    original=([(1,0),(0,1),(1,1),(1,2)],[(0,),(0,),(1,),(1,)],[F(1),F(1),F(1),F(3,2)])
    tests=[('original changing fan',original,F(0),atoms,3),
           ('compressed',normal_form(0,atoms),F(0),atoms,4),
           ('neutral plus two atoms',normal_form(F(2,5),[(F(3,4),F(2)),(F(1,4),F(3,2))]),F(2,5),[(F(3,4),F(2)),(F(1,4),F(3,2))],3),
           ('neutral plus recession atom',normal_form(F(1,3),[(F(2,3),F(3,2)),(F(0),F(1,4))]),F(1,3),[(F(2,3),F(3,2)),(F(0),F(1,4))],3),
           ('pure neutral',normal_form(F(2),[]),F(2),[],3)]
    total=0
    for name,(A,B,c),mu,atoms,mmax in tests:
        print(name,flush=True)
        for M in range(1,mmax+1):
            full,_=normalized_volume(vertices(A,B,c,M))
            proj,_=normalized_volume(vertices(A,B,c,M,True))
            ratio=full/proj
            assert ratio==predicted(mu,atoms,M)
            total+=1
            print(' ',M,ratio,flush=True)
        roots=[l for l,w in atoms]+([F(1)] if mu else [])
        k=len(roots)
        p=recover_known_rank([predicted(mu,atoms,m) for m in range(2*k+1)],k)
        assert all(sum(v*l**i for i,v in enumerate(p))==0 for l in roots)
    # Hold the projected distribution fixed and change only the excess price.
    def old(t):
        l1=F(2,7)+F(5,7)*4/(4+t)
        l2=F(5,7)/(1+t)+F(2,7)/(1+t)**2
        return (F(4,3)*(1-l1)+F(2,3)*(1-l2))/t
    def compressed(t):
        l1=1/(1+t/6); l2=1/(1+4*t/3)
        return (F(4,3)*(1-l1)+F(2,3)*(1-l2))/t
    assert old(F(1))==compressed(F(1))==F(4,7)
    assert old(F(2))==F(76,189) and compressed(F(2))==F(9,22)
    print('Excess price 2:',old(F(2)),compressed(F(2)))
    print(f'{total} exact geometric volume ratios, 5 exact Hankel polynomial recoveries; all passed.')

if __name__=='__main__': main()
