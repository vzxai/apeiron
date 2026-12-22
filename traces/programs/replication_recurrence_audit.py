"""Exact finite-volume checks for three replicated material systems.
No floating point hull or numerical quadrature. Standard-library only.
The cofactor-30 recurrence check uses the supplied formula, not a volume proof.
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


def recurrence_polynomial(roots):
    # ascending powers of the shift operator
    p=[F(1)]
    for root,multiplicity in roots:
        for _ in range(multiplicity):
            q=[F(0)]*(len(p)+1)
            for j,v in enumerate(p): q[j]-=root*v; q[j+1]+=v
            p=q
    return p


def check_recurrence(fn,roots,count):
    p=recurrence_polynomial(roots)
    for m in range(1,count+1):
        assert sum(v*fn(m+j) for j,v in enumerate(p))==0
    return len(p)-1


def main():
    systems=[
        ('two costly directions',[(1,)]*3,[(0,0),(1,0),(0,1)],[1,2,3],
         lambda m:F(1,2)-F(1,2)**m+F(1,2)*F(1,3)**m,
         [(F(1),1),(F(1,2),1),(F(1,3),1)],4),
        ('one neutral direction',[(1,)]*3,[(0,0),(1,0),(0,1)],[1,1,2],
         lambda m:m-1+F(1,2)**m,
         [(F(1),2),(F(1,2),1)],4),
        ('two retained chambers',[(1,0),(0,1),(1,1),(1,1)],[(0,0),(0,0),(1,0),(0,1)],[1,1,1,2],
         lambda m:1-(1+F(m,2))*F(1,2)**m,
         [(F(1),1),(F(1,2),2)],3),
    ]
    nchecks=0
    for name,A,B,c,fn,roots,mmax in systems:
        print(name,flush=True)
        for m in range(1,mmax+1):
            full,nf=normalized_volume(vertices(A,B,c,m))
            proj,np=normalized_volume(vertices(A,B,c,m,True))
            assert full/proj==fn(m)
            nchecks+=1
            print(f'  M={m}: ratio={full/proj}, simplices={nf}/{np}',flush=True)
        print('  recurrence order:',check_recurrence(fn,roots,50),flush=True)
    a,b,c=F(211,235),F(169,235),F(161,235)
    K=F(20756736000,47)
    def cofactor30(m):
        return K*(1-F(1,2)**m)*(m+F(235,4)*(1-a**m-b**m+c**m)-3*m*c**(m-1))
    roots=[(F(1),2),(F(1,2),2),(a,1),(a/2,1),(b,1),(b/2,1),(c,2),(c/2,2)]
    assert cofactor30(1)==K
    print('cofactor-30 supplied expression: recurrence order',check_recurrence(cofactor30,roots,50))
    print(f'Exact independent full/projected polytope volume comparisons: {nchecks}; recurrence assertions: 200; all passed.')

if __name__=='__main__': main()
