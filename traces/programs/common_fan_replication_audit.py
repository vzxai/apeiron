"""Exact supporting-facet and pulling volume checks, standard library only.
A=( (1,0,1,1), (0,1,1,2) ), B=(0,0,1,1), costs=(1,1,1,3/2).
All polytope coordinates are scaled by 3 before integer triangulation.
"""
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from math import prod


def det(a):
    a=[list(row) for row in a]; n=len(a); sign=1; prev=1
    for k in range(n-1):
        p=next((i for i in range(k,n) if a[i][k]),None)
        if p is None: return 0
        if p!=k: a[k],a[p]=a[p],a[k]; sign=-sign
        pivot=a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                v=a[i][j]*pivot-a[i][k]*a[k][j]
                assert v%prev==0
                a[i][j]=v//prev
            a[i][k]=0
        prev=pivot
    return sign*a[-1][-1] if n else 1


def sub(a,b): return tuple(x-y for x,y in zip(a,b))


def volume(points,scale=3):
    pts=sorted(set(points)); d=len(pts[0]); n=len(pts); facets=set()
    for J in combinations(range(n),d):
        a=[sub(pts[j],pts[J[0]]) for j in J[1:]]
        normal=tuple((-1)**k*det([row[:k]+row[k+1:] for row in a]) for k in range(d))
        if not any(normal): continue
        levels=[sum(x*y for x,y in zip(normal,sub(p,pts[J[0]]))) for p in pts]
        if min(levels)<0<max(levels): continue
        if not any(levels): continue
        facets.add(frozenset(i for i,v in enumerate(levels) if v==0))
    @lru_cache(None)
    def triang(face,dim):
        p=min(face)
        if dim==0: return ((p,),)
        candidates={face & f for f in facets}; candidates.discard(face); candidates.discard(frozenset())
        faces=[f for f in candidates if not any(f<g for g in candidates)]
        return tuple((p,)+s for f in faces if p not in f for s in triang(f,dim-1))
    simplices=triang(frozenset(range(n)),d)
    assert simplices
    numerator=sum(abs(det([sub(pts[j],pts[s[0]]) for j in s[1:]])) for s in simplices)
    return F(numerator,scale**d),len(facets),len(simplices)


def points(m,full):
    d=2*m+int(full); p=[(0,)*d]
    # normalized vertices, multiplied by 3
    for i in range(m):
        for a,b,y in [(3,0,0),(0,3,0),(3,3,3),(2,4,2)]:
            v=[0]*d; v[2*i:2*i+2]=[a,b]
            if full: v[-1]=y
            p.append(tuple(v))
    return p


def formula(m): return 2-F(4,3)*F(6,7)**m-F(2,3)*F(3,7)**m

if __name__=='__main__':
    for m in range(1,4):
        p,f1,t1=volume(points(m,True)); q,f2,t2=volume(points(m,False))
        assert q==F(7,3)**m
        assert p/q==formula(m)
        print(f'M={m}: full={p}; projected={q}; ratio={p/q}; facets={f1}/{f2}; simplices={t1}/{t2}',flush=True)
    # Exact recurrence from roots 1, 6/7, 3/7.
    for m in range(1,101):
        assert 49*formula(m+3)-112*formula(m+2)+81*formula(m+1)-18*formula(m)==0
    print('100 exact recurrence checks passed')
