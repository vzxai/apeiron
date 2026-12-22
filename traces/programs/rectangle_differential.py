"""Finite checks of exact differential rectangular precision potentials.
No third-party dependencies. All arithmetic distances are integers.
"""
from random import Random
from itertools import product
from math import inf


def distances(n, edges):
    d = [[0 if i == j else inf for j in range(n)] for i in range(n)]
    for i,j,c in edges:
        d[i][j] = min(d[i][j], c)
    for k in range(n):
        for i in range(n):
            for j in range(n):
                d[i][j] = min(d[i][j], d[i][k]+d[k][j])
    return d


def graph(a,b,ae,be):
    return [(k*b+j,i*b+j,c) for i,k,c in ae for j in range(b)] + [(i*b+k,i*b+l,c) for k,l,c in be for i in range(a)]


def backward(h,d):
    return [max(h[y]-d[x][y] for y in range(len(h))) for x in range(len(h))]


def forward(m,d):
    return [min(m[x]+d[x][y] for x in range(len(m))) for y in range(len(m))]


def relax(h,edges):
    m=h[:]
    while True:
        new=m[:]
        for x,y,c in edges:
            new[x]=max(new[x],m[y]-c)
        if new==m: return m
        m=new


def delete_update(m,h,edges):
    # Determine unchanged values using surviving old tight witnesses.
    stable={x for x in range(len(m)) if m[x]==h[x]}
    for x in sorted(range(len(m)),key=lambda x:-m[x]):
        if any(u==x and v in stable and m[u]+c==m[v] for u,v,c in edges):
            stable.add(x)
    # Freeze stable boundary and solve the remaining Bellman equations.
    init=[m[x] if x in stable else h[x] for x in range(len(m))]
    out=relax(init,edges)
    assert {x for x in range(len(m)) if out[x]==m[x]}==stable
    return out


def main():
    rng=Random(20261219)
    counts=dict(add=0,delete=0,safe=0,duality=0)
    for _ in range(600):
        a,b=rng.randint(2,5),rng.randint(2,5)
        ae=[(i,j,rng.randint(1,4)) for i in range(a) for j in range(a) if i!=j and rng.random()<.32]
        be=[(i,j,rng.randint(1,4)) for i in range(b) for j in range(b) if i!=j and rng.random()<.32]
        h=[rng.randint(1,9) if rng.random()<.35 else 1 for _ in range(a*b)]
        edges=graph(a,b,ae,be)
        d=distances(a*b,edges)
        m=backward(h,d)
        assert m==relax(h,edges)
        da,db=distances(a,ae),distances(b,be)
        assert all(d[i*b+j][s*b+t]==da[s][i]+db[j][t] for i,j,s,t in product(range(a),range(b),range(a),range(b)))
        for side in (0,1):
            n=a if side==0 else b
            u,v=rng.sample(range(n),2); c=rng.randint(1,4)
            ae2=ae+[(u,v,c)] if side==0 else ae
            be2=be+[(u,v,c)] if side==1 else be
            edges2=graph(a,b,ae2,be2); d2=distances(a*b,edges2)
            new=backward(h,d2)
            if side==0:
                predicted=[max(m[i*b+j],m[u*b+j]-c-da[v][i]) for i in range(a) for j in range(b)]
                threshold=max(1,max(m[u*b+j]-m[v*b+j] for j in range(b)))
            else:
                predicted=[max(m[i*b+j],m[i*b+v]-c-db[j][u]) for i in range(a) for j in range(b)]
                threshold=max(1,max(m[i*b+v]-m[i*b+u] for i in range(a)))
            assert new==predicted
            assert (new==m)==(c>=threshold)
            counts['add']+=1; counts['safe']+=1
            l=forward(m,d2)
            assert all(l[x]<=m[x] for x in range(a*b))
            assert all(l[y]<=l[x]+c for x,y,c in edges2)
            assert (new==m)==all(l[x]>=h[x] for x in range(a*b))
            # Independent local descending relaxation for normal hull.
            z=m[:]
            while True:
                z2=z[:]
                for x,y,c in edges2: z2[y]=min(z2[y],z[x]+c)
                if z2==z: break
                z=z2
            assert z==l
            counts['duality']+=1
        ae3=[e for e in ae if rng.random()<.7]; be3=[e for e in be if rng.random()<.7]
        h3=[rng.randint(1,x) for x in h]
        e3=graph(a,b,ae3,be3)
        assert delete_update(m,h3,e3)==backward(h3,distances(a*b,e3))
        counts['delete']+=1
    # Complementary edge edits: exact extra digit counts.
    for n in range(1,31):
        a=b=n+1
        ae=[(1,i,1) for i in range(2,a)]
        be=[(j,1,1) for j in range(2,b)]
        # s=t=0; u=v=1.
        h=[1]*(a*b); h[0]=6
        # Separable formula avoids enumerating the large product graph.
        def loss(A,B):
            da,db=distances(a,A),distances(b,B)
            return sum(max(0,5-da[0][i]-db[j][0]) for i in range(a) for j in range(b))-5
        assert loss(ae+[(0,1,1)],be)==3*n+1
        assert loss(ae,be+[(1,0,1)])==3*n+1
        assert loss(ae+[(0,1,1)],be+[(1,0,1)])==n*n+8*n+2
    print(counts)
    print('30 complementary-edge families; all assertions passed')

if __name__=='__main__': main()
