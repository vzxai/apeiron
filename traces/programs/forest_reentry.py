"""Exact GF(2) verification of forest re-entry and linear-work separation.
Run with Python 3; no dependencies. Bit masks represent rows and columns.
"""
from itertools import product, combinations
from random import Random
from math import prod


def columns(rows):
    return [sum(((r >> j) & 1) << i for i,r in enumerate(rows)) for j in range(len(rows))]


def xor_sum(xs):
    out=0
    for x in xs: out ^= x
    return out


def apply(D,C,i,j):
    # D <- E_ij D, C <- C E_ij; C is stored by columns.
    D[i] ^= D[j]
    C[j] ^= C[i]


def check_inverse(D,C):
    for j,c in enumerate(C):
        assert sum(((r & c).bit_count() % 2) << i for i,r in enumerate(D)) == 1<<j


def mst(ds):
    t=len(ds); used=[False]*t; cost=[t+1]*t; cost[0]=0; total=0
    for _ in ds:
        i=min((j for j in range(t) if not used[j]),key=cost.__getitem__)
        used[i]=True; total+=cost[i]
        for j in range(t):
            if not used[j]: cost[j]=min(cost[j],(ds[i]^ds[j]).bit_count())
    return total


def simplex_ops(k):
    labels=[1<<i for i in range(k)]+sorted((x for x in range(1,1<<k) if x.bit_count()>1),key=lambda x:(x.bit_count(),x))
    pos={v:i for i,v in enumerate(labels)}; ops=[]
    for i,v in enumerate(labels[k:],k):
        bit=v & -v
        ops.extend([(i,pos[v^bit]),(i,pos[bit])])
    return labels,ops


def family(k):
    labels,ops=simplex_ops(k); m=len(labels); t=2*m
    # A=diag(U,U^{-T}); U built by ops, U^{-T} by transposed ops.
    aops=ops+[(m+j,m+i) for i,j in ops]
    seq=list(reversed(aops))+[(i,m+i) for i in range(k)]+aops
    D=[1<<i for i in range(t)]; C=D[:]
    for i,j in seq: apply(D,C,i,j)
    ds=columns(D); w=1<<(k-1)
    for j in range(m):
        assert ds[j]==1<<j
        assert ds[m+j]==(1<<(m+j)) | sum((((x&labels[j]).bit_count()%2)<<i) for i,x in enumerate(labels))
    # Make one D row equal to the all-ones row, via its coefficients in D.
    b=(1<<t)-1
    coeff=sum((c.bit_count()%2)<<i for i,c in enumerate(C))
    o=(coeff&-coeff).bit_length()-1
    for j in range(t):
        if j!=o and coeff>>j&1:
            apply(D,C,o,j); seq.append((o,j))
    assert D[o]==b
    assert [i for i,c in enumerate(C) if c.bit_count()%2]==[o]
    check_inverse(D,C)
    ds=columns(D)
    mind=min((ds[i]^ds[j]).bit_count() for i in range(m,t) for j in range(t) if i!=j)
    assert mind>=w-1
    M=mst(ds); R=M-(t-1)
    assert R>=m*(w-1)-(t-1)
    assert len(seq)<=8*(m-k)+k+t-1
    return t,len(seq),mind,M,R


def trees(t):
    es=list(combinations(range(t),2))
    for E in combinations(es,t-1):
        par=list(range(t))
        def root(i):
            while par[i]!=i: i=par[i]
            return i
        for i,j in E:
            a,b=root(i),root(j)
            if a==b: break
            par[a]=b
        else: yield E


def brute(seed=20261219):
    rng=Random(seed); checks=0; endpoints=0
    for t in range(2,6):
        ts=list(trees(t)); odds=[v for v in range(1,1<<t) if v.bit_count()%2]
        for trial in range(35):
            D=[1<<i for i in range(t)]; C=D[:]
            for _ in range(4*t):
                i,j=rng.sample(range(t),2); apply(D,C,i,j)
            b=(1<<t)-1; coeff=sum((c.bit_count()%2)<<i for i,c in enumerate(C)); o=(coeff&-coeff).bit_length()-1
            for j in range(t):
                if j!=o and coeff>>j&1: apply(D,C,o,j)
            check_inverse(D,C); ds=columns(D)
            actual=min(sum((ds[i]^ds[j]).bit_count() for i,j in T)+xor_sum(ds[i] for i in range(t) if v>>i&1).bit_count()-t for T in ts for v in odds)
            assert actual==mst(ds)-(t-1)
            checks+=1; endpoints+=len(ts)*len(odds)
    return checks,endpoints

def check_hardness_reduction(seed=42):
    rng=Random(seed); count=0
    for n in (3,6,9):
        all_triples=[sum(1<<i for i in T) for T in combinations(range(n),3)]
        for _ in range(40):
            triples=rng.sample(all_triples,rng.randrange(1,min(12,len(all_triples))+1))
            m=len(triples); target=(1<<n)-1; k=n//3
            # Y columns form a basis of {z: A z is 0 or target},
            # A=[triple-incidence | identity]. Every column maps to target.
            y0=target<<m
            Y=[y0]+[y0^(1<<i)^(T<<m) for i,T in enumerate(triples)]
            cost=min(xor_sum(Y[i] for i in range(m+1) if v>>i&1).bit_count() for v in range(1,1<<(m+1)) if v.bit_count()%2)
            brute_cost=min(v.bit_count()+(target^xor_sum(triples[i] for i in range(m) if v>>i&1)).bit_count() for v in range(1<<m))
            exact_cover=any(xor_sum(T)==target for T in combinations(triples,k))
            assert cost==brute_cost
            assert (cost<=k)==exact_cover
            count+=1
    return count

if __name__=='__main__':
    print('Brute comparisons, forest endpoints:',brute())
    print('t, actual preparation, minimum distance from coded half, MST, optimal re-entry')
    for k in range(2,9): print(*family(k))
    print('Exact-cover reduction checks:',check_hardness_reduction())
    print('All assertions passed.')
