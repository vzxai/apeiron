"""Finite binary-linear witnesses for reopening an ideal's invisible material.
No dependencies outside Python's standard library.
"""
from itertools import product
from random import Random


def basis(xs):
    b = {}
    for x in xs:
        while x:
            k = x.bit_length()-1
            if k in b: x ^= b[k]
            else:
                b[k] = x
                break
    return tuple(b[k] for k in sorted(b))


def lin(xs, mask):
    z = 0
    for i, x in enumerate(xs):
        if mask >> i & 1: z ^= x
    return z


def row(x, A): return lin(A, x)
def col(A, y): return sum(((x & y).bit_count() % 2) << i for i,x in enumerate(A))
def outer(u,v,n): return tuple(v if u>>i&1 else 0 for i in range(n))
def unit(i,j,n): return outer(1<<i,1<<j,n)
def transpose(A): return tuple(col(A,1<<i) for i in range(len(A)))
def rank(A): return len(basis(A))
def close(xs, ops):
    b = basis(xs)
    while True:
        c = basis((*b, *(row(x,A) for x in b for A in ops)))
        if len(c)==len(b): return c
        b=c

def masks(d,a,b):
    L=tuple(1<<i for i in range(d+b))
    O=tuple(1<<i for i in (*range(d),*range(d+b,d+b+a)))
    return L,O

def factors(Lp,Op,L,O):
    return (rank(tuple(sum(((x&y).bit_count()%2)<<i for i,y in enumerate(O)) for x in Lp)),
            rank(tuple(sum(((x&y).bit_count()%2)<<i for i,x in enumerate(L)) for y in Op)))

def measurements(Lp,Op,L,O):
    # Each scalar context is a linear functional on the old outer-product coefficients.
    return rank(tuple(sum((((x&k).bit_count()*(l&y).bit_count())%2) << (i*len(L)+j)
                          for i,k in enumerate(O) for j,l in enumerate(L))
                      for x in Lp for y in Op))

def connector(d,a,b,n):
    # Row B->C pairings, then a chain for any surplus on either side.
    if b>a: return dual_connector(d,a,b,n)
    B=list(range(d,d+b)); C=list(range(d+b,d+b+a)); A=[0]*n
    for x,y in zip(B,C): A[x]=1<<y
    if a>b:
        chain=([C[0]]+C[b:]) if b else ([0]+C)
        for x,y in zip(chain,chain[1:]): A[x]=1<<y
    return tuple(A)

def dual_connector(d,a,b,n):
    # Build transpose in coordinate order A,C,B, then permute to A,B,C.
    T=transpose(connector(d,b,a,n))
    perm=list(range(d))+list(range(d+b,d+b+a))+list(range(d,d+b))
    A=[0]*n
    for i,x in enumerate(T):
        A[perm[i]]=sum(1<<perm[j] for j in range(n) if x>>j&1)
    return tuple(A)

def generator_number(actions,n):
    if n==0: return 0
    cyclic=[set([0,*[lin(c,m) for m in range(1<<len(c))]]) for x in range(1,1<<n) for c in [close((x,),actions)]]
    layers={frozenset([0])}; seen=set(layers)
    for t in range(1,n+1):
        nxt=set()
        for W in layers:
            for U in cyclic:
                V=frozenset(x^y for x in W for y in U)
                if len(V)==1<<n: return t
                if V not in seen: nxt.add(V)
        seen |= nxt; layers=nxt
    raise AssertionError('no generators')

def main():
    exhaustive=0; constructions=0
    for n in range(1,4):
        for d in range(1,n+1):
            for a in range(n-d+1):
                for b in range(n-d-a+1):
                    L,O=masks(d,a,b)
                    I=[outer(k,l,n) for k in O for l in L]
                    best={}
                    for Z in product(range(1<<n),repeat=n):
                        t=rank(Z); ops=I+[Z]
                        Lp=close(L,ops); Op=close(O,[transpose(A) for A in ops])
                        p,q=factors(Lp,Op,L,O)
                        assert p<=d+min(t,a) and q<=d+min(t,b)
                        assert measurements(Lp,Op,L,O)==p*q
                        best[t]=max(best.get(t,0),p*q)
                        exhaustive+=1
                    for t in range(n+1):
                        assert max(v for k,v in best.items() if k<=t)==(d+min(t,a))*(d+min(t,b))
    for d in range(1,4):
        for a in range(7):
            for b in range(7):
                n=d+a+b; L,O=masks(d,a,b)
                for t in range(max(a,b)+1):
                    aa,bb=min(a,t),min(b,t)
                    # Embed the smaller active connector with a coordinate permutation.
                    z=connector(d,aa,bb,d+aa+bb)
                    perm=list(range(d+bb))+list(range(d+b,d+b+aa))
                    Z=[0]*n
                    for i,x in enumerate(z): Z[perm[i]]=sum(1<<perm[j] for j in range(len(perm)) if x>>j&1)
                    Z=tuple(Z)
                    assert rank(Z)==max(aa,bb)
                    Lp=close(L,[Z]); Op=close(O,[transpose(Z)])
                    p,q=factors(Lp,Op,L,O)
                    assert (p,q)==(d+aa,d+bb)
                    assert measurements(Lp,Op,L,O)==p*q
                    constructions+=1
    # Random old actions on O0 and L0. Actual old algebra contains I and these block actions.
    rng=Random(29121926); cases=0; rankone=0
    for a in range(1,4):
        for b in range(1,4):
            n=1+a+b; L,O=masks(1,a,b); I=[outer(k,l,n) for k in O for l in L]
            for _ in range(20):
                C=tuple(rng.randrange(1<<a) for i in range(a))
                B=tuple(rng.randrange(1<<b) for i in range(b))
                old=tuple([0]+[x<<1 for x in B]+[x<<(1+b) for x in C]); ops=I+[old]
                ga=generator_number([C],a); gb=generator_number([transpose(B)],b)
                t=max(ga,gb)
                # Find generating lists by exhaustive search on the small modules.
                def gens(A,k,g):
                    from itertools import combinations
                    return next(xs for xs in combinations(range(1,1<<k),g) if len(close(xs,[A]))==k)
                va=gens(C,a,ga); ub=gens(transpose(B),b,gb)
                Zs=[outer(1|((ub[i] if i<gb else 0)<<1),1|((va[i] if i<ga else 0)<<(1+b)),n) for i in range(t)]
                Lp=close(L,ops+Zs); Op=close(O,[transpose(Z) for Z in ops+Zs])
                assert factors(Lp,Op,L,O)==(len(O),len(L))
                # Independently exhaust all single rank-one connectors when small enough.
                if n<=5:
                    possible=False
                    for u in range(1,1<<n):
                        for v in range(1,1<<n):
                            Z=outer(u,v,n); new=ops+[Z]
                            lp=close(L,new); op=close(O,[transpose(W) for W in new])
                            possible |= factors(lp,op,L,O)==(len(O),len(L))
                            rankone+=1
                    assert possible==(t==1)
                cases+=1
    print('Exhaustive ideal-only single-operation cases:',exhaustive)
    print('Constructive rank-budget cases:',constructions)
    print('Old-action module cases:',cases)
    print('Single rank-one connector comparisons with old actions:',rankone)
    print('All assertions passed.')

if __name__=='__main__': main()
