from itertools import product
from functools import lru_cache
from random import Random


def act(x, D):
    y = 0
    for j, row in enumerate(D):
        if x >> j & 1:
            y ^= row
    return y


def span(xs):
    s = {0}
    for x in xs:
        if x not in s:
            s |= {y ^ x for y in s}
    return frozenset(s)


def basis(W):
    b, S = [], {0}
    for x in sorted(W):
        if x not in S:
            b.append(x)
            S |= {y ^ x for y in S}
    return b


@lru_cache(None)
def subspaces(n):
    seen = {frozenset({0})}
    for x in range(1, 1 << n):
        seen |= {span((*basis(W), x)) for W in seen}
    return tuple(seen)


def inv(W, D):
    return all(act(x, D) in W for x in basis(W))


def cyclic(v, D):
    S = {0}
    while v not in S:
        S |= {x ^ v for x in S}
        v = act(v, D)
    return frozenset(S)


def edit(D, u, v):
    return tuple(row ^ (v if u >> i & 1 else 0) for i, row in enumerate(D))


def adapted(D, Dp, R):
    n = len(D)
    b = basis(R)
    k = len(b)
    for j in range(n):
        if 1 << j not in span(b):
            b.append(1 << j)
    coords = {act(x, b): x for x in range(1 << n)}
    return tuple(coords[act(x, D)] for x in b), tuple(coords[act(x, Dp)] for x in b), k


def graph_lattice(D, Dp, k):
    n = len(D)
    mask = (1 << k) - 1
    A = Dp[:k]
    C = tuple(row >> k for row in D[k:])
    assert C == tuple(row >> k for row in Dp[k:])
    Bp = tuple(row & mask for row in Dp[k:])
    result = set()
    for N in subspaces(k):
        if not inv(N, A):
            continue
        reps = sorted({min(x ^ y for y in N) for x in range(1 << k)})
        for S in subspaces(n-k):
            if not inv(S, C):
                continue
            sb = basis(S)
            for vals in product(reps, repeat=len(sb)):
                W = span((*basis(N), *(v ^ (s << k) for s, v in zip(sb, vals))))
                # Check the affine graph equation directly in R/N.
                phi = {act(i, sb): act(i, vals) for i in range(1 << len(sb))}
                if all((phi[act(s,C)] ^ act(phi[s],A) ^ act(s,Bp)) in N for s in sb):
                    result.add(W)
    return result


def check(D, u, v):
    Dp = edit(D,u,v)
    R = cyclic(v,D)
    assert R == cyclic(v,Dp)
    T,Tp,k = adapted(D,Dp,R)
    old = {W for W in subspaces(len(D)) if inv(W,T)}
    actual = {W for W in subspaces(len(D)) if inv(W,Tp)}
    predicted = graph_lattice(T,Tp,k)
    assert actual == predicted
    # Every old submodule survives iff the edit annihilates it or v belongs to it.
    n=len(D)
    old0 = {W for W in subspaces(n) if inv(W,D)}
    new0 = {W for W in subspaces(n) if inv(W,Dp)}
    assert old0 & new0 == {W for W in old0 if v in W or all((x&u).bit_count()%2==0 for x in W)}
    return len(actual-old),len(old-actual)


def gaussian(n,k):
    if not 0 <= k <= n: return 0
    a=b=1
    for j in range(k):
        a *= (1<<(n-j))-1
        b *= (1<<(k-j))-1
    return a//b

if __name__ == '__main__':
    rng=Random(20261219)
    for n in (1,2,3,4,5):
        if n<=2:
            cases=((D,u,v) for D in product(range(1<<n),repeat=n) for u in range(1,1<<n) for v in range(1,1<<n))
        else:
            cases=((tuple(rng.randrange(1<<n) for _ in range(n)),rng.randrange(1,1<<n),rng.randrange(1,1<<n)) for _ in range(200 if n<=4 else 100))
        count=added=removed=0
        for D,u,v in cases:
            a,b=check(D,u,v)
            count+=1; added+=a; removed+=b
        print('dimension',n,'cases',count,'new subspaces',added,'lost subspaces',removed,flush=True)
    for n in range(2,8):
        D=edit((0,)*n,1,2)
        sizes=[sum(len(W)==1<<j and not inv(W,D) for W in subspaces(n)) for j in range(1,n)]
        assert sizes==[(1<<(n-1))*gaussian(n-2,j-1) for j in range(1,n)]
        print('rank-one to zero',n,sizes,'total',sum(sizes),flush=True)

    # Characteristic polynomial of a cyclic operator from its first relation.
    def cyclic_polynomial(D,v):
        b=[]; S={0}; x=v
        while x not in S:
            b.append(x); S|={y^x for y in S}; x=act(x,D)
        return len(b),next(i for i in range(1<<len(b)) if act(i,b)==x)

    for n in range(1,4):
        pairs=0; edits=0
        for D in product(range(1<<n),repeat=n):
            for v in range(1,1<<n):
                if len(cyclic(v,D))!=1<<n: continue
                polynomials={cyclic_polynomial(edit(D,u,v),v) for u in range(1<<n)}
                assert polynomials=={(n,i) for i in range(1<<n)}
                pairs+=1; edits+=1<<n
        print('cyclic feedback',n,'pairs',pairs,'edits including zero',edits,flush=True)
