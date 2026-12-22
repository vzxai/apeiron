"""Finite binary-linear checks for equivariant compression of feedback records.
All polynomials and vectors are bitsets; no external packages required.
"""
from random import Random

def deg(x): return x.bit_length()-1

def rem(x,p):
    while x and deg(x)>=deg(p): x ^= p << (deg(x)-deg(p))
    return x

def gcd(a,b):
    while b: a,b=b,rem(a,b)
    return a

def mul(a,b):
    x=0
    while b:
        if b&1: x^=a
        a<<=1; b>>=1
    return x

def basis(xs):
    d={}
    for x in xs:
        while x:
            i=deg(x)
            if i in d: x^=d[i]
            else: d[i]=x; break
    return d

def null(rows,n):
    d=basis(rows)
    for i in range(n):
        if i in d: continue
        x=1<<i
        for j,r in sorted(d.items()):
            if (x&r).bit_count()%2: x^=1<<j
        yield x

def obs(k,q,f=None):
    for p in range(1<<k,1<<(k+1)):
        if f is not None: gs={gcd(p,f)}
        elif q>=k: gs={p}
        else: gs={gcd(p,g) for g in range(1<<q,1<<(q+1))}
        for g in gs-{1}:
            cols=[rem((p>>(k-i))<<j,g) for i in range(k) for j in range(q)]
            for s in range(deg(g)):
                yield sum(((c>>s)&1)<<i for i,c in enumerate(cols))

def action(x,a,f,k,q):
    mask=(1<<q)-1
    return sum(rem(mul(a,(x>>(i*q))&mask),f)<<(i*q) for i in range(k))

def unit_span(f,q):
    if f&1==0 and f.bit_count()%2==0:
        return [1]+[(1<<i)^2 for i in range(2,q)]
    return [1<<i for i in range(q)]

def hull(k,q,f,K,units):
    return basis(action(x,a,f,k,q) for x in K for a in units)

def check(k,q,f,K,brute=False):
    U=unit_span(f,q)
    if brute:
        actual=basis(a for a in range(1,1<<q) if gcd(a,f)==1)
        assert len(actual)==len(U)==len(basis([*actual.values(),*U]))
        U=list(actual.values())
    G=hull(k,q,f,K,U)
    # Independently obtain the fixed-historical-quotient response kernel.
    rows=list(obs(k,q,f))
    assert all(not (x&r).bit_count()%2 for x in G.values() for r in rows)
    retained=k*q-len(G)
    target=len(basis(rows))
    if q>=(1<<(k+1)) or (q>=(1<<(k+1))-1 and len(U)==q):
        assert retained==target,(k,q,f,retained,target)
    return retained,target

if __name__=='__main__':
    count=0; exact=0; extra=0
    for k in range(1,4):
        for q in range(1,8):
            K=list(null(obs(k,q),k*q))
            for f in range(1<<q,1<<(q+1)):
                r,t=check(k,q,f,K,True)
                count+=1; exact+=r==t; extra+=r>t
    print('Exhaustive small families:',count,'match fixed quotient:',exact,'strictly larger:',extra)
    rng=Random(20261219); total=0
    for k in range(1,5):
        q=1<<(k+1)
        K=list(null(obs(k,q),k*q))
        results={}
        fs=[1<<q,(1<<q)|1,(1<<q)|(1<<(q-1)),(1<<q)|2|1]
        fs += [(1<<q)|rng.getrandbits(q) for _ in range(30)]
        for f in fs:
            r,t=check(k,q,f,K)
            assert r==t
            total+=1; results[r]=results.get(r,0)+1
        print('Saturated k,q:',k,q,'remaining bit histogram:',sorted(results.items()))
    print('Saturated families:',total)
    print('All assertions passed.')
