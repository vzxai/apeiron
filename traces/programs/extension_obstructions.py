"""Finite GF(2) checks of cyclic feedback and extension obstruction formulas.
No external dependencies. Integers encode row vectors and binary polynomials.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from random import Random


def deg(a): return a.bit_length()-1

def pmul(a,b):
    z=0
    while b:
        if b&1: z^=a
        a<<=1; b>>=1
    return z

def divmodp(a,b):
    assert b
    z=0
    while a and deg(a)>=deg(b):
        d=deg(a)-deg(b); z^=1<<d; a^=b<<d
    return z,a

def rem(a,b): return divmodp(a,b)[1]

def gcd(a,b):
    while b: a,b=b,rem(a,b)
    return a

def act(x,A):
    y=0
    while x:
        bit=x&-x; y^=A[deg(bit)]; x^=bit
    return y

def evalp(x,f,A):
    y=0
    while f:
        if f&1: y^=x
        x=act(x,A); f>>=1
    return y

def span(xs):
    S={0}
    for x in xs:
        if x not in S: S|={s^x for s in S}
    return frozenset(S)

def basis(S):
    B=[]; W={0}
    for x in sorted(S):
        if x not in W:
            B.append(x); W|={y^x for y in W}
    return B

def companion(p):
    n=deg(p); return tuple([1<<(i+1) for i in range(n-1)]+[p^(1<<n)])

def direct_sum(fs):
    rows=[]; off=0
    for f in fs:
        rows.extend(x<<off for x in companion(f)); off+=deg(f)
    return tuple(rows)

def matrix(A,B,C):
    k=len(A); return tuple(A)+tuple(b^(c<<k) for b,c in zip(B,C))

def cyclic_coords(A):
    k=len(A); chain=[1]
    for _ in range(k): chain.append(act(chain[-1],A))
    coord={x:y for y in range(1<<k) for x in [act(y,chain[:-1])]}
    assert len(coord)==1<<k
    return coord,(1<<k)^coord[chain[-1]]

def extension_data(A,B,C,fs):
    k=len(A); coords,p=cyclic_coords(A); D=matrix(A,B,C)
    bs=[]; off=0
    for f in fs:
        z=evalp(1<<(k+off),f,D)
        assert z<1<<k
        bs.append(coords[z]); off+=deg(f)
    residues=tuple(rem(b,gcd(p,f)) for b,f in zip(bs,fs))
    return p,bs,residues,coords

def edit(A,B,u):
    k=len(A); return tuple(a^((u>>i)&1) for i,a in enumerate(A)),tuple(b^((u>>(k+i))&1) for i,b in enumerate(B))

@lru_cache(None)
def subspaces(n):
    known={frozenset({0})}; frontier=list(known)
    while frontier:
        W=frontier.pop()
        for x in range(1,1<<n):
            if x not in W:
                T=W|frozenset(y^x for y in W)
                if T not in known: known.add(T); frontier.append(T)
    return tuple(known)

def inv(W,A): return all(act(x,A) in W for x in basis(W))

def cyclic_decomp(S,C):
    # Brute search direct cyclic summands, independent of polynomial factorization.
    if len(S)==1: return []
    for x in sorted(S-{0}):
        ch=[x]; T=span(ch); y=act(x,C)
        while y not in T:
            ch.append(y); T=span(ch); y=act(y,C)
        coeff=next(i for i in range(1<<len(ch)) if act(i,ch)==y)
        f=(1<<len(ch))^coeff
        if T==S: return [(x,f)]
        for U in subspaces(len(C)):
            if U<=S and len(U)*len(T)==len(S) and len(U&T)==1 and inv(U,C):
                rest=cyclic_decomp(U,C)
                if rest is not None: return [(x,f)]+rest
    return None

def predicted_fibers(A,B,C,fs):
    k,q=len(A),len(C); p,bs,_,coords=extension_data(A,B,C,fs)
    # Compute every fiber size by polynomial obstruction pullback/pushout.
    ans={}
    for g in range(1,1<<(k+1)):
        if rem(p,g): continue
        N=span(evalp(1,pmul(g,1<<i),A) for i in range(k-deg(g)))
        for S in subspaces(q):
            if not inv(S,C): continue
            summands=cyclic_decomp(S,C); assert summands is not None
            ok=True; h=0
            for s,f in summands:
                d=gcd(g,f); h+=deg(d); b=0; off=0
                for fj,bj in zip(fs,bs):
                    a=(s>>off)&((1<<deg(fj))-1); off+=deg(fj)
                    c,r=divmodp(pmul(f,a),fj); assert r==0
                    b^=pmul(c,bj)
                ok &= rem(b,d)==0
            ans[N,S]=(1<<h) if ok else 0
    return ans

def direct_fibers(A,B,C):
    k,q=len(A),len(C); D=matrix(A,B,C); mask=(1<<k)-1
    ans=Counter()
    for W in subspaces(k+q):
        if inv(W,D):
            N=frozenset(x for x in W if x<=mask)
            S=frozenset(x>>k for x in W)
            ans[N,S]+=1
    return ans

def random_fs(rng,q):
    fs=[]
    while q:
        n=rng.randint(1,q); fs.append((1<<n)|rng.randrange(1<<n)); q-=n
    return fs

def main():
    rng=Random(20261219)
    models=edits=classes=split_choices=0
    for k in range(1,5):
        for q in range(1,5):
            if k+q>7: continue
            for _ in range(5):
                fs=random_fs(rng,q); C=direct_sum(fs)
                A=companion((1<<k)|rng.randrange(1<<k)); B=tuple(rng.randrange(1<<k) for _ in range(q))
                groups=Counter()
                for u in range(1<<(k+q)):
                    AA,BB=edit(A,B,u); p,bs,z,_=extension_data(AA,BB,C,fs)
                    groups[p,z]+=1; edits+=1
                    if not any(z): split_choices+=1
                for p in range(1<<k,1<<(k+1)):
                    ds=[deg(gcd(p,f)) for f in fs]; e=sum(ds)
                    for z in product(*(range(1<<d) for d in ds)):
                        assert groups.pop((p,z))==1<<(q-e)
                        classes+=1
                assert not groups; models+=1
    fiber_models=fibers=submodules=0
    for k in range(1,4):
        for q in range(1,4):
            if k+q>5: continue
            for _ in range(6):
                fs=random_fs(rng,q); C=direct_sum(fs)
                A=companion((1<<k)|rng.randrange(1<<k)); B=tuple(rng.randrange(1<<k) for _ in range(q))
                A,B=edit(A,B,rng.randrange(1<<(k+q)))
                expected=predicted_fibers(A,B,C,fs); actual=direct_fibers(A,B,C)
                assert {key:v for key,v in expected.items() if v}==dict(actual)
                fiber_models+=1; fibers+=len(expected); submodules+=sum(actual.values())
    print(f'Feedback models: {models}; feedback vectors: {edits}; target polynomial/class pairs: {classes}; split choices: {split_choices}')
    print(f'Fiber models: {fiber_models}; attachment fibers checked: {fibers}; invariant subspaces independently enumerated: {submodules}')
    # In the simple/simple case, every nonsplit extension has exactly the
    # same embedded invariant lattice; only one feedback splits it.
    simple_models=simple_trials=0
    for k,p in [(1,3),(2,7),(3,11)]:
        A=C=companion(p); fs=[p]
        # Vary an unknown baseline feedback, then every possible trial.
        for hidden in range(1<<k):
            B=tuple((hidden>>i)&1 for i in range(k))
            hits=[]
            for trial in range(1<<k):
                BB=tuple(b^((trial>>i)&1) for i,b in enumerate(B))
                D=matrix(A,BB,C)
                lattice={W for W in subspaces(2*k) if inv(W,D)}
                R=frozenset(range(1<<k)); zero=frozenset({0}); full=frozenset(range(1<<(2*k)))
                if lattice!={zero,R,full}:
                    hits.append(trial)
                    assert len(lattice)==3+(1<<k)
                simple_trials+=1
            assert hits==[hidden]; simple_models+=1
    print(f'Simple/simple hidden classes: {simple_models}; full-lattice feedback trials: {simple_trials}')
    print('All assertions passed.')

if __name__=='__main__': main()
