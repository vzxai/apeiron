"""Exact finite checks for grounding through trusted transport cycles.
Matrices are tuples of binary column vectors. No external dependencies.
"""
from itertools import product
from functools import lru_cache

def apply(a,x):
    y=0
    while x:
        b=x&-x; y^=a[b.bit_length()-1]; x^=b
    return y

def mul(a,b): return tuple(apply(a,x) for x in b)
def ident(m): return tuple(1<<i for i in range(m))
def plus(a,b): return tuple(x^y for x,y in zip(a,b))
def rank(a):
    d={}
    for v in a:
        while v:
            i=v.bit_length()-1
            if i in d: v^=d[i]
            else: d[i]=v; break
    return len(d)
@lru_cache(None)
def gl(m):
    def extend(a):
        if len(a)==m: yield a; return
        for v in range(1,1<<m):
            if rank(a+(v,))==len(a)+1: yield from extend(a+(v,))
    return tuple(extend(()))
def inv(a):
    lookup={apply(a,x):x for x in range(1<<len(a))}
    return tuple(lookup[1<<i] for i in range(len(a)))
def centralizer(m,*ts):
    return [d for d in gl(m) if all(mul(d,t)==mul(t,d) for t in ts)]
def fixed(m,ds):
    return {v for v in range(1<<m) if all(apply(d,v)==v for d in ds)}
def predicted_fixed(m,t):
    # Nullity increments of powers of T-I count 1-primary blocks
    # whose lengths are at least the power. Last increment gives the
    # multiplicity of the largest 1-primary Jordan block.
    n=plus(t,ident(m)); a=ident(m); prev=0; last=0
    for k in range(1,m+1):
        a=mul(a,n); cur=m-rank(a)
        if cur==prev: break
        last=cur-prev; prev=cur
    return 2 if last==1 else 1

def jordan(blocks):
    a=[]; offset=0
    for b in blocks:
        for j in range(b): a.append((1<<(offset+j)) ^ ((1<<(offset+j-1)) if j else 0))
        offset+=b
    return tuple(a)

def test_network():
    # Exhaustively check every possible triple of local gauge matrices.
    m=2; gs=gl(m); I=ident(m); t=jordan([2]); f=tuple(reversed(I))
    p=gs[2]; q=gs[4]; p2=mul(q,p)
    # Grounded spanning path 0->1->2, plus up to two loops at node 2.
    for k in range(3):
        loops=[t,f][:k]; edges=[(0,1,p),(1,2,q)]+[(2,2,a) for a in loops]
        actual={ds for ds in product(gs,repeat=3) if all(mul(ds[j],a)==mul(a,ds[i]) for i,j,a in edges)}
        transported=[mul(mul(inv(p2),a),p2) for a in loops]
        expected={(d,mul(mul(p,d),inv(p)),mul(mul(p2,d),inv(p2))) for d in centralizer(m,*transported)}
        assert actual==expected
        print('network loops',k,'residual gauges',len(actual),'assignments checked',len(gs)**3)

if __name__=='__main__':
    total=0
    for m in (2,3,4):
        gs=gl(m); I=ident(m); T=jordan([m]); F=tuple(reversed(I))
        ts=gs if m<4 else tuple(dict.fromkeys([I,T,F,jordan([2,2]),jordan([3,1]),jordan([2,1,1])]+[gs[i] for i in range(0,len(gs),997)]))
        distribution={}
        for t in ts:
            ds=centralizer(m,t); observed=len(fixed(m,ds)); predicted=predicted_fixed(m,t)
            assert observed==predicted,(m,t,observed,predicted)
            distribution[observed]=distribution.get(observed,0)+1
        assert len(centralizer(m,T))==2**(m-1)
        assert fixed(m,centralizer(m,T))=={0,1}
        assert centralizer(m,T,F)==[I]
        total+=len(ts)
        print('dimension',m,'GL size',len(gs),'single-loop matrices checked',len(ts),'fixed set sizes',distribution,'Jordan centralizer',2**(m-1),'two-loop centralizer',1)
    print('single-loop total',total)
    test_network()
    print('All assertions passed.')
