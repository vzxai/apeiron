"""Verify collective restoration over Z/p^(d+1); Python standard library.
All operations are column updates, scheduled in disjoint-position rounds.
No external scratch beyond the original 2r positions.
"""
from itertools import product
from random import Random


def schedule(edges):
    rounds, used = [], []
    for i,j,a in edges:
        assert i != j
        for k, u in enumerate(used):
            if i not in u and j not in u:
                rounds[k].append((i,j,a)); u.update((i,j)); break
        else:
            rounds.append([(i,j,a)]); used.append({i,j})
    return rounds


def inv(rounds, mod):
    return [[(i,j,-a % mod) for i,j,a in round_] for round_ in reversed(rounds)]


def isolate(G,F,H,mod):
    # [G,F H F^-1]
    return G+F+H+inv(F,mod)+inv(G,mod)+F+inv(H,mod)+inv(F,mod)


def execute(N, rounds, mod):
    cols = [{i:1} for i in range(N)]
    for round_ in rounds:
        seen = set()
        for i,j,a in round_:
            assert i != j and i not in seen and j not in seen
            assert a % mod
            seen.update((i,j))
            src, dst = cols[i], cols[j]
            for k,v in src.items():
                w=(dst.get(k,0)+a*v)%mod
                if w: dst[k]=w
                elif k in dst: del dst[k]
    return cols


def check(N, rounds, mod, expected):
    cols=execute(N,rounds,mod)
    want=[{i:1} for i in range(N)]
    for i,j,a in expected:
        assert i!=j
        v=(want[j].get(i,0)+a)%mod
        if v: want[j][i]=v
        elif i in want[j]: del want[j][i]
    assert cols == want
    return sum(map(len,rounds)),len(rounds)


def ceil_log2(n):
    return (n-1).bit_length()


def tree(leaves, root, free, gather):
    """A full balanced binary tree, with leaf depths and internal edges."""
    leaf, internal = [], []
    def visit(xs,node,dep):
        assert len(xs)>=2
        k=len(xs)//2
        for ys in (xs[:k],xs[k:]):
            if len(ys)==1:
                child=ys[0]
                leaf.append((child,node,dep+1) if gather else (node,child,dep+1))
            else:
                child=next(free)
                internal.append((child,node,dep+1) if gather else (node,child,dep+1))
                visit(ys,child,dep+1)
    visit(leaves,root,0)
    return leaf,internal


def tree_block(r, S, T, p, d):
    assert min(len(S),len(T))>=2
    mod=p**(d+1)
    free=iter(sorted(set(range(2*r))-set(S)-set(T)))
    root=next(free)
    sx,si=tree(S,root,free,True)
    tz,ti=tree(T,root,free,False)
    hs=max(z for _,_,z in sx); ht=max(z for _,_,z in tz)
    assert hs==ceil_log2(len(S)) and ht==ceil_log2(len(T))
    assert d>=hs+ht
    G=schedule([(i,j,p**(1+hs-z+d-hs-ht)) for i,j,z in sx])
    H=schedule([(i,j,p**(1+ht-z)) for i,j,z in tz])
    F=[]
    for z in sorted(set(z for _,_,z in si),reverse=True):
        F+=schedule([(i,j,p) for i,j,k in si if k==z])
    for z in sorted(set(z for _,_,z in ti)):
        F+=schedule([(i,j,p) for i,j,k in ti if k==z])
    rounds=isolate(G,F,H,mod)
    assert sum(map(len,rounds))==6*(len(S)+len(T))-16
    assert len(rounds)<=8*(hs+ht)-8
    return rounds


def tree_full(r,p,d):
    assert r>=4
    mod=p**(d+1)
    S=[list(range(r//2)),list(range(r//2,r))]
    T=[list(range(r,r+r//2)),list(range(r+r//2,2*r))]
    rounds=[]
    for s,t in product(S,T):
        rounds+=tree_block(r,s,t,p,d)
    w,depth=check(2*r,rounds,mod,[(i,j,p**d) for i in range(r) for j in range(r,2*r)])
    assert w==24*r-64
    return w,depth


def grid_block(r,S,T,p,d,h):
    """Padded coordinate exchange, with disjoint scratch for each layer."""
    R=1<<ceil_log2(max(len(S),len(T)))
    assert h<=R and h&(h-1)==0
    b=max(1,R//h**(d-1))
    a=[h]; rest=R//(h*b)
    for i in range(d-2):
        z=min(rest,h); a.append(z); rest//=z
    assert rest==1 and b<=h
    src=list(product(*[range(z) for z in a],range(b)))
    assert len(src)==R
    # Drop x1 and introduce v; replace x_i by y_i for i>=2;
    # finish by replacing u with y1.
    layers=[src]
    mid=list(product(*[range(z) for z in a[1:]],range(b),range(b)))
    layers.extend([mid]*(d-1)); layers.append(src)
    free=iter(sorted(set(range(2*r))-set(S)-set(T)))
    ids=[dict(zip(src,S))]
    for mid_ in layers[1:-1]:
        ids.append({z:next(free) for z in mid_})
    ids.append(dict(zip(src,T)))
    edges=[set() for _ in range(d)]
    # Build exactly the paths required by the retained endpoints.
    for s,t in product(src[:len(S)],src[:len(T)]):
        x=s[:-1]; u=s[-1]; y=t[:-1]; v=t[-1]
        path=[s]
        for z in range(d-1):
            path.append(tuple(y[i] if i<=z else x[i] for i in range(1,d-1))+(u,v))
        path.append(t)
        for l in range(d): edges[l].add((ids[l][path[l]],ids[l+1][path[l+1]],p))
    # Confirm unique paths before invoking the ring calculation.
    for s in S:
        state={s:1}
        for es in edges:
            nxt={}
            for i,j,_ in es:
                if i in state: nxt[j]=nxt.get(j,0)+state[i]
            state=nxt
        assert state=={t:1 for t in T}
    factors=[schedule(sorted(es)) for es in edges]
    F=[round_ for factor in factors[1:-1] for round_ in factor]
    rounds=isolate(factors[0],F,factors[-1],p**(d+1))
    assert sum(map(len,rounds)) <= (4*d-4)*R*b
    assert len(rounds) <= (4*d-4)*(2*h-1)
    return rounds


def grid_full(r,p,d,h):
    S=[list(range(r//2)),list(range(r//2,r))]
    T=[list(range(r,r+r//2)),list(range(r+r//2,2*r))]
    rounds=[]
    for s,t in product(S,T):
        rounds+=grid_block(r,s,t,p,d,h)
    return check(2*r,rounds,p**(d+1),[(i,j,p**d) for i in range(r) for j in range(r,2*r)])


def random_chain(rng):
    ell=rng.randint(2,7); sizes=[rng.randint(1,4) for _ in range(ell+1)]
    starts=[0]
    for z in sizes: starts.append(starts[-1]+z)
    N=starts[-1]; p=rng.choice((2,3,5)); d=ell+rng.randint(0,3); mod=p**(d+1)
    edges=[]
    for l in range(ell):
        edges.append([(i,j,p*rng.randint(1,p**(d-1))) for i in range(starts[l],starts[l+1]) for j in range(starts[l+1],starts[l+2]) if rng.random()<.6])
    factors=[schedule(es) for es in edges]
    F=[round_ for factor in factors[1:-1] for round_ in factor]
    rounds=isolate(factors[0],F,factors[-1],mod)
    expected=[]
    for s in range(sizes[0]):
        state={s:1}
        for es in edges:
            nxt={}
            for i,j,a in es:
                nxt[j]=(nxt.get(j,0)+state.get(i,0)*a)%mod
            state=nxt
        expected.extend((s,t,a) for t,a in state.items() if a)
    return check(N,rounds,mod,expected)


def main():
    rng=Random(20261219)
    totals=[0,0,0]
    for _ in range(300):
        w,_=random_chain(rng); totals[0]+=w
    trees=[]
    for p in (2,3):
        for r in list(range(4,26))+[32,64,127,128,256,512]:
            for extra in (0,3):
                d=2*ceil_log2((r+1)//2)+extra
                w,D=tree_full(r,p,d); trees.append((p,r,d,w,D)); totals[1]+=w
    grids=[]
    for p in (2,3):
        for r in (8,12,17,24,31,32,48,63,64,96,128):
            R=1<<ceil_log2((r+1)//2)
            for d in (2,3,4,5,6):
                for j in range(1,R.bit_length()):
                    h=1<<j
                    if h<d or h**d<d*r: continue
                    # Each subblock pads to its own R; ensure h fits it.
                    if h>(1<<ceil_log2(r//2)): continue
                    w,D=grid_full(r,p,d,h); grids.append((p,r,d,h,w,D)); totals[2]+=w
    print('random chains',300,'operations',totals[0])
    print('tree cases',len(trees),'operations',totals[1])
    print('grid cases',len(grids),'operations',totals[2])
    for r in (16,64,128,256,512):
        print('tree example',next(x for x in trees if x[0]==2 and x[1]==r))
    print('all assertions passed')

if __name__=='__main__': main()
