"""Finite checks for complementary blind-subspace repair.
Vectors are binary integers; subspaces are frozensets of vectors.
No external dependencies. Mathematical bounds are proved separately.
"""
from itertools import combinations
from functools import lru_cache
from math import comb

@lru_cache(None)
def spaces(n,h):
    if h==0: return (frozenset({0}),)
    out=set()
    for W in spaces(n,h-1):
        for v in range(1,1<<n):
            if v not in W:
                out.add(W|frozenset(v^w for w in W))
    return tuple(sorted(out,key=lambda W:tuple(sorted(W))))

def complement_match(n,h):
    left,right=spaces(n,h),spaces(n,n-h)
    adj=[[j for j,B in enumerate(right) if len(W&B)==1] for W in left]
    assert all(len(a)==1<<(h*(n-h)) for a in adj)
    owner={}
    def augment(i,seen):
        for j in adj[i]:
            if j in seen: continue
            seen.add(j)
            if j not in owner or augment(owner[j],seen):
                owner[j]=i
                return True
        return False
    for i in range(len(left)): assert augment(i,set())
    assert len(owner)==len(left)==len(right)
    return len(left)

def graph(cols,h):
    W={0}
    for i,b in enumerate(cols):
        v=(1<<i)|(b<<h)
        W|={w^v for w in W}
    return frozenset(W)

def cols_of(W,h):
    return tuple(next(w>>h for w in W if w&((1<<h)-1)==1<<i) for i in range(h))

def check_dichotomy(n,h):
    t=n-h; B=frozenset(b<<h for b in range(1<<t)); count=0
    for W in spaces(n,h):
        if len(W&B)!=1: continue
        for H in spaces(n,h-1):
            if not H<=W: continue
            seen=set()
            for b in B-{0}:
                coset={b^v for v in H}
                assert not (coset&seen or coset&W)
                bad=H|coset
                assert len(bad)==1<<h and len(bad&B)>1
                seen|=coset; count+=1
    return count

def blocks(h,s):
    groups=[]; start=0
    for i in range(s):
        size=h//s+(i<h%s)
        k=(size+1).bit_length()-1; L=(1<<k)-1
        groups.append(tuple(range(start,start+L)))
        start+=size
    return groups

def syndrome(cols,group):
    z=0
    for j,i in enumerate(group,1):
        if cols[i]&1: z^=j
    return z

def center(cols,groups):
    cols=list(cols)
    for group in groups:
        z=syndrome(cols,group)
        if z: cols[group[z-1]]^=1
    return tuple(cols)

def verifier(W,cols,h,groups):
    """Actual membership-query verifier, returns accept and query count."""
    vec=[(1<<i)|(b<<h) for i,b in enumerate(cols)]
    used=set(i for group in groups for i in group)
    q=0
    for i,v in enumerate(vec):
        if i not in used:
            q+=1
            if v not in W: return False,q
    for group in groups:
        extra=1<<h
        for i in group: extra^=vec[i]
        queries=[vec[i] for i in group]+[extra]
        q+=len(queries)
        if sum(v in W for v in queries)<len(group): return False,q
    return True,q

def check_code(n,h,s):
    groups=blocks(h,s); t=n-h
    Wlist=spaces(n,h); B=frozenset(b<<h for b in range(1<<t))
    good={cols_of(W,h):W for W in Wlist if len(W&B)==1}
    centers={center(c,groups) for c in good}
    save=sum((len(g)+1).bit_length()-1 for g in groups)
    assert len(centers)==1<<(h*t-save)
    checks=0
    for c in centers:
        assert c in good and center(c,groups)==c
        for W in Wlist:
            expected=len(W&B)==1 and center(cols_of(W,h),groups)==c
            a,q=verifier(W,c,h,groups)
            assert q<=h+s and a==expected
            checks+=1
    return len(good),len(centers),save,checks

if __name__=='__main__':
    match=0; cosets=0
    for n in range(2,6):
        for h in range(1,n):
            match+=complement_match(n,h)
            cosets+=check_dichotomy(n,h)
    print('Matched blind-subspace instances:',match)
    print('Bad-alternative cosets checked:',cosets)
    total=0
    for n,h,s in [(4,2,1),(5,2,1),(5,3,1),(6,3,1),(6,3,2)]:
        G,C,save,checks=check_code(n,h,s); total+=checks
        print(f'n={n} h={h} t={n-h} s={s}: good={G}, centers={C}, savings={save}, checks={checks}')
    print('Membership verifier checks:',total)
    print('All assertions passed.')
