"""Exact m=3,r=2 verification frontier at q=3,4,5.
Python standard library. Row-major bit positions 0,...,8, least significant first.
Run --quick for the explicit 2-bit construction; --roots A B for an exact
search of orbit indices A,...,B-1 (split the full search if desired).
Without flags the script verifies the construction and all ten root orbits.
"""
from itertools import combinations, product
from functools import lru_cache
import argparse

m=3; r=2; n=9; N=1<<n
ALL=(1<<N)-1

def valid(x):
    return ((x^(x>>3))&3)==0 and sum((x>>i)&1 for i in (2,5,6,7,8))%2==0

V=[x for x in range(N) if valid(x)]
E=sum(1<<x for x in V)
queries=[]; descriptions=[]
for orient in range(2):
    for i in range(m):
        line=[i*m+j if orient==0 else j*m+i for j in range(m)]
        for t in range(r+1 if orient==0 else r,m+1):
            for pos in combinations(line,t):
                mask=sum(1<<j for j in pos)
                for vals in product((0,1),repeat=t):
                    v=sum(b<<j for b,j in zip(vals,pos))
                    queries.append(sum(1<<x for x in range(N) if x&mask==v))
                    descriptions.append(tuple(zip(pos,vals)))
assert len(V)==64 and len(queries)==84 and len(set(queries))==84

# A concrete sound depth-five verifier. A node is (query_index,yes,no).
# True = accept, None = reject.
TREE=(74, (18, (53, (9, (0, True, None), (4, True, None)), (34, (6, True, None), (2, True, None))), (15, (20, (6, True, None), (7, True, None)), (55, (3, True, None), None))), (7, (42, (81, (62, True, None), (55, True, None)), (23, (14, True, None), (15, True, None))), (43, (77, (62, True, None), (63, True, None)), None)))
TRANSLATIONS=(63,150,269,420)
EXPECTED=(63,123,159,160,169,178,187,219,246,255,287,347,383,447,479,507)

def verify(x,cert):
    """Only receives environmental answers to translated legal conjunctions."""
    shift=TRANSLATIONS[cert]
    node=TREE; count=0
    while isinstance(node,tuple):
        k,yes,no=node
        # To ask about x XOR shift, flip the specified values, not the support.
        ask=tuple((i,b^((shift>>i)&1)) for i,b in descriptions[k])
        assert ask in descriptions
        answer=all(((x>>i)&1)==b for i,b in ask)
        count+=1
        node=yes if answer else no
    return node is True,count

def quick():
    base=[x for x in range(N) if verify(x^TRANSLATIONS[0],0)[0]]
    assert tuple(base)==EXPECTED
    maxq=0; populations=[]
    for cert,shift in enumerate(TRANSLATIONS):
        assert valid(shift)
        accepted=set()
        for x in range(N):
            y,q=verify(x,cert);maxq=max(maxq,q)
            assert q<=5
            assert y==((x^shift) in EXPECTED)
            if y:
                assert valid(x);accepted.add(x)
        populations.append(accepted)
    assert all(len(p)==16 for p in populations)
    assert set.union(*populations)==set(V)
    assert sum(map(len,populations))==len(V)
    print('All 2048 input-certificate checks passed; max depth',maxq)
    print('Four disjoint accepting populations of size 16; all 64 valid inputs covered.')

@lru_cache(None)
def capacity(S,d):
    """Exact optimum on domain S; a node may reject any or all valid inputs."""
    v=(S&E).bit_count()
    if not v or S&~E==0: return v
    if not d: return 0
    if d==1:
        best=0
        for Q in queries:
            A=S&Q; B=S^A
            if A and not A&~E: best=max(best,A.bit_count())
            if B and not B&~E: best=max(best,B.bit_count())
        return best
    best=0;seen=set()
    for Q in queries:
        A=S&Q;B=S^A
        if not A or not B or A in seen or B in seen:continue
        seen.add(A)
        va=(A&E).bit_count();vb=v-va
        if va>vb:A,B=B,A;va,vb=vb,va
        a=capacity(A,d-1)
        if a+vb<=best:continue
        best=max(best,a+capacity(B,d-1))
        if best==v:break
    return best

# Orbit representatives and independently calculated child capacities.
# Valid XOR translations and swaps of the first two rows/columns preserve
# the valid family and the complete legal query language.
REPS=(10,17,41,54,74,36,66,80,26,24)
CHILDREN=((8,6),(8,6),(0,5),(8,6),(8,8),(10,5),(6,6),(7,6),(0,6),(8,4))

def orbit_check():
    descset=set(descriptions);all_orbits=[]
    for i in REPS:
        orb=set()
        for x in V:
            for sr,sc in product((0,1),repeat=2):
                d=[]
                for pos,b in descriptions[i]:
                    a,c=divmod(pos,m)
                    p=m*(a^sr if a<2 else a)+(c^sc if c<2 else c)
                    d.append((p,b^((x>>pos)&1)))
                orb.add(tuple(sorted(d)))
        assert orb<=descset
        all_orbits.append(orb)
    assert set.union(*all_orbits)==descset
    assert sum(map(len,all_orbits))==len(descset)
    print('84 legal queries partition into ten certified root orbits.')

def exact(start,stop):
    for j in range(start,stop):
        Q=queries[REPS[j]]
        pair=(capacity(Q,4),capacity(ALL^Q,4))
        assert pair==CHILDREN[j],(j,pair,CHILDREN[j])
        print('orbit',j,'query',descriptions[REPS[j]],'capacities',pair,'total',sum(pair),flush=True)
        capacity.cache_clear()
    if start==0 and stop==10:
        assert max(map(sum,CHILDREN))==16
        print('Exact five-query capacity = 16; two certificate bits necessary and sufficient.')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--quick',action='store_true')
    ap.add_argument('--roots',type=int,nargs=2,default=(0,10))
    args=ap.parse_args()
    quick();orbit_check()
    if not args.quick:exact(*args.roots)
