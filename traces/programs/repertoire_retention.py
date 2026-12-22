from itertools import combinations_with_replacement, product
from collections import Counter, defaultdict
from math import comb


def rank(xs):
    piv = {}
    for x in xs:
        while x:
            j = x.bit_length()-1
            if j in piv: x ^= piv[j]
            else:
                piv[j] = x
                break
    return len(piv)


def gaussian(n,k):
    if not 0 <= k <= n: return 0
    a=b=1
    for i in range(k):
        a *= (1 << (n-i))-1
        b *= (1 << (k-i))-1
    return a//b


def extension_count(m,k,l):
    total=0
    for j in range(l+1):
        mu=(-1)**(l-j)*2**((l-j)*(l-j-1)//2)
        z=mu*gaussian(l,j)*2**(k*(l-j))
        for c in m: z *= comb(c+2**j-1,2**j-1)
        total+=z
    return total


def profile(xs,d):
    m=[0]*(1<<d)
    for x in xs: m[x]+=1
    return tuple(m)


def contract(xs,k): return profile((x&((1<<k)-1) for x in xs),k)

def support(m,u): return sum(c for a,c in enumerate(m) if (a&u).bit_count()%2)

def two_count(m,x,y,k):
    lo=[max(0,a+b-c) for a,b,c in zip(x,y,m)]
    hi=[min(a,b) for a,b in zip(x,y)]
    ans=1
    for a,b in zip(lo,hi): ans*=max(0,b-a+1)
    bad=0
    for ell in range(1<<k):
        if all((a+b==c if (ell&i).bit_count()%2 else a==b)
               for i,(a,b,c) in enumerate(zip(x,y,m))): bad+=1
    return ans-bad

counts=Counter()
for d in range(1,5):
    for t in range(d,7 if d<4 else 6):
        ext=[Counter() for k in range(d)]
        diamonds=Counter()
        for xs in combinations_with_replacement(range(1<<d),t):
            if rank(xs)!=d: continue
            counts['full_rank_profiles']+=1
            for k in range(d): ext[k][contract(xs,k)]+=1
            if d>=2:
                k=d-2; mask=(1<<k)-1; m=contract(xs,k)
                x=tuple(sum((z&mask)==i and bool(z&(1<<k)) for z in xs) for i in range(1<<k))
                y=tuple(sum((z&mask)==i and bool(z&(1<<(k+1))) for z in xs) for i in range(1<<k))
                diamonds[m,x,y]+=1
        for k,fs in enumerate(ext):
            for m,num in fs.items():
                assert extension_count(m,k,d-k)==num
                counts['extension_fibers']+=1
            # Also check rank-impossible fibers by enumerating all old profiles.
            for xs in combinations_with_replacement(range(1<<k),t):
                if rank(xs)!=k: continue
                m=profile(xs,k)
                assert extension_count(m,k,d-k)==fs[m]
                counts['all_extension_checks']+=1
        for (m,x,y),num in diamonds.items():
            assert two_count(m,x,y,d-2)==num
            counts['diamond_fibers']+=1
# All marginal pairs, including incompatible full-rank joins.
for k in range(3):
    for t in range(k+2,6):
        expected=Counter()
        for xs in combinations_with_replacement(range(1<<(k+2)),t):
            if rank(xs)!=k+2: continue
            mask=(1<<k)-1; m=contract(xs,k)
            x=tuple(sum((z&mask)==i and bool(z&(1<<k)) for z in xs) for i in range(1<<k))
            y=tuple(sum((z&mask)==i and bool(z&(1<<(k+1))) for z in xs) for i in range(1<<k))
            expected[m,x,y]+=1
        for xs in combinations_with_replacement(range(1<<k),t):
            if rank(xs)!=k: continue
            m=profile(xs,k)
            splits=[x for x in product(*(range(c+1) for c in m)) if rank([a|(bit<<k) for a,c in enumerate(m) for bit,count in enumerate((c-x[a],x[a])) if count])==k+1]
            for x in splits:
                for y in splits:
                    assert two_count(m,x,y,k)==expected[m,x,y]
                    counts['all_diamond_checks']+=1
# All proper coordinate marginals: one hidden Walsh coefficient.
for d in range(2,6):
    for M in range(1,9):
        mask=(1<<d)-1
        ms=[]
        for c in range(-M,M+1):
            m=tuple(M+c*((-1)**a.bit_count()) for a in range(1<<d))
            if rank(a for a,n in enumerate(m) if n)!=d: continue
            assert all(support(m,u)==M*2**(d-1) for u in range(1,mask))
            ms.append(m)
        assert len(ms)==2*M
        counts['parity_fibers']+=1
        counts['parity_profiles']+=len(ms)
print(dict(counts))
print('diamond example:',two_count((6,6),(3,3),(3,3),1))
print('all assertions passed')
