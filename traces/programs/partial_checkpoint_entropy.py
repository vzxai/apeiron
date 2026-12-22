from itertools import product, permutations, combinations, combinations_with_replacement
from collections import Counter, defaultdict
from math import factorial, prod, log2

# Binary columns encoded as integers. Coordinate permutations act on bits.
def maps(s):
    return [tuple(sum(((x>>i)&1)<<p[i] for i in range(s)) for x in range(1<<s)) for p in permutations(range(s))]

def types(s,b):
    if s==1:return Counter({1:1})
    pm=maps(s); edges=list(combinations(range(s),2)); seen=set(); out=Counter()
    for tree in combinations(edges,s-1):
        reach={0}
        for _ in range(s):
            for i,j in tree:
                if i in reach or j in reach:reach.update((i,j))
        if len(reach)!=s:continue
        for bits in product(range(2),repeat=s-1):
            directed=[(j,i) if z else (i,j) for (i,j),z in zip(tree,bits)]
            for word in permutations(directed):
                for intervals in combinations_with_replacement(range(b),s-1):
                    C=[1<<i for i in range(s)]; seq=[]
                    for l in range(b):
                        for (i,j),q in zip(word,intervals):
                            if q==l:C[j]^=C[i]
                        seq.append(tuple(sorted(C)))
                    seq=tuple(seq)
                    if seq in seen:continue
                    orb=[tuple(tuple(sorted(p[x] for x in Q)) for Q in seq) for p in pm]
                    seen.update(orb)
                    out[sum(x==seq for x in orb)]+=1
    return out

def packed(inv,n,w,rigid_only=False):
    c=max(0,n-w)
    dp={(0,0):1}
    for s,counts in inv.items():
        for a,num in counts.items():
            if rigid_only and a!=1:continue
            # each type with a identical internal automorphisms is separate.
            for _ in range(min(num,n//s)):
                nd={}
                for (k,z),val in dp.items():
                    for m in range(min(c-k,(n-z)//s)+1):
                        key=(k+m,z+s*m); v=val*a**m*factorial(m)
                        nd[key]=min(nd.get(key,v),v)
                dp=nd
    return min(v for (k,z),v in dp.items() if k==c)

# Exhaust all actual ordered elementary words up to w, including all n anchors.
# At checkpoints intersect stabilizers by checking moving permutations directly.
def exhaustive(n,w,b):
    t=2*n; I=tuple(1<<i for i in range(t)); pm=maps(n); low=(1<<n)-1
    ops=[(i,j) for i in range(t) for j in range(t) if i!=j]
    allH=(1<<len(pm))-1; best=factorial(n); cache={}; states=0
    def mask(C):
        key=tuple(sorted(C))
        if key not in cache:
            target=set(key); ans=0
            for j,p in enumerate(pm):
                if all((p[x&low]|(x&~low)) in target for x in key):ans|=1<<j
            cache[key]=ans
        return cache[key]
    def dfs(C,H,used,obs):
        nonlocal best,states
        states+=1
        if obs<b:best=min(best,(H&mask(C)).bit_count())
        if used==w:return
        for i,j in ops:
            D=list(C);D[j]^=D[i];D=tuple(D)
            dfs(D,H,used+1,obs)
            if obs+1<b:dfs(D,H&mask(D),used+1,obs+1)
    dfs(I,allH,0,0)
    return best,states

if __name__=='__main__':
    invs={b:{s:types(s,b) for s in range(1,5)} for b in range(1,4)}
    for b,inv in invs.items():print('inventory',b,dict(inv),flush=True)
    cases=states=0
    for n in range(2,5):
        for b in range(1,4):
            for w in range(0,min(2,n-1)+1):
                got,z=exhaustive(n,w,b); want=packed(invs[b],n,w)
                assert got==want,(n,b,w,got,want)
                cases+=1;states+=z
    print('unrestricted comparisons',cases,'history nodes',states,flush=True)
    # Inventory-based test for nonrigid advantage, restricted to size <=4.
    found=[]
    for b,inv in invs.items():
        for n in range(2,31):
            for w in range(0,n):
                a=packed(inv,n,w);r=packed(inv,n,w,True)
                if a<r:found.append((n,w,b,a,r))
    print('nonrigid improvements (size <=4):',sorted(found)[:12],flush=True)
