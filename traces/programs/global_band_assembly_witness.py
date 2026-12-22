"""Finite exact checks of aligned-cluster assembly; not a prime asymptotic test."""
from itertools import combinations_with_replacement, product
from math import isqrt
from collections import defaultdict

CLUSTERS = (((100,108),(200,216),(300,324)),
            ((125,130),(250,260),(375,390)))
CAP = 4
K = 4

def prime(n):
    return n >= 2 and all(n%d for d in range(2,isqrt(n)+1))
def vp(m,p):
    ans=0
    while m:
        m//=p; ans+=m
    return ans

def test(clusters, cap, K):
    bands=[(g,a,b) for g,C in enumerate(clusters) for a,b in C]
    primes=[(i,p) for i,(g,a,b) in enumerate(bands) for p in range(a,b+1) if prime(p)]
    gen=sorted({(i,k*p) for i,(g,a,b) in enumerate(bands) for j,p in primes
                for k in range(1,K+1) if a<=k*p<=b})
    assert all(p*p>m for _,p in primes for _,m in gen)
    constants={}
    for i,(g,a,b) in enumerate(bands):
        for j,(h,c,d) in enumerate(bands):
            if g!=h:
                assert a//d==b//c
                constants[i,j]=a//d
    def records(gens, obs):
        out={}; histories=0
        for k in range(cap+1):
            for seq in combinations_with_replacement(gens,k):
                histories+=1
                N=tuple(sum(i==j for i,m in seq) for j in range(len(bands)))
                vals=tuple(sum(vp(m,p) for i,m in seq) for j,p in obs)
                key=N,vals; cost=sum(m for i,m in seq)
                out[key]=min(out.get(key,cost),cost)
        return out,histories
    global_,histories=records(gen,primes)
    local=[]
    for g in range(len(clusters)):
        r,_=records([x for x in gen if bands[x[0]][0]==g],
                    [x for x in primes if bands[x[0]][0]==g])
        local.append(r)
    reconstructed={}; tuples=0
    for combo in product(*(r.items() for r in local)):
        N=tuple(sum(key[0][i] for key,cost in combo) for i in range(len(bands)))
        if sum(N)>cap: continue
        tuples+=1
        iters=[iter(key[1]) for key,cost in combo]
        vals=tuple(next(iters[bands[j][0]])+sum(N[i]*constants[i,j] for i in range(len(bands)) if (i,j) in constants) for j,p in primes)
        key=N,vals; cost=sum(c for key,c in combo)
        assert key not in reconstructed
        reconstructed[key]=cost
    assert reconstructed==global_
    raw={}; mult=defaultdict(int)
    for (N,vals),c in global_.items():
        raw[vals]=min(raw.get(vals,c),c); mult[vals]+=1
    # Verify weighted inequalities with common integer denominator for weight 2^-cost.
    maxcost=max(global_.values())
    z_aug=sum(1<<(maxcost-c) for c in global_.values())
    z_raw=sum(1<<(maxcost-c) for c in raw.values())
    assert z_raw<=z_aug<=max(mult.values())*z_raw
    print('bands',len(bands),'observation primes',len(primes),'generators',len(gen))
    print('cross-cluster constant pairs',len(constants),'direct histories',histories)
    print('local tuples',tuples,'augmented records',len(global_),'unaugmented records',len(raw))
    print('maximum total-vector ambiguity',max(mult.values()),'all assertions passed')
if __name__=='__main__': test(CLUSTERS,CAP,K)
