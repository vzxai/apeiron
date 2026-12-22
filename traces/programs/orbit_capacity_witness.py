from itertools import product, combinations_with_replacement
from random import Random

class Space:
    def __init__(self,p,r):
        self.p,self.r=p,r
        self.v=list(product(range(p),repeat=r))
        self.index={v:i for i,v in enumerate(self.v)}
        self.add=[[self.index[tuple((a+b)%p for a,b in zip(x,y))] for y in self.v] for x in self.v]
        self.zero=frozenset([0]); self.full=frozenset(range(p**r))
        self.dims={p**i:i for i in range(r+1)}
        self.spaces=[self.zero]; seen={self.zero}
        for W in self.spaces:
            for x in range(1,p**r):
                if x in W: continue
                z=0; V=set()
                for _ in range(p):
                    V.update(self.add[y][z] for y in W)
                    z=self.add[z][x]
                V=frozenset(V)
                if V not in seen: seen.add(V); self.spaces.append(V)
        self.ids={W:i for i,W in enumerate(self.spaces)}
        self.dim=[self.dims[len(W)] for W in self.spaces]
        self.z=self.ids[self.zero]; self.f=self.ids[self.full]
        self.sum=[[self.ids[frozenset(self.add[x][y] for x in W for y in V)] for V in self.spaces] for W in self.spaces]
        self.sub=[[i for i,U in enumerate(self.spaces) if U<=W] for W in self.spaces]
    def verify(self,vs):
        # Direct dynamic program over ALL possible target orbit quotients.
        dp={self.z:0}
        for v in vs:
            nxt={}
            for w,cost in dp.items():
                for u in self.sub[v]:
                    x=self.sum[w][u]; val=cost+(len(self.spaces[u]) if u!=self.z else 0)
                    nxt[x]=min(nxt.get(x,10**20),val)
            dp=nxt
        if self.f not in dp: return False
        # Independent rank-capacity formula; enumerate subsets of source orbits.
        n=len(vs); sums=[self.z]*(1<<n)
        for mask in range(1,1<<n):
            low=mask&-mask; i=low.bit_length()-1
            sums[mask]=self.sum[sums[mask^low]][vs[i]]
        ranks=[min(self.dim[sums[m]]+t*(n-m.bit_count()) for m in range(1<<n)) for t in range(self.r+1)]
        f=lambda t: self.p**t if t else 0
        predicted=sum((f(t)-f(t-1))*(ranks[t]-ranks[t-1]) for t in range(1,self.r+1))
        assert ranks[-1]==self.r and predicted==dp[self.f],(vs,ranks,predicted,dp[self.f])
        # Exact capped-dimension ranks, directly via reachable spans.
        for t in range(1,self.r+1):
            possible={self.z}
            for v in vs:
                possible={self.sum[w][u] for w in possible for u in self.sub[v] if self.dim[u]<=t}
            assert max(self.dim[w] for w in possible)==ranks[t]
        return True

def main():
    rng=Random(20261219)
    for p,r,max_n,samples in [(2,2,5,0),(2,3,4,0),(3,2,5,0),(2,4,0,500),(3,3,0,200)]:
        S=Space(p,r); nonzero=[i for i in range(len(S.spaces)) if i!=S.z]
        if samples:
            families=(tuple(rng.choice(nonzero) for _ in range(rng.randint(1,6))) for _ in range(samples))
        else:
            families=(v for n in range(1,max_n+1) for v in combinations_with_replacement(nonzero,n))
        checked=sum(S.verify(vs) for vs in families)
        print(f'p={p}, r={r}: {checked} faithful families verified',flush=True)
if __name__=='__main__': main()
