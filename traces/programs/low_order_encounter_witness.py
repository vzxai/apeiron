"""Check the low-order encounter theorem by direct subgroup/quotient optimization.
No third party dependencies. All group and orbit calculations are finite.
"""
from itertools import product, combinations
from functools import lru_cache
from collections import Counter
from random import Random

class Model:
    def __init__(self,p,m,s):
        self.p,self.m,self.s=p,m,s
        self.mod=(p*p,)*m+(p,)*s
        self.zero=(0,)*(m+s)
        self.A=frozenset(product(*(range(x) for x in self.mod)))
        self.top_all=frozenset(product(range(p),repeat=m+s))
        self.trivial=frozenset([self.zero])
        self.cyclics=sorted(set(self.cyclic(x) for x in self.A if self.scale(p,x)!=self.zero),key=lambda v:sorted(v))
    def add(self,x,y):
        return tuple((a+b)%n for a,b,n in zip(x,y,self.mod))
    def scale(self,i,x):
        return tuple(i*a%n for a,n in zip(x,self.mod))
    @lru_cache(None)
    def cyclic(self,x):
        return frozenset(self.scale(i,x) for i in range(self.p**2))
    @lru_cache(None)
    def join(self,U,V):
        return frozenset(self.add(x,y) for x in U for y in V)
    @lru_cache(None)
    def top(self,U):
        return frozenset(tuple(x%self.p for x in v) for v in U)
    @lru_cache(None)
    def topjoin(self,U,V):
        return frozenset(tuple((a+b)%self.p for a,b in zip(x,y)) for x in U for y in V)
    @lru_cache(None)
    def subgroups(self,V):
        seen={self.trivial}; todo=[self.trivial]
        while todo:
            U=todo.pop()
            for x in V-U:
                W=self.join(U,self.cyclic(x))
                if W not in seen: seen.add(W); todo.append(W)
        return seen
    @lru_cache(None)
    def options(self,V):
        # Independent enumeration of possible target orbit duals.
        opts={}
        for U in self.subgroups(V):
            T=self.top(U)
            cost=len(U) if len(T)>1 else 0
            opts[T]=min(opts.get(T,10**9),cost)
        return opts
    def direct(self,Vs,b):
        # Source orbit types from actual ordered b-tuples of orbit labels.
        # Count orbits by the product orbit cardinality / joint orbit cardinality.
        counts=Counter()
        for labels in product(range(len(Vs)+1),repeat=b):
            V=self.trivial; count=1
            for i in labels:
                if i:
                    W=Vs[i-1]; V=self.join(V,W); count*=len(W)
            assert count%len(V)==0
            if len(V)>1: counts[V]+=count//len(V)
        dp={self.trivial:0}
        for V,count in counts.items():
            # No optimum needs more than r copies of any type: every used
            # target orbit must add a top direction not supplied by others.
            for _ in range(min(count,self.m+self.s)):
                nxt=dict(dp)
                for T,c in dp.items():
                    for U,d in self.options(V).items():
                        W=self.topjoin(T,U)
                        nxt[W]=min(nxt.get(W,10**9),c+d)
                dp=nxt
        return 1+dp[self.top_all]
    def code_dimensions(self,Vs):
        # Use one generator per inherited cyclic subgroup; compute low-order
        # distinctions from low-weight words in the high-coordinate kernel.
        gs=[min(x for x in V if self.scale(self.p,x)!=self.zero) for V in Vs]
        n=len(gs); p=self.p
        low=[set() for _ in range(n+1)]
        for c in product(range(p),repeat=n):
            if any(sum(c[i]*gs[i][j] for i in range(n))%p for j in range(self.m)):
                continue
            z=tuple(sum(c[i]*gs[i][j] for i in range(n))%p for j in range(self.m,self.m+self.s))
            low[sum(x!=0 for x in c)].add(z)
        W={(0,)*self.s}; dims=[]
        for Z in low:
            for z in Z:
                W={tuple((a+j*v)%p for a,v in zip(x,z)) for x in W for j in range(p)}
            d=0; size=len(W)
            while size>1: assert size%p==0; size//=p; d+=1
            dims.append(d)
        return dims
    def verify(self,Vs):
        V=self.trivial
        for W in Vs: V=self.join(V,W)
        if V!=self.A:return None
        dims=self.code_dimensions(Vs); checks=0
        for b in range(1,len(Vs)+1):
            expected=1+self.p**2*(self.m+self.s)-(self.p**2-self.p)*dims[b]
            actual=self.direct(Vs,b)
            assert actual==expected,(self.p,self.m,self.s,Vs,b,dims,actual,expected)
            checks+=1
        return checks

def main():
    rng=Random(20261219)
    for p,m,s in [(2,1,1),(2,1,2),(2,2,1),(3,1,1)]:
        M=Model(p,m,s); tests=checks=0
        for n in range(m+s,min(len(M.cyclics),m+s+1)+1):
            families=list(combinations(M.cyclics,n))
            if len(families)>50: families=rng.sample(families,50)
            for Vs in families:
                c=M.verify(Vs)
                if c is not None: tests+=1;checks+=c
        print(f'p={p}, m={m}, s={s}: {tests} faithful families, {checks} copy-budget comparisons',flush=True)
    # Explicit unbounded-gap family. Independently inspect all coefficient
    # tuples for small m, using the single linear dependency construction.
    for p in (2,3):
        for m in range(1,7):
            valid=[]
            for c in product(range(p),repeat=m+1):
                if c[-1] and all((x+c[-1])%p==0 for x in c[:-1]):
                    valid.append(sum(x!=0 for x in c))
            assert min(valid)==m+1
    print('12 explicit dependency checks; all assertions passed.')
if __name__=='__main__': main()
