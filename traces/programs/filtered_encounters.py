"""Verify filtered encounter compression for finite abelian p-groups.
Only standard library. Direct optimizer enumerates actual subgroups and
source orbit multiplicities; prediction uses modular cancellation tests.
"""
from itertools import product, combinations
from functools import lru_cache
from random import Random
from math import prod


def span(vs, p, r):
    W = {tuple([0]*r)}
    for v in vs:
        W = {tuple((x+a*y)%p for x,y in zip(w,v)) for w in W for a in range(p)}
    return frozenset(W)


def predict(p, exps, vs, b):
    e=max(exps); n=len(vs); r=len(exps)
    ds=[0]
    for j in range(1,e):
        images=[]
        for z in range(1,min(b,n)+1):
            for J in combinations(range(n),z):
                # Solve the cancellation congruences at their required powers.
                # Only coefficients modulo p**(e-j) can affect them.
                for cs in product(range(p**(e-j)),repeat=z):
                    if all(sum(c*vs[i][a] for c,i in zip(cs,J)) % p**max(0,h-j)==0
                           for a,h in enumerate(exps)):
                        images.append(tuple(sum(c*vs[i][a] for c,i in zip(cs,J))%p for a in range(r)))
        W=span(images,p,r)
        d=0; size=len(W)
        while size>1: size//=p; d+=1
        ds.append(d)
    ds.append(r)
    return 1+sum(p**j*(ds[j]-ds[j-1]) for j in range(1,e+1)),tuple(ds)


class Direct:
    def __init__(self,p,exps,vs):
        self.p=p; self.exps=exps; self.r=len(exps); self.n=len(vs)
        self.mods=tuple(p**h for h in exps)
        self.elements=list(product(*(range(m) for m in self.mods)))
        index={v:i for i,v in enumerate(self.elements)}
        self.add=[[index[tuple((a+b)%m for a,b,m in zip(x,y,self.mods))] for y in self.elements] for x in self.elements]
        self.vi=tuple(index[v] for v in vs)
        self.red=[tuple(a%p for a in x) for x in self.elements]
        self.zero=frozenset([0]); self.zred=frozenset([tuple([0]*self.r)])
        self.fullred=frozenset(product(range(p),repeat=self.r))
    @lru_cache(None)
    def extend(self,H,x):
        if x in H:return H
        out=set(H); y=x
        while y not in H:
            out.update(self.add[y][a] for a in H); y=self.add[y][x]
        return frozenset(out)
    @lru_cache(None)
    def subgroups(self,V):
        seen={self.zero}; todo=[self.zero]
        while todo:
            H=todo.pop()
            for x in V-H:
                J=self.extend(H,x)
                if J not in seen:seen.add(J);todo.append(J)
        return tuple(seen)
    @lru_cache(None)
    def choices(self,V):
        out={self.zred:0}
        for H in self.subgroups(V):
            W=frozenset(self.red[x] for x in H)
            out[W]=min(out.get(W,10**9),len(H))
        return out
    @lru_cache(None)
    def join(self,W,Z):
        return frozenset(tuple((x+y)%self.p for x,y in zip(a,b)) for a in W for b in Z)
    def solve(self,b):
        counts={}
        # Enumerate products of actual inherited orbit types, including fixed.
        for I in product(range(-1,self.n),repeat=b):
            V=self.zero; size=1
            for i in I:
                if i!=-1:V=self.extend(V,self.vi[i]);size*=max(self.mods)
            if len(V)>1:counts[V]=counts.get(V,0)+size//len(V)
        dp={self.zred:0}
        for V,c in counts.items():
            # At most r nontrivial useful target orbits in an optimum:
            # a redundant orbit can be sent to the fixed point.
            for _ in range(min(c,self.r)):
                new=dict(dp)
                for W,cost in dp.items():
                    for Z,cost2 in self.choices(V).items():
                        U=self.join(W,Z);new[U]=min(new.get(U,10**9),cost+cost2)
                dp=new
        return 1+dp[self.fullred]


def main():
    rng=Random(20261219); cases=checks=0
    samples=[(2,(3,3,1),[(1,0,0),(1,0,1),(0,1,0)]),
             (2,(3,3,1),[(1,0,0),(1,2,1),(0,1,0)])]
    for p,exps,N in [(2,(3,1),30),(2,(3,2),30),(2,(3,2,1),25),(2,(3,3,1),25),(3,(3,1),12)]:
        r=len(exps); e=max(exps); count=0
        while count<N:
            n=r+rng.randrange(2)
            vs=[tuple(rng.randrange(p**h) for h in exps) for _ in range(n)]
            if any(not any(v[i]%p for i,h in enumerate(exps) if h==e) for v in vs):continue
            if len(span([tuple(a%p for a in v) for v in vs],p,r))!=p**r:continue
            samples.append((p,exps,vs)); count+=1
    for idx,(p,exps,vs) in enumerate(samples):
        direct=Direct(p,exps,vs); curve=[]
        for b in range(1,min(len(vs),3)+1):
            pred,ds=predict(p,exps,vs,b); actual=direct.solve(b)
            assert pred==actual,(p,exps,vs,b,pred,actual,ds)
            curve.append((b,pred,ds));checks+=1
        if idx<2: print('carry witness',idx,curve)
        cases+=1
    print('verified families:',cases,'copy-budget comparisons:',checks)

if __name__=='__main__':main()
