"""Exact comparison bases for total finite unary combining operations.
No external dependencies. Brute-force tests use all partitions on five states.
"""
from itertools import combinations, product
from functools import lru_cache
from random import Random
from collections import Counter


def policies(n):
    return [p for p in range(1,1<<(1<<n),2)
            if all(not (p>>s&1) or all(p>>t&1 for t in range(1<<n) if t&s==t)
                   for s in range(1<<n))]

class Geometry:
    def __init__(self,n,ops):
        self.n=n; self.ops=ops
        self.edges=list(combinations(range(n),2))
        self.index={e:i for i,e in enumerate(self.edges)}
    def bits(self,m):
        while m:
            l=m&-m; yield l.bit_length()-1; m^=l
    def partition(self,m):
        p=list(range(self.n))
        def root(x):
            while p[x]!=x:
                p[x]=p[p[x]]; x=p[x]
            return x
        for i in self.bits(m):
            a,b=self.edges[i]; p[root(a)]=root(b)
        return tuple(root(i) for i in range(self.n))
    @lru_cache(None)
    def close(self,m):
        p=self.partition(m)
        return sum(1<<i for i,(a,b) in enumerate(self.edges) if p[a]==p[b])
    def principal(self,e):
        seen={e}; todo=[e]
        while todo:
            a,b=todo.pop()
            for f in self.ops:
                u,v=sorted((f[a],f[b]))
                if u!=v and (u,v) not in seen:
                    seen.add((u,v)); todo.append((u,v))
        return self.close(sum(1<<self.index[p] for p in seen))
    def compatible(self,m):
        for i in self.bits(m):
            a,b=self.edges[i]
            for f in self.ops:
                u,v=sorted((f[a],f[b]))
                if u!=v and not m>>self.index[u,v]&1: return False
        return True
    def basis(self):
        pcs=[self.principal(e) for e in self.edges]
        unique=sorted(set(pcs),key=int.bit_count)
        J={}
        for theta in unique:
            lower=0
            for x in unique:
                if x!=theta and x&theta==x: lower|=x
            lower=self.close(lower)
            if lower!=theta: J[theta]=lower
        query=path=0
        for theta,lower in J.items():
            query |= 1<<pcs.index(theta)
            current=lower
            for i in self.bits(theta&~lower):
                if not current>>i&1:
                    assert pcs[i]==theta
                    path|=1<<i
                    current=self.close(current|1<<i)
            assert current==theta
        assert path.bit_count()==sum(len(set(self.partition(lo)))-len(set(self.partition(th))) for th,lo in J.items())
        for theta in unique:
            union=0
            for j in J:
                if j&theta==j: union|=j
            assert self.close(union)==theta
            assert self.close(path&theta)==theta
        return pcs,J,query,path


def verify_small():
    P=policies(2); n=len(P)
    upper=[[j for j,b in enumerate(P) if a&b==a] for a in P]
    stats=Counter(); witness=None
    for f in product(*upper):
        g=Geometry(n,[f]); pcs,J,q,b=g.basis()
        all_masks=range(1<<len(g.edges))
        congr=[m for m in all_masks if g.close(m)==m and g.compatible(m)]
        qm=min((m.bit_count() for m in all_masks if len({c&m for c in congr})==len(congr)))
        bm=min((m.bit_count() for m in all_masks if all(g.close(m&c)==c for c in congr)))
        assert qm==q.bit_count() and bm==b.bit_count()
        stats[qm,bm]+=1
        if witness is None and qm<bm:
            witness=(P,f,qm,bm)
        g.close.cache_clear()
    print('all inflationary single maps on 5 policies:',sum(stats.values()))
    print('(query,path) counts:',sorted(stats.items()))
    print('separation witness:',witness)
    return stats


def chain_example():
    g=Geometry(3,[(1,2,2)])
    pcs,J,q,b=g.basis()
    print('chain example:',pcs,'join irreducibles:',len(J),'query:',q.bit_count(),'path:',b.bit_count())
    print('primitive two-member principal comparisons:',[e for e,t in zip(g.edges,pcs) if sum(x==g.partition(t)[e[0]] for x in g.partition(t))==2])
    print('minimum path bases:',[[g.edges[i] for i in g.bits(m)] for m in range(8) if m.bit_count()==b.bit_count() and all(g.close(m&t)==t for t in set(pcs))])
    g.close.cache_clear()


def sample_large():
    P=policies(3); n=len(P); rng=Random(417)
    upper=[[j for j,b in enumerate(P) if a&b==a] for a in P]
    stats=Counter(); checks=0
    for _ in range(40):
        ops=[tuple(rng.choice(u) for u in upper) for _ in range(rng.randint(1,3))]
        g=Geometry(n,ops); pcs,J,q,b=g.basis()
        # Independent congruence closure by iterating whole classes, not orbit pairs.
        for i,e in enumerate(g.edges):
            m=1<<i
            while True:
                new=g.close(m)
                for j in g.bits(new):
                    a,c=g.edges[j]
                    for f in ops:
                        u,v=sorted((f[a],f[c]))
                        if u!=v: new|=1<<g.index[u,v]
                new=g.close(new)
                if new==m: break
                m=new
            assert m==pcs[i]; checks+=1
        stats[q.bit_count(),b.bit_count()]+=1
        g.close.cache_clear()
    print('19-policy systems:',sum(stats.values()),'independent principal checks:',checks)
    print('query range:',min(a for a,b in stats),max(a for a,b in stats),'path range:',min(b for a,b in stats),max(b for a,b in stats))
    print('strict separation:',sum(c for (a,b),c in stats.items() if a<b))

def further_examples():
    g=Geometry(3,[(1,2,0)])
    pcs,J,q,b=g.basis()
    assert q.bit_count()==1 and b.bit_count()==2
    print('three-cycle query/path:',q.bit_count(),b.bit_count())
    g.close.cache_clear()
    g=Geometry(5,[(1,4,2,3,4)])
    pcs,J,q,b=g.basis()
    bases=[m for m in range(1024) if m.bit_count()==b.bit_count()
           and all(g.close(m&t)==t for t in set(pcs))]
    assert q.bit_count()==b.bit_count()==5 and len(bases)==2
    print('full five-policy witness: two minimum path bases of size 5')
    print([[g.edges[i] for i in g.bits(m)] for m in bases])
    g.close.cache_clear()

if __name__=='__main__':
    chain_example(); verify_small(); sample_large(); further_examples()
