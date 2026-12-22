"""Cover-edge refinement for arbitrary effects on finite ideal lattices.
Independent full-state partition refinement checks the local algorithm.
Python standard library only. Bit s in a policy denotes vocabulary s.
"""
from collections import deque
from functools import lru_cache
from random import Random

class Lattice:
    def __init__(self,n):
        self.n=n; self.v=(1<<n)-1; self.top=(1<<(1<<n))-1
        self.down=[sum(1<<t for t in range(1<<n) if t&s==t) for s in range(1<<n)]
        self.proper=[d^(1<<s) for s,d in enumerate(self.down)]
        self.policies=[p for p in range(1,self.top+1,2)
            if all(not(p>>s&1) or p&d==d for s,d in enumerate(self.down))]
        self.adds={p:[s for s,d in enumerate(self.proper) if not(p>>s&1) and p&d==d] for p in self.policies}
        self.coverage={p:sum(1<<s for s in range(1<<n) if p>>s&1 or p>>(self.v^s)&1) for p in self.policies}
    @lru_cache(None)
    def path(self,a,b):
        # A deterministic chain a -> b, for a subset b.
        assert a&b==a
        out=[]
        while a!=b:
            t=((b&~a)&-(b&~a)).bit_length()-1
            out.append((a,t)); a|=1<<t
        return tuple(out)
    @lru_cache(None)
    def decompose(self,a,b):
        return self.path(a,a|b)+self.path(b,a|b)

class System:
    def __init__(self,L,m,commands):
        self.L=L; self.m=m; self.commands=commands
        self.states=[(r,p) for r in range(m) for p in L.policies]
        self.ids={s:i for i,s in enumerate(self.states)}
        self.obs=[(r,L.coverage[p],tuple(i for i,c in enumerate(commands) if (r,p) in c)) for r,p in self.states]
    def step(self,s,action):
        r,p=s; kind,v=action
        if kind=='g': return r,p|v
        return self.commands[v].get(s)
    def trace(self,s,actions):
        out=[self.obs[self.ids[s]]]
        for a in actions:
            s=self.step(s,a)
            if s is None:
                out.append(None); break
            out.append(self.obs[self.ids[s]])
        return tuple(out)
    def independent(self):
        # All grants, not just elementary context extensions.
        actions=[('g',p) for p in self.L.policies]+[('c',i) for i in range(len(self.commands))]
        transitions=[[self.ids[t] if t is not None else -1 for a in actions if True for t in [self.step(s,a)]] for s in self.states]
        def classify(rows):
            d={}; return [d.setdefault(row,len(d)) for row in rows]
        col=classify(self.obs); depth=0
        while True:
            nxt=classify((col[i],tuple(col[j] if j>=0 else -1 for j in row)) for i,row in enumerate(transitions))
            if nxt==col: return col,depth
            col=nxt; depth+=1
    def local(self):
        L=self.L
        edges=[(r,p,t) for r,p in self.states for t in L.adds[p]]
        rev={e:[] for e in edges}; seeds={}; deps=0; amplified=0; incomparable=0
        def add(src,dst,action):
            nonlocal deps
            rev[dst].append((src,action)); deps+=1
        for e in edges:
            r,p,t=e; q=p|1<<t; a=(r,p); b=(r,q)
            if self.obs[self.ids[a]]!=self.obs[self.ids[b]]:
                seeds[e]=(); continue
            # Elementary context extensions suffice for all grants.
            for u in L.adds[p]:
                if u==t: continue
                new=p|1<<u
                assert t in L.adds[new]
                add(e,(r,new,t),('g',new))
            for i,c in enumerate(self.commands):
                if a not in c: continue
                x,y=c[a],c[b]
                action=('c',i)
                if self.obs[self.ids[x]]!=self.obs[self.ids[y]]:
                    seeds[e]=(action,); continue
                rr,aa=x; ss,bb=y
                assert rr==ss
                if (aa^bb).bit_count()>1: amplified+=1
                if aa&bb not in (aa,bb): incomparable+=1
                for pp,tt in L.decompose(aa,bb): add(e,(rr,pp,tt),action)
        marked=dict(seeds); queue=deque(seeds); order=list(seeds)
        while queue:
            dst=queue.popleft()
            for src,action in rev[dst]:
                if src not in marked:
                    marked[src]=(action,dst); queue.append(src); order.append(src)
        # Build actual distinguishing sequences; choose one of two grants.
        witnesses={}
        for e in order:
            r,p,t=e; a=(r,p); b=(r,p|1<<t)
            if e in seeds:
                w=seeds[e]
            else:
                action,dst=marked[e]; rr,u,v=dst
                tail=witnesses[dst]
                x,y=self.step(a,action),self.step(b,action)
                # The grant joins one successor to the join, and moves the
                # other to one of the endpoints of the distinguished cover.
                for k in (u,u|1<<v):
                    trial=(action,('g',k))+tail
                    if self.trace(a,trial)!=self.trace(b,trial):
                        w=trial; break
                else: raise AssertionError((e,dst))
            assert self.trace(a,w)!=self.trace(b,w)
            witnesses[e]=w
        # Connected components of unmarked covers.
        par=list(range(len(self.states)))
        def find(i):
            while par[i]!=i:
                par[i]=par[par[i]]; i=par[i]
            return i
        for r,p,t in edges:
            if (r,p,t) not in marked:
                a,b=self.ids[r,p],self.ids[r,p|1<<t]
                par[find(a)]=find(b)
        result=[find(i) for i in range(len(par))]
        return result,dict(edges=len(edges),marked=len(marked),dependencies=deps,amplified=amplified,incomparable=incomparable,witnesses=len(witnesses),max_witness=max(map(len,witnesses.values()),default=0))

def same_partition(a,b):
    ab={}; ba={}
    for x,y in zip(a,b):
        if ab.setdefault(x,y)!=y or ba.setdefault(y,x)!=x: return False
    return True

def random_system(L,m,rng):
    states=[(r,p) for r in range(m) for p in L.policies]
    commands=[]
    for i in range(rng.randint(1,4)):
        mode=rng.randrange(5); c={}
        # Arbitrary boolean guards (tables), arbitrary nonmonotone effects.
        for r,p in states:
            if rng.random()<.68:
                if mode==0: dest=(r,p)
                elif mode==1: dest=(rng.randrange(m),rng.choice(L.policies))
                elif mode==2: dest=(r,rng.choice(L.policies))
                elif mode==3: dest=(rng.randrange(m),p)
                else: dest=(r,p|rng.choice(L.policies))
                c[r,p]=dest
        commands.append(c)
    return System(L,m,commands)

def witness():
    L=Lattice(4); a,b,c,d=1,2,4,8; T=a|b; U=a|c
    base=L.down[c|d]|L.down[b|d]|L.down[a]
    i00=base; i10=base|1<<T; i01=base|1<<U; i11=i10|1<<U
    # At r=0, one command amplifies T into both T and U at r=1.
    amp={(0,p):(1,i11 if p>>T&1 else i00) for p in L.policies}
    xor={(1,p):(1,p) for p in L.policies if bool(p>>T&1)!=bool(p>>U&1)}
    sys=System(L,2,[amp,xor]); s=(0,i00); t=(0,i10)
    actions=[('g',p) for p in L.policies]+[('c',0),('c',1)]
    assert sys.trace(s,())==sys.trace(t,())
    assert all(sys.trace(s,(v,))==sys.trace(t,(v,)) for v in actions)
    w=(('c',0),('g',L.down[T]))
    assert sys.trace(s,w)!=sys.trace(t,w)
    aa,bb=sys.step(s,('c',0)),sys.step(t,('c',0))
    assert (aa[1]^bb[1]).bit_count()==2
    # Check local algorithm against independent verifier for this witness.
    out,stats=sys.local(); exact,depth=sys.independent(); assert same_partition(out,exact)
    print('Amplification witness: minimum depth 2; output differs in 2 vocabularies;',stats,flush=True)

def main():
    rng=Random(572019); total={}; counts=0
    for n,rep in [(2,100),(3,80),(4,15)]:
        L=Lattice(n); agg={}; st=0; depth=0
        for j in range(rep):
            S=random_system(L,rng.randint(1,3),rng)
            a,d=S.independent(); b,stats=S.local()
            assert same_partition(a,b),(n,j)
            for k,v in stats.items():
                agg[k]=max(agg.get(k,0),v) if k=='max_witness' else agg.get(k,0)+v
            st+=len(S.states); depth=max(depth,d)
        print(n,rep,'states',st,'max refinement depth',depth,agg,flush=True)
        counts+=rep; total['states']=total.get('states',0)+st
        for k,v in agg.items(): total[k]=max(total.get(k,0),v) if k=='max_witness' else total.get(k,0)+v
    print('TOTAL',counts,total,flush=True)
    witness()

if __name__=='__main__': main()
