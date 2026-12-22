from itertools import combinations
from collections import deque
from random import Random

def subset(a,b): return a & b == a

def policies(n):
    return [p for p in range(1,1<<(1<<n),2) if all(not (p>>t&1) or all(p>>u&1 for u in range(1<<n) if subset(u,t)) for t in range(1<<n))]

def principal(t): return sum(1<<u for u in range(t+1) if subset(u,t))

def primitive(a,b,gens):
    if subset(b,a): a,b=b,a
    if subset(a,b):
        return not any(subset(g,b) and a < (a|g) and (a|g)!=b for g in gens)
    return all(subset(g,a)==subset(g,b) for g in gens)

def split(a,b,gens):
    if subset(b,a): a,b=b,a
    if subset(a,b):
        return next((a|g for g in gens if subset(g,b) and (a|g) not in (a,b)),None)
    for g in gens:
        if subset(g,a) and not subset(g,b): return b|g
        if subset(g,b) and not subset(g,a): return a|g
    return None

def edge(a,b): return tuple(sorted((a,b)))

def decompose(a,b,gens):
    if a==b: return []
    z=split(a,b,gens)
    if z is None: return [edge(a,b)]
    assert (a^z).bit_count() < (a^b).bit_count() and (z^b).bit_count() < (a^b).bit_count()
    return decompose(a,z,gens)+decompose(z,b,gens)

def principal_class(a,b,ps,gens):
    # Generate the least equivalence respecting all grant generators.
    pairs={edge(a,b)}; todo=list(pairs)
    while todo:
        u,v=todo.pop()
        for g in gens:
            e=edge(u|g,v|g)
            if e not in pairs: pairs.add(e); todo.append(e)
    adj={p:set() for p in ps}
    for u,v in pairs: adj[u].add(v); adj[v].add(u)
    seen={a}; todo=[a]
    while todo:
        for v in adj[todo.pop()]-seen: seen.add(v); todo.append(v)
    return seen

def classes(ps, obs, actions):
    states=list(range(len(obs)))
    def label(keys):
        d={}; return [d.setdefault(k,len(d)) for k in keys]
    c=label(obs)
    while True:
        d=label((c[i],tuple(-1 if j is None else c[j] for j in actions[i])) for i in states)
        if c==d: return c
        c=d

def verify_system(ps,gens,obs,acts):
    idx={p:i for i,p in enumerate(ps)}; n=len(ps); m=len(obs)//n
    # All actions, including the generating grants.
    actions=[tuple(r*n+idx[p|g] for g in gens)+tuple(acts[r*n+i]) for r in range(m) for i,p in enumerate(ps)]
    c=classes(ps,obs,actions)
    basis=[(r,a,b) for r in range(m) for a,b in combinations(ps,2) if primitive(a,b,gens)]
    rev={e:set() for e in basis}; marked=set()
    for e in basis:
        r,a,b=e; i=r*n+idx[a]; j=r*n+idx[b]
        if obs[i]!=obs[j]: marked.add(e); continue
        for u,v in zip(actions[i],actions[j]):
            if u is None or v is None:
                if u!=v: marked.add(e)
                continue
            ru,iu=divmod(u,n); rv,iv=divmod(v,n)
            if ru!=rv: marked.add(e); continue
            for x,y in decompose(ps[iu],ps[iv],gens): rev[ru,x,y].add(e)
    todo=list(marked)
    while todo:
        for e in rev[todo.pop()]-marked: marked.add(e); todo.append(e)
    for r in range(m):
        for a,b in combinations(ps,2):
            assert (c[r*n+idx[a]]!=c[r*n+idx[b]]) == any((r,x,y) in marked for x,y in decompose(a,b,gens))
    return len(basis),len(marked)

def main():
    rng=Random(193); tests=pair_checks=systems=edges=live=0
    for n in (2,3,4):
        ps=policies(n); pairs=list(combinations(ps,2)); X=(1<<n)-1
        print('n',n,'policies',len(ps),'pairs',len(pairs),flush=True)
        for name,gs in [('none',[]),('singletons',[principal(1<<i) for i in range(n)]),('proper principals',[principal(t) for t in range(1,X)]),('all principals',[principal(t) for t in range(1,X+1)]),('one full grant',[principal(X)])]:
            count=sum(primitive(a,b,gs) for a,b in pairs)
            print(' ',name,count,flush=True)
        # Independently construct principal congruences for all pairs (small alphabets), sampled pairs otherwise.
        for k in range(30 if n<4 else 15):
            gs=rng.sample(ps,rng.randrange(min(len(ps),8)+1))
            selected=pairs if n<4 else rng.sample(pairs,200)
            for a,b in selected:
                cls=principal_class(a,b,ps,gs)
                assert primitive(a,b,gs)==(len(cls)==2)
                for u,v in decompose(a,b,gs): assert len(principal_class(u,v,ps,gs))==2
                pair_checks+=1
            tests+=1
        for k in range(25 if n<4 else 10):
            gs=rng.sample(ps,rng.randrange(min(len(ps),8)+1)); m=2; obs=[]; acts=[]
            for r in range(m):
                for p in ps:
                    # coverage of complementary cuts, observed configuration, enabled command bits
                    available=tuple(rng.random()<.8 for _ in range(2))
                    obs.append((r,tuple(bool(p>>t&1 or p>>(X^t)&1) for t in range(1<<n)),available))
                    acts.append([rng.randrange(m*len(ps)) if ok else None for ok in available])
            a,b=verify_system(ps,gs,obs,acts); systems+=1; edges+=a; live+=b
    print('principal systems',tests,'pair checks',pair_checks,'transition systems',systems,'basis edges',edges,'marked',live,flush=True)
if __name__=='__main__': main()

def verify_conditional(ps, grants, enabled, obs, acts):
    n=len(ps); m=len(obs)//n; idx={p:i for i,p in enumerate(ps)}
    def common(r,a,b): return [g for k,g in enumerate(grants) if enabled[r*n+idx[a]][k] and enabled[r*n+idx[b]][k]]
    def dec(r,a,b):
        if a==b: return []
        z=split(a,b,common(r,a,b))
        if z is None: return [(r,*edge(a,b))]
        return dec(r,a,z)+dec(r,z,b)
    actions=[tuple(r*n+idx[p|g] if enabled[r*n+i][k] else None for k,g in enumerate(grants))+tuple(acts[r*n+i]) for r in range(m) for i,p in enumerate(ps)]
    obs=[(o,tuple(en)) for o,en in zip(obs,enabled)]
    c=classes(ps,obs,actions)
    basis=[(r,a,b) for r in range(m) for a,b in combinations(ps,2) if primitive(a,b,common(r,a,b))]
    rev={e:set() for e in basis}; marked=set()
    for e in basis:
        r,a,b=e; i=r*n+idx[a]; j=r*n+idx[b]
        if obs[i]!=obs[j]: marked.add(e); continue
        for u,v in zip(actions[i],actions[j]):
            if u is None or v is None:
                if u!=v: marked.add(e)
                continue
            ru,iu=divmod(u,n); rv,iv=divmod(v,n)
            if ru!=rv: marked.add(e); continue
            for f in dec(ru,ps[iu],ps[iv]): rev[f].add(e)
    todo=list(marked)
    while todo:
        for e in rev[todo.pop()]-marked: marked.add(e); todo.append(e)
    for r in range(m):
        for a,b in combinations(ps,2):
            assert (c[r*n+idx[a]]!=c[r*n+idx[b]]) == any(e in marked for e in dec(r,a,b))
    return len(basis),len(marked)

def conditional_main():
    rng=Random(194); systems=edges=live=0
    for n in (2,3,4):
        ps=policies(n); X=(1<<n)-1
        for k in range(20 if n<4 else 6):
            gs=rng.sample(ps,min(5,len(ps))); m=2; obs=[]; acts=[]; enabled=[]
            for r in range(m):
                for p in ps:
                    available=tuple(rng.random()<.75 for _ in range(2))
                    obs.append((r,tuple(bool(p>>t&1 or p>>(X^t)&1) for t in range(1<<n)),available))
                    acts.append([rng.randrange(m*len(ps)) if ok else None for ok in available])
                    enabled.append(tuple(rng.random()<.6 for _ in gs))
            a,b=verify_conditional(ps,gs,enabled,obs,acts); systems+=1; edges+=a; live+=b
    print('conditional systems',systems,'basis edges',edges,'marked',live,flush=True)
if __name__=='__main__': conditional_main()
