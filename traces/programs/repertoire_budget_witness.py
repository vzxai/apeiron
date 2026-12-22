"""Finite verification of budgeted rectangular repertoire selection.
Only standard library. Precision measured above the baseline b.
"""
from itertools import combinations
from random import Random


def potential(n, edges, h):
    # Independent Bellman relaxation on the coordinate propagation graph.
    m = list(h)
    for _ in range(n):
        old = m[:]
        for x, y, c in edges:
            m[x] = max(m[x], m[y]-c)
        if m == old:
            return m
    assert all(m[x] >= m[y]-c for x,y,c in edges)
    return m


def digit_closure(n, edges, m0, H):
    # Directed dependencies between digit requirements.
    outgoing = {}
    for x in range(n):
        for k in range(2,H+1):
            outgoing.setdefault((x,k), []).append((x,k-1))
    for x,y,c in edges:
        for k in range(c+1,H+1):
            outgoing.setdefault((y,k), []).append((x,k-c))
    seen = {(x,k) for x in range(n) for k in range(1,m0[x]+1)}
    stack = list(seen)
    while stack:
        for v in outgoing.get(stack.pop(), ()):
            if v not in seen:
                seen.add(v)
                stack.append(v)
    return seen


def masks(n):
    for mask in range(1 << n):
        yield [i for i in range(n) if (mask >> i) & 1]


def clique_instance(n, edges):
    # A singleton B; source graph root -> selectors -> element nodes.
    # Propagation reverses source graph. Each selector has n-1 elements.
    D=n-1
    deg=[0]*n
    old=[]
    end=n+1
    for i,j in edges:
        old += [(end,i+1,1),(end,j+1,1)]
        end+=1
        deg[i]+=1; deg[j]+=1
    for i in range(n):
        for _ in range(D-deg[i]):
            old.append((end,i+1,1))
            end+=1
    candidates=[(i+1,0,1) for i in range(n)]
    return end,old,candidates,[3]+[0]*(end-1)


def verify_clique_reduction():
    graphs=selections=decisions=0
    for n in range(2,6):
        all_edges=list(combinations(range(n),2))
        for E_idx in masks(len(all_edges)):
            E={all_edges[i] for i in E_idx}
            N,old,candidates,h=clique_instance(n,E)
            m=potential(N,old,h)
            assert sum(m)==3
            graphs+=1
            costs=[]
            for S in masks(n):
                mp=potential(N,old+[candidates[i] for i in S],h)
                cost=sum(mp)-sum(m)
                within=sum((i,j) in E for i,j in combinations(S,2))
                assert cost==len(S)*(n+1)-within
                costs.append((len(S),cost))
                selections+=1
            for k in range(1,n+1):
                Q=k*(n+1)-k*(k-1)//2
                feasible=any(size>=k and cost<=Q for size,cost in costs)
                clique=any(all(e in E for e in combinations(S,2)) for S in combinations(range(n),k))
                assert feasible==clique
                decisions+=1
    print('clique graphs:',graphs,'selections:',selections,'decision comparisons:',decisions)


def verify_digit_graph():
    rng=Random(20261219)
    cases=0
    for _ in range(300):
        A=rng.randint(1,4); B=rng.randint(1,4); n=A*B
        def idx(i,j): return i*B+j
        bundles=[]
        for a in range(A):
            for k in range(A):
                if a!=k:
                    c=rng.randint(1,3)
                    bundles.append([(idx(k,j),idx(a,j),c) for j in range(B)])
        for k in range(B):
            for l in range(B):
                if k!=l:
                    c=rng.randint(1,3)
                    bundles.append([(idx(i,k),idx(i,l),c) for i in range(A)])
        rng.shuffle(bundles)
        cut=min(len(bundles),rng.randrange(6))
        old=[e for bundle in bundles[:cut] for e in bundle]
        cand=bundles[cut:cut+5]
        h=[rng.randint(0,6) for _ in range(n)]; H=max(h)
        m=potential(n,old,h)
        for S in masks(len(cand)):
            edges=old+[e for i in S for e in cand[i]]
            mp=potential(n,edges,h)
            closure=digit_closure(n,edges,m,H)
            assert closure=={(x,k) for x in range(n) for k in range(1,mp[x]+1)}
            # All interventions preserving mp may be admitted simultaneously.
            safe=[i for i,bundle in enumerate(cand) if all(mp[x]>=mp[y]-c for x,y,c in bundle)]
            assert set(S)<=set(safe)
            assert potential(n,old+[e for i in safe for e in cand[i]],h)==mp
            cases+=1
    print('digit closure and safe saturation comparisons:',cases)


def verify_priced_example():
    n,old,cand,h=clique_instance(2,{(0,1)})
    base=sum(potential(n,old,h))
    points=sorted(set((sum(potential(n,old+[cand[i] for i in S],h))-base,len(S)) for S in masks(2)))
    assert points==[(0,0),(3,1),(5,2)]
    # 1-3 lambda >= 0 needs lambda<=1/3; >= 2-5 lambda needs lambda>=1/2.
    print('unsupported budget-optimal point:',points[1], 'all points:',points)

if __name__=='__main__':
    verify_clique_reduction()
    verify_digit_graph()
    verify_priced_example()
    print('All assertions passed.')
