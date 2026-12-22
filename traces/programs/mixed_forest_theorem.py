from collections import deque, Counter
from fractions import Fraction as F
from itertools import product
from random import Random
from math import prod

rng=Random(192026)
counts=Counter()
def inds(v):
    while v:
        b=v&-v; yield b.bit_length()-1; v^=b

def bfs(t):
    init=tuple(1<<i for i in range(t)); dist={init:0}; queue=deque([init])
    while queue:
        B=queue.popleft(); d=dist[B]
        for i in range(t):
            for j in range(t):
                if i==j: continue
                A=list(B); A[i]^=A[j]; A=tuple(sorted(A))
                if A not in dist: dist[A]=d+1; queue.append(A)
    return dist

def corr(v,r): return prod((r[i] for i in inds(v)),start=F(1))

def check(B, neg, r, W, projections=False):
    t=len(B); n=neg.bit_count(); q=W-n+1
    odds=[v for v in B if (v&neg).bit_count()%2]; assert len(odds)==1
    v=odds[0]; even=[w for w in B if w!=v]
    N=sorted(inds(neg),key=lambda i:(-r[i],i)); root=N[0]; R=r[root]
    P=list(inds(((1<<t)-1)^neg)); c=sum(1<<i not in B for i in P)
    S=set(inds(v&neg)); U=set(inds(v&~neg)); j=(len(S)-1)//2; u=len(U)
    assert q>=j+u
    if projections:
        for J in range(1<<t):
            assert sum((w&J).bit_count()>=2 for w in even)>=max(0,(v&J).bit_count()-1-q+c)
            counts['projection']+=1
    SE=sum((r[i] for i in P),F(0))+R*sum((r[i] for i in N[1:]),F(0))
    delta=SE-sum((corr(w,r) for w in even),F(0))
    assert delta>=0
    m=len(S-{root}); d=max(0,m+u-1-q)
    if not R or d==0:
        high=[]; drop=set(); bound=F(0); loss=F(0); S2=set(S)
        # if R=0, any feasible matching is lossless; choose j disjoint pairs when needed
        if not R and d:
            high=sorted(S-{root})[:d]; low=sorted(S-set(high)-{root})[:d]
        else: low=[]
    else:
        tags=sorted([(r[i]/R,0,i) for i in S-{root}]+[(r[i],1,i) for i in U],key=lambda x:(-x[0],x[1],x[2]))
        chosen=tags[:d]
        bound=R*sum(((1-a)*r[i] for (a,_,_),i in zip(chosen,N[-d:])),F(0))
        assert delta>=bound
        # Verify the determinant assignment and the negative-only filtration directly.
        ref=N[1:]+P; match={}
        def aug(w,seen):
            for i in ref:
                if not (w>>i&1) or i in seen: continue
                seen.add(i)
                if i not in match or aug(match[i],seen): match[i]=w; return True
            return False
        assert all(aug(w,set()) for w in even)
        assert sum(match[i]!=(1<<i) for i in P)==c
        ratios={i:corr(match[i],r)/(R*r[i]) if r[i] else corr(match[i]^(1<<i),r)/R for i in N[1:]}
        # ratio computation independent of zero assigned weights
        for a in sorted({x[0] for x in tags}):
            J=sum(1<<i for a0,_,i in tags if a0<=a)
            D=max(0,J.bit_count()-1-q)
            h=sum((w&J).bit_count()>=2 for w in even)
            assert h>=max(0,J.bit_count()-1-q+c)
            assert sum(z<=a for z in ratios.values())>=D
            counts['threshold']+=1
        high=[i for _,typ,i in chosen if typ==0]; high.sort(key=lambda i:(-r[i],i))
        drop={i for _,typ,i in chosen if typ==1}; dn=len(high)
        available=[i for i in N[1:] if i not in high]
        fill=available[-(m-dn):] if m>dn else []
        S2=set(high+fill)|({root} if root in S else set())
        low=N[-dn:] if dn else []
        assert not (set(low)&set(high)); assert set(low)<=S2
        loss=sum(((R-r[i])*r[k] for i,k in zip(high,low)),F(0))
        assert corr(sum(1<<i for i in S2),r)<=corr(sum(1<<i for i in S),r)
        assert loss+R*r[N[-1]]*sum((1-r[i] for i in drop),F(0))<=bound
        if drop: counts['positive_drop']+=1
    U2=U-drop
    pairs=list(zip(high,low)); assert len(set(high+low))==2*len(pairs)
    edges=[(root,i) for i in N[1:] if i not in low]+pairs
    assert len(edges)==n-1
    adj={i:[] for i in N}
    for i,k in edges: adj[i].append(k); adj[k].append(i)
    # Pick best root by actual tree boundary decomposition and construct the basis.
    def traversal(a):
        parent={a:-1}; order=[a]
        for x in order:
            for y in adj[x]:
                if y not in parent: parent[y]=x; order.append(y)
        assert len(order)==n
        parity={i:int(i in S2)^int(i==a) for i in N}; selected=[]
        for x in reversed(order[1:]):
            if parity[x]: selected.append(x); parity[parent[x]]^=1
        assert parity[a]==0
        return selected,parent,order
    a=min(N,key=lambda a:len(traversal(a)[0])); selected,parent,order=traversal(a)
    A=[1<<i for i in range(t)]; steps=0
    for x in reversed(order[1:]): A[x]^=A[parent[x]]; steps+=1
    for x in selected: A[a]^=A[x]; steps+=1
    for x in U2: A[a]^=A[x]; steps+=1
    assert steps<=W and A[a]==sum(1<<i for i in S2|U2)
    even2=[w for i,w in enumerate(A) if i!=a]
    assert SE-sum((corr(w,r) for w in even2),F(0))==loss
    assert loss+corr(A[a],r)<=delta+corr(v,r)
    counts['replacement']+=1; counts['constructed_ops']+=steps
    if d: counts['deficit']+=1
    if c: counts['missing_positive']+=1
    if any(w.bit_count()>2 for w in even): counts['high_support_even']+=1

# Exhaustive graph, with all parity populations for dimensions <=4.
for t in range(2,6):
    dist=bfs(t); counts['bases']+=len(dist)
    for B,W in dist.items():
        if t==5 and rng.randrange(5): continue
        for neg in range(1,1<<t):
            if t==5 and rng.randrange(3): continue
            if sum((w&neg).bit_count()%2 for w in B)!=1: continue
            r=[F(rng.randrange(11),10) for _ in range(t)]
            check(B,neg,r,W,True)

# Larger explicitly generated histories, beginning with a random tree, then
# changing even columns or the surviving odd direction (including positive ones).
for trial in range(10000):
    n=rng.randrange(3,16); t=n+rng.randrange(1,7); neg=(1<<n)-1
    r=[F(rng.randrange(11),10) for _ in range(t)]
    order=list(range(n)); rng.shuffle(order); a=order[0]; A=[1<<i for i in range(t)]
    parent={order[i]:rng.choice(order[:i]) for i in range(1,n)}
    for x in reversed(order[1:]): A[x]^=A[parent[x]]
    W=n-1; ev=[i for i in range(t) if i!=a]
    for _ in range(rng.randrange(1,n+3)):
        j=rng.choice(ev)
        i=a if rng.random()<.8 else rng.choice([x for x in ev if x!=j])
        A[i]^=A[j]; W+=1
    check(tuple(A),neg,r,W,False)
    counts['larger_histories']+=1
print(dict(counts))
