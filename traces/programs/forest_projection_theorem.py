"""Exact witnesses for the projected-support and pure-negative forest theorems.
All arithmetic is integer scaled; no external dependencies."""
from collections import deque
from itertools import combinations
from random import Random

def bits(v):
    return [i for i in range(v.bit_length()) if v>>i&1]

def bfs(t):
    start=tuple(1<<i for i in range(t)); D={start:0}; Q=deque([start])
    while Q:
        a=Q.popleft(); w=D[a]
        yield a,w
        for x in a:
            for y in a:
                if x==y:continue
                z=tuple(sorted((set(a)-{x})|{x^y}))
                if z not in D:D[z]=w+1;Q.append(z)

def scaled_weight(v,r,M=100):
    a=1
    for i in range(len(r)):a*=r[i] if v>>i&1 else M
    return a

def check_pure(a,W,r,M=100):
    n=len(r); odd=[x for x in a if x.bit_count()%2]
    if len(odd)!=1:return 0
    v=odd[0]; ev=[x for x in a if x!=v]; q=W-(n-1)
    assert q>=(v.bit_count()-1)//2
    J=bits(v&~1); m=len(J); d=max(0,m-1-q)
    top=sorted(J,key=lambda i:(-r[i],i))[:d]
    bot=sorted(range(1,n),key=lambda i:(-r[i],i))[n-1-d:] if d else []
    lb=sum((r[0]-r[i])*r[j] for i,j in zip(top,bot))*M**(n-2)
    SE=sum(r[0]*r[i] for i in range(1,n))*M**(n-2)
    delta=SE-sum(scaled_weight(x,r,M) for x in ev)
    assert delta>=lb,(a,W,r,delta,lb)
    # Independent integer integration of the threshold counting bound.
    integ=0
    for alpha in range(r[0]):
        Jmask=sum(1<<i for i in J if r[i]<=alpha)
        h=sum((x&Jmask).bit_count()>=2 for x in ev)
        D=max(0,Jmask.bit_count()-1-q)
        assert h>=D
        integ+=sum(sorted(r[1:])[:D])
    assert integ*M**(n-2)==lb
    # Replace all non-matching-upper coordinates by globally least reliable ones.
    remain=sorted((i for i in range(1,n) if i not in top),key=lambda i:(r[i],-i))[:m-d]
    S=set(top+remain); vp=sum(1<<i for i in S)|(v&1)
    assert len(S)==m and set(bot)<=S and not set(bot)&set(top)
    assert scaled_weight(vp,r,M)<=scaled_weight(v,r,M)
    pairs=list(zip(top,bot)); low=set(bot)
    edges=[(0,i) for i in range(1,n) if i not in low]+pairs
    # Orient tree at a root in the unmatched odd population.
    unmatched=S-set(top)-low
    root=min(unmatched) if unmatched else 0
    assert vp>>root&1
    adj=[[] for _ in r]
    for i,j in edges:adj[i].append(j);adj[j].append(i)
    order=[root]; parent={root:-1}
    for i in order:
        for j in adj[i]:
            if j not in parent:parent[j]=i;order.append(j)
    assert len(order)==n
    C=[1<<i for i in range(n)]; work=0
    for i in order[:0:-1]:C[i]^=C[parent[i]];work+=1
    for i in order[1:]:
        if ((vp^(1<<root))&sum(1<<j for j in subtree(i,parent))).bit_count()%2:
            C[root]^=C[i];work+=1
    assert C[root]==vp and work<=W
    assert sum(scaled_weight(x,r,M) for i,x in enumerate(C) if i!=root)-scaled_weight(vp,r,M)>=sum(scaled_weight(x,r,M) for x in ev)-scaled_weight(v,r,M)
    return int(d>0)

def subtree(i,parent):
    q=[i]
    for j in q:q.extend(k for k,v in parent.items() if v==j)
    return q

def relaxation_witness():
    n=8; r=[90]+[50]*6+[1]; v=sum(1<<i for i in range(1,n)); w=v^2
    ev=[1|(1<<i) for i in range(1,n-1)]+[w]
    SE=sum(r[0]*r[i] for i in range(1,n))*100**(n-2)
    loss=SE-sum(scaled_weight(x,r) for x in ev)
    forest=(40*50+40*1)*100**(n-2)
    assert loss<forest and v^w==2
    q=4; h=sum((x&(v&~1)).bit_count()>=2 for x in ev)
    assert h==1 and q < (v&~1).bit_count()-1-h
    # An explicit history at q=5: star except edge 0--7 is replaced by 2--7.
    C=[1<<i for i in range(n)]; ops=[]
    def add(i,j):C[i]^=C[j];ops.append((i,j))
    # root 1, path 1--0--2--7; other leaves at 0
    add(7,2)
    for i in range(2,7):add(i,0)
    add(0,1)
    for i in range(3,7):add(7,i)
    add(1,7)
    assert C[1]==v and set(C)==set(ev+[v]) and len(ops)==12
    print('relaxation loss, forest loss, exact distance:',loss/100**n,forest/100**n,len(ops))

if __name__=='__main__':
    rng=Random(20261219); total=checks=profiles=slack=0
    for t in range(2,6):
        c=0
        for a,w in bfs(t):
            total+=1
            for n in range(1,t+1):
                neg=(1<<n)-1; odd=[x for x in a if (x&neg).bit_count()%2]
                if len(odd)!=1:continue
                v=odd[0]; ev=[x for x in a if x!=v]
                for J in range(1,1<<t):
                    h=sum((x&J).bit_count()>=2 for x in ev)
                    assert w>=n-1+max(0,(v&J).bit_count()-1)-h
                    c+=1
                if n==t:
                    for _ in range(3):
                        r=sorted([rng.randrange(101) for i in range(t)],reverse=True)
                        slack+=check_pure(a,w,r);profiles+=1
        checks+=c;print('dimension',t,'projected checks',c,flush=True)
    random_cases=0; random_slack=0
    for _ in range(6000):
        n=rng.randrange(4,21); C=[1<<i for i in range(n)]
        root=rng.randrange(n); order=[root]+rng.sample([i for i in range(n) if i!=root],n-1)
        parent={order[i]:order[rng.randrange(i)] for i in range(1,n)}
        for i in order[:0:-1]:C[i]^=C[parent[i]]
        W=n-1
        for __ in range(rng.randrange(n)):
            j=rng.choice(order[1:]); i=root if rng.randrange(4) else rng.choice([k for k in order[1:] if k!=j]); C[i]^=C[j]; W+=1
        r=sorted([rng.randrange(101) for i in range(n)],reverse=True)
        random_slack+=check_pure(C,W,r);random_cases+=1
    print('bases',total,'projection checks',checks,'pure objective checks',profiles,'positive-defect cases',slack)
    print('random pure histories',random_cases,'positive-defect histories',random_slack)
    relaxation_witness()
