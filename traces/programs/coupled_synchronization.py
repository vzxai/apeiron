from itertools import combinations, permutations, product
from collections import deque, Counter
from math import factorial, prod

# Matrices are tuples of binary columns; bit 0 is the first row.
def act(B,E):
    return tuple(xorcols(B,c) for c in E)
def xorcols(B,c):
    out=0
    while c:
        l=c&-c;out^=B[l.bit_length()-1];c^=l
    return out
def rank(B):
    p={}
    for x in B:
        while x:
            j=x.bit_length()-1
            if j in p:x^=p[j]
            else:p[j]=x;break
    return len(p)
def eye(t):return tuple(1<<i for i in range(t))
def elementary(t,i,j):
    E=list(eye(t));E[j]^=E[i];return tuple(E)
def inv(B):
    return tuple(next(x for x in range(1<<len(B)) if xorcols(B,x)==1<<i) for i in range(len(B)))
def ap(B,k):return tuple(sorted(x&((1<<k)-1) for x in B))
def canon(B,k):return tuple(sorted(B,key=lambda x:(x&((1<<k)-1),x)))
def actions(A):
    c=Counter(A)
    return tuple((a,b) for a in c for b in c if a!=b or c[a]>=2)
def pairs(A,alpha):
    a,b=alpha
    return [(i,j) for i,x in enumerate(A) for j,y in enumerate(A) if i!=j and x==a and y==b]
def succ(B,k,alpha):
    B=canon(B,k);A=ap(B,k)
    return frozenset(canon(act(B,elementary(len(B),i,j)),k) for i,j in pairs(A,alpha))
def pg(A):
    t=len(A)
    return frozenset(tuple(1<<i for i in p) for p in permutations(range(t)) if tuple(A[i] for i in p)==A)
def gen(G,t):
    G=tuple(set(G));H={eye(t)};q=deque(H)
    while q:
        x=q.popleft()
        for y in G:
            z=act(x,y)
            if z not in H:H.add(z);q.append(z)
    return frozenset(H)
def relative(K,k):
    B0=min(K);A=ap(B0,k);D=inv(B0)
    return B0,gen([act(D,B) for B in K]+list(pg(A)),len(A))
def groupstep(A,H,alpha):
    t=len(A);i,j=pairs(A,alpha)[0];E=elementary(t,i,j)
    A1=act(A,E);perm=tuple(sorted(range(t),key=lambda i:A1[i]));P=tuple(1<<i for i in perm)
    U=act(E,P);A1=act(A,U);Uinv=inv(U)
    H1=gen([act(act(Uinv,h),U) for h in H]+list(pg(A1)),t)
    return A1,H1

def subsets_graph(t,k,d):
    Bs=[canon(B,k) for B in combinations(range(1<<d),t) if rank(B)==d] if t==d else None
    assert Bs is not None
    fibres={}
    for B in Bs:fibres.setdefault(ap(B,k),[]).append(B)
    # Compute all synchronizable uncertainty subsets backwards using explicit successor sets.
    states=[];rev={};edges={}
    for A,bs in fibres.items():
        for mask in range(1,1<<len(bs)):
            K=frozenset(b for i,b in enumerate(bs) if mask>>i&1);states.append(K)
            for alpha in actions(A):
                N=frozenset().union(*(succ(B,k,alpha) for B in K));edges[K,alpha]=N
                rev.setdefault(N,[]).append((K,alpha))
    dist={K:0 for K in states if len(K)==1};word={K:() for K in dist};q=deque(dist)
    while q:
        N=q.popleft()
        for K,a in rev.get(N,[]):
            if K not in dist:dist[K]=dist[N]+1;word[K]=(a,)+word[N];q.append(K)
    # Group quotient and direct subset classification must agree, including distances.
    gkeys={K:(ap(min(K),k),relative(K,k)[1]) for K in states}
    gd={};ge={}
    for K,key in gkeys.items():
        dd=dist.get(K)
        if key in gd:assert gd[key]==dd
        gd[key]=dd
        for a in actions(key[0]):
            nxt=gkeys[edges[K,a]]
            if (key,a) not in ge:
                assert groupstep(*key,a)==nxt
                ge[key,a]=nxt
            else:assert ge[key,a]==nxt
    if k==t-1:
        for K in states:
            A=ap(min(K),k)
            if len(K)==1:continue
            expected=None
            if len(K)==2 and len(set(A))==t:
                B0,B1=sorted(K);g=act(inv(B0),B1)
                v=next(z for z in range(1,1<<t) if xorcols(A,z)==0)
                lam=tuple(int((g[i]^(1<<i))!=0) for i in range(t))
                assert all((g[i]^(1<<i))==v*lam[i] for i in range(t))
                x=sum(bool(v>>i&1) and not lam[i] for i in range(t))
                y=sum(not (v>>i&1) and lam[i] for i in range(t))
                z=sum(bool(v>>i&1) and lam[i] for i in range(t))
                expected=x+y-1 if z==0 else x+y+3*z//2-3
            assert dist.get(K)==expected
    print('square',t,k,'states',len(Bs),'uncertainty sets',len(states),'group states',len(gd),'group transitions',len(ge),'sync',len(dist),'distance histogram',dict(sorted(Counter(dist.values()).items())))
    for K in sorted(dist,key=lambda K:(-dist[K],len(K),tuple(sorted(K))))[:1]:
        print('longest example',sorted(K),word[K]);N=K
        for a in word[K]:N=edges[N,a];print(' ',a,sorted(N))
    # Example of the group obstruction, without the realization measure obstruction.
    if t==3 and k==1:
        K=frozenset([canon(eye(3),1),canon((3,6,4),1)])
        A=ap(min(K),1);H=relative(K,1)[1]
        assert K not in dist and len(K)*len(pg(A))<=factorial(t)
        print('group obstruction',sorted(K),'group order',len(H),'initial mass numerator',len(K)*len(pg(A)),'maximum',factorial(t))
    return len(states),len(gd),len(ge)

# Fixed zero-active supplier, disjoint receiver: exact one-step synchronization criterion.
def local_succ(N,B):
    out=set()
    for x,n in enumerate(N):
        if not n:continue
        for b in B:
            M=list(N);M[x]-=1;M[x^b]+=1;out.add(tuple(M))
    return frozenset(out)
def comps(n,K):
    if K==1:yield (n,);return
    for x in range(n+1):
        for y in comps(n-x,K-1):yield (x,)+y

def local_checks():
    checks=0
    for h in (1,2):
        K=1<<h
        for n in range(1,6):
            Ns=list(comps(n,K))
            for mask in range(1,1<<K):
                B=tuple(i for i in range(K) if mask>>i&1)
                ss={N:local_succ(N,B) for N in Ns}
                for N in Ns:
                    for M in ss[N]:assert N in ss[M]
                for N,M in combinations(Ns,2):
                    actual=len(ss[N]|ss[M])==1
                    # Distinct states can have a common forced successor only for n=2,
                    # one nonzero supplying pattern, opposite homogeneous populations.
                    pred=False
                    if n==2 and len(B)==1 and B[0]!=0 and max(N)==max(M)==2:
                        pred=(N.index(2)^M.index(2))==B[0]
                    assert actual==pred
                    checks+=1
    print('fixed-supplier pair checks',checks)


# Independent BFS over the pair (kernel-vector, relative covector), with forbidden premature collisions.
def codim_checks():
    checks=0
    for t in range(2,9):
        goal={(v,v) for v in range(1,1<<t) if v.bit_count()==2}
        dist={s:0 for s in goal};q=deque(goal)
        while q:
            v,l=q.popleft()
            for i in range(t):
                for j in range(t):
                    if i==j:continue
                    a=v^((1<<i) if v>>j&1 else 0)
                    b=l^((1<<j) if l>>i&1 else 0)
                    if a.bit_count()==2 and a!=b:continue
                    if (a,b) not in dist:dist[a,b]=dist[v,l]+1;q.append((a,b))
        hist=Counter()
        for v in range(1,1<<t):
            if v.bit_count()==2:continue
            for l in range(1,1<<t):
                z=(v&l).bit_count()
                if z%2:continue
                x=(v&~l).bit_count();y=(l&~v).bit_count()
                expected=x+y-1 if z==0 else x+y+3*z//2-3
                assert dist[v,l]==expected
                hist[expected]+=1;checks+=1
        print('codimension one',t,'pairs',sum(hist.values()),'maximum',max(hist))
    print('codimension one total checks',checks)

if __name__=='__main__':
    codim_checks()
    local_checks()
    subsets_graph(2,1,2)
    subsets_graph(3,1,3)
    subsets_graph(3,2,3)
