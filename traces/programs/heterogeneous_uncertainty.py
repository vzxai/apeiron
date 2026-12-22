from collections import deque
from itertools import product
from random import Random


def graph(t):
    start=tuple(1<<i for i in range(t))
    dist={start:0}; queue=deque([start])
    while queue:
        a=queue.popleft()
        for i in range(t):
            for j in range(t):
                if i==j: continue
                b=tuple(sorted(a[:i]+(a[i]^a[j],)+a[i+1:]))
                if b not in dist:
                    dist[b]=dist[a]+1; queue.append(b)
    return dist


def scores(t, b, r):
    # correlation multiplied by 10**t, exact integer arithmetic
    return [0]+[(-1 if (b&v).bit_count()%2 else 1)*
        __import__('math').prod(r[i] if v>>i&1 else 10 for i in range(t))
        for v in range(1,1<<t)]


def verify(t,b,r,dist):
    score=scores(t,b,r)
    best=[-10**20]*(max(dist.values())+1)
    for basis,d in dist.items():
        best[d]=max(best[d],sum(score[v] for v in basis))
    for i in range(1,len(best)): best[i]=max(best[i],best[i-1])
    neg=sorted([i for i in range(t) if b>>i&1],key=lambda i:-r[i]); n=len(neg)
    pos=[i for i in range(t) if not b>>i&1]
    start=sum(score[1<<i] for i in range(t))
    checks=0
    if n==0:
        assert all(x==start for x in best); checks+=len(best)
    else:
        for P in range(n):
            gain=sum(r[i] for i in neg[:P])*10**(t-1) + r[neg[0]]*sum(r[i] for i in neg[1:P+1])*10**(t-2) if t>=2 else 0
            assert best[P]==start+gain,(t,b,r,P,best[P],start+gain)
            checks+=1
        even=sum(score[1<<i] for i in pos)+sum(score[(1<<neg[0])|(1<<i)] for i in neg[1:])
        odd=max(score[v] for v in range(1,1<<t) if (b&v).bit_count()%2)
        opt=even+odd
        assert best[-1]==opt
        checks+=1
        if n==1:
            for P,value in enumerate(best):
                subset=[neg[0]]+sorted(pos,key=lambda i:r[i])[:P]
                v=sum(1<<i for i in subset)
                assert value==even+score[v]
                checks+=1
        # Construct saturation with a star, keeping a leaf as the odd root.
        if n>=2:
            a=neg[0]; root=neg[-1]
            cols=[1<<i for i in range(t)]
            ops=0
            for i in neg[1:-1]: cols[i]^=cols[a];ops+=1
            cols[a]^=cols[root];ops+=1
            target=(1<<t)-1 if n%2 else ((1<<t)-1)^(1<<a)
            # Other negative columns are star edges, positives are unit vectors.
            for i in range(t):
                if i==root: continue
                # Choose an edge if its leaf needs flipping, or a positive unit.
                leaf=root if i==a else i
                if ((cols[root]^target)>>leaf)&1:
                    cols[root]^=cols[i];ops+=1
            # The edge stored in a has leaf root, which is not otherwise touched.
            assert cols[root]==target,(t,b,r,cols,root,target)
            assert sum(score[v] for v in cols)==opt
            assert ops<=t+n-3,(t,n,ops)
            checks+=3
    return checks,best

if __name__=='__main__':
    rng=Random(1093); total=cases=checks=0
    for t in (2,3,4,5):
        dist=graph(t);total+=len(dist)
        print('dimension',t,'bases',len(dist),'diameter',max(dist.values()),flush=True)
        for b in range(1<<t):
            for _ in range(3 if t==5 else 20):
                r=[rng.randrange(11) for _ in range(t)]
                c,_=verify(t,b,r,dist);cases+=1;checks+=c
        if t>=3:
            r=list(range(9,9-t,-1)); b=(1<<t)-1
            c,best=verify(t,b,r,dist);cases+=1;checks+=c
            print('all negative',r,'correlation numerators',best,flush=True)
    print('total bases',total,'instances',cases,'assertion groups',checks,flush=True)

    # A finite obstruction to optimizing the even sector first.
    D=graph(5)
    z=scores(5,31,[9,8,7,6,5])
    star={3,5,9,17}
    full=tuple(sorted(star|{31}))
    assert D[full]==7
    unrestricted=max(sum(z[v] for v in a) for a,d in D.items() if d<=6)
    star_only=max(sum(z[v] for v in a) for a,d in D.items() if d<=6 and star.issubset(a))
    assert (unrestricted,star_only)==(213880,213000)
    a={1,2,4,8,16}
    for x,y in [(16,2),(4,1),(2,1),(1,8),(8,18),(26,5)]:
        assert x in a and y in a and x!=y
        a.remove(x);a.add(x^y)
    assert sum(z[v] for v in a)==unrestricted
    print('six-operation example: unrestricted',unrestricted,'star-constrained',star_only,'full star distance',D[full])
