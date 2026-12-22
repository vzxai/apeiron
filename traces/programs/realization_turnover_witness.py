"""Exhaustive finite check of rank-one realization graph connectivity.
Rows are bit masks; q and o are row/column bit masks.
No external packages.  Full behavior classes are identified by words of
length <= 2*n-1 (reachable difference-space stabilization).
"""
from itertools import product
from collections import defaultdict

def mul(x,A):
    y=0
    for i,a in enumerate(A):
        if x>>i&1: y^=a
    return y

def dot(x,y): return (x&y).bit_count()&1

def span(xs):
    S={0}
    for x in xs:
        if x not in S: S |= {y^x for y in S}
    return S

def rank(xs): return len(span(xs)).bit_length()-1

def words(k,L):
    return [w for i in range(L+1) for w in product(range(k),repeat=i)]

def state(q,Ds,w):
    for a in w: q=mul(q,Ds[a])
    return q

def check(n,k,q,o):
    mats=list(product(range(1<<n),repeat=n))
    W=words(k,2*n-1); small=words(k,n-1)
    classes=defaultdict(list)
    for Ds in product(mats,repeat=k):
        f=tuple(dot(state(q,Ds,w),o) for w in W)
        if any(f): classes[f].append(Ds)
    edits=[tuple(v if u>>i&1 else 0 for i in range(n)) for u in range(1,1<<n) for v in range(1,1<<n)]
    cases=defaultdict(lambda:[0,0,0])
    for f,group in classes.items():
        D=group[0]
        r=rank([sum(dot(state(q,D,u+v),o)<<j for j,v in enumerate(small)) for u in small])
        unseen=set(group); components=0; edges=0
        while unseen:
            components+=1; stack=[unseen.pop()]
            while stack:
                Ds=stack.pop()
                for i in range(k):
                    for E in edits:
                        new=Ds[:i]+(tuple(x^y for x,y in zip(Ds[i],E)),)+Ds[i+1:]
                        if new in unseen: unseen.remove(new); stack.append(new)
        assert components==(len(group) if r==n else 1),(n,k,q,o,r,len(group),components)
        cases[r][0]+=1; cases[r][1]+=len(group); cases[r][2]+=components
    return dict(cases)

if __name__=='__main__':
    for n,k in [(2,1),(2,2),(3,1)]:
        for o in [1,1<<(n-1)]:
            print('n,k,q,o=',n,k,1,o,'rank: [behavior classes, realizations, components]',check(n,k,1,o),flush=True)

    # Explicit shortest path between padded minimal parity realizations.
    from collections import deque
    A=(2,1,0); B=(3,2,0); q=1; o=2
    ref=tuple(dot(state(q,(A,),w),o) for w in words(1,5))
    edits=[tuple(v if u>>i&1 else 0 for i in range(3))
           for u in range(1,8) for v in range(1,8)]
    seen={A:None}; todo=deque([A])
    while B not in seen:
        D=todo.popleft()
        for E in edits:
            C=tuple(x^y for x,y in zip(D,E))
            if C not in seen and tuple(dot(state(q,(C,),w),o) for w in words(1,5))==ref:
                seen[C]=D; todo.append(C)
    path=[]; D=B
    while D is not None:
        path.append(D); D=seen[D]
    path.reverse()
    assert len(path)==5
    assert all(rank([x^y for x,y in zip(C,D)])==1 for C,D in zip(path,path[1:]))
    print('Shortest padded parity handoff:',path)
    print('Common behavior through length five:',ref)
