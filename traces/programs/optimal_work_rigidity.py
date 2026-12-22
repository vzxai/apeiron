"""Finite checks for exact-work rigidity. Standard library only."""
from itertools import product
from functools import lru_cache
from heapq import heapify, heappop, heappush

# Each label occurs twice, with coefficients +1 and -1.
def signed_paths(k):
    counts=[0]*k; state=[1]+[0]*k; total=0
    def walk(depth):
        nonlocal total
        if depth==2*k:
            assert state[k] in (-1,0,1)
            total+=1; return
        for i in range(k):
            if counts[i]==2: continue
            sign=1 if counts[i]==0 else -1
            change=sign*state[i]
            counts[i]+=1; state[i+1]+=change
            walk(depth+1)
            state[i+1]-=change; counts[i]-=1
    walk(0); return total

# Partition lower bound: all component types (a,b) with at least one vertex.
@lru_cache(None)
def saving(a,b):
    if a+b==0: return 0
    return max(x*y-2*(x+y-1)+saving(a-x,b-y)
               for x in range(a+1) for y in range(b+1) if x+y)

# Construct a labeled tree from its Prufer code.
def tree_edges(n,code):
    deg=[1]*n
    for x in code: deg[x]+=1
    leaves=[i for i in range(n) if deg[i]==1]; heapify(leaves)
    edges=[]
    for x in code:
        a=heappop(leaves); edges.append((a,x)); deg[x]-=1
        if deg[x]==1: heappush(leaves,x)
    edges.append(tuple(leaves)); return edges

# Every cut edge must be oriented consistently with all S-to-T paths.
# Check the necessary path valuation condition: no two cross paths of
# length >= 2 can stand in strict containment (positive edge valuations).
def inspect_tree(r,edges):
    n=2*r; adj=[[] for _ in range(n)]
    for i,j in edges: adj[i].append(j); adj[j].append(i)
    directions={}; paths=[]
    for s in range(r):
        parent={s:-1}; todo=[s]
        for u in todo:
            for v in adj[u]:
                if v not in parent: parent[v]=u; todo.append(v)
        for t in range(r,n):
            path=[]; v=t
            while v!=s:
                u=parent[v]; edge=(u,v); key=(min(u,v),max(u,v))
                if key in directions and directions[key]!=edge: return 0
                directions[key]=edge; path.append(edge); v=u
            if len(path)>=2: paths.append(frozenset(path))
    if any(a<b for a in paths for b in paths): return 1
    assert max(map(len,adj))==n-1, (r,edges)
    return 2

def star_check(p,d,r):
    mod=p**(d+1); n=2*r
    cols=[[int(i==j) for i in range(n)] for j in range(n)]
    ops=[]
    def add(i,j,c):
        c%=mod; assert c and c%p==0
        old=cols[i][:]
        cols[j]=[(x+c*y)%mod for x,y in zip(cols[j],old)]
        ops.append((i,j,c))
    for i in range(1,r): add(i,0,p)
    for j in range(r,n): add(0,j,p**(d-1))
    for i in range(1,r): add(i,0,-p)
    for j in range(r,n): add(0,j,p**d-p**(d-1))
    assert len(ops)==4*r-2
    assert all(0 in (i,j) for i,j,c in ops)
    for j in range(n):
        assert cols[j]==[(int(i==j)+(p**d if i<r<=j else 0))%mod for i in range(n)]
    return len(ops)

if __name__=='__main__':
    paths=sum(signed_paths(k) for k in range(1,6))
    print('signed path words:', paths)
    for r in range(4,21):
        assert saving(r,r)==r*r-4*r+2
        # Any proper first component yields strictly smaller total saving.
        assert all(a*b-2*(a+b-1)+saving(r-a,r-b)<saving(r,r)
                   for a in range(r+1) for b in range(r+1) if 0<a+b<2*r)
    print('partition lower bounds and equality:',17)
    for r in (2,3,4):
        n=2*r; counts=[0]*3
        for code in product(range(n),repeat=n-2):
            counts[inspect_tree(r,tree_edges(n,code))]+=1
        assert counts[2]==2*r
        print('r=',r,'trees',sum(counts),'orientation impossible, valuation impossible, stars:',counts)
    ncfg=0; work=0
    for p in (2,3,5):
        for d in range(2,9):
            for r in range(4,21):
                work+=star_check(p,d,r); ncfg+=1
    print('actual star preparations:',ncfg,'elementary operations:',work)
