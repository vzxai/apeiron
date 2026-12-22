"""Independent finite checks of exponent-eight preparation length.
No external packages. Matrices are row-major tuples modulo 8.
"""
from collections import deque
from itertools import product

def identity(n):
    return tuple(int(i==j) for i in range(n) for j in range(n))

def step(M,n,i,j,a):
    out=list(M)
    for r in range(n):
        out[r*n+j]=(M[r*n+j]+a*M[r*n+i])%8
    return tuple(out)

def bfs(n):
    I=identity(n); dist={I:0}; queue=deque([I])
    while queue:
        M=queue.popleft()
        for i,j,a in product(range(n),range(n),(2,4,6)):
            T=step(M,n,i,j,a)
            if T not in dist:
                dist[T]=dist[M]+1;queue.append(T)
    return dist

def skeleton_check(n):
    dist=bfs(n); limit=max(dist.values()); I=identity(n)
    # A skeleton uses coefficient 2 at each position. Independently
    # changing any visited coefficient to 6 permits a central toggle.
    best={}
    def explore(M,visited,length):
        # Each central adjustment is one extra step iff its position
        # has not appeared in the skeleton.
        for mask in range(1<<(n*n)):
            cost=length+(mask&~visited).bit_count()
            if cost>limit: continue
            T=tuple((x+4*((mask>>i)&1))%8 for i,x in enumerate(M))
            best[T]=min(best.get(T,limit+1),cost)
        if length==limit: return
        for i,j in product(range(n),repeat=2):
            explore(step(M,n,i,j,2),visited|(1<<(i*n+j)),length+1)
    explore(I,0,0)
    assert best==dist
    return len(dist),limit

def rect_target(m,n):
    N=m+n; M=list(identity(N))
    for i in range(m):
        for j in range(m,N): M[i*N+j]=4
    return tuple(M)

def rect_construct(m,n):
    N=m+n; M=identity(N); count=0
    for i,j,a in ([(i,0,2) for i in range(1,m)] +
                  [(0,j,2) for j in range(m,N)] +
                  [(i,0,6) for i in range(1,m)] +
                  [(0,j,2) for j in range(m,N)]):
        M=step(M,N,i,j,a); count+=1
    assert M==rect_target(m,n)
    assert count==2*(m+n-1)

def partition_bound(m,n):
    # Optimizes the component lower bound over every partition of the
    # labelled vertices' source/target counts (pure components allowed).
    from functools import lru_cache
    @lru_cache(None)
    def gain(a,b):
        if not a+b:return 0
        # designate a vertex of whichever side is nonempty
        return max(x*y-2*(x+y-1)+gain(a-x,b-y)
                   for x in range(a+1) for y in range(b+1)
                   if x+y and (x>=1 if a else y>=1))
    assert m*n-gain(m,n)==min(m*n,2*(m+n-1))

if __name__=='__main__':
    for n in (1,2):
        count,diam=skeleton_check(n)
        print('BFS and skeleton:',n,count,'diameter',diam)
    for m,n in product(range(1,13),repeat=2):
        rect_construct(m,n)
        partition_bound(m,n)
    print('144 rectangle constructions and component partition bounds passed')
    # A direct BFS is tractable for the 1-by-1 rectangle.
    assert bfs(2)[rect_target(1,1)]==1
    print('All assertions passed')
