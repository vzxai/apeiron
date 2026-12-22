"""Exact restricted-hub distances and general block preparation over Z/8."""
from collections import deque
from itertools import product
from random import Random


def gray_cycle(coords):
    if not coords:
        return [0]
    def embed(x):
        return sum(((x >> i) & 1) << j for i, j in enumerate(coords))
    return [embed(i ^ (i >> 1)) for i in range(1 << len(coords))] + [0]


def prepare(B, m, n, block):
    # B is a tuple of n bitmasks, each of m bits. Source 0 is the hub.
    N = m + n
    cols = [[int(i == j) for i in range(N)] for j in range(N)]
    moves = 0
    def op(i, j, a):
        nonlocal moves
        cols[j] = [(x+a*y)%8 for x,y in zip(cols[j], cols[i])]
        moves += 1
    for start in range(1, m, block):
        coords = list(range(start, min(m,start+block)))
        halves = (coords[:len(coords)//2], coords[len(coords)//2:])
        masks = [sum(1<<i for i in c) for c in halves]
        active = [j for j,b in enumerate(B) if b & (masks[0] | masks[1])]
        for half, mask, sign in zip(halves, masks, (2,6)):
            pending = set(active)
            prev = 0
            for g in gray_cycle(half):
                diff = g ^ prev
                if diff:
                    assert diff.bit_count() == 1
                    i = diff.bit_length()-1
                    op(i, 0, 2 if g & diff else 6)
                prev = g
                for j in tuple(pending):
                    if B[j] & mask == g:
                        op(0,m+j,sign)
                        pending.remove(j)
            assert not pending and prev == 0
        assert cols[0] == [1]+[0]*(N-1)
    for j,b in enumerate(B):
        if b & 1:
            op(0,m+j,4)
    for j in range(N):
        expected = [int(i==j) for i in range(N)]
        if j>=m:
            for i in range(m):
                expected[i] = 4*((B[j-m]>>i)&1)
        assert cols[j] == expected
    bound = n
    for start in range(1,m,block):
        k=min(block,m-start)
        bound += 2*n + (2**(k//2) if k//2 else 0) + 2**(k-k//2)
    assert moves<=bound
    return moves


def bfs_dist(m,n):
    # h offsets are encoded in Z/4 (actual coefficients are twice these).
    # A target stores its h coefficient divided by two in Z/4, and its
    # source coefficients divided by four as a binary mask.
    initial = ((0,)*m, (0,)*n, (0,)*n)
    d={initial:0}; q=deque([initial])
    while q:
        h,u,z=q.popleft(); nd=d[(h,u,z)]+1
        nxt=[]
        for i in range(m):
            for sign in (1,-1):
                h2=list(h); h2[i]=(h2[i]+sign)%4
                nxt.append((tuple(h2),u,z))
        g=sum((v&1)<<i for i,v in enumerate(h))
        for j in range(n):
            for sign in (1,-1):
                u2=list(u);u2[j]=(u2[j]+sign)%4
                z2=list(z);z2[j]^=g
                nxt.append((h,tuple(u2),tuple(z2)))
            for i in range(m):
                z2=list(z);z2[j]^=1<<i
                nxt.append((h,u,tuple(z2)))
        for v in nxt:
            if v not in d:
                d[v]=nd;q.append(v)
    result={b:d[((0,)*m,(0,)*n,b)] for b in product(range(1<<m),repeat=n)}
    return result,len(d)


def walk_formula(m,n):
    # Independent search on the hypercube with visited-vertex masks.
    init=(0,1); dist={init:0};q=deque([init])
    while q:
        pos,seen=q.popleft()
        for i in range(m):
            v=pos^(1<<i);nxt=(v,seen|(1<<v))
            if nxt not in dist:
                dist[nxt]=dist[(pos,seen)]+1;q.append(nxt)
    targets=list(product(range(1<<m),repeat=n))
    ans={b:10**9 for b in targets}
    for (pos,seen),length in dist.items():
        if pos:continue
        points=[i for i in range(1<<m) if seen>>i&1]
        costs=[b.bit_count() for b in range(1<<m)]
        for sub in range(1<<len(points)):
            k=sub.bit_count()
            if k%2:continue
            val=0
            for i,p in enumerate(points):
                if sub>>i&1:val^=p
            for b in range(1<<m):
                costs[b]=min(costs[b],k+(b^val).bit_count())
        for b in targets:
            ans[b]=min(ans[b],length+sum(costs[x] for x in b))
    return ans


def main():
    count=states=0
    for m,n in [(1,1),(2,1),(2,2),(3,1),(3,2)]:
        actual,sz=bfs_dist(m,n); pred=walk_formula(m,n)
        assert actual==pred
        count+=len(actual);states+=sz
        print('hub BFS',m,n,'states',sz,'targets',len(actual),'max',max(actual.values()))
    exact=0
    for m,n in [(1,3),(2,3),(3,2),(3,3)]:
        for B in product(range(1<<m),repeat=n):
            for k in range(1,m+1):
                prepare(B,m,n,k);exact+=1
    rng=Random(20261219);sample=0
    for m,n in [(4,7),(8,8),(13,20),(25,15),(64,64)]:
        for _ in range(15):
            B=tuple(rng.randrange(1<<m) for _ in range(n))
            k=rng.randint(1,min(m,10))
            prepare(B,m,n,k);sample+=1
    print('total BFS states',states,'target distances',count,'exhaustive schedules',exact,'sampled schedules',sample)
    for r in [16,32,64,128,256,1024]:
        import math
        def bound(k):
            return r+sum(2*r+(2**(s//2) if s//2 else 0)+2**(s-s//2) for s in [min(k,r-i) for i in range(1,r,k)])
        k=min(range(1,r),key=bound)
        lower=math.ceil(r*r/math.log2(12*r*r)-1)
        print('r',r,'counting lower',lower,'upper',min(r*r,bound(k)),'block',k)

if __name__=='__main__': main()
