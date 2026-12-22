"""Exact small-instance verification of rooted parity synthesis.
Uses only Python standard library. Graphs are simple, undirected, labelled.
A local coupling is a directed XOR along either orientation of an edge.
Adjoint state = support mask; a read toggles root, a coupling toggles a
vertex having an active neighbor. Optional parity bit tracks read count.
"""
from itertools import combinations
from heapq import heappush, heappop


def connected(mask, adj):
    if not mask:
        return False
    seen = mask & -mask
    while True:
        nxt = seen
        bits = seen
        while bits:
            b = bits & -bits; bits ^= b
            nxt |= adj[b.bit_length()-1] & mask
        if nxt == seen:
            return seen == mask
        seen = nxt


def shortest(adj, read, gate, biased=False):
    n = len(adj); size = 1 << n
    dist = [10**9] * (size * (2 if biased else 1))
    dist[0] = 0; heap = [(0,0)]
    while heap:
        d, state = heappop(heap)
        if d != dist[state]: continue
        mask = state % size; p = state // size
        moves = [((mask ^ 1) + ((p ^ 1)*size if biased else 0), read)]
        moves += [((mask ^ (1<<v)) + p*size, gate)
                  for v in range(n) if adj[v] & mask]
        for nxt, cost in moves:
            if d+cost < dist[nxt]:
                dist[nxt]=d+cost; heappush(heap,(d+cost,nxt))
    return dist[:size]


def expected(adj, target, read, gate, biased=False):
    n=len(adj); need=target|1; s=target.bit_count()
    # An unknown fixed output offset requires two or more readouts.
    # If the target is root alone, an adjacent workspace vertex is needed.
    h=min((u.bit_count() for u in range(1,1<<n)
           if u&need==need and connected(u,adj)
           and (not biased or u.bit_count()>=2)), default=None)
    if h is None: return 10**9
    base=gate*(2*(h-1)-(s-int(bool(target&1))))
    if biased:
        return base+2*read+(gate if target&1 else 0)
    return base+read+(0 if target&1 else min(read,gate))


def compile_adjoint(adj, target, read, gate, biased=False):
    n=len(adj); need=target|1
    U=min((u for u in range(1,1<<n) if u&need==need and connected(u,adj)
           and (not biased or u.bit_count()>=2)), key=int.bit_count)
    # ('read',) or ('gate', source, destination) in reverse physical order.
    ops=[('read',)]; mask=1
    while mask!=U:
        v=next(v for v in range(n) if U>>v&1 and not mask>>v&1 and adj[v]&mask)
        u=(adj[v]&mask&-(adj[v]&mask)).bit_length()-1
        ops.append(('gate',v,u)); mask^=1<<v
    if biased and target&1:
        v=(adj[0]&mask&-(adj[0]&mask)).bit_length()-1
        ops += [('read',),('gate',0,v)] # off then on; workspace stays active
    # Delete nonterminal vertices in decreasing distance from target.
    reached=target; layers=[]
    while reached!=U:
        layer=sum(1<<v for v in range(n) if U>>v&1 and not reached>>v&1 and adj[v]&reached)
        assert layer
        layers.append(layer); reached |= layer
    for layer in reversed(layers):
        for v in range(n):
            if not layer>>v&1: continue
            if v==0 and (biased or read<=gate):
                ops.append(('read',))
            else:
                u=(adj[v]&mask&-(adj[v]&mask)).bit_length()-1
                assert u>=0
                ops.append(('gate',v,u))
            mask ^= 1<<v
    assert mask==target
    return list(reversed(ops))


def execute(ops,x,offset=0):
    y=0
    for op in ops:
        if op[0]=='read': y ^= (x&1)^offset
        else:
            _,v,u=op
            x ^= ((x>>v)&1)<<u
    return y


def main():
    graphs=comparisons=executions=0
    for n in range(2,6):
        pairs=list(combinations(range(n),2))
        for edges in range(1<<len(pairs)):
            adj=[0]*n
            for i,(u,v) in enumerate(pairs):
                if edges>>i&1: adj[u]|=1<<v; adj[v]|=1<<u
            if not connected((1<<n)-1,adj): continue
            graphs+=1
            for read,gate in [(1,1),(1,3),(3,1)]:
                for biased in (False,True):
                    dist=shortest(adj,read,gate,biased)
                    for target in range(1,1<<n):
                        ans=expected(adj,target,read,gate,biased)
                        assert dist[target]==ans,(adj,target,read,gate,biased,dist[target],ans)
                        comparisons+=1
                        if n<=4:
                            ops=compile_adjoint(adj,target,read,gate,biased)
                            assert sum(read if a[0]=='read' else gate for a in ops)==ans
                            for x in range(1<<n):
                                for offset in range(2 if biased else 1):
                                    assert execute(ops,x,offset)==(x&target).bit_count()%2
                                    executions+=1
    print('Connected labelled graphs:',graphs)
    print('Exact shortest-path comparisons:',comparisons)
    print('Forward execution checks:',executions)
    print('All assertions passed.')

if __name__=='__main__': main()
