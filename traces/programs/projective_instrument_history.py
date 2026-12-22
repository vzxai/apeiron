from itertools import product
from collections import deque, Counter

def axes(t):
    return tuple(tuple(int(i==j) for j in range(t)) for i in range(t))

def line(v,p):
    a=next(x for x in v if x)
    return tuple(x*pow(a,-1,p)%p for x in v)

def add(v,w,a,p):
    return tuple((x+a*y)%p for x,y in zip(v,w))

def all_lines(p,t):
    return { (0,)*i+(1,)+tail for i in range(t) for tail in product(range(p),repeat=t-i-1)}

def change(G,i,j,a,p):
    H=list(G);H[i]=add(H[i],H[j],a,p);return tuple(H)

def gray(p,n):
    if n==0:
        yield (); return
    tail=list(gray(p,n-1))
    for i in range(p):
        for v in (tail if i%2==0 else reversed(tail)):
            yield (i,)+v

def verify_construct(p,t):
    E=axes(t); seen=set(E); depths=Counter({0:t}); edges=0
    def walk(G,i,last,d):
        nonlocal edges
        for j in range(last+1,t):
            for a in range(1,p):
                H=change(G,i,j,a,p); v=line(H[i],p)
                assert H[j]==E[j] and v not in seen
                assert sum(x!=0 for x in v)==d+2
                seen.add(v);edges+=1;depths[d+1]+=1
                walk(H,i,j,d+1)
    for i in range(t): walk(E,i,i,0)
    expected=all_lines(p,t); assert seen==expected and edges==len(expected)-t
    from math import comb
    for d in range(t): assert depths[d]==comb(t,d+1)*(p-1)**d
    G=E;seen=set(E);moves=0
    for i in range(t):
        last=(0,)*(t-i-1)
        assert G[i]==E[i]
        for v in gray(p,t-i-1):
            if v==last: continue
            delta=[j for j in range(len(v)) if v[j]!=last[j]]
            assert len(delta)==1
            j=delta[0]; donor=i+1+j
            assert G[donor]==E[donor]
            G=change(G,i,donor,(v[j]-last[j])%p,p)
            target=line(G[i],p);assert target not in seen
            seen.add(target);moves+=1;last=v
    assert seen==expected and moves==edges
    return edges,moves

def bfs(p,t):
    E=axes(t); dist={E:0}; queue=deque([E]); earliest={v:0 for v in E}
    expected=all_lines(p,t)
    while queue:
        G=queue.popleft(); d=dist[G]
        for i in range(t):
            for j in range(t):
                if i==j: continue
                for a in range(1,p):
                    H=change(G,i,j,a,p)
                    if H not in dist:
                        dist[H]=d+1;queue.append(H)
                        for v in H: earliest.setdefault(line(v,p),d+1)
        # Count coefficient supports in this basis by synthesizing all coefficient lines.
        # Invertibility of elementary operations ensures the outputs are distinct.
        observed=set();total=0
        for v in expected:
            w=tuple(sum(v[i]*G[i][j] for i in range(t))%p for j in range(t))
            observed.add(line(w,p));total+=sum(x!=0 for x in v)
        assert observed==expected and total==t*p**(t-1)
    assert set(earliest)==expected
    for v,d in earliest.items(): assert d==sum(x!=0 for x in v)-1
    return len(dist),len(earliest)

if __name__=='__main__':
    configs=0;edges=moves=0
    for p,top in [(2,10),(3,7),(5,5),(7,4)]:
        for t in range(2,top+1):
            a,b=verify_construct(p,t);configs+=1;edges+=a;moves+=b
    print('construct configurations',configs,'tree edges',edges,'sequential moves',moves)
    states=targets=0
    for p,t in [(2,2),(2,3),(2,4),(3,2),(3,3),(5,2),(7,2)]:
        a,b=bfs(p,t);states+=a;targets+=b;print('BFS',p,t,a,b)
    print('BFS total bases',states,'minimum target distances',targets)
