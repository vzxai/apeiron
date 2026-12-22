from itertools import combinations, product
from collections import deque
from math import inf

def unit(n,i,j):
    return tuple(int(k==i*n+j) for k in range(n*n))
def sub(x,y,p): return tuple((a-b)%p for a,b in zip(x,y))
def bracket(n,x,y,p):
    return tuple(sum(x[i*n+k]*y[k*n+j]-y[i*n+k]*x[k*n+j] for k in range(n))%p for i in range(n) for j in range(n))
def basis(vs,p):
    d={}
    for x in vs:
        x=list(x)
        for k,y in sorted(d.items()):
            if x[k]: x=[(a-x[k]*b)%p for a,b in zip(x,y)]
        if any(x):
            k=next(i for i,v in enumerate(x) if v); f=pow(x[k],-1,p)
            d[k]=tuple(v*f%p for v in x)
    return list(d.values())
def labels(n,l,p):
    kind,i,j=l
    return unit(n,i,j) if kind=='e' else sub(unit(n,i,i),unit(n,j,j),p)
def advance(n,edges,ls,p):
    out=set(ls)
    for a,b in edges:
        for kind,i,j in ls:
            if kind=='e':
                if b==i and a==j: out.add(('d',min(i,j),max(i,j)))
                elif b==i: out.add(('e',a,j))
                elif a==j: out.add(('e',i,b))
            else:
                f=lambda k:int(k==i)-int(k==j)
                if (f(b)-f(a))%p: out.add(('e',a,b))
    return out

def graph_tests():
    configs=layers=0
    n=3; edges0=[(i,j) for i in range(n) for j in range(n) if i!=j]
    seeds=[('e',i,j) for i,j in edges0]+[('d',i,j) for i in range(n) for j in range(i+1,n)]
    for p in (2,3,5):
        for mask in range(1<<len(edges0)):
            edges=[e for i,e in enumerate(edges0) if mask>>i&1]
            gs=[unit(n,*e) for e in edges]
            for seed in seeds:
                ls={seed}; bs=[labels(n,seed,p)]; configs+=1
                for t in range(n*n+1):
                    lb=basis([labels(n,l,p) for l in ls],p)
                    assert len(lb)==len(bs)==len(basis(lb+bs,p))
                    # Independent dimension from the diagonal-component graph.
                    parent=list(range(n))
                    def root(i):
                        while parent[i]!=i:i=parent[i]
                        return i
                    for k,i,j in ls:
                        if k=='d':parent[root(i)]=root(j)
                    assert len(lb)==sum(k=='e' for k,_,_ in ls)+n-len({root(i) for i in range(n)})
                    layers+=1
                    nxt=advance(n,edges,ls,p)
                    nb=basis(bs+[bracket(n,g,x,p) for g in gs for x in bs],p)
                    if nxt==ls:
                        assert len(nb)==len(bs);break
                    ls,bs=nxt,nb
                else: raise AssertionError('nontermination')
    return configs,layers

def conjugate(n,x,a,b,t,m):
    # (I+t E_ab) X (I-t E_ab), computed by row and column updates.
    z=list(x)
    for j in range(n):z[a*n+j]=(z[a*n+j]+t*z[b*n+j])%m
    for i in range(n):z[i*n+b]=(z[i*n+b]-t*z[i*n+a])%m
    return tuple(z)
def add(x,y,m):return tuple((a+b)%m for a,b in zip(x,y))
def dist(n,edges):
    d=[[0 if i==j else inf for j in range(n)] for i in range(n)]
    for i,j,c in edges:d[i][j]=min(d[i][j],c)
    for k in range(n):
        for i in range(n):
            for j in range(n):d[i][j]=min(d[i][j],d[i][k]+d[k][j])
    return d

def closure(n,edges,seed,p,H):
    m=p**H; zero=(0,)*(n*n); seen={zero}; queue=deque([zero]); tlist=[(a,b,p**c) for a,b,c in edges]
    while queue:
        x=queue.popleft()
        for y in [add(x,seed,m)]+[conjugate(n,x,a,b,t,m) for a,b,t in tlist]:
            if y not in seen:seen.add(y);queue.append(y)
    return seen

def rectangle_tests():
    count=states=0
    for p,H in ((2,3),(3,2)):
        n=3; es=[(i,j) for i in range(n) for j in range(n) if i!=j]
        for mask in range(1<<len(es)):
            edges=[(i,j,1+((i+j+mask)%2)) for k,(i,j) in enumerate(es) if mask>>k&1]
            d=dist(n,edges)
            for u,v in es:
                if d[v][u]!=inf:continue
                seen=closure(n,edges,unit(n,u,v),p,H)
                ranges=[]
                for i in range(n):
                    for j in range(n):
                        w=d[i][u]+d[v][j]
                        ranges.append(range(0,p**H,p**min(H,int(w))) if w!=inf else (0,))
                expected=set(product(*ranges));assert seen==expected
                count+=1;states+=len(seen)
    return count,states

def observation_tests():
    # Two disjoint blocks, one-dimensional source or target block included.
    count=states=0
    for p,H in ((2,2),(3,2)):
        n=3;m=p**H; A=(0,1);B=(2,); positions=[(i,j) for i in A for j in B]
        for edges in ([],[(0,1,1)],[(1,0,1)],[(0,1,1),(1,0,1)]):
            d=dist(n,edges)
            for mask in range(1,1<<len(positions)):
                obs=[ij for k,ij in enumerate(positions) if mask>>k&1]
                for vals in product(range(m),repeat=len(positions)):
                    x=[0]*(n*n)
                    for (i,j),v in zip(positions,vals):x[i*n+j]=v
                    x=tuple(x); seen={x};q=deque([x]); invisible=True
                    while q:
                        y=q.popleft()
                        if any(y[i*n+j] for i,j in obs):invisible=False;break
                        for a,b,c in edges:
                            z=conjugate(n,y,a,b,p**c,m)
                            if z not in seen:seen.add(z);q.append(z)
                    expected=True
                    for (i,j),v in zip(positions,vals):
                        w=min(d[s][i]+d[j][t] for s,t in obs)
                        if w!=inf and v*p**int(w)%m:expected=False
                    assert invisible==expected
                    states+=1
                count+=1
    return count,states

if __name__=='__main__':
    print('graded graph families, layer comparisons:',graph_tests())
    print('actual modular additive conjugation closures, elements:',rectangle_tests())
    print('observation configurations, state tests:',observation_tests())
    for p in (2,3,5):
        n=4; edges=[(i,j) for i in range(n) for j in range(n) if i!=j];ls={('e',0,1)}; ds=[]
        for _ in range(4):
            ds.append(len(basis([labels(n,l,p) for l in ls],p)));ls=advance(n,edges,ls,p)
        print('rank-one growth',p,ds)
