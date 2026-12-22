from itertools import product
from collections import defaultdict, deque

def rows(m,n):
    return product(range(1<<n),repeat=m)
def act(x,A):
    y=0
    while x:
        bit=x&-x; y^=A[bit.bit_length()-1]; x^=bit
    return y
def mul(A,B): return tuple(act(x,B) for x in A)
def dot(x,y): return (x&y).bit_count()&1
def col(A,o): return sum(dot(x,o)<<j for j,x in enumerate(A))
def rank(A):
    basis={}
    for x in A:
        while x:
            j=x.bit_length()-1
            if j in basis:x^=basis[j]
            else:basis[j]=x;break
    return len(basis)
def diff(A,B): return tuple(x^y for x,y in zip(A,B))
def identity(n): return tuple(1<<j for j in range(n))
def words(m,n):
    yield ()
    for k in range(1,n+1):yield from product(range(m),repeat=k)
def row_word(q,Ds,w):
    for a in w:q=act(q,Ds[a])
    return q
def col_word(o,Ds,w):
    for a in reversed(w):o=col(Ds[a],o)
    return o

def probe_fibers(n,m,q,o):
    ws=list(words(m,n)); groups=defaultdict(list)
    allmat=list(rows(n,n))
    # Full one-probe responses are equivalent to the row and column lists,
    # also directly check the rank-one evaluations on this finite horizon.
    probes=[tuple(v if (u>>j)&1 else 0 for j in range(n))
            for u in range(1,1<<n) for v in range(1,1<<n)]
    full_signatures={}
    for Ds in product(allmat,repeat=m):
        L=tuple(row_word(q,Ds,w) for w in ws)
        O=tuple(col_word(o,Ds,w) for w in ws)
        key=(L,O)
        groups[key].append(Ds)
        sig=tuple(dot(act(x,U),y) for x in L for y in O for U in probes)
        old=full_signatures.setdefault(sig,key)
        assert old==key
    assert len(full_signatures)==len(groups)
    for (L,O),g in groups.items():
        assert len(g)==2**(m*(n-rank(L))*(n-rank(O)))
        ref=g[0]
        for Ds in g:
            for A,B in zip(ref,Ds):
                E=diff(A,B)
                assert all(act(x,E)==0 for x in L)
                assert all(col(E,y)==0 for y in O)
            # Two independently selected rank-one probes recover each coefficient.
            u0=q&-q; w0=o&-o
            for A in Ds:
                for i in range(n):
                    U=tuple((1<<i) if (u0>>j)&1 else 0 for j in range(n))
                    for j in range(n):
                        Z=tuple(w0 if h==j else 0 for h in range(n))
                        assert dot(act(act(act(q,U),A),Z),o)==((A[i]>>j)&1)
    return len(allmat)**m,len(groups),max(map(len,groups.values()))

def handoffs(r,n,alpha,beta,q,o):
    Is=[i for i in rows(r,n) if rank(i)==r and act(alpha,i)==q and col(i,o)==beta]
    Ps=list(rows(n,r))
    nodes=[(i,p) for i in Is for p in Ps if mul(i,p)==identity(r) and col(p,beta)==o]
    adj=[[] for _ in nodes]; edges=0; checks=0
    Bs=list(rows(r,r))
    for j,(i,p) in enumerate(nodes):
        for k in range(j):
            ii,pp=nodes[k]
            same_i=i==ii and rank(diff(p,pp))==1
            same_p=p==pp and rank(diff(i,ii))==1
            if not(same_i or same_p):continue
            adj[j].append(k);adj[k].append(j);edges+=1
            for B in Bs:
                X=mul(mul(p,B),i);Y=mul(mul(pp,B),ii)
                assert rank(X)==rank(Y)==rank(B)
                assert rank(diff(X,Y))<=1
                if same_i:
                    assert mul(i,X)==mul(B,i)==mul(i,Y)
                else:
                    assert mul(X,p)==mul(p,B)==mul(Y,p)
                checks+=1
    seen={0};todo=deque([0])
    while todo:
        for j in adj[todo.popleft()]:
            if j not in seen:seen.add(j);todo.append(j)
    assert len(seen)==len(nodes)
    return len(nodes),edges,checks

if __name__=='__main__':
    for n,m in [(2,1),(2,2),(3,1)]:
        for o in (1,2):
            print('probe fibers',n,m,o,probe_fibers(n,m,1,o),flush=True)
    for r,n in [(1,2),(2,3),(2,4)]:
        for beta in (1,2) if r>1 else (1,):
            print('handoffs',r,n,beta,handoffs(r,n,1,beta,1,beta),flush=True)
