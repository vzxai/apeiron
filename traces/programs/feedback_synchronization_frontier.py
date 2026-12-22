"""Exact finite feedback/synchronization checks; Python standard library."""
from itertools import combinations
from functools import lru_cache
from collections import defaultdict

def rank(rows):
    piv={}
    for r in rows:
        while r:
            i=r.bit_length()-1
            if i in piv:r^=piv[i]
            else:piv[i]=r;break
    return len(piv)

def active_rows(t,v):
    rows=[]
    for x in range(1,1<<t):
        if (x&v).bit_count()%2==0 and rank(rows+[x])>len(rows):
            rows.append(x)
    return rows

def matrix_columns(rows,t):
    return tuple(sum(((r>>i)&1)<<j for j,r in enumerate(rows)) for i in range(t))

def initial_fiber(t,v):
    A=active_rows(t,v)
    u=next(i for i in range(1<<t) if (i&v).bit_count()%2)
    # parameter alpha is bottom row change; v may be selected so B0 v has last bit 1.
    return {tuple(sorted(matrix_columns(A+[u^a],t))):a for a in range(1<<t)
            if (a&v).bit_count()%2==0}

def sync_distance(v,a):
    z=(v&a).bit_count()
    x=(v&~a).bit_count()
    y=(a&~v).bit_count()
    return x+y-1 if z==0 else x+y+3*z//2-3

def subsets(seq):
    for k in range(1,len(seq)+1):
        yield from combinations(seq,k)

def maxmatch(params,v,w):
    @lru_cache(None)
    def mm(P):
        if len(P)<2:return 0
        a,*rest=P
        best=mm(tuple(rest))
        for j,b in enumerate(rest):
            if sync_distance(v,a^b)<=w:
                best=max(best,1+mm(tuple(rest[:j]+rest[j+1:])))
        return best
    return mm(tuple(sorted(params)))

def test(t, full=True):
    mask=(1<<(t-1))-1
    @lru_cache(None)
    def moves(K):
        first=K[0]
        actions={(a&mask,b&mask) for i,a in enumerate(first)
                 for j,b in enumerate(first) if i!=j}
        result=set()
        for a,c in actions:
            out=set()
            for B in K:
                for i,x in enumerate(B):
                    if x&mask!=a:continue
                    for j,y in enumerate(B):
                        if i!=j and y&mask==c:
                            C=list(B);C[j]^=x
                            out.add(tuple(sorted(C)))
            result.add(tuple(sorted(out)))
        result.discard(K)
        return tuple(result)
    @lru_cache(None)
    def splits(K):
        # binary partitions, each once; messages depend only on current state
        return tuple((tuple(x for i,x in enumerate(K) if m>>i&1),
                      tuple(x for i,x in enumerate(K) if not(m>>i&1)))
                     for m in range(1,(1<<len(K))-1,2))
    @lru_cache(None)
    def cap(K,w,b):
        if len(K)==1:return True
        if len(K)>2**(b+1):return False # universal label-capacity obstruction
        if b and any(cap(X,w,b-1) and cap(Y,w,b-1) for X,Y in splits(K)):
            return True
        return w>0 and any(cap(X,w-1,b) for X in moves(K))
    @lru_cache(None)
    def feasible(K,E,costW,costB):
        if len(K)==1:return True
        if len(K)>2**(E//costB+1):return False
        if E>=costB and any(feasible(X,E-costB,costW,costB) and
                             feasible(Y,E-costB,costW,costB) for X,Y in splits(K)):
            return True
        return E>=costW and any(feasible(X,E-costW,costW,costB) for X in moves(K))
    nK=ncap=nscalar=0
    for wt in range(1,t+1):
        v=(1<<wt)-1
        fiber=initial_fiber(t,v)
        for subset in subsets(sorted(fiber)):
            if len(subset)==1:continue
            K=tuple(subset)
            N=len(K); b=(N-1).bit_length()
            params=[fiber[x] for x in K]
            nK+=1
            repeated=wt==2
            lim=max(1,2*t-3)
            if not repeated:
                # Compute all possible matching thresholds, independently of dynamic search.
                match=[maxmatch(params,v,w) for w in range(lim+1)]
                need=N-(1<<(b-1))
                ws=next(w for w,a in enumerate(match) if a>=need)
            for w in range(lim+1):
                for bits in range(b+1):
                    expected=(N<=2**bits if repeated else N-match[w]<=2**bits)
                    assert cap(K,w,bits)==expected,(t,wt,K,w,bits,expected)
                    ncap+=1
            for cw,cb in [(1,1),(1,2),(1,3),(2,1),(2,3)]:
                opt=b*cb if repeated else min(b*cb,(b-1)*cb+cw*ws)
                assert feasible(K,opt,cw,cb)
                assert not feasible(K,opt-1,cw,cb)
                nscalar+=1
    print(f"t={t}: populations={nK}, cap checks={ncap}, scalar checks={nscalar}, cap cache={cap.cache_info().currsize}, scalar cache={feasible.cache_info().currsize}")
    return nK,ncap,nscalar

if __name__=='__main__':
    results=[test(t) for t in (2,3,4)]
    print("TOTAL",tuple(map(sum,zip(*results))))
    v=1
    # Shift covectors to positions outside support of v.
    A=tuple(x<<1 for x in (0,1,2,4))
    B=tuple(x<<1 for x in (0,1,2,6))
    assert rank(A)==rank(B)==3
    assert maxmatch(A,v,1)==1 and maxmatch(A,v,2)==2
    assert maxmatch(B,v,1)==2
    print("Same ambiguity group witness verified.")
