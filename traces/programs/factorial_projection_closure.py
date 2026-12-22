from bisect import bisect_right, bisect_left
from collections import Counter, deque
from functools import lru_cache
from random import Random


def primes(n):
    a = bytearray(b'\1')*(n+1)
    a[:2] = b'\0\0'
    for p in range(2, int(n**.5)+1):
        if a[p]: a[p*p:n+1:p] = b'\0'*((n-p*p)//p+1)
    return [p for p in range(n+1) if a[p]]


def add(dst, src, factor=1):
    for k,v in src.items():
        dst[k] += factor*v
        if not dst[k]: del dst[k]
    return dst


def model(lo,hi):
    P = [p for p in primes(hi) if p>=lo]
    D = hi//P[0]
    assert P[0]**2>hi
    def top(m): return bisect_right(P,m)-1
    @lru_cache(None)
    def h(m):
        return Counter(top(m//k) for k in range(1,m//P[0]+1))
    events = sorted({k*p for p in P for k in range(1,hi//p+1)})
    return P,D,top,h,events


def closure(P,D,hi,top,I):
    deleted=set(I); boundary=set(); queue=deque()
    def mark(p):
        if p<len(P) and p not in boundary:
            boundary.add(p); queue.append(p)
    def delete(p):
        deleted.add(p); mark(p); mark(p+1)
    for p in I: delete(p)
    while queue:
        q=queue.popleft()
        for k in range(2,D+1):
            x=k*P[q]
            if x<=hi:
                p=top(x)
                assert P[p]*2>=3*P[q]
                delete(p)
    return deleted,boundary


def shear(P,D,top,deleted,boundary):
    lam=[]
    for p,x in enumerate(P):
        z=Counter({p:1}) if p in deleted else Counter()
        if p not in deleted:
            for k in range(2,min(D,x//P[0])+1):
                add(z,lam[top(x//k)],-1)
        if p and p not in boundary: assert z==lam[-1]
        lam.append(z)
    return lam


def check(lo,hi,patterns):
    P,D,top,h,events=model(lo,hi)
    rng=Random(lo+hi)
    mx=0; tested=0; decomps=0; allzeros=0
    for I in patterns(P,rng):
        if not I: continue
        deleted,boundary=closure(P,D,hi,top,I)
        mx=max(mx,len(deleted)/len(I))
        lam=shear(P,D,top,deleted,boundary)
        def T(m):
            out=Counter({p:v for p,v in h(m).items() if p not in deleted})
            for p,v in h(m).items(): add(out,lam[p],v)
            return out
        @lru_cache(None)
        def cert(m):
            p=top(m)
            if p<0: return 0,Counter()
            if p not in deleted:
                out=T(m); assert not set(out)&deleted
                return 6*m,out
            a,u=cert(m//2); b,v=cert(m//3)
            out=add(add(Counter({p:1}),u),v)
            return P[0]+a+b,out
        for m in events:
            p=top(m); x=T(m)
            if p not in deleted:
                assert not set(x)&deleted
                allzeros+=1
            if D<=4:
                assert h(m)==add(add(Counter({p:1}),h(m//2)),h(m//3))
                cost,out=cert(m)
                assert cost<=6*m and out==x
                decomps+=1
            tested+=1
    return len(P),len(events),D,mx,tested,allzeros,decomps


def patterns(P,rng):
    n=len(P)
    for i in range(n) if n<=50 else rng.sample(range(n),30): yield {i}
    for k in (2,5,10,20):
        for _ in range(4): yield set(rng.sample(range(n),min(k,n)))
    yield set(range(n))


def fifth(lo,hi):
    P,D,top,h,events=model(lo,hi)
    m=11*lo//2
    assert m//P[0]==5
    t=h(m).copy(); t[top(m)]-=1
    if not t[top(m)]: del t[top(m)]
    assert len(t)==4 and all(v==1 for v in t.values())
    ids={p:1<<i for i,p in enumerate(t)}
    dp=[10**20]*16; dp[0]=0
    for e in events:
        u=h(e)
        if set(u)<=set(t) and all(v==1 for v in u.values()):
            mask=sum(ids[p] for p in u)
            for q in range(16):
                if not q&mask: dp[q|mask]=min(dp[q|mask],dp[q]+e)
    ps=[P[top(m//k)] for k in (2,3,5)]
    assert dp[15]>=sum(ps)>m
    assert dp[15]<=m//2+m//3+m//5
    return m,dp[15],sum(ps)

if __name__=='__main__':
    print('lo hi n events D max expansion checks zero checks certificates')
    for lo,hi in [(100,290),(100,390),(100,490),(1000,2999),(1000,3999),(1000,4999),(1000,8999),(1000,11999),(10000,49999)]:
        print(lo,hi,*check(lo,hi,patterns))
    print('fifth: m, exact minimum tail material, lower bound')
    for lo in (1000,10000,100000): print(lo,*fifth(lo,6*lo-1))
