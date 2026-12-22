"""Exact relative continuation learning over F2; standard library only.
The learner gets an established old linear model, a new-output oracle, and
an independently justified upper bound on the rank increment.
"""
from itertools import product
from functools import lru_cache
from random import Random

ALPHABET='01'
def words(n):
    return [''.join(w) for k in range(n+1) for w in product(ALPHABET,repeat=k)]
def xorrows(rows, coeff):
    x=0
    for i,b in enumerate(rows):
        if coeff>>i&1: x^=b
    return x
def coords(rows,x):
    # Express x in independent binary row vectors, with exact elimination.
    piv={}
    for i,v in enumerate(rows):
        c=1<<i
        while v:
            j=v.bit_length()-1
            if j not in piv: piv[j]=(v,c); break
            w,b=piv[j]; v^=w; c^=b
        else: raise ValueError('dependent basis')
    c=0
    while x:
        j=x.bit_length()-1
        if j not in piv: return None
        w,b=piv[j]; x^=w; c^=b
    return c

def independent(items, vector):
    chosen=[]; rows=[]
    for item in items:
        v=vector(item)
        if coords(rows,v) is None: chosen.append(item); rows.append(v)
    return chosen,rows

def pack(seq): return sum((v&1)<<i for i,v in enumerate(seq))
def step(x,T): return xorrows(T,x)
def state(w,alpha,T):
    for a in w: alpha=step(alpha,T[a])
    return alpha
def output(w,alpha,T,beta): return (state(w,alpha,T)&beta).bit_count()&1

def learn(alpha,T,beta,r,s,g):
    """Keep the old state coordinates and exact old transition matrices."""
    assert r>0
    old=lambda w:state(w,alpha,T)
    P,R=independent(words(r-1),old)
    assert len(P)==r and P[0]==''
    lam=lambda u:coords(R,old(u))
    @lru_cache(None)
    def query(w): return g(w)
    # seed (i,a), shifted by t: e_{p_i a}(t v)
    def ev(item,v):
        i,a,t=item; u=P[i]+a; tail=t+v
        ans=query(u+tail)
        c=lam(u)
        for j,p in enumerate(P):
            if c>>j&1: ans^=query(p+tail)
        return ans
    if s:
        W=words(s-1)
        items=[(i,a,t) for i in range(r) for a in ALPHABET for t in W]
        K,M=independent(items,lambda item:pack(ev(item,v) for v in W))
        assert len(K)<=s
        # select independent columns of the kernel Hankel block
        Q,_=independent(range(len(W)),lambda j:pack(row>>j&1 for row in M))
        Q=[W[j] for j in Q]
    else: K=[]; Q=[]
    h=len(K)
    H=[pack(ev(item,v) for v in Q) for item in K]
    def kc(item):
        c=coords(H,pack(ev(item,v) for v in Q))
        assert c is not None
        return c
    newT={}
    for a in ALPHABET:
        B=[kc((i,a,'')) for i in range(r)]
        C=[kc((i,b,t+a)) for i,b,t in K]
        newT[a]=[T[a][i] | (xorrows(B,coords(R,1<<i))<<r) for i in range(r)]+[v<<r for v in C]
    gb=[query(p) for p in P]
    gamma=pack((xorrows(gb,coords(R,1<<i))) for i in range(r))
    eta=pack(ev(item,'') for item in K)
    # epsilon is in P; initial kernel coordinate is zero.
    # Record query lengths independently from the cache internals.
    return alpha,newT,beta,gamma|(eta<<r),P,K,Q,query.cache_info().misses

D=('0','01','10','111')
def counts(w):
    # independent segmentation recurrence, retaining parity of even/odd piece counts
    dp=[(0,0)]*(len(w)+1); dp[0]=(1,0)
    for i in range(1,len(w)+1):
        even=odd=0
        for d in D:
            if i>=len(d) and w[i-len(d):i]==d:
                e,o=dp[i-len(d)]; even^=o; odd^=e
        dp[i]=(even,odd)
    return dp[-1]

if __name__=='__main__':
    alpha=pack([1,1,0]); beta=1
    T={'0':[pack(x) for x in [(0,0,1),(1,1,0),(0,0,0)]],
       '1':[pack(x) for x in [(0,1,1),(0,0,1),(1,1,0)]]}
    queried=set()
    def g(w): queried.add(w); return counts(w)[1]
    a,U,b,c,P,K,Q,n=learn(alpha,T,beta,3,5,g)
    assert n==len(queried)
    print('old prefix basis',P,'kernel basis',K,'kernel suffix basis',Q)
    print('old rank 3, increment',len(K),'joint rank',3+len(K))
    print('new oracle queries',n,'max length',max(map(len,queried)))
    for sym in ALPHABET:
        assert [x&7 for x in U[sym]]==T[sym]+[0]*len(K)
        print('T'+sym,[format(x,'0'+str(3+len(K))+'b')[::-1] for x in U[sym]])
    print('initial',a,'old output',b,'new output',c)
    test=words(12); unseen=0
    for w in test:
        e,o=counts(w)
        assert output(w,a,U,b)==e^o==output(w,alpha,T,beta)
        assert output(w,a,U,c)==o
        unseen+=w not in queried
    print('verified',len(test),'including unseen',unseen)
    for w in ['01'*1000,'111'*1000,'0'*10000]:
        e,o=counts(w); assert (output(w,a,U,b),output(w,a,U,c))==(e^o,o)
        print('long',len(w),'old',e^o,'new',o)
    # Independently exercise reconstruction with random block-triangular extensions.
    rng=Random(20261219); checks=0
    for r in range(1,4):
        # old unary-delay behavior on both alphabet symbols, minimal rank r
        oldT={sym:[1<<(i+1) if i+1<r else 0 for i in range(r)] for sym in ALPHABET}
        for s in range(0,4):
            for _ in range(20):
                Z={sym:[v|(rng.randrange(1<<s)<<r) for v in oldT[sym]]+[rng.randrange(1<<s)<<r for i in range(s)] for sym in ALPHABET}
                true_c=rng.randrange(1<<(r+s)); log=set()
                def oracle(w): log.add(w); return output(w,1,Z,true_c)
                aa,V,bb,cc,_,ks,_,_=learn(1,oldT,1<<(r-1),r,s,oracle)
                assert max(map(len,log))<=r+2*s-1
                for w in words(7):
                    assert output(w,aa,V,cc)==output(w,1,Z,true_c)
                    assert output(w,aa,V,bb)==output(w,1,oldT,1<<(r-1))
                checks+=1
    print('random extensions verified',checks)
