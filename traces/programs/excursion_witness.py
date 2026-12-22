from itertools import product
from random import Random

# Matrices are tuples of row bitmasks; all arithmetic is over F2.
def xor(xs):
    a=0
    for x in xs: a^=x
    return a

def act(x,A): return xor(A[i] for i in range(len(A)) if x>>i&1)
def mul(A,B): return tuple(act(x,B) for x in A)
def ident(n): return tuple(1<<i for i in range(n))
def col(A,j): return sum(((x>>j)&1)<<i for i,x in enumerate(A))
def parity(x): return x.bit_count()&1

def independent(xs):
    piv={}; ids=[]
    for i,x in enumerate(xs):
        while x:
            p=x.bit_length()-1
            if p in piv: x^=piv[p]
            else: piv[p]=x; ids.append(i); break
    return ids

def inverse(A):
    n=len(A); a=[x|(1<<(n+i)) for i,x in enumerate(A)]
    for j in range(n):
        k=next(k for k in range(j,n) if a[k]>>j&1)
        a[j],a[k]=a[k],a[j]
        for k in range(n):
            if k!=j and a[k]>>j&1: a[k]^=a[j]
    return tuple(x>>n for x in a)

def words(m,l):
    return [w for j in range(l+1) for w in product(range(m),repeat=j)]

def prodmat(D,w,n):
    x=ident(n)
    for a in w: x=mul(x,D[a])
    return x

def span_closure(seeds,D):
    B=list(seeds); B=[B[i] for i in independent(B)]
    j=0
    while j<len(B):
        for A in D:
            x=act(B[j],A)
            if len(independent(B+[x]))>len(B): B.append(x)
        j+=1
    return B

def rank_full(D,q,o):
    L=span_closure([q],D)
    n=len(D[0]); Dt=[tuple(col(A,j) for j in range(n)) for A in D]
    O=span_closure([o],Dt)
    return len(independent([sum(parity(x&y)<<j for j,y in enumerate(O)) for x in L]))

def reconstruct(r,h,m,oracle):
    # Only accesses excursion scalar responses, never the source matrices.
    if not h: return 0,[tuple(0 for _ in range(r)) for _ in range(m)],[() for _ in range(m)],[() for _ in range(m)]
    W=words(m,h-1)
    rows=[(a,i,u) for a in range(m) for i in range(r) for u in W]
    cols=[(v,b,j) for v in W for b in range(m) for j in range(r)]
    def entry(row,co,mid=()):
        a,i,u=row; v,b,j=co
        return (oracle(a,u+mid+v,b)[i]>>j)&1
    H=[sum(entry(row,co)<<j for j,co in enumerate(cols)) for row in rows]
    R=[rows[i] for i in independent(H)]; d=len(R)
    if not d: return 0,[tuple(0 for _ in range(r)) for _ in range(m)],[() for _ in range(m)],[() for _ in range(m)]
    sel=independent([sum(entry(row,co)<<i for i,row in enumerate(R)) for co in cols]); Q=[cols[j] for j in sel]
    def vec(row,mid=()): return sum(entry(row,co,mid)<<j for j,co in enumerate(Q))
    H0=tuple(vec(row) for row in R); Hi=inverse(H0)
    CC=[mul(Hi,tuple(vec(row,(a,)) for row in R)) for a in range(m)]
    UU=[tuple(vec((a,i,())) for i in range(r)) for a in range(m)]
    VV=[mul(Hi,tuple(sum(entry(row,((),b,j))<<j for j in range(r)) for row in R)) for b in range(m)]
    return d,UU,CC,VV

def main():
    rng=Random(4317); cases=0; checks=0; ranks={}; sharp=0
    for r in range(1,4):
      for h in range(5):
       for m in (1,2):
        for _ in range(12):
         n=r+h; mask=(1<<r)-1
         D=[tuple(rng.randrange(1<<n) for _ in range(n)) for _ in range(m)]
         A=[tuple(x&mask for x in X[:r]) for X in D]
         U=[tuple(x>>r for x in X[:r]) for X in D]
         V=[tuple(x&mask for x in X[r:]) for X in D]
         C=[tuple(x>>r for x in X[r:]) for X in D]
         def F(w): return tuple(x&mask for x in prodmat(D,w,n)[:r])
         cache={}
         def E(w):
            if w not in cache:
                val=F(w)
                for j in range(1,len(w)):
                    val=tuple(x^y for x,y in zip(val,mul(E(w[:j]),F(w[j:]))))
                cache[w]=val
            return cache[w]
         def direct(a,w,b): return mul(mul(U[a],prodmat(C,w,h)),V[b])
         for w in words(m,4)[1:]:
            assert E(w)==(A[w[0]] if len(w)==1 else direct(w[0],w[1:-1],w[-1]))
         d,UU,CC,VV=reconstruct(r,h,m,lambda a,w,b:E((a,)+w+(b,)))
         for a,b in product(range(m),repeat=2):
            for w in words(m,4):
                assert mul(mul(UU[a],prodmat(CC,w,d)),VV[b])==direct(a,w,b)
                checks+=1
         old=[tuple((1<<j) if l==i else 0 for l in range(n)) for i in range(r) for j in range(r)]
         assert rank_full(D+old,1,1)==r+d
         ranks[(h,d)]=ranks.get((h,d),0)+1; cases+=1
    for s in range(1,9):
        for r in range(1,4):
            # One new operation: leave from first reference coordinate, observe last hidden coordinate.
            n=r+s; common=[(1<<r) if i==0 else 0 for i in range(r)]
            chain=[1<<(r+j+1) for j in range(s-1)]
            D0=tuple(common+chain+[1]); D1=tuple(common+chain+[1|(1<<r)])
            def response(D,l): return tuple(x&((1<<r)-1) for x in prodmat([D],(0,)*l,n)[:r])
            assert all(response(D0,l)==response(D1,l) for l in range(2*s+1))
            assert response(D0,2*s+1)!=response(D1,2*s+1)
            sharp+=1
    print('sampled models:',cases,'excursion comparisons:',checks,'sharp horizons:',sharp)
    print('ambient hidden dimension -> minimal residual dimension counts:', sorted(ranks.items()))

if __name__=='__main__': main()
