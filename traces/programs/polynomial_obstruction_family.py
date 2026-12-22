"""Verify the all-polynomial coupling-retention rank theorem over F2.
Polynomials and binary rows are encoded as integers. No external packages.
Direct oracle: apply f(D_p) to a quotient generator and convert the returned
row to the actual cyclic basis of A_p. Compare its residue against a second
implementation using the common polynomial representation.
"""
from collections import Counter

def deg(a): return a.bit_length()-1

def pmul(a,b):
    c=0
    while b:
        if b&1: c^=a
        a<<=1; b>>=1
    return c

def divmodp(a,b):
    assert b
    q=0
    while a and deg(a)>=deg(b):
        i=deg(a)-deg(b); q^=1<<i; a^=b<<i
    return q,a

def rem(a,b): return divmodp(a,b)[1]

def gcd(a,b):
    while b: a,b=b,rem(a,b)
    return a

def factor(f):
    out=[]
    for d in range(1,deg(f)+1):
        for g in range(1<<d,1<<(d+1)):
            e=0
            while f!=1 and rem(f,g)==0:
                f=divmodp(f,g)[0]; e+=1
            if e: out.append((g,e))
        if f==1: break
    assert f==1
    return out

def act(x,rows):
    y=0
    while x:
        bit=x&-x; y^=rows[deg(bit)]; x^=bit
    return y

def rank(xs):
    piv={}
    for x in xs:
        while x:
            i=deg(x)
            if i in piv: x^=piv[i]
            else: piv[i]=x; break
    return len(piv)

def coord(x,rows):
    piv={}
    for i,r in enumerate(rows):
        a=1<<i
        while r:
            j=deg(r)
            if j in piv: z,b=piv[j]; r^=z; a^=b
            else: piv[j]=(r,a); break
        assert r
    a=0
    while x:
        z,b=piv[deg(x)]; x^=z; a^=b
    return a

def ap_rows(k,p):
    return [((1<<(i+1)) if i+1<k else 0) ^ ((p>>(k-1-i))&1) for i in range(k)]

def direct(k,f,p,B):
    n=deg(f); A=ap_rows(k,p)
    cyc=[1]
    for _ in range(k-1): cyc.append(act(cyc[-1],A))
    C=[(1<<(i+1)) if i+1<n else f^(1<<n) for i in range(n)]
    D=A+[B[i]^(C[i]<<k) for i in range(n)]
    x=1<<k; y=0
    for i in range(n+1):
        if f>>i&1: y^=x
        x=act(x,D)
    assert y < 1<<k
    return rem(coord(y,cyc),gcd(p,f))

def common(k,f,p,B):
    # H_i(t)=f(t)>>(i+1), since polynomial coefficients are bits.
    b=[0]*k
    for i,row in enumerate(B):
        for j in range(k):
            if row>>j&1: b[j]^=f>>(i+1)
    kap=1; z=0
    for i in range(k):
        z^=pmul(b[i],kap)
        if i+1<k: kap=(kap<<1)^((p>>(k-1-i))&1)
    return rem(z,gcd(p,f))

def predicted(k,f):
    z=0
    for g,e in factor(f):
        d=deg(g); s=min(e,k//d)
        z+=d*(s*(k+1)-d*s*(s+1)//2)
    return z

def check(k,f):
    n=deg(f); cols=[]; checks=0
    for b in range(k*n):
        B=[0]*n; B[b//k]=1<<(b%k)
        v=0; off=0
        for p in range(1<<k,1<<(k+1)):
            x=direct(k,f,p,B); y=common(k,f,p,B)
            assert x==y,(k,f,p,B,x,y)
            v|=x<<off; off+=deg(gcd(p,f)); checks+=1
        cols.append(v)
    r=rank(cols); want=predicted(k,f)
    assert r==want,(k,f,r,want)
    tau=sum(deg(g)*min(e,k//deg(g)) for g,e in factor(f))
    assert rank(cols[::k])==tau,(k,f,tau)
    return checks,r,tau

def main():
    stats=Counter(); example=[]
    for k in range(1,7):
        for n in range(1,6):
            for f in range(1<<n,1<<(n+1)):
                checks,r,tau=check(k,f)
                stats['families']+=1; stats['responses']+=checks
                stats['strict_compression']+=r<k*n
                stats['zero_retention']+=r==0
                stats['no_universal_repair_for_some_couplings']+=r>tau
                if k==n and f==1<<n: example.append((k,k*n,r))
    print(dict(stats)); print('k, full coupling bits, retained bits for f=t^k:',example)
    for k,f in [(2,4),(3,8),(4,0b10101),(3,0b10011),(4,0b10011)]:
        print('k,f,full,retained:',k,bin(f),k*deg(f),predicted(k,f))
if __name__=='__main__': main()
