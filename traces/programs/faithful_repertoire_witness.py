"""Finite checks of invariant factors and minimal faithful linear quotients.
Polynomials over F2 are encoded as bit patterns. Standard library only.
"""
from itertools import combinations
from functools import lru_cache


def deg(a): return a.bit_length()-1

def rem(a,b):
    assert b
    while deg(a)>=deg(b): a ^= b << (deg(a)-deg(b))
    return a

def mul(a,b):
    z=0
    while b:
        if b&1: z ^= a
        a <<= 1; b >>= 1
    return z

def gcd(a,b):
    while b: a,b=b,rem(a,b)
    return a

def div(a,b):
    q=0
    while deg(a)>=deg(b):
        s=deg(a)-deg(b); q ^= 1<<s; a ^= b<<s
    assert a==0
    return q

def factor(a):
    out=[]
    for d in range(1,deg(a)+1):
        for p in range(1<<d,1<<(d+1)):
            e=0
            while a!=1 and rem(a,p)==0:
                a=div(a,p); e+=1
            if e: out.append((p,e))
        if a==1: break
    assert a==1
    return out

def lam(k):
    a=1
    for i in range(1,k+1): a=mul(a,(1<<(1<<i))^2)
    return a

def rank(vecs):
    piv={}
    for a in vecs:
        while a:
            j=deg(a)
            if j in piv: a ^= piv[j]
            else: piv[j]=a; break
    return len(piv)

def kappa(p,k):
    a=[1]
    for i in range(1,k): a.append((a[-1]<<1)^((p>>(k-i))&1))
    return a

def response_columns(k,f,a=1):
    q=deg(f); out=[]
    for i in range(k):
        for j in range(q):
            b=rem(a<<j,f); val=0; shift=0
            for p in range(1<<k,1<<(k+1)):
                g=gcd(p,f)
                val |= rem(mul(b,kappa(p,k)[i]),g)<<shift
                shift+=deg(g)
            out.append(val)
    return tuple(out)

@lru_cache(None)
def subspaces(n):
    # Enumerate each RREF basis using pivot positions, then make a set bitmask.
    out=[]
    for d in range(n+1):
        for piv in combinations(range(n),d):
            free=[(i,j) for i,p in enumerate(piv) for j in range(p+1,n) if j not in piv]
            for z in range(1<<len(free)):
                rows=[1<<p for p in piv]
                for i,(r,c) in enumerate(free):
                    if z>>i&1: rows[r] ^= 1<<c
                vs=[0]
                for r in rows: vs += [x^r for x in vs]
                out.append((d,tuple(rows),sum(1<<x for x in vs)))
    return tuple(sorted(out,reverse=True))

def faithful_minimum(gs):
    n=sum(map(deg,gs)); g=gs[-1]
    if g==1: return 0,0,1
    units=[a for a in range(1<<deg(g)) if gcd(a,g)==1]
    def act(a,x):
        y=0; off=0
        for h in gs:
            d=deg(h); z=(x>>off)&((1<<d)-1)
            y |= rem(mul(a,z),h)<<off; off+=d
        return y
    # Directly calculate the distinct group actions and each difference image.
    actions=[tuple(act(a,x) for x in range(1<<n)) for a in units]
    assert len(set(actions))==len(units)
    differences=[sum(1<<z for z in {x^y for x,y in enumerate(T)})
                 for a,T in zip(units,actions) if a!=1]
    best=None
    for d,rows,K in subspaces(n):
        if any((I & K)==I for I in differences): continue
        if not all(all(K>>T[r]&1 for r in rows) for T in actions): continue
        if best is None: best=n-d
        if any(all(not (K>>(x^T[x])&1) for a,T in zip(units,actions) if a!=1)
               for x in range(1<<n)):
            return best,n-d,len(units)
    raise AssertionError('no faithful quotient')

def predicted_min(g):
    nonlinear=0; binary=[]; order=1
    for p,s in factor(g):
        d=deg(p); order*=((1<<d)-1)*(1<<(d*(s-1)))
        if d>=2: nonlinear+=d*s
        elif s>=2: binary.append(s)
    return nonlinear+sum(binary)-max(0,len(binary)-1),nonlinear+sum(binary),order

def main():
    cases=layers=actions=0
    models=set()
    for k in range(1,5):
        for q in range(1,8):
            for f in range(1<<q,1<<(q+1)):
                gs=tuple(gcd(f,lam(j)) for j in range(1,k+1))
                g=gs[-1]
                base=rank(response_columns(k,f))
                assert base==sum(map(deg,gs)),(k,f,base,gs)
                cases+=1
                for p,s in factor(g):
                    a=1; old=base
                    for j in range(1,s+1):
                        a=mul(a,p); new=rank(response_columns(k,f,a))
                        predicted=deg(p)*sum(rem(h,a)==0 for h in gs)
                        assert old-new==predicted,(k,f,p,j,old,new,predicted)
                        old=new; layers+=1
                # Exact equality of induced actions on the actual response space.
                if q<=5:
                    seen={}
                    for a in range(1<<q):
                        if gcd(a,f)!=1: continue
                        cols=response_columns(k,f,a); z=rem(a,g)
                        if z in seen: assert seen[z]==cols
                        else: seen[z]=cols
                        actions+=1
                    assert len(set(seen.values()))==len(seen)==predicted_min(g)[2]
                if base<=6: models.add(tuple(h for h in gs if h!=1) or (1,))
    for gs in models:
        assert faithful_minimum(gs)==predicted_min(gs[-1]),gs
    print('response configurations:',cases)
    print('primary layers:',layers)
    print('unit action comparisons:',actions)
    print('exhaustive faithful and free-orbit quotient models:',len(models))
    print('all assertions passed')

if __name__=='__main__': main()
