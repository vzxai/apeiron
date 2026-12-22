from bisect import bisect_right, bisect_left
from collections import Counter
from math import isqrt, log


def primes_to(n):
    flags=bytearray(b'\x01')*(n+1)
    flags[:2]=b'\x00\x00'
    for p in range(2,isqrt(n)+1):
        if flags[p]: flags[p*p:n+1:p]=b'\x00'*((n-p*p)//p+1)
    return [i for i,v in enumerate(flags) if v]


def floorprime(P,x,R=2):
    j=bisect_right(P,x)-1
    return P[j] if j>=0 and P[j]>=R else None


def difference(P,m,r,R):
    d=Counter()
    for j in range(1,m//R+1):
        a=floorprime(P,m//j,R); b=floorprime(P,r//j,R)
        if a: d[a]+=1
        if b: d[b]-=1
    return {p:v for p,v in d.items() if v}


def inverse(P,d,R):
    d=Counter(d); out={}
    while d:
        p=max(d); v=d.pop(p)
        if not v: continue
        out[p]=v
        for j in range(2,p//R+1):
            q=floorprime(P,p//j,R)
            if q: d[q]-=v
    return out


def valuation(m,p):
    v=0
    while m:
        m//=p; v+=m
    return v


def main():
    Ps=primes_to(1700000)
    total=0; inverse_checks=0; private_checks=0
    for k in (2,4,8,16):
        counts=[]
        for Q in (10000,100000):
            # narrow upper window, width chosen as in the proof
            a=Q*k; z=a+Q//40; R=Q-Q//(10*k); U=Q+Q//(10*k)
            selected=[]; prev=None
            for p in Ps[bisect_left(Ps,Q):bisect_right(Ps,z//k)]:
                m=k*p; r=floorprime(Ps,m); j=bisect_right(Ps,m)
                if r==prev or r< a-(a//(20*k)): continue
                if any(floorprime(Ps,m//d)!=floorprime(Ps,r//d) for d in (2**i for i in range(1,k.bit_length()-1))): continue
                q0=floorprime(Ps,r//k,R)
                if q0 is None or not (R<=q0<p<=U): continue
                # Use only examples with all the finite separation inequalities.
                if r//(k-1)<=U or m//(k+1)>=R: continue
                b=inverse(Ps,difference(Ps,m,r,R),R)
                local={q:v for q,v in b.items() if R<=q<=U}
                assert local=={p:1,q0:-1}, (k,Q,m,r,local,p,q0)
                # independently recover the full projected valuation on all primes
                # for a sample, including prime powers (the range is large).
                if len(selected)<4:
                    for q in Ps[bisect_left(Ps,R):bisect_right(Ps,m)]:
                        assert valuation(m,q)-valuation(r,q)==sum(v*valuation(t,q) for t,v in b.items())
                        inverse_checks+=1
                selected.append((p,q0)); prev=r; total+=1
            kept=selected[::2]; seen=set()
            for p,q0 in kept:
                assert p not in seen and q0 not in seen
                seen.update((p,q0)); private_checks+=1
            counts.append((len(selected),len(kept)))
        print('k=',k,'clean,disjoint (Q=10000,100000):',counts)
    print('local signatures:',total,'valuation equalities:',inverse_checks,'private pairs:',private_checks)

if __name__=='__main__': main()
