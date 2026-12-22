import math, random, bisect
from collections import Counter

def audit(events, layer, H, origin=0):
    # Complete half-open gaps, marked events included at left, excluded at right.
    cells=Counter((x-origin)//H for x in events)
    E=len(events); S2=sum(n*n for n in cells.values())
    ds=[]; gs=[]; pos=neg=0.
    for l,r in zip(layer,layer[1:]):
        d=bisect.bisect_left(events,r)-bisect.bisect_left(events,l)
        a=1+(r-l)/H
        u=d*math.log((1+d)/a) # diagnostic only
        v=d*(math.log1p(d)-math.log1p(a))
        pos+=max(v,0); neg+=max(-v,0)
        ds.append(d); gs.append(a)
    # a=1+g/H; compare log(1+d) with log(1+a), so both nonnegative
    bound_pos=sum(n*math.log1p(2*n) for n in cells.values())
    bound_neg=sum(a for a in gs)/math.e
    assert pos<=bound_pos+1e-8*max(1,bound_pos)
    assert neg<=bound_neg+1e-8*max(1,bound_neg)
    for L in [1,2,4,8,16,64]:
        err=sum(d*abs(math.log1p(min(L,d))-math.log1p(min(L,a))) for d,a in zip(ds,gs))
        assert err<=bound_pos+bound_neg+1e-8*max(1,bound_pos+bound_neg)
    return sum(ds),sum(d*math.log1p(d) for d in ds)/E,sum(d*math.log1p(a) for d,a in zip(ds,gs))/E

def primes(n):
    p=bytearray(b'\1')*(n+1); p[:2]=b'\0\0'
    for i in range(2,math.isqrt(n)+1):
        if p[i]: p[i*i::i]=b'\0'*((n-i*i)//i+1)
    return [i for i in range(n+1) if p[i]]

if __name__=='__main__':
    rng=random.Random(613); checks=0
    for _ in range(1000):
        ev=sorted(rng.sample(range(2000),rng.randint(2,300)))
        layer=sorted(rng.sample(ev,rng.randint(2,len(ev))))
        audit(ev,layer,rng.randint(1,100),rng.randint(-100,100)); checks+=1
    print('synthetic configurations:',checks)
    ps=primes(2**21); total=0; configs=0
    for X in [2**14,2**16,2**18,2**20]:
        layers=[[j*p for p in ps[bisect.bisect_left(ps,(X+j-1)//j):bisect.bisect_left(ps,(2*X+j-1)//j)]] for j in [1,2,3,5]]
        ev=sorted(sum(layers,[])); assert len(ev)==len(set(ev)); total+=len(ev)
        H=math.ceil(math.log(X)); print('X',X,'E',len(ev))
        for j,lay in zip([1,2,3,5],layers):
            for h in [H,2*H,4*H]:
                for off in [0,h//2]:
                    covered,A,B=audit(ev,lay,h,off); configs+=1
                    if h==H and off==0: print(j,round(A,6),round(B,6), 'coverage',round(covered/len(ev),6))
    print('prime events',total,'prime configurations',configs,'assertions per configuration',8)
