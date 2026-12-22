"""Check the deterministic truncated-count/void return-tail inequality.
No sieve theorem or prime-void asymptotic is tested by this script.
"""
from bisect import bisect_left
from collections import Counter
from math import isqrt
from random import Random


def primes(n):
    a = bytearray(b'\1')*(n+1)
    a[:2] = b'\0\0'
    for p in range(2,isqrt(n)+1):
        if a[p]:
            a[p*p::p] = b'\0'*((n-p*p)//p+1)
    return [i for i in range(n+1) if a[i]]


def verify(events, layers, H, origin, thresholds):
    # Ordered (position,label) events; no coincidences required by the bound.
    events = sorted(events)
    xs = [x for x,j in events]
    counts = Counter((x-origin)//H for x in xs)
    nchecks = 0
    for label in layers:
        obs = [x for x,j in events if j == label]
        if len(obs)<2: continue
        occupied = {(x-origin)//H for x in obs}
        gaps = []
        for p,q in zip(obs,obs[1:]):
            d = bisect_left(xs,q)-bisect_left(xs,p)
            gaps.append((p,q,d))
        # The ambient event range here is exactly the observed input. Empty
        # exterior cells are allowed; only complete consecutive gaps counted.
        bad = {i for i in counts if i-1 not in occupied or i+1 not in occupied}
        void_mass = sum(counts[i] for i in bad)
        long_mass = 0
        for p,q,d in gaps:
            if q-p>4*H:
                long_mass += d
                assert all((x-origin)//H in bad for x in xs[bisect_left(xs,p):bisect_left(xs,q)])
        assert long_mass <= void_mass
        for D in thresholds:
            short = sum(d for p,q,d in gaps if q-p<=4*H and d>=D)
            high_mass = sum(n for n in counts.values() if 5*n>=D)
            total = sum(d for p,q,d in gaps if d>=D)
            assert short <= 5*high_mass
            assert total <= 5*high_mass+void_mass
            nchecks += 1
    return nchecks


def main():
    rng=Random(1729)
    P=primes(2**19)
    J=(1,2,3,5)
    nchecks=0; nevents=0
    for X in (2**14,2**16,2**18):
        ev=[(j*p,j) for j in J for p in P if X<=j*p<2*X]
        nevents+=len(ev)
        for H in (8,16,33,65,129):
            for origin in (0, H//2, H-1):
                nchecks+=verify(ev,J,H,origin,(4,8,16,32,64,128))
    print('genuine events', nevents, 'checks', nchecks)
    synthetic=0
    for _ in range(250):
        ev=[(x,rng.randrange(3)) for x in rng.sample(range(300),rng.randrange(10,180))]
        H=rng.randrange(1,60)
        synthetic+=verify(ev,range(3),H,rng.randrange(H),(2,5,9,20,50))
    print('synthetic checks',synthetic,'failed assertions 0')

if __name__=='__main__': main()
