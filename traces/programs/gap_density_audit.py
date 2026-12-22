#!/usr/bin/env python3
"""Finite tests of the long-gap density moment inequality.
All assertions use integers or fractions. Not a test of asymptotic sieve bounds.
Usage: python gap_density_audit.py --powers 14 16 18 20
"""
import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction
from math import isqrt, log, ceil


def primes_upto(n):
    a = bytearray(b'\x01')*(n+1)
    a[:2] = b'\x00\x00'
    for p in range(2,isqrt(n)+1):
        if a[p]:
            a[p*p:n+1:p] = b'\x00'*((n-p*p)//p+1)
    return [i for i,v in enumerate(a) if v]


def integral_data(events,H,kmax):
    changes = Counter()
    for x in events:
        changes[x-H] += 1
        changes[x] -= 1
    xs = sorted(changes)
    n=0; prev=xs[0]; moments=[0]*(kmax+1); prefix=[]; counts=[]
    for x in xs:
        for k in range(1,kmax+1):
            moments[k] += (x-prev)*n**k
        prefix.append(moments[1]); n+=changes[x]; counts.append(n); prev=x
    assert n==0 and moments[1]==H*len(events)
    def area(x):
        i=bisect_right(xs,x)-1
        return 0 if i<0 else prefix[i]+(x-xs[i])*counts[i]
    return moments,area


def audit(layers,H,kmax):
    events=sorted(x for layer in layers for x in layer)
    assert len(events)==len(set(events))
    pos={x:i for i,x in enumerate(events)}
    moments,area=integral_data(events,H,kmax)
    gapchecks=momentchecks=0; maxratio=0.0; max_density_moment=0.0
    for layer in layers:
        sums=[defaultdict(int) for _ in range(kmax+1)]
        for l,r in zip(layer,layer[1:]):
            g=r-l
            if g<H: continue
            d=pos[r]-pos[l]
            assert H*d<=area(r)-area(l-H)
            gapchecks+=1
            for k in range(1,kmax+1): sums[k][g]+=d**k
        for k in range(1,kmax+1):
            lhs=H**k*sum((Fraction(v,g**(k-1)) for g,v in sums[k].items()),Fraction(0))
            rhs=2**k*moments[k]
            assert lhs<=rhs
            momentchecks+=1
            if rhs: maxratio=max(maxratio,float(lhs/rhs))
    return len(events),gapchecks,momentchecks,maxratio


def main():
    p=argparse.ArgumentParser(); p.add_argument('--powers',type=int,nargs='+',default=[14,16,18,20]); p.add_argument('--kmax',type=int,default=6); args=p.parse_args()
    primes=primes_upto(2**(max(args.powers)+1))
    total_events=total_gaps=total_moments=0
    for power in args.powers:
        X=2**power
        layers=[[j*p for p in primes if X<=j*p<2*X] for j in (1,2,3,5)]
        total_events+=sum(map(len,layers))
        for H in (max(1,ceil(log(X)/2)),ceil(log(X)),ceil(2*log(X))):
            E,g,k,ratio=audit(layers,H,args.kmax)
            total_gaps+=g;total_moments+=k
            print(f'X=2^{power} H={H} events={E} long_gap_checks={g} moment_checks={k} max_lhs_rhs={ratio:.6f}',flush=True)
    print(f'TOTAL unique_scale_events={total_events} long_gap_checks={total_gaps} moment_checks={total_moments} failures=0')
if __name__=='__main__': main()
