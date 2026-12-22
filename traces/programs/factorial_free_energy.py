#!/usr/bin/env python3
"""Finite witnesses for the factorial-product free-energy reduction.
No asymptotic entropy or singularity theorem is inferred from the tests.
All support and tree symmetry checks are exact; free energies are numerical.
"""
from collections import Counter
from math import factorial, log, exp, lgamma, pi, sqrt
from itertools import product


def primes(n):
    sieve = bytearray(b'\1')*(n+1)
    sieve[:2] = b'\0\0'
    for p in range(2, int(n**.5)+1):
        if sieve[p]:
            sieve[p*p:n+1:p] = b'\0'*((n-p*p)//p+1)
    return [i for i in range(2,n+1) if sieve[i]]


def material_inventory(t, parts=None):
    parts = list(range(2,t+1)) if parts is None else sorted(parts)
    f = {m:factorial(m) for m in parts}
    inv = {}
    histories = 0
    def rec(k,left,a):
        nonlocal histories
        histories += 1
        used = t-left
        if a not in inv or used < inv[a]: inv[a]=used
        for i in range(k,len(parts)):
            m=parts[i]
            if m>left: break
            rec(i,left-m,a*f[m])
    rec(0,t,1)
    return inv,histories


def spine_symmetry(parts, size):
    # Canonical rooted trees as sorted tuples of child signatures.
    # One leaf-continuation vertex plus a terminal leaf ensures that no
    # continuation is identical to the leaves of a designated class.
    used=sum(m+1 for m in parts)+2
    assert used<=size
    def root(children):
        c=Counter(children)
        order=1
        for child,k in c.items():
            order*=factorial(k)*child[1]**k
        sig=tuple(sorted((child[0] for child in children)))
        return (sig,order)
    leaf=((),1)
    v=root([leaf])
    for m in reversed(parts):
        v=root([v]+[leaf]*m)
    for _ in range(size-used):v=root([v])
    return v[1]


def free_energy(inv,t,q):
    return log(sum(exp(-q*log(a)) for a,m in inv.items() if m<=t))


def run():
    tmax=48
    full,nh=material_inventory(tmax)
    prime,ph=material_inventory(tmax,primes(tmax))
    assert len(prime)==ph  # triangular independence
    assert set(prime)<=set(full)
    for a,m in prime.items():assert full[a]<=m
    print('budget | all products | prime products | log Z(all,.01) | log Z(prime,.01)')
    for t in (8,16,24,32,40,48):
        print(t,sum(m<=t for m in full.values()),sum(m<=t for m in prime.values()),
              round(free_energy(full,t,.01),8),round(free_energy(prime,t,.01),8))
    # Exact splitting certificate for a fixed small-factor cutoff and slack.
    checks=0
    for t in (12,18,24,32,40,48):
        for k in (2,3,4,5,6):
            if k>=t:continue
            # m>k factors: at most floor(t/(k+1)) entries; small factors
            # greedily split into budget t-k and a remainder of budget 2k.
            def rec(m,left,parts):
                nonlocal checks
                large=[x for x in parts if x>k]
                small=[x for x in parts if x<=k]
                h=[]; tail=[]; room=t-k
                for x in small:
                    if x<=room and not tail:h.append(x);room-=x
                    else:tail.append(x)
                assert sum(tail)<=2*k
                a=1
                for x in parts:a*=factorial(x)
                b=1
                for x in large+h+tail:b*=factorial(x)
                assert a==b and sum(h)<=t-k
                checks+=1
                for x in range(m,left+1):rec(x,left-x,parts+[x])
            rec(2,t,[])
    # Actual rigid spine constructions with arbitrary prime multiplicities.
    spine=0
    ps=[2,3,5,7,11]
    seen=set()
    for counts in product(range(4),repeat=len(ps)):
        parts=[p for p,c in zip(ps,counts) for _ in range(c)]
        a=1
        for p in parts:a*=factorial(p)
        assert a not in seen;seen.add(a)
        size=sum(m+1 for m in parts)+2
        assert spine_symmetry(parts,size+3)==a
        spine+=1
    print('partition histories',nh,'prime histories',ph,'split checks',checks,'spine checks',spine)
    # Prime-factorial canonical free energy, evaluated at small q.
    print('q | q log(1/q)^2 log Z_prime | target zeta(2)')
    for q in (1e-2,1e-3,1e-4,1e-5):
        cutoff=int(40/(q*log(1/q)))+100
        val=0.
        import math
        for p in primes(cutoff):
            x=q*lgamma(p+1)
            val-=math.log1p(-exp(-x))
        print(q,q*log(1/q)**2*val,pi*pi/6)
    print('all assertions passed')

if __name__=='__main__':run()
