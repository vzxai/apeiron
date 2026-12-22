#!/usr/bin/env python3
"""Exact finite witness for bounded-cofactor factorial projection.
No third-party dependencies.  The asymptotic estimates are not tested here.
"""
from math import factorial, log
from bisect import bisect_right

def primes_up_to(n):
    sieve = bytearray(b'\x01') * (n + 1)
    sieve[:2] = b'\x00\x00'
    for p in range(2, int(n**0.5) + 1):
        if sieve[p]:
            sieve[p*p:n+1:p] = b'\x00' * (((n-p*p)//p)+1)
    return [i for i in range(2, n+1) if sieve[i]]

def inventory(t, generators):
    # Each exact-cost dictionary retains a witness, not all histories.
    D = [dict() for _ in range(t+1)]
    D[0][1] = ()
    for m in sorted(generators):
        f = factorial(m)
        for n in range(m, t+1):
            for a, rep in D[n-m].items():
                D[n].setdefault(a*f, rep+(m,))
    out = {}
    for n, row in enumerate(D):
        for a, rep in row.items():
            out.setdefault(a, rep)
    return out

def val(a, p):
    n = 0
    while a % p == 0:
        a //= p
        n += 1
    return n

def product_factorials(rep):
    a = 1
    for m in rep:
        a *= factorial(m)
    return a

def verify(t, K, R, full, restricted):
    ps = primes_up_to(t)
    small = [p for p in ps if p <= R]
    large = [p for p in ps if p > R]
    events = sorted({k*p for p in large for k in range(1, t//p+1)})
    rounded = [0]*(t+1)
    for m in range(1, t+1):
        j = bisect_right(events, m)
        rounded[m] = events[j-1] if j else 0
        for p in large:
            assert val(factorial(m),p) == val(factorial(rounded[m]),p)
    H = K*R
    seen = set()
    lows, tails = set(), set()
    for a, rep in full.items():
        lo = tuple(val(a,p) for p in small)
        mid_rep = tuple(rounded[m] for m in rep if m <= H and rounded[m])
        hi = tuple(sorted(rounded[m] for m in rep if m > H and rounded[m]))
        assert all(any(m%p==0 and m//p<=K for p in large) for m in mid_rep)
        assert all(2*m>H for m in hi)
        mid = product_factorials(mid_rep)
        assert mid in restricted and a % mid == 0
        assert sum(mid_rep)+sum(hi) <= t
        assert all(val(a,p)==val(mid*product_factorials(hi),p) for p in large)
        key = (lo,mid,hi)
        assert key not in seen
        seen.add(key); lows.add(lo); tails.add(hi)
    assert len(full) <= len(lows)*len(tails)*len(restricted)
    # Exact weighted comparison for q=1,2, using the common denominator t!^q.
    den = factorial(t)
    for q in (1,2):
        assert all(den % a == 0 for a in full)
        left = sum((den//a)**q for a in full)
        right = len(lows)*len(tails)*sum((den//a)**q for a in restricted)
        assert left <= right
    return len(full), len(lows), len(tails)

def main():
    profiles = checked = 0
    print('t    full      K=1      K=2      K=3      K=4      K=8')
    for t in (12,20,28,36,44):
        ps = primes_up_to(t)
        full = inventory(t, range(2,t+1))
        counts = []
        for K in (1,2,3,4,8):
            gens = {p*k for p in ps for k in range(1,min(K,t//p)+1)}
            restricted = inventory(t,gens)
            counts.append(len(restricted))
            if K>=2:
                for R in (2,3,5,7):
                    n, _, _ = verify(t,K,R,full,restricted)
                    checked += n; profiles += 1
        print(f'{t:2d} {len(full):7d} ' + ' '.join(f'{n:8d}' for n in counts))
    print(f'Projection profiles: {profiles}; distinct products checked across profiles: {checked}; exact weighted comparisons: {2*profiles}')

if __name__=='__main__':
    main()
