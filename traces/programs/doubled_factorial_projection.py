"""Exact checks for the two-cofactor projection theorem.
All generator columns and costs are integer; scaled bounds use lo as aQ.
No numerical volume computation is used.
"""
from bisect import bisect_right
from collections import defaultdict, Counter
from itertools import combinations
from math import isqrt
from random import Random


def primes_up_to(n):
    sieve = bytearray(b'\1') * (n+1)
    sieve[:2] = b'\0\0'
    for p in range(2,isqrt(n)+1):
        if sieve[p]:
            sieve[p*p:n+1:p] = b'\0' * ((n-p*p)//p+1)
    return [p for p in range(2,n+1) if sieve[p]]


def legendre(m,p):
    v=0
    while m:
        m//=p
        v+=m
    return v


def make(lo,hi):
    assert hi < 3*lo
    ps=[p for p in primes_up_to(hi) if p>=lo]
    assert ps and ps[0]**2>hi
    sizes=sorted(set(ps)|{2*p for p in ps if 2*p<=hi})
    low={p for p in ps if 2*p<=hi}
    high=set(ps)-low
    columns={}
    for m in sizes:
        v=[legendre(m,p) for p in ps]+[0]
        h={p:v[i]-v[i+1] for i,p in enumerate(ps) if v[i]!=v[i+1]}
        top=ps[bisect_right(ps,m)-1]
        pred=bisect_right(ps,m//2)-1
        expect=Counter([top])
        if pred>=0:
            assert top in high
            assert ps[pred] in low
            expect[ps[pred]]+=1
        assert h==dict(expect)
        columns[m]=set(h)
    for p in low: assert columns[p]=={p}
    return ps,low,high,columns


def verify(lo,hi,ps,low,high,columns,removed):
    delete_high=high & removed
    delete_low=low & removed
    surviving={}
    for m,h in columns.items():
        removed_high=h & delete_high
        if removed_high:
            assert len(removed_high)==1
            left=h-removed_high
            # Containment in the free sum: one deleted unit costs lo,
            # and the retained part has a singleton realization of cost p.
            assert len(left)<=1 and left<=low
            assert sum(left)+lo<=m
            # Projected generator is zero or dominated by a retained lower basis.
            if left: assert columns[next(iter(left))]==left
        else:
            surviving[m]=h.copy()
    groups=defaultdict(list)
    for m,h in surviving.items():
        j=h & high
        assert len(j)<=1
        if j: groups[next(iter(j))].append((m,h))
    assigned={}
    for j,items in groups.items():
        common=set.intersection(*(h for _,h in items)) & delete_low
        assert len(common)<=1
        if common: assigned[j]=next(iter(common))
    residual=Counter()
    for m,h in surviving.items():
        for j in h & high:
            if j in assigned:
                assert assigned[j] in h
                h.remove(assigned[j])
        for i in h & delete_low:
            residual[i]+=1
    for i in delete_low:
        assert 1<=residual[i]<=3,(lo,hi,i,residual[i])
    return len(delete_high),len(delete_low),max(residual.values(),default=0)


def main():
    rng=Random(20261220)
    ranges=[(10,19),(10,27),(20,55),(30,87),(100,250),(100,299),
            (200,599),(500,1300),(1000,2999),(10000,29999)]
    tests=checked_cols=high_rows=low_rows=0
    max_residual=0
    for lo,hi in ranges:
        ps,low,high,cols=make(lo,hi)
        checked_cols+=len(cols)
        if len(ps)<=12:
            patterns=[set(c) for r in range(len(ps)+1) for c in combinations(ps,r)]
        else:
            patterns=[set(),set(ps),set(low),set(high)]
            patterns.extend({p} for p in ps[:50])
            for _ in range(100):
                prob=rng.random()
                patterns.append({p for p in ps if rng.random()<prob})
        localmax=0
        for removed in patterns:
            h,l,r=verify(lo,hi,ps,low,high,cols,removed)
            tests+=1; high_rows+=h; low_rows+=l
            max_residual=max(max_residual,r); localmax=max(localmax,r)
        print(lo,hi,len(ps),len(cols),len(patterns),localmax)
    print('projection patterns',tests,'generator columns',checked_cols,
          'deleted high rows',high_rows,'deleted low rows',low_rows,
          'maximum residual row degree',max_residual)

if __name__=='__main__': main()
