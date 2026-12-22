"""Exact finite witnesses for allocation mass without projection ambiguity.
Standard library only; no high-dimensional volume calculations.
"""
from bisect import bisect_left, bisect_right
from collections import Counter
from math import isqrt

def primes_to(n):
    s=bytearray(b'\x01')*(n+1); s[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if s[p]: s[p*p:n+1:p]=b'\0'*((n-p*p)//p+1)
    return [i for i in range(n+1) if s[i]]

P=primes_to(2800000)
for Q in [100,1000,10000,100000,1000000]:
    ps=P[bisect_left(P,Q):bisect_right(P,28*Q//10)]
    n=len(ps)
    # Interior lower gaps; select one with the most upper primes.
    choices=[]
    for i,p in enumerate(ps[:-1]):
        pp=ps[i+1]
        if not (11*Q<=10*p and 10*pp<=13*Q): continue
        lo=bisect_right(ps,2*p); hi=bisect_left(ps,2*pp)
        choices.append((hi-lo,i,lo,hi))
    count,i,lo,hi=max(choices)
    interior=set(range(lo,hi-1))
    gens=sorted(set(ps+[2*p for p in ps if 2*p<=28*Q//10]))
    projected_min={}
    checked=0
    for m in gens:
        h=Counter([bisect_right(ps,m)-1])
        if m>=2*ps[0]: h[bisect_right(ps,m//2)-1]+=1
        # Check all generator columns touching a selected interior row.
        for j in interior.intersection(h):
            assert h==Counter({i:1,j:1}), (Q,m,h,i,j)
            checked+=1
            projected_min[j]=min(m,projected_min.get(j,m))
    assert all(projected_min[j]==ps[j] for j in interior)
    assert count>=2
    # In the projected free sum, Q0 is the opposite facet of a
    # simplex on len(interior) axes; its exact mixed-volume sum is k.
    print(Q,ps[i],ps[i+1],count,len(interior),checked,sep='\t')
