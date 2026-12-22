"""Exact residual-incidence certificates for upper gaps in the two-cofactor model.
Run: python residual_slack_audit.py
Only genuine prime event columns are used. No volume integration or LP solver.
The lower bound on the L1 optimum is the explicit dual certificate assigning
+Q/m to each affected upper event, and -Q/m to its lower singleton.
"""
from bisect import bisect_right, bisect_left
from fractions import Fraction
from math import isqrt


def primes_to(n):
    sieve = bytearray(b'\x01') * (n+1)
    sieve[:2] = b'\x00\x00'
    for p in range(2,isqrt(n)+1):
        if sieve[p]:
            sieve[p*p:n+1:p] = b'\x00' * ((n-p*p)//p+1)
    return [p for p in range(2,n+1) if sieve[p]]


def check(Q, all_primes):
    A = 14*Q//5
    primes = all_primes[bisect_left(all_primes,Q):bisect_right(all_primes,A)]
    events = sorted(set(primes) | {2*p for p in primes if 2*p<=A})
    def h(m):
        out = []
        for k in (1,2):
            i = bisect_right(primes,m//k)-1
            if i>=0: out.append(primes[i])
        return tuple(out)
    groups = {}
    for m in events:
        col=h(m)
        if len(col)==2: groups.setdefault(col[0],[]).append((m,col[1]))
    # All selected upper gaps are complete and are above 2Q.
    q, pairs=max(((q,ps) for q,ps in groups.items() if q>=2*Q and q<primes[-1]),key=lambda item:len(item[1]))
    qnext=primes[bisect_right(primes,q)]
    assert len({p for _,p in pairs})==len(pairs)
    assert [(m,h(m)[1]) for m in events if q<=m<qnext]==pairs
    dual={}
    for m,p in pairs:
        assert h(p)==(p,) and h(m)==(q,p)
        assert 2*p<=m and m-p>=Q
        dual[m]=Fraction(Q,m)
        dual[p]=-Fraction(Q,m)
    retained={}
    for m,t in dual.items():
        assert abs(t)<=Fraction(Q,m)
        for p in h(m):
            if p!=q: retained[p]=retained.get(p,Fraction(0))+t
    assert not any(retained.values())
    objective=sum((t for m,t in dual.items() if q in h(m)),Fraction(0))
    raw=sum((Fraction(Q,m) for m in events if q in h(m)),Fraction(0))
    assert objective==raw
    # The projected lower singleton is available at cost p/Q, so its
    # material saving is at least (m-p)/Q >= 1. The entire vertical
    # contribution e_q can therefore be paid for using this saving.
    return q,qnext,len(pairs),raw,len(events),len(dual)

if __name__=='__main__':
    scales=[100,1000,10000,100000,1000000]
    ps=primes_to(14*max(scales)//5)
    print('Q q q_next affected exact_residual events dual_nonzero')
    for Q in scales:
        q,qn,k,r,g,d=check(Q,ps)
        print(Q,q,qn,k,f'{float(r):.9f}',g,d)
