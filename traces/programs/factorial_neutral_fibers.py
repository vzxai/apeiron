"""Exact incidence and price witnesses for near-neutral factorial projection fibers.
No external dependencies. The continuous fiber integrals are evaluated numerically,
while all column, cost, and minimal event assertions use integers/Fraction.
"""
from bisect import bisect_left, bisect_right
from fractions import Fraction
from math import exp


def primes_upto(n):
    sieve = bytearray(b'\x01') * (n+1)
    sieve[:2] = b'\x00\x00'
    for k in range(2, int(n**0.5)+1):
        if sieve[k]:
            sieve[k*k:n+1:k] = b'\x00' * ((n-k*k)//k+1)
    return [i for i,v in enumerate(sieve) if v]


def check(Q):
    A = 14*Q//5
    primes = primes_upto(A)
    P = primes[bisect_left(primes,Q):]
    pmin = P[0]
    assert A < 3*pmin and pmin*pmin > A
    def pred(t):
        j = bisect_right(P,t)-1
        return P[j] if j >= 0 else None
    def column(m):
        ans = [pred(m)] if m >= pmin else []
        if m >= 2*pmin:
            ans.append(pred(m//2))
        return tuple(sorted(ans))
    # Choose a genuine doubled prime, then the first doubled event in its upper gap.
    seed = P[bisect_left(P,6*Q//5)]
    q = pred(2*seed)
    p0 = pred(q//2)
    p1 = P[bisect_right(P,p0)]
    assert p0 < p1 <= seed and q < 2*p1
    assert pred(2*p1) == q and q > A/2 and p1 < 2*pmin
    assert column(p0) == (p0,) and column(p1) == (p1,)
    assert column(q) == (p0,q) and column(2*p1) == (p1,q)
    # Independently check all allowed generator columns on these three coordinates.
    events = sorted(set(P) | {2*p for p in P if 2*p <= A})
    W = {p0,p1,q}
    costs = {}
    for m in events:
        h = column(m)
        if set(h) <= W:
            costs[h] = min(m,costs.get(h,m))
    assert costs == {(p0,):p0,(p1,):p1,(p0,q):q,(p1,q):2*p1}, costs
    # Exact ordinary-basis price and two gaps in expenditure.
    w0,w1,wq = Fraction(p0,Q),Fraction(p1,Q),Fraction(q-p0,Q)
    c = w0+wq
    gap = w1-w0
    orig_gap = Fraction(2*p1-q,Q)
    assert c == Fraction(q,Q) and gap > 0 and orig_gap > 0
    # Minimum-cost lift of z=t is (t,0), with an alternative of gap*t.
    # Verify the exact min-cost formula on integer points of the face.
    checks = 0
    for t in range(11):
        for y0 in range(11):
            for y1 in range(11):
                if y0+y1<t: continue
                lo,hi=max(0,t-y0),min(t,y1)
                vals=[q*(t-b)+2*p1*b+p0*(y0-(t-b))+p1*(y1-b) for b in range(lo,hi+1)]
                base=p0*y0+p1*y1+(q-p0)*t
                slope=p1+p0-q
                assert min(vals)==base+min(slope*lo,slope*hi)
                checks += 1
    # K for the exact linearized model at t=1/gap; numeric illustration only.
    f0,f1,fc,fd=map(float,(w0,w1,c,gap))
    K=(1-exp(-1))/(f0*fd)+exp(-1)/(f0*f1)
    avg=(f1+fc)/(f0*f1*(fc+fd))
    # original-model lower bound at t=1/orig_gap
    Klower=(1-exp(-1))/(f0*float(orig_gap))
    return (Q,p0,p1,q,p1-p0,2*p1-q,float(gap),K,Klower,avg,len(events),checks)

if __name__ == '__main__':
    print('Q p0 p1 q gap_p gap_m linear_gap K_linear K_original_lower local_mean events checks')
    for Q in (100,1000,10000,100000,1000000):
        print(*check(Q))
