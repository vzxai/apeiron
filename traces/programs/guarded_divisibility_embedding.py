"""Exact incidence tests for the conditional guarded factorial-face embedding.

This is a synthetic ordered-threshold test, NOT a prime search or evidence for
 the prime-tuples conjecture. All thresholds, sizes and incidences are integers.
"""
from bisect import bisect_right
from fractions import Fraction
from math import lcm
from random import Random

D = 30
I = {2,5,12,14,22,24,25,26}
R = set(range(1,D+1))-I

def ceildiv(a,b): return -(-a//b)

def check(M, modulus, seed):
    rng = Random(seed)
    # The central scale is divisible by every layer index.
    base = lcm(*range(1,D+1))*100
    lo = ceildiv(2*base,61)  # base/30.5
    hi = (123*base)//122   # 30.75 times base/30.5
    width = D*modulus+2*D
    stride = width+2*D
    # Slot 0 = shared start; slot 1 = guard 0;
    # slot 2i = selected i; slot 2i+1 = guard i;
    # slot 2M+2 = shared end.
    def slot(j,t):
        start = t*stride
        b = 1+modulus*ceildiv(ceildiv(start,j)-1,modulus)
        assert start <= j*b < start+width
        return base//j+b
    mandatory = set()
    selected = {}
    forbidden = []
    for j in range(1,D+1):
        if j in I:
            times = [0,2*M+2]
        else:
            times = list(range(1,2*M+2))
        points = [slot(j,t) for t in times]
        assert points == sorted(set(points))
        assert lo <= points[0] < points[-1] <= hi
        mandatory.update(points)
        forbidden.append((points[0],points[-1]))
        if j in I:
            selected[points[0]] = (0,j)
        else:
            for i in range(1,M+1): selected[slot(j,2*i)] = (i,j)
    # Additional pseudo-primes outside controlled intervals. Their placement
    # is arbitrary and includes values immediately next to those intervals.
    assert len(mandatory)==sum(2 if j in I else 2*M+1 for j in range(1,D+1))
    extra = {lo,hi}
    for a,b in forbidden:
        extra.update([a-1,b+1])
        extra.update(a-rng.randrange(1,1000) for _ in range(4))
        extra.update(b+rng.randrange(1,1000) for _ in range(4))
    extra.update(rng.randrange(lo,hi+1) for _ in range(150))
    extra = {p for p in extra if lo<=p<=hi and not any(a<=p<=b for a,b in forbidden)}
    primes = sorted(mandatory|extra)
    assert primes[0]==lo
    def h(m):
        return tuple(sorted(primes[bisect_right(primes,m//k)-1] for k in range(1,m//lo+1)))
    def signature(m):
        col=h(m)
        if not all(p in selected for p in col): return None
        return tuple(sorted(selected[p] for p in col))
    expected = {}
    for i in range(1,M+1):
        # Common interval after all selected events and before all guards.
        low = base+2*i*stride+width
        high = base+(2*i+1)*stride
        for k in range(1,D+1):
            sig=tuple(sorted((0 if j in I else i,j) for j in range(k,D+1,k)))
            m=ceildiv(low,k)
            assert low<=k*m<high and m<=hi
            assert signature(m)==sig
            expected.setdefault(sig, k)
            assert expected[sig]==k
    events=sorted({k*p for p in primes for k in range(1,hi//p+1)})
    actual={}
    for m in events:
        sig=signature(m)
        if sig is not None and sig:
            assert sig in expected, (m,sig)
            actual.setdefault(sig,m)
    assert actual.keys()==expected.keys()
    for sig,m in actual.items():
        k=expected[sig]
        # Costs converge to 1/k when the central scale increases and
        # the finite slot offsets stay fixed.
        assert 0 <= k*m-base <= (2*M+3)*stride
    return len(events),len(actual),len(primes)

def circuit_check():
    def v(k): return [int(j%k==0) for j in range(1,D+1)]
    plus=(2,15,20); minus=(4,5,6)
    h=[sum(v(k)[j] for k in plus)-sum(v(k)[j] for k in minus) for j in range(D)]
    assert {j+1 for j,x in enumerate(h) if x}==I
    assert sum(Fraction(1,k) for k in plus)==sum(Fraction(1,k) for k in minus)==Fraction(37,60)
    # Independent six-coordinate dual witness.
    retained=(4,6,10,15,20,30)
    lam=list(map(Fraction,['1/5','1/5','1/12','1/10','1/20','-1/30']))
    slacks=[Fraction(1,k)-sum(l for j,l in zip(retained,lam) if j%k==0) for k in range(1,D+1)]
    assert all(t>=0 for t in slacks)
    assert [k for k,t in enumerate(slacks,1) if not t]==[2,4,5,6,10,15,20]
    print('Circuit and all 30 dual inequalities: exact pass')
    # Recover full dual certificate via triangular substitution in V^T.
    slack={12:Fraction(1,12),14:Fraction(1,28),22:Fraction(1,22),
           24:Fraction(1,24),25:Fraction(1,25),26:Fraction(1,26),30:Fraction(1,15)}
    dual={}
    for k in range(D,0,-1):
        dual[k]=Fraction(1,k)-slack.get(k,0)-sum(dual[j] for j in range(2*k,D+1,k))
    assert all(dual[k]==0 for k in I)
    assert all(Fraction(1,k)-sum(dual[j] for j in R if j%k==0)==slack.get(k,0)
               for k in range(1,D+1))
    tight=sorted(set(range(1,D+1))-set(slack)-{2})
    a=[[Fraction(j%k==0) for k in tight] for j in sorted(R)]
    det=Fraction(1)
    for i in range(len(a)):
        p=next(j for j in range(i,len(a)) if a[j][i])
        if p!=i: a[p],a[i]=a[i],a[p];det=-det
        v=a[i][i];det*=v
        for j in range(i+1,len(a)):
            f=a[j][i]/v
            for k in range(i,len(a)):a[j][k]-=f*a[i][k]
    assert det==-1
    assert all((j%14==0)==(j%28==0) for j in R)
    print('Full 22-coordinate certificate: all 30 slacks exact; tight minor determinant',det)

if __name__=='__main__':
    circuit_check()
    total=0
    for M in (1,2,3,5,10):
        for modulus in (2,6,30):
            e,p,n=check(M,modulus,100*M+modulus)
            total+=e
            print(f'M={M:2d} modulus={modulus:2d} thresholds={e:5d} patterns={p:3d} pseudo-primes={n:4d}')
    print(f'PASS: {total} threshold checks; 15 synthetic schedules; no primality claim.')
