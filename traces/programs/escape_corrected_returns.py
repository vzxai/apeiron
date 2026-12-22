"""Finite checks for escape-corrected gap entropy (standard library only)."""
from fractions import Fraction as F
from math import log, isqrt
from bisect import bisect_left, bisect_right


def primes(n):
    s = bytearray(b'\1')*(n+1)
    s[:2] = b'\0\0'
    for p in range(2,isqrt(n)+1):
        if s[p]: s[p*p:n+1:p] = b'\0'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if s[p]]


def void_integral(points, left, right, h):
    # Exact Lebesgue measure of start positions with no point in (u,u+h].
    intervals = sorted((max(left,p-h),min(right,p)) for p in points if p>left and p-h<right)
    total=0; end=left
    for a,b in intervals:
        if b>max(a,end): total += b-max(a,end)
        end=max(end,b)
    return right-left-total


def check_primes(X, ps):
    layers=(1,2,3,5); H=X.bit_length()-1 # integer reference scale; asymptotically proportional to ln X
    events=sorted(j*p for j in layers for p in ps if X<=j*p<2*X)
    checks=0
    for j in layers:
        points=[j*p for p in ps if X<=j*p<=2*X+64*H]
        inner=[p for p in points if p<2*X]
        gaps=list(zip(inner,inner[1:]))
        d=[bisect_left(events,b)-bisect_left(events,a) for a,b in gaps]
        for t in (1,2,4,8,16,32):
            h=t*H
            # On the union of complete gaps, the void kernel is exact.
            direct=void_integral(points,inner[0],inner[-1],h)
            predicted=sum(max(0,b-a-h) for a,b in gaps)
            assert direct==predicted
            checks+=1
            # Dilate union of selected gaps backwards by H; every event in
            # selected gaps is integrated over H units of starting positions.
            for R in (2*t,4*t,8*t):
                selected=[(a,b) for a,b in gaps if t*H<=b-a<=R*H]
                union=[]
                for a,b in selected:
                    a-=H
                    if union and a<=union[-1][1]: union[-1]=(union[-1][0],max(b,union[-1][1]))
                    else: union.append((a,b))
                length=sum(b-a for a,b in union)
                gsum=sum(b-a for a,b in selected)
                assert length*t<=(t+1)*gsum
                # Integral of count (u,u+H] over the expanded union.
                count_integral=0
                for a,b in union:
                    for x in events[bisect_right(events,a):bisect_left(events,b+H)]:
                        count_integral+=max(0,min(b,x)-max(a,x-H))
                count=sum(bisect_left(events,b)-bisect_left(events,a) for a,b in selected)
                assert count_integral>=H*count
                checks+=2
    return len(events),checks


def synthetic(N,m=32,L=32):
    E=3*N+1
    mass=F(N+1,E)
    w=(2*N*min(1,m/2)*log(3)+(N+1)*min(1,m/(N+1))*log(N+2))/E
    trunc=(2*N*log(1+min(L,2))+(N+1)*log(1+min(L,N+1)))/E
    void1=F(N-1,2*N)
    return mass,w,trunc,void1

if __name__=='__main__':
    print('synthetic: N, escaped-candidate mass, mW(m), truncated entropy, void(1)')
    for N in (100,10000,1000000,100000000):
        a,b,c,d=synthetic(N)
        print(N,float(a),b,c,float(d))
    ps=primes(2**19+2048)
    total=checks=0
    for X in (2**14,2**16,2**18):
        n,k=check_primes(X,ps);total+=n;checks+=k
        print('prime events and exact checks:',X,n,k)
    print('TOTAL',total,checks)
