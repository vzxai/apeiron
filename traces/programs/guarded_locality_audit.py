from fractions import Fraction as F
from functools import lru_cache
from bisect import bisect_right
from math import gcd, floor, ceil
from time import perf_counter
import argparse

def inside(a,b): return 61*a>=2*b and 122*a<=123*b
def reduce_pair(a,b):
    g=gcd(a,b); return a//g,b//g
S0={(1,j) for j in range(1,31)}
S1={reduce_pair(a*l,b*k) for a,b in S0 for l in range(1,31) for k in range(1,31) if inside(a*l,b*k)}
S2={reduce_pair(a*u,b) for a,b in S1 for u in range(1,31) if inside(a*u,b)}
ratios={reduce_pair(l,k) for l in range(1,31) for k in range(1,31)}
S3={reduce_pair(a*l,b*k) for a,b in S2 for l,k in ratios if inside(a*l,b*k)}
D=30
I={2,5,12,14,22,24,25,26}
R=set(range(1,31))-I
shared={F(1,j) for j in I}
a,Amax=F(2,61),F(123,122)
X=10**18

# Synthetic thresholds, not primality tests. All initial replica incidences
# and all ordinary-basis closure edges are checked. Full event incidence
# across the closed set is sampled at roughly 100 rows per replica.
def run_fast(M,seed):
    W=10000
    buffer=16
    selected=[buffer+2*i for i in range(M)]
    end=selected[-1]+buffer
    @lru_cache(None)
    def primes(r):
        assert (r.numerator,r.denominator) in S3
        stages=[0,1,end-1,end] if r in shared else range(end+1)
        # deterministic jitter, integer coordinates
        return tuple(ceil(r*(X+h*W)) + (r.numerator*97+r.denominator*61+h*1237+seed*677)%floor(r*W/4) for h in stages)
    @lru_cache(None)
    def row(r,p):
        return (r,p)
    def row_at(r,m,d):
        ps=primes(r)
        j=bisect_right(ps,m//d)-1
        assert 0<=j<len(ps)-1,(r,m,d,j)
        return (r,ps[j])
    def selected_row(r,h):return (r,primes(r)[h])
    deleted={(r,primes(r)[1]) for r in shared}
    RR=[{selected_row(F(1,j),h) for j in R} for h in selected]
    allsel=set.union(*RR)|deleted
    @lru_cache(None)
    def events(r,p):
        ps=primes(r); j=bisect_right(ps,p)-1; assert ps[j]==p and j<len(ps)-1
        pn=ps[j+1]
        result=set()
        for l in range(1,D+1):
            rho=l*r
            if rho>Amax:break
            for k in range(1,D+1):
                rq=rho/k
                if rq<a: break
                if rq>Amax:continue
                # candidate q at this scale, enumerate only relevant stage interval
                qs=primes(rq)
                start=bisect_right(qs,(l*p-1)//k)
                stop=bisect_right(qs,(l*pn-1)//k)
                for q in qs[start:stop]:
                    result.add((rho,k*q))
        return frozenset(result)
    @lru_cache(None)
    def support(rho,m):
        return frozenset(row_at(rho/d,m,d) for d in range(1,D+1) if a<=rho/d<=Amax)
    @lru_cache(None)
    def ordinary(r,p):
        ps=primes(r); pn=ps[bisect_right(ps,p)]
        out=set()
        for l in range(1,D+1):
            rho=l*r
            if rho>Amax:break
            qs=primes(rho)
            lo=bisect_right(qs,l*p-1); hi=bisect_right(qs,l*pn-1)
            out.update((rho,q) for q in qs[lo:hi])
        return out
    expected=[]
    for i in range(M):
        lookup={j:selected_row(F(1,j),selected[i]) for j in R}
        lookup.update({j:(F(1,j),primes(F(1,j))[1]) for j in I})
        expected.append({frozenset(lookup[j] for j in range(k,31,k)) for k in range(1,31)})
    maxS=maxdeg=total=0
    for i in range(M):
        Ri=RR[i]
        ev=set().union(*(events(*r) for r in Ri))
        S=set(Ri)
        for rho,m in ev:
            h=support(rho,m)
            assert h&Ri
            if h<=allsel:assert h in expected[i],(rho,m,h)
            if h not in expected[i]:assert h-deleted-Ri
            S.update(h-deleted)
        assert all((r.numerator,r.denominator) in S1 for r,p in S)
        queue=list(S)
        while queue:
            r,p=queue.pop()
            for rho,m in ordinary(r,p):
                if True:
                    v=(rho,m)
                    if v not in deleted and v not in S:
                        S.add(v);queue.append(v)
        assert all((r.numerator,r.denominator) in S2 for r,p in S)
        # confirm outside basis vanishes on monitored set; no shared retained endpoints
        assert all(r not in shared for r,p in S)
        evS=set()
        for r,p in sorted(S)[::max(1,len(S)//100)]:
            e=events(r,p);evS.update(e)
            maxdeg=max(maxdeg,len(e))
            for rho,m in e:
                if m in primes(rho) and (rho,m) not in deleted:assert (rho,m) in S
        for r,p in S:
            assert ordinary(r,p)-deleted <= S
        maxS=max(maxS,len(S));total+=len(evS)
    return M,seed,maxS,maxdeg,total,primes.cache_info().currsize

if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replicas',type=int,nargs='+',default=[2,5])
    parser.add_argument('--seed',type=int,default=1)
    args=parser.parse_args()
    print('scale counts:',*[len(s) for s in (S0,S1,S2,S3)])
    print('M, seed, max closed rows, max sampled row degree, sum sampled event unions, cached scales')
    for M in args.replicas:
        print(run_fast(M,args.seed),flush=True)
