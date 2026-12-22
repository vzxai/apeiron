"""Exact tests for divisor-layer factorial projections (standard library).
Tests selected event populations, not asymptotic prime statistics.
"""
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from itertools import product, combinations_with_replacement


def sieve(n):
    a=bytearray(b'\1')*(n+1); a[:2]=b'\0\0'
    for p in range(2,int(n**0.5)+1):
        if a[p]: a[p*p:n+1:p]=b'\0'*((n-p*p)//p+1)
    return [i for i,v in enumerate(a) if v]


def legendre(m,p):
    v=0
    while m:
        m//=p; v+=m
    return v


def eligible(i,j,K): return j%i==0 and j//i<=K


def advance(profile,j,x,N,bands,K,observed=True):
    """For each output label, retain only the cheapest history per state."""
    out=defaultdict(dict)
    for a,cost in profile.items():
        ranges=[range(ai,ni+1) if eligible(i,j,K) else (ai,)
                for i,ai,ni in zip(bands,a,N)]
        for z in product(*ranges):
            label=sum(zi for i,zi in zip(bands,z) if j%i==0) if observed else None
            nc=cost+sum((zi-ai)*(x//i) for i,ai,zi in zip(bands,a,z) if zi!=ai)
            old=out[label].get(z)
            if old is None or nc<old: out[label][z]=nc
    return out


def transfer(events,N,bands,K,J):
    """Deterministic min-cost profile DP; counts distinct observed words."""
    root=tuple([0]*len(N)); profiles={((root,0),):1}
    for x,j,p in events:
        nxt=Counter()
        for profile,multiplicity in profiles.items():
            for label,state in advance(dict(profile),j,x,N,bands,K,j<=J).items():
                nxt[tuple(sorted(state.items()))]+=multiplicity
        profiles=nxt
    hist=Counter()
    for profile,multiplicity in profiles.items():
        d=dict(profile)
        if N in d: hist[d[N]]+=multiplicity
    return hist


def brute(events,N,bands,K,J,anchors):
    """Enumerate actual factorial multiplicities and compute Legendre valuations."""
    options=[]
    for i,n in zip(bands,N):
        ms=[x//i for x,j,p in events if eligible(i,j,K)]
        options.append(list(combinations_with_replacement(ms,n)))
    obs=[(j,p) for x,j,p in events if j<=J]
    primes=[p for j,p in obs]+anchors
    best={}; histories=0; checks=0
    for groups in product(*options):
        ms=[m for group in groups for m in group]; histories+=1
        vals=tuple(sum(legendre(m,p) for m in ms) for p in primes)
        for (j,p),v in zip(obs,vals):
            pred=sum((j//i-(j%i==0))*len(group)+sum(i*m>=j*p for m in group)*(j%i==0)
                     for i,group in zip(bands,groups))
            assert v==pred; checks+=1
        for j,v in enumerate(vals[len(obs):],1):
            assert v==sum((j//i)*n for i,n in zip(bands,N)); checks+=1
        cost=sum(ms)
        best[vals]=min(best.get(vals,cost),cost)
    return Counter(best.values()),histories,checks


def events_for(primes,Y,J,K,den=10,limit=12):
    # eps=1/(den*J); select a finite sample of genuine events, including silent ones.
    hi=Y+Y//(den*J)
    ev=[]
    for j in range(1,J*K+1):
        for p in primes[bisect_left(primes,(Y+j-1)//j):bisect_right(primes,hi//j)]:
            if any(eligible(i,j,K) for i in range(1,J+1)):
                ev.append((j*p,j,p))
    ev.sort(reverse=True)
    if len(ev)>limit:
        # even sample in event order
        ev=[ev[i*(len(ev)-1)//(limit-1)] for i in range(limit)]
    assert len({x for x,j,p in ev})==len(ev)
    anchors=[primes[bisect_left(primes,(Y+j-1)//j)-1] for j in range(1,J+1)]
    return ev,anchors


def ambiguity(primes):
    # Realize a restricted event word on bands 2,3,5, with observation layers 6,30,10,6,30.
    J=30; K=15; Y=2000000; hi=Y+Y//(10*J)
    layers=[6,30,10,6,30]; events=[]; top=hi
    for j in layers:
        p=primes[bisect_right(primes,top//j)-1]; x=j*p
        assert x>=Y
        events.append((x,j,p)); top=x-1
    bands=(2,3,5); N=(1,1,1)
    def follow(word):
        profile={(0,0,0):0}
        for (x,j,p),label in zip(events,word):
            profile=advance(profile,j,x,N,bands,K)[label]
        return profile
    A=follow([0,1,1]); B=follow([1,1,1])
    def box(S):
        return tuple((min(z[i] for z in S),max(z[i] for z in S)) for i in range(3))+( (min(map(sum,S)),max(map(sum,S))), )
    assert box(A)==box(B)
    assert set(A)=={(0,0,1),(0,1,1),(1,0,0),(1,1,0)}
    assert set(B)=={(0,1,1),(1,0,0),(1,1,0)}
    x,j,p=events[3]
    assert 0 in advance(A,j,x,N,bands,K) and 0 not in advance(B,j,x,N,bands,K)
    assert N in follow([0,1,1,0,3])
    anchors=[primes[bisect_left(primes,(Y+j-1)//j)-1] for j in range(1,J+1)]
    exact,h,c=brute(events,N,bands,K,J,anchors)
    assert exact==transfer(events,N,bands,K,J)
    print('actual ambiguity events (x,j,p):',events)
    print('ambiguity histories:',h,'valuation checks:',c)
    return h,c


def main():
    primes=sieve(2010000)
    cases=histories=checks=distinct=0
    for J,K in [(2,1),(2,2),(3,2),(3,3),(4,2),(4,3),(6,2),(6,3)]:
        for Y in [30000,100000,300000]:
            ev,anchors=events_for(primes,Y,J,K)
            bands=tuple(range(1,J+1))
            # Every binary total count vector with at most 3 occurrences, plus one repeated occurrence.
            totals=[N for N in product(range(2),repeat=J) if sum(N)<=3]
            totals += [tuple(2 if i==j else 0 for i in bands) for j in bands]
            for N in totals:
                direct,h,c=brute(ev,N,bands,K,J,anchors)
                assert direct==transfer(ev,N,bands,K,J),(J,K,Y,N,direct)
                cases+=1; histories+=h; checks+=c; distinct+=sum(direct.values())
    h,c=ambiguity(primes)
    print('cases:',cases,'histories:',histories,'valuation checks:',checks,'distinct projected vectors:',distinct)
    print('all assertions passed')

if __name__=='__main__': main()
