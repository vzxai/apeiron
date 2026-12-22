"""Finite checks for the linear witness acquisition profile (standard library)."""
from itertools import combinations, product
from collections import defaultdict
from random import Random


def rank(rows, p, n):
    a = [list(row) for row in rows]
    k = 0
    for j in range(n):
        pivot = next((i for i in range(k, len(a)) if a[i][j] % p), None)
        if pivot is None:
            continue
        a[k], a[pivot] = a[pivot], a[k]
        u = pow(a[k][j] % p, -1, p)
        a[k] = [(u*x) % p for x in a[k]]
        for i in range(k+1, len(a)):
            u = a[i][j] % p
            a[i] = [(x-u*y) % p for x,y in zip(a[i],a[k])]
        k += 1
    return k


def dot(a,b,p):
    return sum(x*y for x,y in zip(a,b)) % p


def lincomb(coeff, rows, p, n):
    return tuple(sum(c*w[j] for c,w in zip(coeff,rows)) % p for j in range(n))


def span(rows,p,n):
    return {lincomb(c,rows,p,n) for c in product(range(p),repeat=len(rows))}


def profile_check(rng):
    cases = checks = 0
    for p in (2,3):
        for _ in range(100):
            n=rng.randint(2,4); s=rng.randint(2,6)
            W=[tuple(rng.randrange(p) for _ in range(n)) for _ in range(s)]
            r=rank(W,p,n)
            if not r:
                continue
            R=[]; goal=rng.randint(1,r)
            while len(R)<goal:
                v=lincomb([rng.randrange(p) for _ in W],W,p,n)
                if rank(R+[v],p,n)>len(R): R.append(v)
            t=len(R); Rset=span(R,p,n)
            states=list(product(range(p),repeat=n))
            # Code preimages: count codewords with each exact support.
            C=[0]*(1<<s); D=[0]*(1<<s)
            for coeff in product(range(p),repeat=s):
                v=lincomb(coeff,W,p,n)
                mask=sum(1<<i for i,c in enumerate(coeff) if c)
                if not any(v): C[mask]+=1
                if v in Rset: D[mask]+=1
            for i in range(s):
                for mask in range(1<<s):
                    if mask&(1<<i):
                        C[mask]+=C[mask^(1<<i)]
                        D[mask]+=D[mask^(1<<i)]
            best=[0]+[s+1]*t
            for mask in range(1<<s):
                J=[W[i] for i in range(s) if mask&(1<<i)]
                u=t+rank(J,p,n)-rank(R+J,p,n)
                assert D[mask]==C[mask]*p**u
                # Independently enumerate actual measurement transcript fibers.
                fibers=defaultdict(set)
                for x in states:
                    fibers[tuple(dot(w,x,p) for w in J)].add(tuple(dot(v,x,p) for v in R))
                assert all(len(f)==p**(t-u) for f in fibers.values())
                for k in range(1,u+1): best[k]=min(best[k],len(J))
                checks+=1
            for k in range(1,t+1):
                assert best[k]>best[k-1]
                assert k<=best[k]<=r-t+k
                assert best[k]*(p**t-1)<=r*(p**t-p**(t-k))
            cases+=1
    return cases,checks


def simplex_check():
    cases=checks=0; samples=[]
    for p,t in [(2,2),(2,3),(2,4),(2,5),(3,2),(3,3),(5,2),(5,3)]:
        vectors=list(product(range(p),repeat=t)); zero=(0,)*t
        reps=[v for v in vectors if any(v) and next(x for x in v if x)==1]
        spaces={frozenset([zero])}
        result=[]
        for k in range(1,t+1):
            nxt=set()
            for S in spaces:
                for v in reps:
                    if v not in S:
                        nxt.add(frozenset(tuple((x+a*y)%p for x,y in zip(u,v)) for u in S for a in range(p)))
            spaces=nxt
            expect=(p**t-p**(t-k))//(p-1)
            for S in spaces:
                actual=sum(any(dot(v,u,p) for u in S) for v in reps)
                assert actual==expect
                checks+=1
            result.append(expect)
        samples.append((p,t,len(reps),result)); cases+=1
    return cases,checks,samples


def exact_cover_check(rng):
    count=0
    for p in (2,3,5):
        for q in (1,2,3):
            n=3*q; triples=list(combinations(range(n),3)); target=(1,)*n
            singletons=[tuple(int(i==j) for i in range(n)) for j in range(n)]
            for _ in range(25):
                F=rng.sample(triples,rng.randint(0,min(13,len(triples))))
                exact=any(len(set().union(*map(set,S)))==n for S in combinations(F,q))
                W=[tuple(int(i in T) for i in range(n)) for T in F]+singletons
                linear=any(rank(list(J)+[target],p,n)==rank(J,p,n) for J in combinations(W,q))
                assert exact==linear
                count+=1
    return count


if __name__=='__main__':
    rng=Random(20261219)
    print('Random witness configurations, transcript/code comparisons:',profile_check(rng))
    a,b,s=simplex_check()
    print('Simplex configurations, subspace checks:',a,b)
    for row in s: print('  p,t,length,profile:',row)
    print('X3C recovery equivalences:',exact_cover_check(rng))
    print('All assertions passed.')
