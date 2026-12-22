"""Exact checks for rational ambiguity closure and synchronizing words.
Standard library only. No prime-statistics assumptions are tested here.
"""
from fractions import Fraction as F
from itertools import combinations
from collections import deque
from random import Random


def rref(rows, d):
    a = [list(map(F, row)) for row in rows if any(row)]
    r = 0
    for c in range(d):
        p = next((p for p in range(r, len(a)) if a[p][c]), None)
        if p is None:
            continue
        a[r], a[p] = a[p], a[r]
        q = a[r][c]
        a[r] = [x/q for x in a[r]]
        for i in range(len(a)):
            if i != r and a[i][c]:
                q = a[i][c]
                a[i] = [x-q*y for x,y in zip(a[i],a[r])]
        r += 1
        if r == len(a):
            break
    return tuple(tuple(row) for row in a[:r])


def axis(d, i):
    return tuple(int(j == i) for j in range(d))


def step(V, E, O, d):
    W = rref(list(V)+[axis(d,i) for i in E], d)
    if O is None:
        return W, 0
    val = [sum(row[i] for i in O) for row in W]
    p = next((i for i,x in enumerate(val) if x), None)
    if p is None:
        return W, 0
    Vnew = [tuple(x-val[i]/val[p]*y for x,y in zip(row,W[p]))
            for i,row in enumerate(W) if i != p]
    return rref(Vnew,d), 1


def subsets(d):
    return [tuple(c) for k in range(d+1) for c in combinations(range(d),k)]


def abstract_repertoire(d, low):
    """Superset of genuine cutoff operations: E is a suffix of O;
    all observed high coordinates are eligible; silent E lies in high."""
    ops = set()
    for O in subsets(d):
        for j in range(len(O)+1):
            if all(i < low for i in O[:j]):
                ops.add((O[j:],O))
        if all(i >= low for i in O):
            ops.add((O,None))
    return list(ops)


def closure(d, ops):
    seen = {()}
    queue = deque([()])
    checks = 0
    while queue:
        V = queue.popleft()
        for E,O in ops:
            W,_ = step(V,E,O,d)
            checks += 1
            if W not in seen:
                seen.add(W)
                queue.append(W)
    return seen,checks


def divisor_op(I,K,J,j):
    O = tuple(i for i,a in enumerate(I) if j%a == 0)
    E = tuple(i for i in O if j//I[i] <= K)
    return E, O if j <= J else None


def four_band():
    I=(2,3,5,7); K=7; J=1155; P=11
    def gen(V,inds):
        j=1
        for i in inds: j*=I[i]
        E,O=divisor_op(I,K,J,j)
        assert E==O==tuple(sorted(inds))
        return step(V,E,O,4)[0]
    def read(V,inds):
        j=P
        for i in inds: j*=I[i]
        E,O=divisor_op(I,K,J,j)
        assert E==() and O==tuple(sorted(inds))
        return step(V,E,O,4)[0]
    V=gen((),(0,1)); V=gen(V,(1,))
    for r in range(101):
        assert V==rref([(1,3*r,0,0)],4)
        for old,neg,pos in [(1,2,3),(3,1,2),(2,3,1)]:
            V=gen(V,(neg,pos))
            V=read(V,(0,old,neg))
            V=gen(V,(old,)); V=gen(V,(neg,))
    print('Four-band orbit: 101 exact distinct lines verified')


def sync_checks():
    rng=Random(20261219); count=0
    for _ in range(200):
        d=rng.randrange(1,7)
        I=tuple(sorted(rng.sample(range(1,21),d)))
        K=rng.randrange(1,9); J=max(I)+rng.randrange(0,21)
        def sync(V):
            for j in I:
                E,O=divisor_op(I,K,J,j)
                V,_=step(V,E,O,d)
            return V
        target=sync(())
        for _ in range(10):
            V=rref([[rng.randrange(-4,5) for _ in I]
                    for __ in range(rng.randrange(d+1))],d)
            assert sync(V)==target
            count+=1
    print(f'Synchronization: {count} exact tests across 200 repertoires')


def stationary_example():
    I=(2,3); K=3; J=12; d=2
    labels=tuple(j for j in range(1,J+1) if any(j%i==0 for i in I))
    probs=[F(1,j) for j in labels]; den=sum(probs); probs=[p/den for p in probs]
    ops=[divisor_op(I,K,J,j) for j in labels]
    states=sorted(closure(d,ops)[0]); n=len(states)
    P=[[F(0) for _ in states] for _ in states]; rewards=[F(0)]*n
    for i,V in enumerate(states):
        for p,(E,O) in zip(probs,ops):
            W,b=step(V,E,O,d); P[i][states.index(W)]+=p; rewards[i]+=p*b
    # Solve stationary equations plus normalization by exact RREF.
    eq=[[P[i][j]-int(i==j) for i in range(n)]+[F(0)] for j in range(n-1)]
    eq.append([F(1)]*n+[F(1)])
    sol=rref(eq,n+1); pi=[row[-1] for row in sol]
    assert sum(pi)==1 and all(x>=0 for x in pi)
    assert all(sum(pi[i]*P[i][j] for i in range(n))==pi[j] for j in range(n))
    rate=sum(a*b for a,b in zip(pi,rewards))
    print('Example labels:',labels)
    print('Example states, stationary probabilities, reward:')
    for s,p,r in zip(states,pi,rewards): print(s,p,r)
    print('Exact rank density:',rate,'=',float(rate))

if __name__=='__main__':
    for d in (1,2,3):
        results=[]; checks=0
        for low in range(d+1):
            seen,c=closure(d,abstract_repertoire(d,low))
            results.append(len(seen)); checks+=c
        print(f'd={d}: closure sizes by number of low bands {results}; {checks} transitions')
    four_band(); sync_checks(); stationary_example()
