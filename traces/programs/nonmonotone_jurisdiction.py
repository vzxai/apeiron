"""Exact certificates for finite nonmonotone operator-control systems.
Standard library only.  Independent partition refinement and pair BFS.
A policy is a bitset of subsets of the historical alphabet.
A command is (generation/exercise guard, restriction, partial control map).
"""
from itertools import product
from collections import deque
from random import Random
from functools import lru_cache

@lru_cache(None)
def policies(n):
    v = 1 << n
    return tuple(I for I in range(1, 1 << v, 2)
                 if all(not (I >> t & 1) or all(I >> (t ^ (1 << i)) & 1
                        for i in range(n) if t >> i & 1) for t in range(v)))

def has(I,t): return bool(I >> t & 1)
def subset(I,J): return I & ~J == 0

def maxima(I,n):
    return tuple(t for t in range(1,1<<n) if has(I,t) and
                 not any(has(I,t | (1<<i)) for i in range(n) if not t>>i&1))

@lru_cache(None)
def uncovered(I,n):
    X=(1<<n)-1
    return sum(1<<t for t in range(X+1) if not has(I,t) and not has(I,X^t))


def required(n, size, cmds):
    """Compute D(r) by reverse graph reachability, one graph per vocabulary."""
    D=[0]*size
    X=(1<<n)-1
    for t in range(1,X+1):
        reverse=[[] for _ in range(size)]
        targets=set()
        for G,J,F in cmds:
            maximal=t in maxima(G,n)
            exposure=has(J,t) and not has(J,X^t) and not has(G,t)
            for r,s in enumerate(F):
                if s<0: continue
                if maximal or exposure: targets.add(r)
                if not has(G,t) and has(J,t): reverse[s].append(r)
        seen=set(targets); q=deque(targets)
        while q:
            for r in reverse[q.popleft()]:
                if r not in seen: seen.add(r); q.append(r)
        for r in seen: D[r] |= 1<<t
    return D


def partition(keys):
    ids={}
    return tuple(ids.setdefault(k,len(ids)) for k in keys)


def verify(n,size,cmds):
    ps=policies(n); ids={I:i for i,I in enumerate(ps)}; p=len(ps)
    states=list(product(range(size),ps)); D=required(n,size,cmds)
    obs=[]; trans=[]; updates=0; born0=born1=0
    grants=[[ids[I|K] for K in ps] for I in ps]
    for r,I in states:
        enabled=tuple(F[r]>=0 and subset(G,I) for G,J,F in cmds)
        obs.append((r,uncovered(I,n),enabled))
        successors=[r*p+k for k in grants[ids[I]]]
        for (G,J,F),ok in zip(cmds,enabled):
            if not ok: successors.append(-1); continue
            s=F[r]; new=I&J
            successors.append(s*p+ids[new]); updates+=1
            born=D[s]&~D[r]
            assert subset(born,G|~J)
            assert new&born == born&G&J
            born0+=(born&~J).bit_count(); born1+=(born&J).bit_count()
        trans.append(successors)
    # Actual observation and enabled transitions only, independent of D.
    labels=partition(obs); depth=0
    while True:
        refined=partition((labels[i],tuple(labels[j] if j>=0 else -1 for j in ts))
                          for i,ts in enumerate(trans))
        if refined==labels: break
        labels=refined; depth+=1
    expected=partition((r,uncovered(I,n),I&D[r]) for r,I in states)
    assert labels==expected, (n,size,cmds,D,labels,expected)
    return len(states),updates,born0,born1,depth


def random_systems():
    rng=Random(20261217)
    for n,size,count in [(2,2,100),(2,4,100),(3,4,100),(3,8,80),(4,4,24)]:
        totals=[0]*5; maxdepth=0
        ps=policies(n)
        for _ in range(count):
            cmds=[]
            for _ in range(rng.randint(1,6)):
                G,J=rng.choice(ps),rng.choice(ps)
                F=tuple(rng.choice(tuple(range(size))+(-1,-1)) for _ in range(size))
                cmds.append((G,J,F))
            a=verify(n,size,cmds)
            for i in range(4): totals[i]+=a[i]
            maxdepth=max(maxdepth,a[4])
        print('random',n,size,count,'states, transitions, born0, born1, maxdepth',*totals[:4],maxdepth,flush=True)


def counter_commands(m):
    # Each digit is 0, 1, or 2 (missing).  Deletion cannot restore a missing digit.
    configs=list(product(range(3),repeat=m)); index={r:i for i,r in enumerate(configs)}
    cmds=[]
    top=15; bottom=1 # 2 historical coordinates
    for i in range(m):
        F=[]
        for r in configs:
            if r[i]==0 and all(x==1 for x in r[:i]):
                F.append(index[(0,)*i+(1,)+r[i+1:]])
            else: F.append(-1)
        cmds.append((bottom,top,tuple(F)))
    for i in range(m):
        for value in (0,1):
            F=tuple(index[r[:i]+(2,)+r[i+1:]] if r[i]==value else -1 for r in configs)
            cmds.append((bottom,top,F))
    # Only all-ones configuration can exercise the distinguishing restriction to a.
    F=tuple(i if all(x==1 for x in r) else -1 for i,r in enumerate(configs))
    cmds.append((bottom,3,F))
    return configs,cmds


def counter_depth(m):
    configs,cmds=counter_commands(m); ps=policies(2)
    # I0 = down(b); I1 = down(a,b) (separate singleton vocabularies).
    initial=(0,5,7)
    seen={initial}; q=deque([(initial,0)])
    while q:
        (r,I,K),d=q.popleft()
        a=tuple(F[r]>=0 and subset(G,I) for G,J,F in cmds)
        b=tuple(F[r]>=0 and subset(G,K) for G,J,F in cmds)
        if uncovered(I,2)!=uncovered(K,2) or a!=b:
            return d,len(seen)
        successors={(r,I|L,K|L) for L in ps}
        successors.update((F[r],I&J,K&J) for (G,J,F),ok in zip(cmds,a) if ok)
        for s in successors-seen:
            seen.add(s); q.append((s,d+1))
    raise AssertionError('not distinguishable')

if __name__=='__main__':
    random_systems()
    for m in range(1,9):
        d,visited=counter_depth(m)
        assert d==2**m
        print('counter',m,'depth',d,'visited',visited,flush=True)
