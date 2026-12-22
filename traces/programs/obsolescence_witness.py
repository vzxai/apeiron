"""Exact finite checks of revocable temporal grounds over F_2."""
from itertools import product, combinations
from random import Random

def dot(a,d): return (a&d).bit_count()&1

def suffix(seq,active):
    s={0}; out=[None]*(len(seq)+1); out[-1]=frozenset(s)
    for i in reversed(range(len(seq))):
        if i in active: s=s|{x^seq[i] for x in s}
        out[i]=frozenset(s)
    return tuple(out)

def greedy(seq,active):
    s=suffix(seq,active)
    return {i for i in active if s[i]!=s[i+1]}

def depth(seq,m,i,active):
    return min(sum(dot(seq[j],d) for j in active if j>i)
               for d in range(1,1<<m) if dot(seq[i],d))

def minimal(seq,m,k,active):
    return {i for i in active if depth(seq,m,i,active)<=k}

def top(seq,m,k,active):
    return set().union(*(set([i for i in sorted(active) if dot(seq[i],d)][-(k+1):])
                         for d in range(1,1<<m)))

def faults(active,k):
    for j in range(min(k,len(active))+1):
        for f in combinations(sorted(active),j): yield set(f)

def verify(seq,m,c):
    active=set(range(len(seq)))
    ds=[depth(seq,m,i,active) for i in range(len(seq))]
    for i in active:
        tail={j for j in active if j>i}
        direct=next(len(e) for e in faults(tail,len(tail)) if seq[i] not in suffix(seq,tail-e)[i+1])
        assert direct==ds[i]; c['depths']+=1
    for k in range(3):
        s={i for i in active if ds[i]<=k}
        assert s==top(seq,m,k,active)
        assert len(s)<=(k+1)*(len(suffix(seq,active)[0]).bit_length()-1)
        ref=set()
        for e in faults(active,k):
            surviving=active-e
            a=suffix(seq,surviving); b=suffix(seq,s-e)
            assert a==b
            ref|={i for i in surviving if a[i]!=a[i+1]}
            assert minimal(seq,m,k-len(e),surviving)==minimal(seq,m,k-len(e),s-e)
            c['fault_scenarios']+=1
        assert s==ref
        prev=minimal(seq,m,k,active-{len(seq)-1})
        assert minimal(seq,m,k,prev|{len(seq)-1})==s
        c['append_updates']+=1
        remaining=active.copy(); layered=set()
        for _ in range(k+1):
            layer=greedy(seq,remaining); remaining-=layer; layered|=layer
        assert s<=layered
        c['retention_problems']+=1
    c['histories']+=1

def main():
    c=dict.fromkeys(['histories','depths','retention_problems','fault_scenarios','append_updates'],0)
    for m,max_t in [(2,6),(3,4)]:
        for t in range(1,max_t+1):
            for seq in product(range(1,1<<m),repeat=t): verify(seq,m,c)
    rng=Random(718)
    for _ in range(160):
        m=rng.choice([3,4,5]); t=rng.randint(5,8)
        verify(tuple(rng.randrange(1,1<<m) for _ in range(t)),m,c)
    for m in range(1,7):
        for k in range(4):
            seq=tuple(1<<i for i in range(m) for _ in range(k+1))
            assert len(minimal(seq,m,k,set(range(len(seq)))))==(k+1)*m
    print(c)
    print('All assertions passed. Tight examples checked for dimensions 1..6 and budgets 0..3.')

if __name__=='__main__': main()
