"""Finite checks for temporal closure. Python standard library only."""
from itertools import combinations, product
from random import Random

def dot(a,x): return (a & x).bit_count() % 2

def span(xs):
    s={0}
    for x in xs: s |= {y^x for y in s}
    return frozenset(s)

def rank(s): return len(s).bit_length()-1

def can_decode(message,u,d,n):
    seen={}
    for x in range(1<<n):
        k=(message[x],dot(u,x)); y=dot(d,x)
        if k in seen and seen[k]!=y: return False
        seen[k]=y
    return True

def cycle():
    n=3; a,b,c=1,2,4
    stages=[(a^b,b),(b^c,c),(c^a,a)]
    tables=list(product(range(2),repeat=1<<n))
    sets=[{f for f in tables if can_decode(f,u,d,n)} for u,d in stages]
    assert [len(s) for s in sets]==[4]*3
    assert [len(s&t) for s,t in combinations(sets,2)]==[2]*3
    assert not set.intersection(*sets)
    for x in range(1<<n):
        w=dot(a,x)
        for u,d in stages:
            w ^= dot(u,x)
            assert w==dot(d,x)
        assert w==dot(a,x)
    print('3-bit cycle: all 256 one-bit records, pairwise intersections 2/2/2, triple intersection 0; all 8 circulating worlds pass')

def allspaces(n):
    ss={frozenset({0})}; todo=list(ss)
    while todo:
        s=todo.pop()
        for x in range(1,1<<n):
            t=span((*s,x))
            if t not in ss: ss.add(t); todo.append(t)
    return sorted(ss,key=rank)

def cut_cost(stages):
    # Each stage provides side info U, then asks for D. All prior side info
    # and demands are accessible to the recipient after the cut.
    known=span([]); cost=0; record=[]
    for u,d in stages:
        known=span((*known,*u))
        for a in sorted(d):
            if a not in known:
                record.append(a); cost+=1; known=span((*known,a))
    return cost,span(record)

def feasible(w,stages):
    # Receiver can retain previous side information and decoded outputs.
    known=w
    for u,d in stages:
        known=span((*known,*u))
        if not d <= known: return False
    return True

def check_cut():
    rng=Random(20261219); count=0
    for n in (2,3,4):
        spaces=allspaces(n)
        if n==2:
            cases=product(product(spaces,repeat=2),repeat=2)
        else:
            cases=(tuple((rng.choice(spaces),rng.choice(spaces)) for _ in range(rng.randint(1,5))) for _ in range(3000))
        k=0
        for stages in cases:
            cost,w=cut_cost(stages)
            assert rank(w)==cost and feasible(w,stages)
            optimum=next(rank(t) for t in spaces if feasible(t,stages))
            assert cost==optimum
            k+=1
        count+=k
        print(f'dimension {n}: {len(spaces)} subspaces, {k} cut problems checked')
    print(f'Total cut problems checked: {count}')

if __name__=='__main__': cycle(); check_cut()
