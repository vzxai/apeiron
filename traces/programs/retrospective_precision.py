"""Finite checks for canonical old-word lifts. Python standard library."""
from collections import deque, Counter, defaultdict
from itertools import product
from math import ceil, log2


def alphabet(p,a,n):
    return [(i,j,c) for i in range(n) for j in range(n) for c in range(p,p**a,p)]


def identity(n):
    return tuple(int(i==j) for i in range(n) for j in range(n))


def step(A,g,n,mod=None):
    i,j,c=g
    B=list(A)
    for row in range(n):
        x=A[row*n+j]+c*A[row*n+i]
        B[row*n+j]=x if mod is None else x%mod
    return tuple(B)


def det2(A):
    return A[0]*A[3]-A[1]*A[2]


def lift_group(p,a,b,n):
    mod=p**b
    gs=alphabet(p,a,n)
    I=identity(n)
    seen={I}; queue=deque([I])
    while queue:
        A=queue.popleft()
        for g in gs:
            B=step(A,g,n,mod)
            if B not in seen:
                seen.add(B); queue.append(B)
    fibers=Counter(tuple(x%(p**a) for x in A) for A in seen)
    expected=p**((b-a)*n*n)//(2 if p==2 and a==2 and b>=3 else 1)
    assert len(fibers)==p**((a-1)*n*n)
    assert set(fibers.values())=={expected}
    if p==2 and a==2 and b>=3:
        assert all((A[0] if n==1 else det2(A))%8 in (1,3) for A in seen)
    return len(seen),len(fibers),expected


def free_words(p,n,L):
    assert n==2
    gs=[(0,1,p),(1,0,p)]
    frontier={identity(n)}
    for j in range(1,L+1):
        nxt={step(A,g,n) for A in frontier for g in gs}
        assert len(nxt)==2**j
        for A in nxt:
            assert max(A)<(p+1)**j+1
            c0=(A[0],A[2]); c1=(A[1],A[3])
            assert all(x>=y for x,y in zip(c0,c1)) or all(y>=x for x,y in zip(c0,c1))
        frontier=nxt
    return len(frontier)


def bounded_fibers(p,a,n,L):
    gs=alphabet(p,a,n)
    seen={identity(n)}; frontier=set(seen)
    for _ in range(L):
        frontier={step(A,g,n) for A in frontier for g in gs}
        seen.update(frontier)
    exact=Counter(tuple(x%p**a for x in A) for A in seen)
    b=a*L
    residues={tuple(x%p**b for x in A) for A in seen}
    assert len(residues)==len(seen)
    # All canonical products at this length have entries strictly below p**(a*L).
    assert all(max(A)<p**b for A in seen)
    return len(seen),max(exact.values()),ceil(log2(max(exact.values())))


if __name__=='__main__':
    total=0
    for p,a,b,n in [(2,2,b,n) for b in range(3,6) for n in (1,2)]+[(2,3,4,2),(2,3,5,1),(3,2,3,2),(3,2,4,1),(5,2,3,1)]:
        size,fibers,each=lift_group(p,a,b,n);total+=size
        print('group',p,a,b,n,'size',size,'fibers',fibers,'per_fiber',each)
    print('total group elements',total)
    for p in (2,3,5):
        print('free words',p,12,free_words(p,2,12))
    for L in range(1,9):
        print('bounded',L,*bounded_fibers(2,2,2,L))
