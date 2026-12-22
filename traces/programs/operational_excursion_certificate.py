"""Finite mathematical experiment: literal-operation equality, no dimension bound
passed to reconstruction. Python matrix backend is the supplied execution/equality
substrate; no claim of independently provisioned hardware. Standard library only.
"""
from random import Random
from itertools import product


def rowmul(x, A):
    y = 0
    while x:
        b = x & -x
        y ^= A[b.bit_length()-1]
        x ^= b
    return y


def rank_add(B, x):
    while x:
        p = x.bit_length()-1
        if p in B: x ^= B[p]
        else:
            B[p] = x
            return True
    return False


def reach(q, Ts):
    B, todo = {}, []
    if rank_add(B,q): todo.append(q)
    for x in todo:
        for T in Ts:
            y = rowmul(x,T)
            if rank_add(B,y): todo.append(y)
    return todo


def transpose(A):
    return tuple(sum(((x>>j)&1)<<i for i,x in enumerate(A)) for j in range(len(A)))


class Op:
    def __init__(self, rows): self._rows = tuple(rows)
    def __eq__(self, other): return self._rows == other._rows
    def __add__(self, other): return Op(a^b for a,b in zip(self._rows,other._rows))
    def __mul__(self, other): return Op(rowmul(x,other._rows) for x in self._rows)


def zero_like(x): return x+x


def total(items, zero):
    for x in items: zero = zero+x
    return zero


def closure(seeds, transitions, left=False):
    # Uses only equality, addition, composition; no ambient coordinates or n.
    zero = zero_like(transitions[0])
    basis, provenance, combinations = [], [], [zero]
    def admit(x, witness):
        for old in combinations:
            if x == old: return
        basis.append(x); provenance.append(witness)
        combinations.extend([old+x for old in combinations])
    for i,x in enumerate(seeds): admit(x,(i,()))
    for x,(i,w) in zip(basis,provenance):
        for a,C in enumerate(transitions):
            admit(C*x if left else x*C, (i,(a,)+w if left else w+(a,)))
    def coord(x):
        for c,y in enumerate(combinations):
            if x==y: return c
        raise AssertionError('closure missing')
    # Verify closure independently of admission decisions.
    seed_coords = [coord(x) for x in seeds]
    action = [[coord(C*x if left else x*C) for x in basis] for C in transitions]
    for x,c in zip(seeds,seed_coords): assert x==total((b for j,b in enumerate(basis) if c>>j&1),zero)
    for C,cs in zip(transitions,action):
        for x,c in zip(basis,cs): assert (C*x if left else x*C)==total((b for j,b in enumerate(basis) if c>>j&1),zero)
    return basis, provenance


def select_minor(G, cols):
    B, I = {}, []
    for i,row in enumerate(G):
        if rank_add(B,row): I.append(i)
    B, K = {}, []
    for j in range(cols):
        col = sum(((G[i]>>j)&1)<<h for h,i in enumerate(I))
        if rank_add(B,col): K.append(j)
    assert len(I)==len(K)
    return I,K


def inverse(A):
    n=len(A); A=[x | (1<<(n+i)) for i,x in enumerate(A)]
    for j in range(n):
        i=next(i for i in range(j,n) if A[i]>>j&1)
        A[i],A[j]=A[j],A[i]
        for i in range(n):
            if i!=j and A[i]>>j&1: A[i]^=A[j]
    return [x>>n for x in A]


def reconstruct(E, X):
    # Reference matrix units and arriving opaque operation handles only.
    r=len(E); J=E[0][0]; zero=zero_like(J)
    P=total((E[i][i] for i in range(r)),zero)
    C=[x+P*x+x*P+P*x*P for x in X]
    R0=[E[0][i]*x+E[0][i]*x*P for x in X for i in range(r)]
    S0=[x*E[i][0]+P*x*E[i][0] for x in X for i in range(r)]
    R,rprov=closure(R0,C)
    S,sprov=closure(S0,C,left=True)
    def scalar(x):
        if x==zero: return 0
        assert x==J
        return 1
    G=[sum(scalar(a*b)<<j for j,b in enumerate(S)) for a in R]
    I,K=select_minor(G,len(S)); s=len(I)
    Gamma=[sum(((G[i]>>j)&1)<<h for h,j in enumerate(K)) for i in I]
    inv=inverse(Gamma)
    H=[R[i] for i in I]
    Z=[total((S[K[k]] for k in range(s) if inv[k]>>j&1),zero) for j in range(s)]
    rows=list(E[0])+H; cols=[E[i][0] for i in range(r)]+Z
    d=len(rows)
    for i,j in product(range(d),repeat=2): assert rows[i]*cols[j]==(J if i==j else zero)
    units=[[a*b for b in rows] for a in cols]
    for i,j in product(range(r),repeat=2): assert units[i][j]==E[i][j]
    Pplus=total((units[i][i] for i in range(d)),zero)
    assert Pplus*Pplus==Pplus
    assert Pplus*P==P*Pplus==P
    # Independently retained matrix coordinates for new operations.
    compiled=[tuple(sum(scalar(a*x*b)<<j for j,b in enumerate(cols)) for a in rows) for x in X]
    for x,T in zip(X,compiled):
        materialized=total((units[i][j] for i,j in product(range(d),repeat=2) if T[i]>>j&1),zero)
        assert materialized==Pplus*x*Pplus
    return len(R),len(S),s,compiled,units,Pplus


def matrix_units(n,r):
    return [[Op((1<<j if k==i else 0 for k in range(n))) for j in range(r)] for i in range(r)]


def units_raw(n,r): return [a._rows for row in matrix_units(n,r) for a in row]


def verify(r,h,X):
    n=r+h; E=matrix_units(n,r)
    ell,obs,s,compiled,units,Pplus=reconstruct(E,[Op(x) for x in X]); d=r+s
    Ts=units_raw(n,r)+X
    Fs=units_raw(d,r)+compiled
    # Independent joint-system reachability checks equivalence on ALL words.
    joint=[tuple(a)+tuple(x<<n for x in b) for a,b in zip(Ts,Fs)]
    states=reach(1|(1<<n),joint)
    assert all((x&1)==((x>>n)&1) for x in states)
    L=reach(1,Ts); O=reach(1,[transpose(T) for T in Ts])
    B={}
    for x in L: rank_add(B,sum(((x&y).bit_count()%2)<<j for j,y in enumerate(O)))
    assert len(B)==d
    # Test all matrix-unit products for selected corner.
    J=units[0][0]; zero=zero_like(J)
    for i,j,k,l in product(range(d),repeat=4):
        assert units[i][j]*units[k][l]==(units[i][l] if j==k else zero)
    return ell,obs,s,d**4,len(states)


def dormant(m):
    # reference e0; reachable hidden chain a1..am; independent returning chain b1..bm.
    n=1+2*m; X=[0]*n; X[0]=2
    for i in range(1,m): X[i]=1<<(i+1)
    for i in range(m+1,2*m): X[i]=1<<(i+1)
    X[2*m]=1
    return tuple(X)


def main():
    rng=Random(20261219); results=[]
    for r,h,k in product(range(1,4),range(5),range(1,3)):
        for sample in range(10):
            n=r+h
            X=[tuple(rng.randrange(1<<n) for _ in range(n)) for _ in range(k)]
            results.append((r,h,*verify(r,h,X)))
    print('random models:',len(results))
    print('matrix unit product checks:',sum(t[5] for t in results))
    print('joint reachable basis directions checked:',sum(t[6] for t in results))
    print('nonminimal hidden models:',sum(t[4]<t[1] for t in results))
    print('strict forward and backward excess:',sum(t[2]>t[4] and t[3]>t[4] for t in results))
    print('dormant chains: m, forward, backward, excursion rank')
    for m in range(1,9):
        a,b,s,_,_=verify(1,2*m,[dormant(m)])
        assert (a,b,s)==(m,m,0)
        print(m,a,b,s)
    print('All assertions passed.')

if __name__=='__main__': main()
