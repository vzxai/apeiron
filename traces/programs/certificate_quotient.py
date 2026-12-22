from itertools import product

# A row vector is a bit mask. A matrix is a tuple of row masks.
def dot(x,y): return (x&y).bit_count()&1
def act(x,D):
    y=0
    for i,d in enumerate(D):
        if x>>i&1:y^=d
    return y
def add(A,B): return tuple(a^b for a,b in zip(A,B))
def outer(u,v,n):return tuple(v if u>>i&1 else 0 for i in range(n))
def span(S):
    V={0}
    for x in S:
        if x not in V: V|={y^x for y in V}
    return frozenset(V)
def subspaces(n):
    S={frozenset({0})}; todo=list(S)
    for L in todo:
        for x in range(1,1<<n):
            if x not in L:
                K=L|frozenset(y^x for y in L)
                if K not in S:S.add(K);todo.append(K)
    return S
def closure(S,Ds):
    L=span(S)
    while True:
        M=span(list(L)+[act(x,D) for D in Ds for x in L])
        if M==L:return L
        L=M
def invariant(C,D):return all(act(x,D) in C for x in C)
def spaces(n,Ds,q,o):
    L=closure([q],Ds)
    K=frozenset(x for x in range(1<<n) if all(not dot(y,o) for y in closure([x],Ds)))
    return L,K

def exhaustive_n3():
    n=3;q=1;o=4;S=subspaces(n); mats=list(product(range(1<<n),repeat=n))
    old=checks=0; signatures={}; actual_distinct=set()
    for D in mats:
        L,K=spaces(n,[D],q,o)
        if not L<=K:continue
        old+=1
        lattice=tuple(sorted(tuple(sorted(C)) for C in S if L<=C<=K and invariant(C,D)))
        summary=(L,K,lattice)
        answers=[]
        for E in mats:
            Dp=add(D,E)
            direct=all(not dot(x,o) for x in closure([q],[D,Dp]))
            predicted=any(all(act(x,E) in C for x in C) for C in lattice)
            assert direct==predicted
            answers.append(direct);checks+=1
        sig=tuple(answers)
        assert signatures.setdefault(summary,sig)==sig
        actual_distinct.add(sig)
    assert len(signatures)==len(actual_distinct)
    print('n=3 zero unary systems:',old,'all additive edits checked:',checks,'distinct summaries/signatures:',len(signatures))

def quotient_lattices_and_probes(h):
    n=h+2;q=1;o=1<<(n-1); mask=(1<<h)-1
    S=subspaces(h); lattices={}; checks=0
    for M in product(range(1<<h),repeat=h):
        lat=frozenset(C for C in S if invariant(C,M))
        signature=[]
        # Fixed zero old dynamics on entry/exit, arbitrary on hidden quotient.
        D=(0,)+tuple(x<<1 for x in M)+(0,)
        for x in range(1,1<<h):
            cyc=closure([x],[M])
            for u in range(1,1<<h):
                E=add(outer(q,x<<1,n),outer(u<<1,o,n))
                assert len(span(E))==4 # actual rank two
                direct=all(not dot(y,o) for y in closure([q],[D,add(D,E)]))
                predicted=all(not dot(y,u) for y in cyc)
                assert direct==predicted
                signature.append(direct);checks+=1
        sig=tuple(signature)
        assert lattices.setdefault(lat,sig)==sig
    assert len(set(lattices.values()))==len(lattices)
    print('hidden dimension:',h,'unary operators:',(1<<h)**h,'distinct lattices/signatures:',len(lattices),'rank-two probes:',checks)

def static_counterexample():
    q=1;o=4;D=(2,0,0);Z=(0,0,0);E=(2,4,0)
    old1=[Z,D];old2=[D,D]
    assert spaces(3,old1,q,o)==spaces(3,old2,q,o)==(frozenset({0,1,2,3}),frozenset({0,1,2,3}))
    new1=[Z,add(D,E)];new2=[D,add(D,E)]
    assert all(not dot(x,o) for x in closure([q],new1))
    assert dot(act(act(q,new2[0]),new2[1]),o)==1
    for Ds in [old1,old2]:assert any(dot(x,o) for x in closure([q],Ds+[add(D,E)]))
    print('static equivalence counterexample verified')

if __name__=='__main__':
    exhaustive_n3()
    for h in (1,2,3):quotient_lattices_and_probes(h)
    static_counterexample()
