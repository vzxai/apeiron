"""Binary verification of moving cyclic feedback directions, standard library only."""
from itertools import combinations


def rank(xs):
    basis = {}
    for x in xs:
        while x:
            i = x.bit_length() - 1
            if i in basis: x ^= basis[i]
            else: basis[i] = x; break
    return len(basis)


def span(xs):
    s = {0}
    for x in xs: s |= {v ^ x for v in s}
    return frozenset(s)


def act(x, A):
    y = 0
    for i, a in enumerate(A):
        if x >> i & 1: y ^= a
    return y


def companion(f, n):
    return tuple(((1 << (i+1)) if i+1<n else 0) ^ ((f >> (n-1-i)) & 1) for i in range(n))


def powers(x, A):
    for _ in A:
        yield x
        x = act(x, A)


def adjrow(x, A, f, lam):
    ans = 0
    n = len(A)
    for i, y in enumerate(powers(x, A)):
        h = ((f >> (i+1)) & 1) if not lam else ((f >> (i+1)).bit_count() & 1)
        if h: ans ^= y
    return ans


def cyclic(x, A): return rank(powers(x,A)) == len(A)


def minimum_cover(planes, target, n):
    # Exhaustive BFS on spans, used for dimensions <= 4.
    seen = {frozenset({0})}
    frontier = seen.copy()
    for depth in range(1,n+1):
        nxt = set()
        for U in frontier:
            for V in planes:
                W = frozenset(u^v for u in U for v in V)
                if W == target: return depth
                if W not in seen: nxt.add(W)
        seen |= nxt; frontier = nxt
    raise AssertionError('no cover')


def run():
    cases=dirs=exact=0
    for n in range(1,8):
        for low in range(1<<n):
            f=(1<<n)|low; A=companion(f,n)
            ws=[x for x in range(1,1<<n) if cyclic(x,A)]
            pairs=[(adjrow(x,A,f,0),adjrow(x,A,f,1)) for x in ws]
            target=span(y for pair in pairs for y in pair)
            z0=(f&1)==0; z1=(f.bit_count()%2)==0
            dim=2 if z0 and z1 else n
            assert len(target)==1<<dim
            predicted=1 if z0 and z1 else (max(1,n-1) if z0 or z1 else (n+1)//2)
            if n<=4:
                actual=minimum_cover(set(span(p) for p in pairs), target, n)
                assert actual==predicted,(n,f,actual,predicted)
                exact+=1
            # For every n, independently validate a population meeting the bound.
            if z0 and z1: chosen=[pairs[0]]
            elif z0 or z1:
                missing=1 if z0 else 0
                common=pairs[0][1-missing]
                basis=[common]; chosen=[]
                for pair in pairs:
                    if rank(basis+[pair[missing]])>len(basis):
                        basis.append(pair[missing]); chosen.append(pair)
                if not chosen: chosen=[pairs[0]]
            else:
                # T=C(C+I)^-1; construct it by solving y(C+I)=xC.
                inverse={act(y,A)^y:y for y in range(1<<n)}
                assert len(inverse)==1<<n
                x=1; chosen=[]
                for _ in range(predicted):
                    assert cyclic(x,A)
                    chosen.append((adjrow(x,A,f,0),adjrow(x,A,f,1)))
                    x=inverse[act(x,A)]; x=inverse[act(x,A)]
            assert len(chosen)==predicted
            assert span(y for pair in chosen for y in pair)==target
            cases+=1; dirs+=len(ws)
    print('cyclic quotient cases:',cases,'directions:',dirs,'exhaustive minimum-cover searches:',exact)
    # For nilpotent base, lambda=1 observations from every cyclic direction
    # and all k independent internal null-eigenvalue-one test columns recover B.
    checks=0
    for q in range(1,9):
        A=companion(1<<q,q)
        rows=[adjrow(w,A,1<<q,1) for w in range(1,1<<q,2)]
        assert rank(rows)==q
        for k in range(1,7):
            # p=(t+1)h, h monic degree k-1. kappa_j(1)=sum of leading coefficients.
            columns=[]
            for low in range(1<<(k-1)):
                h=(1<<(k-1))|low; p=(h<<1)^h
                col=0; acc=0
                for j in range(k):
                    acc^=(p>>(k-j))&1
                    col|=acc<<j
                columns.append(col)
            assert rank(columns)==k
            forms=[sum((col<<(i*k)) for i in range(q) if row>>i&1) for row in rows for col in columns]
            assert rank(forms)==q*k
            checks+=1
    print('nilpotent full-retention checks:',checks)

if __name__=='__main__': run()
