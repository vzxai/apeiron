from fractions import Fraction as F
from itertools import combinations


def span(basis):
    s = [0]
    for v in basis:
        s += [v ^ x for x in s]
    return s


def mask(s):
    return sum(1 << x for x in s)


def spaces(n, h):
    for piv in combinations(range(n), h):
        free = [(i, j) for i, p in enumerate(piv) for j in range(p+1,n) if j not in piv]
        for z in range(1 << len(free)):
            basis = [1 << p for p in piv]
            for k, (i,j) in enumerate(free):
                if z >> k & 1:
                    basis[i] |= 1 << j
            yield mask(span(basis))


def candidates(h,t):
    b = 1 << h
    return [mask(u ^ (b if (f & u).bit_count()%2 else 0) for u in range(1<<h)) for f in range(1<<h)]


def dual(h,t):
    b = 1 << h
    H, N = (1<<h)-1, (1<<t)-1
    A, D = set(), set()
    for a in range(1,H+1):
        U = [u for u in range(H+1) if (u&a).bit_count()%2 == 0]
        A.add(mask(U+[u^b for u in U]))
        for l in range(2,N+1):
            L = l<<h
            for f in range(H+1):
                V = [u ^ (b if (f&u).bit_count()%2 else 0) for u in U]
                D.add(mask(V+[v^L for v in V]))
    assert len(A)==H and len(D)==H*(N-1)*(1<<(h-1)) and not A&D
    p=F((1<<(h-1))-1,H)
    alpha = p/(1+p) if t==2 else F(1,2*N-1)
    wa,wd=alpha/len(A),(1-alpha)/len(D)
    A,D=list(sorted(A)),list(sorted(D))
    Z=A+D
    amask=(1<<len(A))-1
    def wt(z):
        return (z&amask).bit_count()*wa+(z>>len(A)).bit_count()*wd
    P=candidates(h,t)
    V=range(1,1<<(h+t))
    qP=[mask(i for i,w in enumerate(P) if w>>v&1) for v in V]
    qZ=[mask(i for i,w in enumerate(Z) if w>>v&1) for v in V]
    fullP=(1<<len(P))-1; fullZ=(1<<len(Z))-1
    def branch(Ps,Zs):
        if not Ps: return F(0)
        best=wt(Zs)
        for pm,zm in zip(qP,qZ):
            if Ps&pm==Ps: cost=wt(Zs&zm)
            elif Ps&pm==0: cost=wt(Zs&~zm)
            else: continue
            best=min(best,cost)
        return best
    root_values=[branch(fullP&pm,fullZ&zm)+branch(fullP&~pm,fullZ&~zm) for pm,zm in zip(qP,qZ)]
    return min(root_values),len(A),len(D),len(root_values)


def upper(h,t):
    b=1<<h; H=(1<<h)-1; N=(1<<t)-1
    p=F((1<<(h-1))-1,H)
    alpha=F(1) if t==2 else F(1,2*N-1)
    mix=1/(1+p) if t==2 else F(1)
    maxerr=F(0); valid=bad=0
    P=set(candidates(h,t))
    for W in spaces(h+t,h):
        lset=[l for l in range(1,N+1) if W>>(l<<h)&1]
        reject=alpha*(1 in lset)+(1-alpha)*F(sum(l!=1 for l in lset),N-1)
        counts=[0,0,0]
        for u in range(1,H+1):
            hit=((W>>u)&1)+((W>>(u^b))&1)
            counts[hit]+=1
        # First hit followed by negative B-query, or first miss then other hit.
        err=(F(counts[1]+2*counts[2],2*H)*(1-reject)+F(counts[1],2*H))*mix
        if t==2:
            err+=(1-mix)*int(2 not in lset and 3 not in lset)
        if W in P:
            assert err==1
            valid+=1
        elif lset:
            bad+=1
            maxerr=max(maxerr,err)
    assert valid==len(P)
    return maxerr,valid,bad

if __name__=='__main__':
    for h,t in [(2,2),(2,3),(2,4),(3,2),(3,3),(3,4),(4,2),(4,3)]:
        p=F((1<<(h-1))-1,(1<<h)-1); N=(1<<t)-1
        expected=p/(1+p) if t==2 else p*F(2*N-2,2*N-1)
        lo,a,d,roots=dual(h,t)
        hi,g,bad=upper(h,t)
        assert lo==hi==expected,(h,t,lo,hi,expected)
        print(f'h={h} t={t}: exact={lo}; dual A={a} B={d}; root queries={roots}; required={g}; invalid={bad}',flush=True)
