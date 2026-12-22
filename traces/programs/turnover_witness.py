from itertools import combinations, product
from collections import deque


def span(xs):
    s={0}
    for x in xs:
        s |= {y^x for y in s}
    return s


def check_binary():
    totals=[0,0,0,0]
    for r in (2,3):
        points=range(1,1<<r)
        for n in range(r,len(points)+1):
            for a in combinations(points,n):
                if len(span(a)) != 1<<r: continue
                bases=[frozenset(b) for b in combinations(a,r) if len(span(b))==1<<r]
                seen={bases[0]}; work=deque(seen)
                while work:
                    b=work.popleft()
                    for c in bases:
                        if c not in seen and len(b-c)==1:
                            seen.add(c); work.append(c)
                assert len(seen)==len(bases)
                unavoidable=set.intersection(*(set(b) for b in bases))
                assert unavoidable=={i for i in a if len(span(x for x in a if x!=i))<1<<r}
                for b in bases:
                    for i in b-unavoidable:
                        assert any(i not in c and len(b-c)==1 for c in bases)
                        totals[2]+=1
                totals[0]+=1; totals[1]+=len(bases)
                totals[3]+=len(a)-len(unavoidable)
    return totals


def check_coded():
    # Four distinct evaluation locations over F_5; degree < 2.
    q=5; sites=tuple(range(4)); r=2
    transitions=0; recoveries=0; evaluations=0
    for p in product(range(q),repeat=r):
        truth={i:(p[0]+i*p[1])%q for i in sites}
        def weights(i,j,h):
            return ((h-j)*pow((i-j)%q,-1,q)%q,(h-i)*pow((j-i)%q,-1,q)%q)
        def produce(i,j,h):
            u,v=weights(i,j,h)
            return (u*truth[i]+v*truth[j])%q
        for B in combinations(sites,3):
            j=next(i for i in sites if i not in B)
            for pair in combinations(B,2):
                for h in sites:
                    assert produce(*pair,h)==truth[h]; evaluations+=1
                assert produce(*pair,j)==truth[j]
                for retired in B:
                    new=set(B)|{j}; new.remove(retired)
                    assert len(new)==3
                    for fault in new:
                        live=sorted(new-{fault})
                        # regenerate lost share, and verify both coefficients
                        assert produce(*live,fault)==truth[fault]
                        assert produce(*live,0)==p[0]
                        assert (produce(*live,1)-produce(*live,0))%q==p[1]
                        recoveries+=1
                    transitions+=1
    return transitions,recoveries,evaluations

if __name__=='__main__':
    print('binary spanning configurations, bases, immediate retirement checks, dispensable sites:',check_binary())
    print('coded handoff cases, post-handoff single-fault recovery cases, interpolation checks:',check_coded())
