"""Exact weighted checkpoint-tree inventories and their critical point.
No external dependencies. Weighted counts are checked against literal binary
column operations, not against the local tree specification.
"""
from itertools import combinations, permutations, product, combinations_with_replacement
from fractions import Fraction as Q
from math import factorial, exp, log, sqrt, pi


def mul(a,b,N):
    out=[Q(0)]*(N+1)
    for i,x in enumerate(a[:N+1]):
        for j,y in enumerate(b[:N+1-i]):
            out[i+j]+=x*y
    return out


def power(a,k,N):
    out=[Q(1)]+[Q(0)]*N
    while k:
        if k&1:out=mul(out,a,N)
        k//=2
        if k:a=mul(a,a,N)
    return out


def phi_power(b,s,N):
    # exp(b*s*x) / (2-exp(x))**((b+1)*s)
    E=[Q(1,factorial(j)) for j in range(N+1)]
    inv=[Q(1)]+[Q(0)]*N
    for j in range(1,N+1):
        inv[j]=sum(E[i]*inv[j-i] for i in range(1,j+1))
    return mul([Q((b*s)**j,factorial(j)) for j in range(N+1)],power(inv,(b+1)*s,N),N)


def weight(b,s):
    if s==1:return Q(1)
    return Q(2*b,s*(s-1))*phi_power(b,s,s-2)[s-2]


def literal(s,b):
    if s==1:return 1,1
    seen=set(); words=0
    for edges in combinations(combinations(range(s),2),s-1):
        connected={0}
        for _ in range(s):
            for i,j in edges:
                if i in connected or j in connected:connected.update((i,j))
        if len(connected)!=s:continue
        for orient in product((0,1),repeat=s-1):
            directed=[(j,i) if q else (i,j) for (i,j),q in zip(edges,orient)]
            for word in permutations(directed):
                for times in combinations_with_replacement(range(b),s-1):
                    C=[1<<i for i in range(s)]; obs=[]
                    for t in range(b):
                        for (i,j),k in zip(word,times):
                            if k==t:C[j]^=C[i]
                        obs.append(tuple(sorted(C)))
                    seen.add(tuple(obs));words+=1
    return len(seen),words


def critical(b):
    lo=0.;hi=log(2)
    for _ in range(80):
        x=(lo+hi)/2
        if 2-exp(x)>x*(2*b+exp(x)):lo=x
        else:hi=x
    x=(lo+hi)/2
    rho=x*(2-exp(x))**(b+1)*exp(-b*x)
    Z=x*(2-exp(x))-b*x*x
    mu=(2*b+exp(x))/(b+exp(x))
    variance=1+x*x*(b+1)*2*exp(x)/(2-exp(x))**2
    return x,rho,Z,mu,variance

if __name__=='__main__':
    cases=words=states=0
    for b in range(1,5):
        for s in range(1,6 if b<=2 else 5):
            count,w=literal(s,b)
            result=weight(b,s)
            assert result==Q(count,factorial(s)),(b,s,result,count)
            cases+=1;words+=w;states+=count
            print('b,s,weighted,labeled,words',b,s,result,count,w,flush=True)
    print('literal comparisons',cases,'histories',words,'distinct labeled checkpoint sequences',states,flush=True)
    for b in (1,2,3,4,8):
        x,rho,Z,mu,var=critical(b)
        vals=[weight(b,s) for s in range(1,21)]
        assert all((v*factorial(s)).denominator==1 for s,v in enumerate(vals,1))
        coeff=2*b*x*x/sqrt(2*pi*var)
        ratios=[float(vals[s-1])*rho**s*s**2.5/coeff for s in (10,20)]
        print('critical',b,'tau',x,'rho',rho,'growth',1/rho,'Z',Z,'mean',mu,'work',1-1/mu,'asymptotic ratios at 10,20',ratios,flush=True)
