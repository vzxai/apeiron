"""Planted temporal-tree inventory and symmetry-density bounds.
Literal edge-order enumeration, independent formal coefficient calculation.
Standard library only. Natural logarithms throughout.
"""
from itertools import product, permutations, combinations_with_replacement
from collections import Counter
from fractions import Fraction as Q
from math import factorial, exp, log, lgamma
import heapq

def trees(s):
    if s==1:
        yield []; return
    for pr in product(range(s), repeat=s-2):
        deg=[1]*s
        for v in pr: deg[v]+=1
        h=[i for i,d in enumerate(deg) if d==1];heapq.heapify(h)
        es=[]
        for v in pr:
            u=heapq.heappop(h);es.append((u,v));deg[v]-=1
            if deg[v]==1:heapq.heappush(h,v)
        es.append(tuple(h));yield es

def signature(order,labels):
    # The distinguished external vertex is s, its edge is external -> root 0.
    edges=tuple(sorted((u,v,k) for (u,v),k in zip(order,labels)))
    prec=tuple(sorted((u,v,w) for i,(u,v) in enumerate(order)
                     for j,(x,w) in enumerate(order) if i<j and x==v and labels[i]==labels[j]))
    return edges,prec

def relabel(sig,p):
    es,pr=sig
    return (tuple(sorted((p[u],p[v],k) for u,v,k in es)),
            tuple(sorted((p[u],p[v],p[w]) for u,v,w in pr)))

def blocks(order,labels,s):
    # Count nonempty child blocks at the root, with parent removed.
    out=Counter()
    for k in set(labels):
        groups=[]
        for (u,v),j in zip(order,labels):
            if j!=k or 0 not in (u,v):continue
            direction=(v==0);child=int(u!=s)
            if groups and groups[-1][0]==direction:groups[-1][1]+=child
            else:groups.append([direction,child])
        for _,d in groups:
            if d:out[d]+=1
    return out

def literal(s,b):
    profiles={};words=0
    for tree in trees(s):
        for dirs in product(range(2),repeat=s-1):
            es=[edge[::(-1 if d else 1)] for edge,d in zip(tree,dirs)]+[(s,0)]
            for order in permutations(es):
                pos=order.index((s,0))
                for labels in combinations_with_replacement(range(b),s):
                    if labels[pos]!=0:continue
                    words+=1
                    sig=signature(order,labels);B=blocks(order,labels,s)
                    if sig in profiles:assert profiles[sig]==B
                    profiles[sig]=B
    aut=Counter();mom=Counter()
    ps=[(0,)+p+(s,) for p in permutations(range(1,s))]
    for sig,B in profiles.items():
        a=sum(relabel(sig,p)==sig for p in ps)
        aut[a]+=1
        for k,v in B.items():mom[k]+=v
    # Number of unlabeled rooted types by automorphism order.
    types={a:Q(v*a,factorial(s-1)) for a,v in aut.items()}
    assert all(v.denominator==1 for v in types.values())
    return words,len(profiles),types,{k:Q(v,factorial(s-1)) for k,v in mom.items()}

def mul(a,b,N):
    return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(N)]

def power(a,k,N):
    r=[Q(1)]+[Q(0)]*(N-1)
    for _ in range(k):r=mul(r,a,N)
    return r

def inv(a,N):
    r=[1/a[0]]
    for i in range(1,N):r.append(-sum(a[j]*r[i-j] for j in range(1,i+1))/a[0])
    return r

def formal(b,N):
    # x = z Phi(x); Lagrange inversion [z^s]x = [u^(s-1)]Phi(u)^s/s
    ex=[Q(1,factorial(i)) for i in range(N)];den=[Q(1)]+[-v for v in ex[1:]]
    phi=mul(power(ex,b,N),power(inv(den,N),b+1,N),N)
    X=[Q(0)]+[power(phi,s,N)[s-1]/s for s in range(1,N)]
    # Root block marker k: X * X^k/k! * (b/e^X+(b+1)/(2-e^X))
    em=[Q((-1)**i,factorial(i)) for i in range(N)];di=inv(den,N)
    H=[b*a+(b+1)*d for a,d in zip(em,di)]
    marks={}
    for k in range(1,N):
        # coefficient of z^s in h(X), use h'(u) Phi(u)^s/s
        hu=[Q(0)]*(k+1)+[v/factorial(k) for v in H[:N-k-1]]
        der=[(i+1)*hu[i+1] for i in range(N-1)]+[Q(0)]
        marks[k]=[Q(0)]+[mul(der,power(phi,s,N),N)[s-1]/s for s in range(1,N)]
    return X,marks

def critical(b):
    lo,hi=0.,log(2)
    for _ in range(100):
        x=(lo+hi)/2
        if 2-exp(x)>x*(2*b+exp(x)):lo=x
        else:hi=x
    tau=(lo+hi)/2;rho=tau*(2-exp(tau))**(b+1)*exp(-b*tau)
    return tau,rho

def poisson_logfact(lam):
    return sum(exp(-lam)*lam**j/factorial(j)*lgamma(j+1) for j in range(2,40))

def main():
    words=profiles=cases=marks_checked=0
    for b in range(1,5):
        X,marks=formal(b,6);known={}
        for s in range(1,5):
            w,p,T,M=literal(s,b);words+=w;profiles+=p;cases+=1;known[s]=T
            assert sum(v/a for a,v in T.items())==X[s]
            for k in range(1,s):
                assert M.get(k,0)==marks[k][s],(b,s,k,M,marks[k][s]);marks_checked+=1
        tau,rho=critical(b)
        mass=sum(float(v)*rho**s/a for s,T in known.items() for a,v in T.items())
        lo=sum(float(v)*poisson_logfact(rho**s/a) for s,T in known.items() for a,v in T.items())/tau
        hi=lo+log(2)/2*rho**5*(tau-mass)/tau
        print(f'b={b}, tau={tau:.10f}, rho={rho:.10f}, alpha in [{lo:.10f}, {hi:.10f}], size/L in [{1/(-log(rho)+hi):.10f}, {1/(-log(rho)+lo):.10f}]')
    print('cases',cases,'literal histories',words,'profiles',profiles,'root block checks',marks_checked)
if __name__=='__main__':main()
