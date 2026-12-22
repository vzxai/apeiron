"""Checks for marked tree dissymmetry and the constant-order occupancy boundary.
Standard-library tree enumeration; NumPy/SciPy only for the Gaussian diagnostic.
The Gaussian model is a diagnostic, not an exact finite integer optimum.
"""
from itertools import product, permutations, combinations_with_replacement
from collections import Counter
from fractions import Fraction
from math import factorial, exp, log, lgamma, sqrt, floor
import heapq


def trees(s):
    if s==1:
        yield []; return
    for pr in product(range(s),repeat=s-2):
        deg=[1]*s
        for v in pr: deg[v]+=1
        h=[i for i,d in enumerate(deg) if d==1]; heapq.heapify(h)
        es=[]
        for v in pr:
            u=heapq.heappop(h); es.append((u,v)); deg[v]-=1
            if deg[v]==1: heapq.heappush(h,v)
        es.append(tuple(h)); yield es


def signature(order,labels):
    edges=tuple(sorted((u,v,k) for (u,v),k in zip(order,labels)))
    prec=tuple(sorted((u,v,w) for i,(u,v) in enumerate(order)
                      for j,(x,w) in enumerate(order)
                      if i<j and x==v and labels[i]==labels[j]))
    return edges,prec


def relabel(sig,p):
    es,pr=sig
    return (tuple(sorted((p[u],p[v],k) for u,v,k in es)),
            tuple(sorted((p[u],p[v],p[w]) for u,v,w in pr)))


def inventory(s,b,planted=False):
    profiles=set(); words=0
    for tree in trees(s):
        for dirs in product(range(2),repeat=s-1):
            es=[edge[::(-1 if d else 1)] for edge,d in zip(tree,dirs)]
            if planted: es.append((s,0))
            for order in permutations(es):
                for labels in combinations_with_replacement(range(b),len(es)):
                    if planted and labels[order.index((s,0))]!=0:continue
                    words+=1; profiles.add(signature(order,labels))
    if planted:
        ps=[(0,)+p+(s,) for p in permutations(range(1,s))]
        tally=Counter(sum(relabel(sig,p)==sig for p in ps) for sig in profiles)
        return words,len(profiles),{a:Fraction(v*a,factorial(s-1)) for a,v in tally.items()}
    ps=list(permutations(range(s)))
    tally=Counter(); identity_checks=0
    for sig in profiles:
        group=[p for p in ps if relabel(sig,p)==sig]
        a=len(group); tally[a]+=1
        # Identity as a polynomial in the stabilizer order, stronger than checking one exponent.
        v=Counter(sum(p[i]==i for p in group) for i in range(s))
        e=Counter(sum(p[i]==i and p[j]==j for p in group) for i,j,_ in sig[0])
        v.subtract(e); v[a]-=1
        assert all(k==0 for k in v.values()),(s,b,sig,v)
        identity_checks+=1
    return words,len(profiles),{a:Fraction(v*a,factorial(s)) for a,v in tally.items()},identity_checks


def critical(b):
    lo,hi=0.,log(2)
    for _ in range(100):
        x=(lo+hi)/2
        if 2-exp(x)>x*(2*b+exp(x)):lo=x
        else:hi=x
    tau=(lo+hi)/2; rho=tau*(2-exp(tau))**(b+1)*exp(-b*tau)
    return tau,rho


def constants(b,known):
    tau,rho=critical(b); R1=R2=Q=0.
    for s,T in known.items():
        for a,count in T.items():
            w=rho**s/a; p=exp(-w); L=V=Lprime=0.
            for j in range(40):
                if j: p*=w/j
                lj=lgamma(j+1)
                L+=p*lj; V+=p*lj*lj; Lprime+=p*log(j+1)
            V-=L*L
            R1+=float(count)*L
            R2+=float(count)*(V+2*log(a)*w*Lprime)
            Q+=float(count)*s*w*Lprime
    alpha=R1/tau; gamma=Q/tau
    B=exp(tau); gp=(2*b+B)/(2-B)
    gpp=2*(b+1)*B/(2-B)**2
    gppp=2*(b+1)*B*(2+B)/(2-B)**3
    sigma2=tau*tau*(gpp+gp*gp)
    ratio=(gppp+3*gp*gpp+gp**3)/(gpp+gp*gp)
    beta=(R2-2*alpha*Q)/tau+alpha*alpha*(1-1/sigma2)
    mean=alpha*(3/(2*sigma2)-1-tau*ratio/(2*sigma2))+1.5*gamma
    return alpha,beta,gamma,mean


def kernel_integral(N):
    # integral of g-1 on [0,log N]
    m=floor(N); harmonic=sum(1/j for j in range(1,m+1))
    F=m*log(N)-lgamma(m+1)
    return harmonic-(F+m)/N-log(N)


def gaussian_diagnostic():
    import numpy as np
    from scipy.special import ndtr
    lam=2.3; beta=.4; mean=.17
    for S in [1000.3,10000.3,100000.3,1000000.3,10000000.3]:
        u=.5*log(S)+log(log(S)); delta=u/S; q=lam-delta; d=u-.4
        h=10*sqrt(S); s=np.arange(max(1,int(S-h)),int(S+h)+1,dtype=float); x=s-S
        t=(d-mean-q*x)/np.sqrt(beta*s)
        diff=np.where(x<=0,-ndtr(-t),ndtr(t))
        val=np.sum(np.exp(delta*x)*(s/S)**(-2.5)*diff)
        leading=(d-mean)/q+delta*beta*S/(2*q*q)
        constant=(S-floor(S))-.5-3*beta/(4*q*q)
        print(f'S={S:.1f}, Gaussian residual={val-leading:.9f}, constant={constant:.9f}, error={val-leading-constant:.3g}')
        if S>1e6:assert abs(val-leading-constant)<.003


def main():
    words=profiles=checks=cases=0
    for b,limit in [(1,5),(2,4),(3,4),(4,4)]:
        for s in range(1,limit+1):
            w,p,T,C=inventory(s,b); words+=w;profiles+=p;checks+=C;cases+=1
    print('unrooted cases',cases,'histories',words,'profiles',profiles,'polynomial dissymmetry checks',checks)
    words=profiles=0
    for b in range(1,5):
        known={}
        for s in range(1,5):
            w,p,T=inventory(s,b,True);words+=w;profiles+=p;known[s]=T
        print('b=%d alpha=%.9f beta=%.9f orbit-mean=%.9f unrooted mean offset=%.9f'%(b,*constants(b,known)))
    print('planted histories',words,'profiles',profiles)
    Euler=.5772156649015329
    for N in (100,10000,1000000):
        val=kernel_integral(N);print('kernel N',N,'integral',val,'error',val-(Euler-2))
    assert abs(val-(Euler-2))<1e-5
    gaussian_diagnostic()
    print('all assertions passed')
if __name__=='__main__': main()
