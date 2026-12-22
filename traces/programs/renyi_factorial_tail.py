#!/usr/bin/env python3
"""Finite diagnostic for factorial-tail encoding and Renyi entropy.
Uses exact integer inventories. Numerical entropy/Holder checks are not an
asymptotic proof. Requires growing_prime_spectrum.py in the same directory.
"""
from collections import defaultdict
from fractions import Fraction
from math import comb, factorial, log, exp, sqrt, lgamma, log1p
from growing_prime_spectrum import inventory, unrooted, distribution


def mul(A,B,K):
    C=defaultdict(int)
    for (s,a,t),v in A.items():
        for (j,g,u),w in B.items():
            if s+j<=K:C[s+j,a*g,t+u]+=v*w
    return dict(C)


def power(A,n,K):
    B={(0,1,0):1}
    while n:
        if n&1:B=mul(B,A,K)
        n//=2
        if n:A=mul(A,A,K)
    return B


def marked_inventory(b,K,P):
    base=K+1
    X={}
    for s in range(1,K+1):
        if s==1:
            X[1,1,0]=1;continue
        B={(0,1,0):1}
        for (d,a,t),N in X.items():
            block={(m*d,a**m*factorial(m),m*t+(base**(m-P-1) if m>P else 0)):1
                   for m in range((s-1)//d+1)}
            B=mul(B,power(block,N,s-1),s-1)
        C={key:v for key,v in B.items() if key[0]}
        W={(0,1,0):1};R=defaultdict(int)
        for j in range(1,s):
            W=mul(W,C,s-1)
            coefficient=sum(comb(b,i)*comb(b+j-i,j-i) for i in range(min(b,j)+1))
            for (d,a,t),N in W.items():
                if d==s-1:R[s,a,t]+=coefficient*N
        X.update(R)
    E={key:b*N for key,N in mul(X,X,K).items()}
    return E,base


def primes(n):return [p for p in range(2,n+1) if all(p%d for d in range(2,int(sqrt(p))+1))]
def val(a,p):
    k=0
    while a%p==0:k+=1;a//=p
    return k

def decode(t,base,K,P):
    return tuple((t//base**(m-P-1))%base for m in range(P+1,K+1))

def entropy(P,q):
    if q==0:return log(len(P))
    if q==1:return -sum(float(x)*log(float(x)) for x in P.values())
    if q==float('inf'):return -log(float(max(P.values())))
    return log(sum(float(x)**q for x in P.values()))/(1-q)

def main():
    profiles=holder=0
    print('b s H_inf H_1 H_0.5 H_0.05 H_0 (nats)')
    for b,K,P in [(1,12,3),(2,10,3),(4,9,4)]:
        X,E=inventory(b,K);Z=unrooted(X,E,b,K)
        M,base=marked_inventory(b,K,P)
        collapse=defaultdict(int)
        for (s,a,t),N in M.items():collapse[s,a]+=N
        assert dict(collapse)==E
        ps=primes(P)
        for s in range(2,K+1):
            W=defaultdict(Fraction);orders={}
            for (j,a,t),N in M.items():
                if j!=s:continue
                low=tuple(val(a,p) for p in ps)
                counts=decode(t,base,K,P)
                tail=1
                for m,c in zip(range(P+1,K+1),counts):tail*=factorial(m)**c
                reconstructed=1
                for p in primes(s):
                    reconstructed*=p**(low[ps.index(p)] if p in ps else val(tail,p))
                assert reconstructed==a
                key=low,counts
                assert orders.setdefault(key,a)==a
                W[key]+=Fraction(N,a)
                profiles+=1
            total=sum(W.values());W={k:v/total for k,v in W.items()}
            mean=[sum(float(v)*k[0][i] for k,v in W.items()) for i in range(len(ps))]
            sigma=[sqrt(1+sum(float(v)*(k[0][i]-mean[i])**2 for k,v in W.items())) for i in range(len(ps))]
            def cost(k):
                return .1*sum(abs(x-m)/z for x,m,z in zip(k[0],mean,sigma))/len(ps)+sum(c*lgamma(m+1)/8 for m,c in zip(range(P+1,K+1),k[1]))
            T={k:cost(k) for k in W};mgf=sum(float(v)*exp(T[k]) for k,v in W.items())
            for q in (.05,.25,.5,.9):
                eta=q/(1-q)
                bound=eta*log(mgf)+log(sum(exp(-eta*t) for t in T.values()))
                assert entropy(W,q)<=bound+1e-10
                Pe,_=distribution(E,s)
                assert entropy(Pe,q)<=entropy(W,q)+1e-10
                holder+=1
            if s in (4,8,K):
                D,_=distribution(Z,s)
                print(b,s,*(f'{entropy(D,q):.6f}' for q in (float('inf'),1,.5,.05,0)))
    print('marked inventory profiles:',profiles,'Holder and deterministic encoding comparisons:',holder,'failed assertions: 0')
if __name__=='__main__':main()
