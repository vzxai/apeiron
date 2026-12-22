#!/usr/bin/env python3
"""Finite checks for the growing-prime symmetry spectrum.

Counts decorated trees by size and exact integer automorphism order using
unordered-child blocks. Restricted inventories exclude local repetitions of
multiplicity >= cap. All counts and probabilities before entropy evaluation
are exact integers/Fractions. This is not a test of the asymptotic exponent.
"""
from collections import defaultdict
from fractions import Fraction
from math import comb, factorial, log2


def mul(P,Q,K):
    R=defaultdict(int)
    for (s,a),v in P.items():
        for (t,b),w in Q.items():
            if s+t<=K:
                R[s+t,a*b]+=v*w
    return dict(R)


def power(P,n,K):
    R={(0,1):1}
    while n:
        if n&1: R=mul(R,P,K)
        n//=2
        if n: P=mul(P,P,K)
    return R


def block(X,K,cap):
    B={(0,1):1}
    for (d,a),N in X.items():
        if d>K: continue
        limit=K//d
        if cap is not None: limit=min(limit,cap-1)
        P={(m*d,a**m*factorial(m)):1 for m in range(limit+1)}
        B=mul(B,power(P,N,K),K)
    return B


def root_layer(X,b,s,planted,cap):
    # z*(1+C)^b/(1-C)^(b+1) for planted; power b for vertex-rooted.
    if s==1: return {(1,1):1}
    B=block(X,s-1,cap)
    C={key:v for key,v in B.items() if key[0]}
    P={(0,1):1}; R=defaultdict(int)
    for j in range(1,s):
        P=mul(P,C,s-1)
        exponent=b+int(planted)
        coefficient=sum(comb(b,i)*comb(exponent+j-i-1,j-i)
                        for i in range(min(b,j)+1))
        for (d,a),N in P.items():
            if d==s-1: R[s,a]+=coefficient*N
    return dict(R)


def inventory(b,K,cap=None):
    X={}
    for s in range(1,K+1): X.update(root_layer(X,b,s,True,cap))
    E={key:b*v for key,v in mul(X,X,K).items()}
    return X,E


def unrooted(X,E,b,K):
    V={}
    for s in range(1,K+1): V.update(root_layer(X,b,s,False,None))
    Z={k:V.get(k,0)-E.get(k,0) for k in V.keys()|E.keys()}
    assert all(v>=0 for v in Z.values())
    return {k:v for k,v in Z.items() if v}


def distribution(P,s):
    W={a:Fraction(N,a) for (d,a),N in P.items() if d==s}
    total=sum(W.values())
    return {a:w/total for a,w in W.items()},total


def stats(P):
    return max(P.values()),-sum(float(p)*log2(float(p)) for p in P.values())


def main():
    checked=0; capchecks=0
    print('b s distinct_orders max_atom H_bits edge_probability_all_repetitions_lt_4')
    for b,K in [(1,18),(2,14),(4,12)]:
        X,E=inventory(b,K)
        Z=unrooted(X,E,b,K)
        _,good=inventory(b,K,4)
        for (s,a),N in good.items():
            assert N<=E.get((s,a),0)
            assert a==1 or all(a%p for p in range(5,s+1) if all(p%d for d in range(2,int(p**.5)+1)))
            capchecks+=1
        for s in range(2,K+1):
            P,total=distribution(Z,s)
            Pe,te=distribution(E,s)
            assert te==(s-1)*total
            assert all(factorial(s)%a==0 for a in P)
            assert all(factorial(s)%a==0 for a in Pe)
            assert max(P.values())<=(s-1)*max(Pe.values())
            goodweight=sum(Fraction(N,a) for (d,a),N in good.items() if d==s)
            assert 0<=goodweight<=te
            checked+=1
            if s in (4,8,12,16,K):
                atom,H=stats(P)
                print(b,s,len(P),f'{float(atom):.8f}',f'{H:.6f}',f'{float(goodweight/te):.8f}')
    print('size/inventory checks:',checked,'restricted order bins checked:',capchecks)

if __name__=='__main__': main()
