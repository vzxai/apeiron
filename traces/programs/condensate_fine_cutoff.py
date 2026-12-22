#!/usr/bin/env python3
"""Symmetry-marked planted inventories and Gaussian cutoff diagnostic.
Only stdlib. Numerical diagnostics are not finite integer optima.
"""
from collections import defaultdict
from math import factorial, comb, exp, log, sqrt, erfc, pi, fsum

# Polynomials in size, with multiplicative automorphism-order grading.
def mul(P,Q,K):
    R=defaultdict(int)
    for (s,a),v in P.items():
        for (t,b),w in Q.items():
            if s+t<=K:R[s+t,a*b]+=v*w
    return dict(R)
def power(P,n,K):
    R={(0,1):1}
    while n:
        if n&1:R=mul(R,P,K)
        n//=2
        if n:P=mul(P,P,K)
    return R

def inventory(b,K):
    X={(1,1):1}
    for s in range(2,K+1):
        B={(0,1):1}
        for (d,a),N in X.items():
            P={(m*d,a**m*factorial(m)):1 for m in range((s-1)//d+1)}
            B=mul(B,power(P,N,s-1),s-1)
        C={key:v for key,v in B.items() if key[0]}
        P={(0,1):1}
        for j in range(1,s):
            P=mul(P,C,s-1)
            coeff=sum(comb(b,i)*comb(b+j-i,j-i) for i in range(min(b,j)+1))
            for (d,a),N in P.items():
                if d==s-1:X[s,a]=X.get((s,a),0)+coeff*N
    return X

def critical(b):
    lo,hi=0.,log(2.)
    for _ in range(100):
        t=(lo+hi)/2
        if 2-exp(t)>t*(2*b+exp(t)):lo=t
        else:hi=t
    t=(lo+hi)/2
    rho=t*(2-exp(t))**(b+1)*exp(-b*t)
    sig=1+2*(b+1)*t*t*exp(t)/(2-exp(t))**2
    return t,rho,sig

def poisson(w):
    # mean log(M!), its variance, and derivative of mean
    p=exp(-w); m1=m2=der=0.
    for j in range(40):
        l=log(factorial(j));m1+=p*l;m2+=p*l*l;der+=p*log(j+1)
        p*=w/(j+1)
    return m1,m2-m1*m1,der

def moments(b,K):
    X=inventory(b,K);t,rho,sig=critical(b)
    # Verify low-order X=z Phi(X) via known inventory coefficients:
    assert X[1,1]==1
    assert X[2,1]==2*b+1
    # X^2 edge rooting gives Z_3=2b^2+b, Z_4=b/3*(16b^2+18b+6)
    from fractions import Fraction as Q
    W={s:sum((Q(N,a) for (d,a),N in X.items() if d==s),Q(0)) for s in range(1,K+1)}
    assert b*(W[1]*W[2])==2*b*b+b
    if K>=3:assert b*(2*W[3]+W[2]**2)/3==Q(b*(16*b*b+18*b+6),3)
    R=R2=Rz=0.
    for (s,a),N in X.items():
        w=rho**s/a;L,V,Lp=poisson(w)
        R+=N*L;R2+=N*(V+2*log(a)*w*Lp);Rz+=N*s*w*Lp
    alpha=R/t
    beta=(R2-2*alpha*Rz)/t+alpha*alpha*(1-1/sig)
    return alpha,beta,1/(log(1/rho)+alpha),len(X)

def gaussian_diagnostic(S,lam,beta):
    # S fixed as the real cutoff; u at its asymptotic scale.
    u=.5*log(S)+log(log(S));delta=u/S;q=lam-delta;h=u
    M=int(sqrt(S)*log(S)**.8)+2
    # Actual s-dependent Gaussian variance and power-law envelope.
    terms=[]
    for x in range(max(1-S,-M),M+1):
        s=S+x
        # Stable normal CDF difference.
        t=(h-q*x)/sqrt(beta*s)
        diff=.5*erfc(-t/sqrt(2)) if x>0 else -.5*erfc(t/sqrt(2))
        terms.append(exp(delta*x)*(s/S)**(-2.5)*diff)
    value=fsum(terms)
    integral=(exp(delta*h/q+delta*delta*beta*S/(2*q*q))-1)/delta
    pred=u*(1/lam+beta/(2*lam*lam))
    return value,integral,pred

if __name__=='__main__':
    print('Truncated symmetry moment calculations (not interval certificates)')
    for b in (1,2,3,4):
        for K in (4,7):
            a,v,scale,N=moments(b,K)
            print(f'b={b} K={K} alpha={a:.9f} variance={v:.9f} 1/lambda={scale:.9f} size/order bins={N}')
    print('\nGaussian boundary diagnostic, illustrative lambda=2.3, variance=0.4')
    for S in (10**3,10**4,10**5,10**6):
        val,I,pred=gaussian_diagnostic(S,2.3,.4)
        print(f'S={S:8d} discrete={val:.6f} frozen-integral={I:.6f} leading={pred:.6f} ratio={val/pred:.6f}')
