#!/usr/bin/env python3
"""Numerical diagnostic of the linear characteristic displacement.
Requires mpmath and growing_prime_spectrum.py (the existing exact inventory).
Uses finite planted-size and factorial-series truncations; not a proof.
"""
import mpmath as mp
from growing_prime_spectrum import inventory
import random

mp.mp.dps = 90

def valuation(a,p):
    v=0
    while a%p==0:
        a//=p; v+=1
    return v

def run(b,K):
    X,_=inventory(b,K)
    phi=lambda y: mp.exp(b*y)/(2-mp.exp(y))**(b+1)
    dp=lambda y: phi(y)*(b+(b+1)*mp.exp(y)/(2-mp.exp(y)))
    tau=mp.findroot(lambda y:y*dp(y)/phi(y)-1,(mp.mpf('.01'),mp.mpf('.2')))
    rho=tau/phi(tau)
    rng=random.Random(241+b)
    print('b',b,'rho',mp.nstr(rho,12),'tau',mp.nstr(tau,12),'reference exp(-rho)',mp.nstr(mp.exp(-rho),10))
    for primes in [(3,5,7),(5,7,11),(11,13,17),(17,19,23)]:
        ratios=[]; rratios=[]; deficits=[]
        for trial in range(4):
            angles=[mp.mpf(str(rng.uniform(-3.14,3.14))) for p in primes]
            def mark(a):
                vals=[valuation(a,p) for p in primes]
                return mp.exp(1j*sum(t*v for t,v in zip(angles,vals))) if any(vals) else mp.mpf(1)
            coeff=[(mark(__import__('math').factorial(m))-1)/mp.factorial(m) for m in range(81)]
            J=-mp.re(sum(coeff[m]*rho**m for m in range(len(coeff))))
            bins=[(s,mp.mpf(a),N,mark(a)) for (s,a),N in X.items()]
            def R(z):
                total=0
                for s,a,N,chi in bins:
                    w=chi*z**s/a
                    D=sum(coeff[m]*w**m for m in range(primes[0],len(coeff)))
                    total+=N*mp.log1p(mp.exp(-w)*D)
                return total
            Rt=R(rho)
            # At the characteristic point z=1/Phi'(y).
            y=mp.findroot(lambda y:y-phi(y)/dp(y)-R(1/dp(y)),(tau,tau+mp.mpf('.00001')),tol=mp.mpf('1e-80'))
            z=1/dp(y)
            ratio=tau*mp.log(abs(z/rho))/J
            ratios.append(ratio); rratios.append(-mp.re(Rt)/J)
            deficits.append(J)
            assert ratio>0
        print(' primes',primes,'J range',mp.nstr(min(deficits),4),mp.nstr(max(deficits),4),' -ReR/J',mp.nstr(min(rratios),9),mp.nstr(max(rratios),9),' tau*log-radius/J',mp.nstr(min(ratios),9),mp.nstr(max(ratios),9))

if __name__=='__main__':
    for b in [1,2,4]: run(b,5)
