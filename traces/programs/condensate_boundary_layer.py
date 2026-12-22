"""Numerical diagnostic for the endpoint Laplace sum, NOT a finite tree optimum.

Replace the critical material coefficients by s**(-3/2) exactly. For
cutoff S solve sum_{s<=S} s**(-3/2) exp(u*s/S) = zeta(3/2)+d.
The theorem predicts u = .5 log S + log log S + log(d/2) + o(1).
Conditional on s>S/2, (u/S)(S-s) tends to Exp(1).
Requires NumPy; no exhaustive tree-type inventory is used.
"""
import math
import numpy as np

# Euler-Maclaurin evaluation of the convergent series.
def zeta_3_2(N=10000):
    s = sum(k**-1.5 for k in range(1,N))
    return s + 2*N**-0.5 + .5*N**-1.5 + .125*N**-2.5

def diagnostic(S,d=1.0):
    j=np.arange(1,S+1,dtype=float)
    base=j**(-1.5)
    target=zeta_3_2()+d
    lo,hi=0.,2*math.log(S)+10
    for _ in range(48):
        u=(lo+hi)/2
        if np.sum(base*np.exp(u*j/S))>target: hi=u
        else: lo=u
    u=(lo+hi)/2
    weights=base*np.exp(u*j/S)
    mask=j>S/2
    y=u*(1-j[mask]/S)
    ww=weights[mask]
    predicted=.5*math.log(S)+math.log(math.log(S))+math.log(d/2)
    return u,u-predicted,ww.sum(),ww[y>=1].sum()/ww.sum(),ww[y>=2].sum()/ww.sum()

if __name__=='__main__':
    print('S           u       u-pred     upper mass    P(Y>=1)    P(Y>=2)')
    for S in (100,1000,10000,100000,1000000):
        u,e,m,p1,p2=diagnostic(S)
        print(f'{S:7d} {u:10.6f} {e:10.6f} {m:14.6f} {p1:10.6f} {p2:10.6f}')
    print('Limiting values: error 0, upper mass 1, tails',math.exp(-1),math.exp(-2))
