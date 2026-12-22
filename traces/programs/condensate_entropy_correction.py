"""Scalar cutoff diagnostic, not a finite integer tree-optimization experiment.

Uses critical coefficients w_s=s**(-5/2), a fixed material/component mean,
and a sharp cutoff S. Compares the exact finite tilted sums with the
inverse-logarithmic expansion of their normalization and entropy.
Requires numpy and scipy.
"""
import math
import numpy as np
from scipy.optimize import brentq
from scipy.special import zeta

ZC = float(zeta(2.5, 1))
MU_C = float(zeta(1.5, 1)) / ZC
MU = 3.0
R = (MU-MU_C)*ZC

def series(r, u, m):
    ans = term = 1.0
    for j in range(1, m+1):
        term *= (r+j-1)/u
        ans += term
    return ans

def diagnose(S):
    s = np.arange(1, S+1, dtype=float)
    w = s**-2.5
    # Stable evaluation of the difference from the infinite critical sum.
    tail = float(zeta(2.5, S+1))
    def sums(u):
        diff = np.dot(w, np.expm1(u*s/S))-tail
        mass = np.dot(s*w, np.exp(u*s/S))
        return diff, mass
    u = brentq(lambda u: sums(u)[1] - MU*(ZC+sums(u)[0]), 0, 2*math.log(S)+10, xtol=1e-12)
    diff, mass = sums(u)
    B = (MU*u-S*math.log1p(diff/ZC))/(MU-MU_C)
    v = 0.5*math.log(S)
    a = math.log(v)+math.log(R)
    B0 = v+a-1
    B1 = B0+(a-2.5)/v
    # Numerically evaluate the endpoint ratio; this avoids truncating its
    # asymptotic series at a small u.
    mask = s > S/2
    N = np.dot(w[mask], np.exp(u*s[mask]/S))
    M = np.dot((s*w)[mask], np.exp(u*s[mask]/S))
    ratio = S*N/M
    return u, B-u, B-B0, B-B1, ratio

if __name__ == '__main__':
    print('critical mean:', MU_C, 'target:', MU)
    print('S, u, B-u (limit -1), B-B0, B-B1, S*N_tail/M_tail')
    for S in (100, 1000, 10000, 100000, 1000000):
        print(S, *(f'{x:.9f}' for x in diagnose(S)))
    # Algebraic coefficients in the ratio F_{5/2}/F_{3/2}.
    # First orders: 1 + 1/u + (7/2)/u^2.
    for u in (1000, 10000, 100000):
        rr = series(2.5,u,5)/series(1.5,u,5)
        assert abs((rr-1-1/u)*u*u-3.5) < 0.1
    print('ratio expansion assertions passed')
