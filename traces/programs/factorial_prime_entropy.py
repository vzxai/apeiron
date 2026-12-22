#!/usr/bin/env python3
"""Finite factorial prime-sum diagnostic (not an automorphism inventory simulation).

L = ln(component size). Entropies are in natural logarithmic units.
The rho values below are approximate critical parameters.
"""
import math

def primes_up_to(n):
    sieve = bytearray(b"\x01") * (n + 1)
    sieve[:2] = b"\x00\x00"
    for p in range(2, math.isqrt(n) + 1):
        if sieve[p]:
            sieve[p*p::p] = b"\x00" * ((n - p*p)//p + 1)
    return [p for p in range(2, n + 1) if sieve[p]]

def factorial_prime_sum(L, kappa, primes):
    return 0.5 * math.fsum(
        max(0.0, L - kappa*p - math.lgamma(p+1))
        for p in primes
    )

def main():
    logs = [1e3, 1e4, 1e5, 1e6, 1e7]
    k1, k2 = [-math.log(r) for r in (0.100452923, 0.065593)]
    # The support endpoint solves ln(p!) + kappa*p <= L.
    # Check that our sieve extends beyond this endpoint for both inventories.
    limit = 2_000_000
    assert math.lgamma(limit+1) + min(k1,k2)*limit > max(logs)
    primes = primes_up_to(limit)
    print("L, F1/T, corrected coefficient, normalized inventory difference")
    for L in logs:
        ell = math.log(L)
        T = (L/ell)**2
        F1, F2 = [factorial_prime_sum(L,k,primes) for k in (k1,k2)]
        corrected = 4*ell*(F1/T-0.25)-2*math.log(ell)
        difference = 4*ell*(F1-F2)/((k2-k1)*T)
        assert F1 > F2
        print(f"{L:.0f}, {F1/T:.6f}, {corrected:.6f}, {difference:.6f}")
    print("Limiting values: 0.25,", 3-k1, ", 1.0")

if __name__ == "__main__":
    main()
