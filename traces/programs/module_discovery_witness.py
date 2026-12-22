"""Finite checks for cyclic-generator discovery from orbit dimensions.
Python 3, standard library only. Coordinates are binary integers.
"""
from itertools import product, combinations
from math import prod
import random

def rank(rows):
    basis = {}
    for x in rows:
        while x:
            j = x.bit_length()-1
            if j in basis: x ^= basis[j]
            else:
                basis[j] = x
                break
    return len(basis)

def act(x, rows):
    y = 0
    for i, row in enumerate(rows):
        if x >> i & 1: y ^= row
    return y

def matrices(n):
    for rows in product(range(1, 1<<n), repeat=n):
        if rank(rows)==n: yield rows

def recover(n, oracle):
    weights = [oracle(1<<i) for i in range(n)]
    gram = [0]*n
    for i in range(n):
        gram[i] |= (weights[i]&1)<<i
        for j in range(i):
            c = ((weights[i]+weights[j]-oracle((1<<i)^(1<<j)))//2)&1
            gram[i] |= c<<j
            gram[j] |= c<<i
    target = sum((w&1)<<i for i,w in enumerate(weights))
    # Solve x G = target with a binary elimination carrying witnesses.
    basis = {}
    for i, z in enumerate(gram):
        x=1<<i
        while z:
            j=z.bit_length()-1
            if j in basis:
                b,w=basis[j]; z^=b; x^=w
            else:
                basis[j]=(z,x); break
        assert z
    x=0
    while target:
        b,w=basis[target.bit_length()-1]; target^=b; x^=w
    return x

def main():
    rng=random.Random(20261219)
    total=0
    for n in range(1,10):
        if n<=4: data=matrices(n)
        else:
            def sampled():
                for _ in range(100):
                    while True:
                        rows=tuple(rng.randrange(1,1<<n) for _ in range(n))
                        if rank(rows)==n: yield rows; break
            data=sampled()
        cases=0
        for rows in data:
            calls=0
            def oracle(x):
                nonlocal calls
                return act(x,rows).bit_count()
            def counted(x):
                nonlocal calls
                calls+=1
                return oracle(x)
            x=recover(n,counted)
            assert act(x,rows)==(1<<n)-1
            assert calls==n*(n+1)//2
            cases+=1
        total+=cases
        print('dimension',n,'bases',cases,'queries per basis',n*(n+1)//2)
    print('total bases',total)
    # Diagonal module: the exact probability of generation by t uniform vectors.
    tests=0
    for n in range(1,5):
        for t in range(1,4):
            good=sum(1 for xs in product(range(1<<n),repeat=t) if __import__('functools').reduce(int.__or__,xs,0)==(1<<n)-1)
            assert good==(2**t-1)**n
            tests+=1
    # Full matrix simple modules: t generators iff their stacked rows span multiplicity k.
    # Count full column rank and compare the product formula, in small cases.
    for n in range(1,4):
        for k in range(1,4):
            for t in range(1,3):
                if n*t*k>15: continue
                good=sum(rank(rows)==k for rows in product(range(1<<k),repeat=n*t))
                expected=prod((1<<(n*t))-(1<<j) for j in range(k)) if n*t>=k else 0
                assert good==expected
                tests+=1
    print('generation-count checks',tests)
    # For every proper trial span in dimension <=4, find an independent hidden
    # diagonal basis with a coordinate functional vanishing on all trial rows.
    checks=0
    for n in range(1,5):
        for t in range(n):
            for xs in combinations(range(1,1<<n),t):
                if rank(xs)!=t: continue
                f=next(v for v in range(1,1<<n) if all((v&x).bit_count()%2==0 for x in xs))
                cols=[f]
                for v in range(1,1<<n):
                    if rank(cols+[v])>len(cols): cols.append(v)
                assert len(cols)==n
                assert all(not ((f&x).bit_count()%2) for x in xs)
                checks+=1
    print('blind-selection counterexamples',checks)

if __name__=='__main__': main()
