"""Finite checks of the commutation-layer / forest encoding bound.
No dependencies beyond Python standard library. The asymptotic theorem is proved
analytically; these checks verify normal forms, actual products, and decoding.
"""
from itertools import product
from random import Random
from math import comb


def alphabet(n):
    return [(i,j,a) for i in range(n) for j in range(n) for a in (2,4,6)]


def tables(n):
    letters=alphabet(n)
    deps=[]
    for i,j,a in letters:
        deps.append(tuple(k for k,(u,v,b) in enumerate(letters)
                          if j==u or v==i or (i,j)==(u,v)))
    return letters,deps


def normal(word,deps):
    last=[0]*len(deps)
    layers=[]
    for a in word:
        h=1+max(last[b] for b in deps[a])
        last[a]=h
        if h>len(layers): layers.append([])
        layers[h-1].append(a)
    return tuple(tuple(sorted(layer)) for layer in layers)


def value(word,n,letters):
    v=[[int(i==j) for j in range(n)] for i in range(n)]
    for a in word:
        i,j,c=letters[a]
        for row in v:
            row[j]=(row[j]+c*row[i])%8
    return tuple(tuple(row) for row in v)


def encode(layers,deps):
    # Parent chosen as least dependent label in preceding layer.
    children={(h,a):[] for h,layer in enumerate(layers) for a in layer}
    for h in range(1,len(layers)):
        for a in layers[h]:
            parent=min(b for b in layers[h-1] if a in deps[b])
            children[h-1,parent].append(a)
    def tree(h,a):
        return tuple((deps[a].index(b),tree(h+1,b))
                     for b in children[h,a])
    return tuple((a,tree(0,a)) for a in (layers[0] if layers else ()))


def decode(forest,deps):
    layers=[]
    def walk(h,a,children):
        if len(layers)==h: layers.append([])
        layers[h].append(a)
        for idx,sub in children: walk(h+1,deps[a][idx],sub)
    for a,children in forest: walk(0,a,children)
    return tuple(tuple(sorted(layer)) for layer in layers)


def flatten(layers):
    return tuple(a for layer in layers for a in layer)


def exhaustive(n,maxlen):
    letters,deps=tables(n)
    m=len(letters); delta=max(map(len,deps))
    total=0; previous=[]
    print('N, length, raw words, layer forms, distinct products')
    for L in range(maxlen+1):
        forms=set(); vals=set()
        for word in product(range(m),repeat=L):
            layers=normal(word,deps)
            forms.add(layers)
            expected=value(word,n,letters)
            assert expected==value(flatten(layers),n,letters)
            vals.add(expected)
            total+=1
        for layers in forms:
            assert decode(encode(layers,deps),deps)==layers
            for layer in layers:
                assert all(b not in deps[a] for i,a in enumerate(layer) for b in layer[i+1:])
        bound=4**L*sum(comb(m,k)*delta**(L-k) for k in range(min(m,L)+1))
        assert len(forms)<=bound
        print(n,L,m**L,len(forms),len(vals))
        previous.append((len(forms),len(vals)))
    return total


def random_checks():
    rng=Random(61023); checks=swaps=0
    for n in (3,5,8,16):
        letters,deps=tables(n)
        for _ in range(100):
            word=[rng.randrange(len(letters)) for _ in range(rng.randrange(1,101))]
            layers=normal(word,deps)
            assert decode(encode(layers,deps),deps)==layers
            assert value(word,n,letters)==value(flatten(layers),n,letters)
            for j in range(len(word)-1):
                if word[j+1] not in deps[word[j]]:
                    word[j],word[j+1]=word[j+1],word[j]
                    assert normal(word,deps)==layers
                    swaps+=1
            checks+=1
    return checks,swaps

if __name__=='__main__':
    total=exhaustive(1,5)+exhaustive(2,4)+exhaustive(3,3)
    checks,swaps=random_checks()
    print('Exhaustive word checks:',total)
    print('Random word/forest checks:',checks)
    print('Independent adjacent-swap checks:',swaps)
    print('All assertions passed.')
