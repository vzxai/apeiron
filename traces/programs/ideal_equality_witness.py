"""Exact finite checks of the ideal/pairing and invisible-operation theorems.
Python standard library; all matrices are binary row bitmasks.
"""
from itertools import product


def mul(a,b):
    out=[]
    for row in a:
        x=0
        while row:
            j=(row & -row).bit_length()-1
            x ^= b[j]
            row &= row-1
        out.append(x)
    return tuple(out)


def xor(a,b):
    return tuple(x^y for x,y in zip(a,b))


def zero(a):
    return not any(a)


def matrices(m,n):
    return list(product(range(1<<n),repeat=m))


def check(m,l,d):
    n=m+l-d
    # Realize the abstract pairing as actual coordinate row/column spaces.
    ci=list(range(d))+list(range(l,n))
    L=tuple(1<<j for j in range(l))
    O=tuple((1<<ci.index(j)) if j in ci else 0 for j in range(n))
    G=mul(L,O)
    Xs=matrices(m,l)
    ambient={x:mul(mul(O,x),L) for x in Xs}
    assert len(set(ambient.values()))==1<<(m*l)
    # Determine the invisible ideal and action kernel directly in ambient coordinates.
    invisible=[x for x in Xs if zero(mul(mul(L,ambient[x]),O))]
    actions={x:(mul(L,ambient[x]),mul(ambient[x],O)) for x in Xs}
    annih=[x for x in Xs if all(zero(a) for a in actions[x])]
    assert len(invisible)==1<<(m*l-d*d)
    k=(m-d)*(l-d)
    assert len(annih)==1<<k
    counts={}
    for pair in actions.values():
        counts[pair]=counts.get(pair,0)+1
    assert set(counts.values())=={1<<k}
    # All products agree with actual ambient multiplication.
    for x in Xs:
        xg=mul(x,G)
        for y in Xs:
            assert ambient[mul(xg,y)]==mul(ambient[x],ambient[y])
    # All products of invisible elements span the entire two-sided annihilator.
    products={mul(mul(x,G),y) for x in invisible for y in invisible}
    span={tuple(0 for _ in range(m))}
    for z in products:
        if z not in span:
            span |= {xor(z,w) for w in span}
    assert span==set(annih)
    for z in annih:
        for x in Xs:
            assert zero(mul(ambient[z],ambient[x]))
            assert zero(mul(ambient[x],ambient[z]))
    return len(Xs),len(Xs)**2,len(invisible)**2


def explicit_witness():
    J=(1,0,0)
    U=(2,0,0)
    V=(0,0,1)
    W=mul(V,U)
    assert W==(0,0,2)
    assert zero(mul(U,V))
    I={tuple(0 for _ in range(3))}
    for a in (J,U,V,W): I |= {xor(a,b) for b in I}
    assert len(I)==16
    assert W in I and not zero(W)
    assert all(zero(mul(W,a)) and zero(mul(a,W)) for a in I)
    # Scalar contexts of every element in the ideal see neither W nor zero.
    assert all(not (mul(mul(a,W),b)[0]&1) for a in I for b in I)


if __name__=='__main__':
    totals=[0,0,0]; cases=0
    for m in range(1,4):
        for l in range(1,4):
            for d in range(1,min(m,l)+1):
                result=check(m,l,d)
                totals=[a+b for a,b in zip(totals,result)]
                cases+=1
    explicit_witness()
    print('Canonical pairing dimensions checked:',cases)
    print('Operations enumerated:',totals[0])
    print('Ambient multiplication comparisons:',totals[1])
    print('Invisible-element products enumerated:',totals[2])
    print('All assertions passed.')
