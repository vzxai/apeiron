"""Finite prime-event word diagnostics; no asymptotic claims.
Uses standard library only. All event counts are exact; normalized values float.
"""
from collections import Counter
from itertools import product
from math import isqrt, log


def sieve(n):
    a = bytearray(b'\x01')*(n+1)
    a[:2] = b'\x00\x00'
    for p in range(2,isqrt(n)+1):
        if a[p]:
            a[p*p:n+1:p] = b'\x00'*((n-p*p)//p+1)
    return a


def events(a, lo, hi, layers):
    return sorted((j*p,j) for j in layers for p in range((lo+j-1)//j,hi//j+1) if a[p])


def word_tv(labels, layers, m):
    c=Counter(zip(*(labels[i:] for i in range(m))))
    n=len(labels)-m+1
    rate=sum(1/j for j in layers)
    probs={j:1/j/rate for j in layers}
    def expected(w):
        result=1.
        for j in w: result*=probs[j]
        return result
    assert sum(c.values())==n
    return .5*sum(abs(c[w]/n-expected(w)) for w in product(layers,repeat=m))


def occupancy(labels):
    c=Counter(); d=None
    for j in labels:
        if j==1:
            if d is not None: c[d]+=1
            d=0
        elif d is not None: d+=1
    return c


def main():
    qs=[10**k for k in range(3,8)]
    a=sieve(22*qs[-1]//10)
    print('Q, events(1,2), mixed gaps, density, TV2, TV4, TV4(1,2,3,4)')
    for q in qs:
        es=events(a,2*q,22*q//10,(1,2))
        assert len({x for x,j in es})==len(es)
        labels=[j for x,j in es]
        c=occupancy(labels); mixed=sum(v for d,v in c.items() if d>0)
        ls=[j for x,j in events(a,2*q,22*q//10,(1,2,3,4))]
        print(q,len(es),mixed, f'{mixed*log(q)/q:.7f}',f'{word_tv(labels,(1,2),2):.7f}',f'{word_tv(labels,(1,2),4):.7f}',f'{word_tv(ls,(1,2,3,4),4):.7f}')
        if q==qs[-1]:
            n=sum(c.values())
            print('occupancy distribution',[(d,c[d],round(c[d]/n,6),round(2/3*(1/3)**d,6)) for d in range(7)])
    print('conditional mixed gap density',1/15)

if __name__=='__main__': main()
