"""Exact certificates for the two-comparison repair frontier.
Run with Python 3; no dependencies. Vectors are binary integers (XOR).
The finite distributions were discovered with an LP, but this verifier uses
only exhaustive orbit enumeration and exact rational arithmetic.
"""
from itertools import combinations, product
from fractions import Fraction
from collections import Counter

CERTIFICATES = [{'A': [[1, 2, 3], [2, 5, 7], [2, 13, 15], [5, 11, 14]],
  'lower': '1/3',
  's': 4,
  'size': 72,
  't': 2,
  'weights': [[[1, 8, 9], '1/3'], [[2, 4, 6], '1/3'], [[2, 12, 14], '1/3']]},
 {'A': [[1, 2, 3], [2, 9, 11], [5, 10, 15], [7, 10, 13]],
  'lower': '1/3',
  's': 4,
  'size': 9,
  't': 2,
  'weights': [[[2, 4, 6], '1/6'],
              [[4, 10, 14], '1/6'],
              [[5, 8, 13], '1/3'],
              [[6, 10, 12], '1/6'],
              [[7, 11, 12], '1/6']]},
 {'A': [[1, 2, 3], [1, 6, 7], [1, 10, 11], [3, 9, 10]],
  'lower': '1/3',
  's': 4,
  'size': 72,
  't': 2,
  'weights': [[[1, 4, 5], '1/6'],
              [[1, 12, 13], '1/6'],
              [[3, 8, 11], '1/6'],
              [[4, 10, 14], '1/6'],
              [[5, 8, 13], '1/6'],
              [[5, 9, 12], '1/6']]},
 {'A': [[1, 2, 3], [1, 6, 7], [2, 9, 11], [6, 11, 13]],
  'lower': '1/3',
  's': 4,
  'size': 36,
  't': 2,
  'weights': [[[1, 4, 5], '1/4'],
              [[1, 12, 13], '1/6'],
              [[2, 4, 6], '1/12'],
              [[2, 8, 10], '1/12'],
              [[2, 12, 14], '1/12'],
              [[3, 8, 11], '1/6'],
              [[6, 8, 14], '1/12'],
              [[6, 10, 12], '1/12']]},
 {'A': [[1, 2, 3], [5, 10, 15], [6, 9, 15], [7, 9, 14]],
  'lower': '1/3',
  's': 4,
  'size': 72,
  't': 2,
  'weights': [[[1, 12, 13], '1/6'],
              [[3, 4, 7], '1/6'],
              [[4, 11, 15], '1/6'],
              [[6, 8, 14], '1/3'],
              [[7, 11, 12], '1/6']]},
 {'A': [[1, 2, 3], [1, 6, 7], [2, 13, 15], [7, 9, 14]],
  'lower': '1/3',
  's': 4,
  'size': 72,
  't': 2,
  'weights': [[[2, 8, 10], '1/3'], [[4, 9, 13], '1/3'], [[7, 11, 12], '1/3']]},
 {'A': [[1, 2, 3], [1, 10, 11], [3, 5, 6], [5, 11, 14]],
  'lower': '1/3',
  's': 4,
  'size': 18,
  't': 2,
  'weights': [[[1, 4, 5], '1/12'],
              [[1, 8, 9], '1/12'],
              [[1, 12, 13], '1/12'],
              [[3, 4, 7], '1/4'],
              [[3, 8, 11], '1/6'],
              [[3, 12, 15], '1/6'],
              [[5, 8, 13], '1/12'],
              [[5, 9, 12], '1/12']]},
 {'A': [[1, 2, 3], [1, 6, 7], [1, 10, 11], [1, 14, 15]],
  'lower': '1/3',
  's': 4,
  'size': 3,
  't': 2,
  'weights': [[[1, 4, 5], '1/3'], [[1, 12, 13], '1/3'], [[6, 8, 14], '1/3']]},
 {'A': [[1, 2, 3], [1, 6, 7], [2, 9, 11], [3, 9, 10]],
  'lower': '1/3',
  's': 4,
  'size': 72,
  't': 2,
  'weights': [[[1, 8, 9], '1/3'], [[2, 4, 6], '1/3'], [[5, 9, 12], '1/3']]},
 {'A': [[1, 2, 3], [1, 6, 7], [6, 9, 15], [7, 10, 13]],
  'lower': '1/3',
  's': 4,
  'size': 24,
  't': 2,
  'weights': [[[1, 4, 5], '1/3'], [[2, 12, 14], '1/3'], [[7, 8, 15], '1/3']]},
 {'A': [[1, 2, 3], [1, 14, 15], [2, 13, 15], [3, 13, 14]],
  'lower': '1/4',
  's': 4,
  'size': 3,
  't': 2,
  'weights': [[[1, 4, 5], '1/16'],
              [[1, 8, 9], '1/16'],
              [[1, 12, 13], '1/16'],
              [[2, 4, 6], '1/16'],
              [[2, 8, 10], '1/16'],
              [[2, 12, 14], '1/16'],
              [[3, 8, 11], '1/8'],
              [[3, 12, 15], '1/8'],
              [[4, 9, 13], '1/16'],
              [[4, 10, 14], '1/16'],
              [[4, 11, 15], '1/8'],
              [[5, 8, 13], '1/16'],
              [[6, 8, 14], '1/16']]},
 {'A': [[1, 2, 3], [5, 10, 15], [6, 11, 13], [7, 9, 14]],
  'lower': '1/3',
  's': 4,
  'size': 2,
  't': 2,
  'weights': [[[4, 11, 15], '1/3'], [[5, 9, 12], '1/3'], [[6, 8, 14], '1/3']]},
 {'A': [[1, 2, 3], [1, 10, 11], [2, 5, 7], [3, 13, 14], [6, 9, 15]],
  'lower': '1/3',
  's': 5,
  'size': 30,
  't': 2,
  'weights': [[[2, 4, 6], '1/3'], [[2, 12, 14], '1/3'], [[7, 8, 15], '1/3']]},
 {'A': [[1, 2, 3], [1, 6, 7], [1, 14, 15], [2, 9, 11], [3, 5, 6]],
  'lower': '1/3',
  's': 5,
  'size': 180,
  't': 2,
  'weights': [[[4, 9, 13], '1/3'], [[6, 10, 12], '1/3'], [[7, 8, 15], '1/3']]},
 {'A': [[1, 2, 3], [1, 6, 7], [3, 5, 6], [3, 9, 10], [5, 10, 15]],
  'lower': '1/3',
  's': 5,
  'size': 90,
  't': 2,
  'weights': [[[2, 12, 14], '1/3'], [[3, 8, 11], '1/3'], [[4, 9, 13], '1/3']]},
 {'A': [[1, 2, 3], [2, 13, 15], [3, 5, 6], [3, 13, 14], [6, 9, 15]],
  'lower': '1/3',
  's': 5,
  'size': 180,
  't': 2,
  'weights': [[[1, 12, 13], '1/3'],
              [[2, 8, 10], '1/6'],
              [[3, 4, 7], '1/6'],
              [[3, 8, 11], '1/6'],
              [[4, 11, 15], '1/6']]},
 {'A': [[1, 2, 3], [1, 10, 11], [1, 14, 15], [2, 13, 15], [5, 10, 15]],
  'lower': '1/3',
  's': 5,
  'size': 45,
  't': 2,
  'weights': [[[1, 4, 5], '1/12'],
              [[1, 8, 9], '1/12'],
              [[1, 12, 13], '1/12'],
              [[3, 12, 15], '1/12'],
              [[4, 10, 14], '1/6'],
              [[4, 11, 15], '1/12'],
              [[5, 8, 13], '1/4'],
              [[6, 10, 12], '1/6']]},
 {'A': [[1, 2, 3], [1, 6, 7], [2, 5, 7], [2, 9, 11], [7, 10, 13]],
  'lower': '1/3',
  's': 5,
  'size': 90,
  't': 2,
  'weights': [[[1, 4, 5], '1/3'],
              [[2, 12, 14], '1/6'],
              [[6, 8, 14], '1/6'],
              [[7, 8, 15], '1/6'],
              [[7, 11, 12], '1/6']]},
 {'A': [[1, 2, 3], [1, 6, 7], [2, 9, 11], [5, 10, 15], [5, 11, 14]],
  'lower': '1/3',
  's': 5,
  'size': 90,
  't': 2,
  'weights': [[[1, 4, 5], '1/3'], [[1, 12, 13], '1/3'], [[2, 8, 10], '1/3']]},
 {'A': [[1, 2, 3], [1, 14, 15], [2, 13, 15], [3, 5, 6], [3, 9, 10]],
  'lower': '1/3',
  's': 5,
  'size': 45,
  't': 2,
  'weights': [[[3, 8, 11], '1/3'], [[3, 12, 15], '1/3'], [[4, 10, 14], '1/3']]},
 {'A': [[1, 2, 3], [1, 14, 15], [2, 5, 7], [3, 5, 6], [7, 10, 13]],
  'lower': '1/3',
  's': 5,
  'size': 90,
  't': 2,
  'weights': [[[1, 4, 5], '1/3'], [[2, 12, 14], '1/3'], [[7, 8, 15], '1/3']]},
 {'A': [[1, 2, 3], [2, 13, 15], [3, 13, 14], [6, 11, 13], [7, 10, 13]],
  'lower': '1/3',
  's': 5,
  'size': 45,
  't': 2,
  'weights': [[[1, 12, 13], '1/3'], [[4, 9, 13], '1/3'], [[6, 8, 14], '1/3']]},
 {'A': [[1, 2, 3], [3, 5, 6], [3, 13, 14], [5, 11, 14], [6, 11, 13]],
  'lower': '1/3',
  's': 5,
  'size': 45,
  't': 2,
  'weights': [[[2, 8, 10], '1/3'], [[3, 4, 7], '1/3'], [[3, 12, 15], '1/3']]},
 {'A': [[1, 2, 3], [2, 9, 11], [3, 13, 14], [5, 10, 15], [6, 11, 13]],
  'lower': '1/3',
  's': 5,
  'size': 45,
  't': 2,
  'weights': [[[1, 12, 13], '1/3'], [[4, 11, 15], '1/3'], [[6, 8, 14], '1/3']]},
 {'A': [[1, 2, 3], [1, 6, 7], [3, 9, 10], [5, 10, 15], [6, 9, 15]],
  'lower': '1/3',
  's': 5,
  'size': 90,
  't': 2,
  'weights': [[[2, 12, 14], '1/3'], [[4, 11, 15], '1/3'], [[5, 8, 13], '1/3']]},
 {'A': [[1, 2, 3], [1, 14, 15], [5, 11, 14], [6, 9, 15], [6, 11, 13]],
  'lower': '1/3',
  's': 5,
  'size': 90,
  't': 2,
  'weights': [[[4, 11, 15], '1/3'], [[5, 9, 12], '1/3'], [[6, 8, 14], '1/3']]},
 {'A': [[1, 2, 3], [2, 13, 15], [3, 5, 6], [3, 9, 10], [7, 10, 13]],
  'lower': '1/3',
  's': 5,
  'size': 90,
  't': 2,
  'weights': [[[2, 12, 14], '1/3'], [[3, 4, 7], '1/3'], [[5, 8, 13], '1/3']]},
 {'A': [[1, 2, 3], [1, 10, 11], [2, 5, 7], [3, 13, 14], [7, 10, 13]],
  'lower': '1/3',
  's': 5,
  'size': 30,
  't': 2,
  'weights': [[[1, 4, 5], '1/3'], [[2, 12, 14], '1/3'], [[3, 8, 11], '1/3']]},
 {'A': [[1, 2, 3], [2, 5, 7], [2, 13, 15], [5, 11, 14], [6, 9, 15]],
  'lower': '1/3',
  's': 5,
  'size': 90,
  't': 2,
  'weights': [[[3, 8, 11], '1/3'], [[4, 9, 13], '1/3'], [[6, 10, 12], '1/3']]},
 {'A': [[1, 2, 3], [5, 10, 15], [5, 26, 31]],
  'lower': '5/7',
  's': 3,
  'size': 756,
  't': 3,
  'weights': [[[1, 4, 5], '1/10'],
              [[1, 12, 13], '1/70'],
              [[1, 28, 29], '1/70'],
              [[2, 16, 18], '1/35'],
              [[3, 16, 19], '1/70'],
              [[3, 20, 23], '1/70'],
              [[4, 17, 21], '3/70'],
              [[5, 8, 13], '9/70'],
              [[5, 9, 12], '9/70'],
              [[5, 16, 21], '1/10'],
              [[5, 17, 20], '1/10'],
              [[5, 24, 29], '9/70'],
              [[5, 25, 28], '9/70'],
              [[7, 19, 20], '1/35'],
              [[8, 19, 27], '1/70'],
              [[11, 19, 24], '1/70']]},
 {'A': [[1, 2, 3], [13, 22, 27], [14, 21, 27]],
  'lower': '5/7',
  's': 3,
  'size': 189,
  't': 3,
  'weights': [[[3, 24, 27], '1/7'],
              [[4, 27, 31], '1/7'],
              [[5, 17, 20], '1/7'],
              [[7, 27, 28], '1/7'],
              [[8, 19, 27], '1/7'],
              [[11, 16, 27], '1/7'],
              [[12, 23, 27], '1/7']]},
 {'A': [[1, 2, 3], [6, 25, 31], [7, 26, 29]],
  'lower': '5/7',
  's': 3,
  'size': 42,
  't': 3,
  'weights': [[[1, 4, 5], '1/7'],
              [[2, 16, 18], '1/7'],
              [[7, 11, 12], '2/21'],
              [[7, 19, 20], '1/21'],
              [[8, 21, 29], '2/21'],
              [[8, 22, 30], '1/21'],
              [[10, 20, 30], '1/21'],
              [[11, 19, 24], '1/21'],
              [[12, 17, 29], '1/21'],
              [[13, 17, 28], '2/21'],
              [[13, 20, 25], '1/21'],
              [[15, 19, 28], '1/21'],
              [[15, 23, 24], '2/21']]},
 {'A': [[1, 2, 3], [2, 17, 19], [3, 9, 10]],
  'lower': '3/7',
  's': 3,
  'size': 378,
  't': 3,
  'weights': [[[2, 4, 6], '1/14'],
              [[2, 8, 10], '1/14'],
              [[2, 12, 14], '1/14'],
              [[2, 16, 18], '1/14'],
              [[2, 20, 22], '1/14'],
              [[2, 24, 26], '1/14'],
              [[2, 28, 30], '1/14'],
              [[3, 4, 7], '1/14'],
              [[3, 8, 11], '1/14'],
              [[3, 12, 15], '1/14'],
              [[3, 16, 19], '1/14'],
              [[3, 20, 23], '1/14'],
              [[3, 24, 27], '1/14'],
              [[3, 28, 31], '1/14']]},
 {'A': [[1, 2, 3], [5, 18, 23], [7, 10, 13]],
  'lower': '5/7',
  's': 3,
  'size': 504,
  't': 3,
  'weights': [[[1, 4, 5], '1/14'],
              [[1, 24, 25], '1/14'],
              [[4, 25, 29], '1/14'],
              [[5, 9, 12], '1/14'],
              [[6, 8, 14], '1/14'],
              [[6, 18, 20], '1/14'],
              [[7, 11, 12], '1/14'],
              [[7, 16, 23], '1/14'],
              [[8, 18, 26], '1/14'],
              [[9, 20, 29], '1/14'],
              [[11, 16, 27], '1/14'],
              [[13, 17, 28], '1/7'],
              [[14, 22, 24], '1/14']]},
 {'A': [[1, 2, 3], [3, 9, 10], [3, 29, 30]],
  'lower': '5/7',
  's': 3,
  'size': 63,
  't': 3,
  'weights': [[[1, 4, 5], '1/7'],
              [[3, 8, 11], '1/7'],
              [[3, 12, 15], '1/7'],
              [[3, 16, 19], '1/7'],
              [[3, 20, 23], '1/7'],
              [[3, 24, 27], '1/7'],
              [[3, 28, 31], '1/7']]},
 {'A': [[1, 2, 3], [2, 5, 7], [3, 5, 6]],
  'lower': '2/7',
  's': 3,
  'size': 21,
  't': 3,
  'weights': [[[1, 8, 9], '1/21'],
              [[2, 8, 10], '1/21'],
              [[2, 12, 14], '1/21'],
              [[2, 16, 18], '1/21'],
              [[2, 20, 22], '1/21'],
              [[2, 24, 26], '1/21'],
              [[2, 28, 30], '1/21'],
              [[3, 4, 7], '1/21'],
              [[3, 8, 11], '1/21'],
              [[3, 12, 15], '1/21'],
              [[3, 16, 19], '1/21'],
              [[3, 20, 23], '1/21'],
              [[3, 24, 27], '1/21'],
              [[3, 28, 31], '1/21'],
              [[5, 8, 13], '1/21'],
              [[5, 9, 12], '1/21'],
              [[5, 16, 21], '1/21'],
              [[5, 17, 20], '1/21'],
              [[5, 24, 29], '1/21'],
              [[5, 25, 28], '1/21'],
              [[6, 18, 20], '1/21']]}]

def spaces(t):
    n=2**(t+2)
    B=set(range(4,n,4))
    all_spaces=sorted({tuple(sorted((a,b,a^b))) for a,b in combinations(range(1,n),2)})
    return n, [w for w in all_spaces if not B.intersection(w)], [w for w in all_spaces if B.intersection(w)]

def linear(d):
    for cols in product(range(1,2**d),repeat=d):
        a=[0]
        for v in cols: a += [x^v for x in a]
        if len(set(a))==2**d: yield a

def symmetry(t,good):
    index={w:i for i,w in enumerate(good)}
    def code(w):return tuple(next(v>>2 for v in w if v%4==u) for u in (1,2))
    def idx(a,b):return index[tuple(sorted((1+4*a,2+4*b,3+4*(a^b))))]
    codes=[code(w) for w in good]
    translations=[[idx(a^u,b^v) for a,b in codes] for u,v in codes]
    perms=[]
    for p,q in product(linear(2),linear(t)):
        perm=[]
        for a,b in codes:
            f=(0,a,b,a^b)
            perm.append(idx(q[f[p[1]]],q[f[p[2]]]))
        perms.append(perm)
    return index,translations,perms

def orbit(a,translations,perms):
    result=set()
    for j in a:
        b=[translations[j][i] for i in a]
        for p in perms:result.add(tuple(sorted(p[i] for i in b)))
    return result

def exact_lower(n,A,weights):
    def branch(a,d):
        if not a:return 0
        return min(sum(wt for w,wt in d.items() if (v in w) in {v in z for z in a}) for v in range(1,n))
    return min(sum(branch([z for z in A if (u in z)==ans],{w:wt for w,wt in weights.items() if (u in w)==ans}) for ans in (False,True)) for u in range(1,n))

def special(A):
    # Common-image rank-one class: all pairwise map differences land in one line.
    def code(w):return tuple(next(v>>2 for v in w if v%4==u) for u in (1,2))
    a,b=code(A[0]); return len({0}|{x^a for x,y in map(code,A)}|{y^b for x,y in map(code,A)})==2

def main():
    for t,s in [(2,4),(2,5),(3,3)]:
        n,good,bad=spaces(t); index,translations,perms=symmetry(t,good)
        zero=index[(1,2,3)]
        unseen={(zero,)+a for a in combinations([i for i in range(len(good)) if i!=zero],s-1)}
        count=Counter()
        for rec in CERTIFICATES:
            if (rec['t'],rec['s'])!=(t,s):continue
            A=[tuple(w) for w in rec['A']]
            a=tuple(index[w] for w in A); assert a in unseen
            orb=orbit(a,translations,perms); assert len(orb)==rec['size']
            assert orb<=unseen; unseen-=orb
            weights={tuple(w):Fraction(v) for w,v in rec['weights']}
            assert set(weights)<=set(bad) and sum(weights.values())==1 and min(weights.values())>0
            lower=Fraction(rec['lower']); assert exact_lower(n,A,weights)==lower
            if t==3: assert special(A) == (lower==Fraction(2,7))
            if t==2 and s==4: assert special(A) == (lower==Fraction(1,4))
            count[lower]+=1
        assert not unseen
        print(f't={t}, size={s}: verified {sum(count.values())} orbits; lower bounds {dict(count)}')
    # Check the original pair lower-bound distributions as well.
    n,g,bad=spaces(2)
    for A,rows in [([(1,2,3),(2,5,7)],[(2,4,6,1),(1,8,9,2),(2,8,10,1),(3,8,11,2),(5,9,12,2),(7,11,12,2),(4,9,13,1),(2,12,14,1)]), ([(1,2,3),(5,10,15)],[(2,4,6,1),(3,4,7,1),(1,8,9,1),(5,9,12,1),(4,10,14,1),(7,8,15,1)])]:
        total=sum(row[-1] for row in rows); weights={tuple(row[:3]):Fraction(row[3],total) for row in rows}
        assert set(weights)<=set(bad) and exact_lower(n,A,weights)==Fraction(1,6)
    print('Both inherited pair distributions verified.')
    # Independently execute the improved four-candidate upper bound.
    for t in range(2,6):
        n,g,bad=spaces(t); N=2**t-1; B=list(range(4,n,4)); b=4
        A=[w for w in g if special([(1,2,3),w]) or w==(1,2,3)]
        # Restrict specifically to the line <4> (the other special pairs may use other lines).
        A=[w for w in A if all(v in (1,2,3,5,6,7) for v in w)]
        assert len(A)==4
        def lift_strategy(W,alpha):
            ans=Fraction(0)
            for u in (1,2,3):
                for v in (u,u^b):
                    if v not in W: ans+=Fraction(int((v^b) in W),6)
                    else:
                        ans+=(alpha*int(b not in W)+(1-alpha)*Fraction(sum(d not in W for d in B if d!=b),N-1))/6
            return ans
        def accept(W):
            if t==2:return Fraction(3,4)*lift_strategy(W,Fraction(1))+Fraction(1,4)*int(all(d not in W for d in B if d!=b))
            return lift_strategy(W,Fraction(1,2*N-1))
        assert all(accept(w)==1 for w in A)
        target=Fraction(1,4) if t==2 else Fraction(2*N-2,3*(2*N-1))
        assert max(map(accept,bad))==target
        print(f't={t}: upper bound verified over {len(bad)} incompatible spaces, error {target}')
    print('All exact checks passed.')

if __name__=='__main__':main()
