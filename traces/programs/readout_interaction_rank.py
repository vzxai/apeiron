from itertools import product, combinations
from fractions import Fraction
from math import prod, log
import random

D=3
COST=(15,10,6)
LIMIT=84

def subsets(d):
    return [tuple(i for i in range(d) if mask>>i&1) for mask in range(1<<d)]

# Two generating events; a readout subset is placed between them.
checks=0
counts={}
for s in subsets(D):
    direct=[set() for _ in range(LIMIT+1)]
    predicted=[0]*(LIMIT+1)
    for N in product(*(range(LIMIT//c+1) for c in COST)):
        grade=sum(a*c for a,c in zip(N,COST))
        if grade>LIMIT: continue
        predicted[grade]+=prod(N[i]+1 for i in s)*(1+sum(N[i] for i in range(D) if i not in s))
        for a in product(*(range(n+1) for n in N)):
            direct[grade].add((N,sum(a),tuple(a[i] for i in s)))
    assert [len(x) for x in direct]==predicted
    checks+=LIMIT+1
    counts[s]=sum(predicted)
print('coefficient comparisons',checks,'record counts',counts)

# Exact rational partition functions and the fifth-order interaction.
for t in [Fraction(1,2),Fraction(4,5),Fraction(9,10),Fraction(19,20),Fraction(99,100)]:
    q=[t**c for c in COST]
    m=[x/(1-x) for x in q]
    Z={s:prod(1/(1-x) for x in q)*prod(1+m[i] for i in s)*(1+sum(m[i] for i in range(D) if i not in s)) for s in subsets(D)}
    ratio=prod(Z[s]**((-1)**(D-len(s))) for s in Z)
    assert 0<ratio<1
    print('t',str(t),'exp(kappa5)',float(ratio),'kappa5',log(float(ratio)))

# Rank bound: choose independent rows after nonnegative observation differences.
def rank(A):
    A=[list(map(Fraction,r)) for r in A]
    if not A:return 0
    rr=0
    for c in range(len(A[0])):
        p=next((i for i in range(rr,len(A)) if A[i][c]),None)
        if p is None:continue
        A[rr],A[p]=A[p],A[rr]
        v=A[rr][c]; A[rr]=[x/v for x in A[rr]]
        for i in range(rr+1,len(A)):
            v=A[i][c]
            if v:A[i]=[a-v*b for a,b in zip(A[i],A[rr])]
        rr+=1
        if rr==len(A):break
    return rr

def matrix(word,d):
    cols=[(t,i) for t,(eligible,obs) in enumerate(word) for i in eligible]
    rows=[]; prev={}
    for t,(eligible,obs) in enumerate(word):
        if obs is None:continue
        last=prev.get(obs,-1)
        rows.append([int(last<s<=t and i in obs) for s,i in cols]);prev[obs]=t
    rows.extend([[int(i==j) for t,i in cols] for j in range(d)])
    return rows,cols

def streaming_rank(word,d):
    # Ambiguity basis, with row-vector representation of state directions.
    B=[]; r=0
    for eligible,obs in word:
        for i in eligible:
            e=[Fraction(int(j==i)) for j in range(d)]
            if rank(B+[e])>len(B):B.append(e)
        if obs is not None:
            vals=[sum(b[i] for i in obs) for b in B]
            p=next((i for i,v in enumerate(vals) if v),None)
            if p is not None:
                r+=1
                b=B[p];vp=vals[p]
                B=[[x-vals[i]/vp*y for x,y in zip(row,b)] for i,row in enumerate(B) if i!=p]
    return r+len(B)

rng=random.Random(20261219)
for n in range(500):
    d=rng.randint(1,5)
    ss=subsets(d)
    word=[(rng.choice(ss),rng.choice(ss+[None])) for _ in range(rng.randint(0,15))]
    A,cols=matrix(word,d)
    assert rank(A)==streaming_rank(word,d)
    assert all(sum(row[c] for row in A)<=2**d for c in range(len(cols)))
print('rank checks',500)
