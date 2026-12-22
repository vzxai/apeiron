"""Finite checks for the advice/preparation construction. Standard library only."""
from itertools import product
from math import comb
from random import Random
from collections import Counter

rng=Random(731904)

def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]

def mul(A,B,p):
    return [[sum(x*y for x,y in zip(row,col))%p for col in zip(*B)] for row in A]

def rank(A,p):
    A=[r[:] for r in A]; j=0
    for c in range(len(A[0])):
        k=next((k for k in range(j,len(A)) if A[k][c]),None)
        if k is None: continue
        A[k],A[j]=A[j],A[k]; z=pow(A[j][c],-1,p)
        A[j]=[x*z%p for x in A[j]]
        for k in range(j+1,len(A)):
            z=A[k][c]; A[k]=[(x-z*y)%p for x,y in zip(A[k],A[j])]
        j+=1
        if j==len(A): break
    return j

def prepare(B,p):
    s,t=len(B),len(B[0]); M=[r[:] for r in B]; C=eye(t); G=eye(t); ops=0
    def add(i,j,a): # coefficient column j += a column i; inverse on witness row i
        nonlocal ops
        if not a%p: return
        for T in (M,C):
            for row in T: row[j]=(row[j]+a*row[i])%p
        G[i]=[(x-a*y)%p for x,y in zip(G[i],G[j])]; ops+=1
    piv=[]
    for j in range(t):
        test=piv+[j]
        if rank([[row[k] for k in test] for row in B],p)>len(piv): piv.append(j)
        if len(piv)==s: break
    assert len(piv)==s
    reps={}
    for j in range(t):
        if j in piv: continue
        v=tuple(row[j] for row in M)
        if not any(v): continue
        if v in reps: add(reps[v],j,-1)
        else: reps[v]=j
    # Gauss-Jordan without physical swaps: choose a nonzero unused pivot in each row.
    remaining=piv[:]; ordered=[]
    for r in range(s):
        i=next(j for j in remaining if M[r][j]); remaining.remove(i); ordered.append(i)
        for j in piv:
            if j!=i and M[r][j]: add(i,j,-M[r][j]*pow(M[r][i],-1,p))
    for j in reps.values():
        for r,i in enumerate(ordered):
            if M[r][j]: add(i,j,-M[r][j]*pow(M[r][i],-1,p))
    assert all(sum(x!=0 for x in row)==1 for row in M)
    assert mul(B,C,p)==M and mul(M,G,p)==B and mul(C,G,p)==eye(t)
    nnz=sum(x!=0 for row in C for x in row)
    assert nnz<=2*t+s*s+s*min(t-s,p**s-1)
    assert ops<=t+s*(s-1)+s*(p**s-1)
    return M,C,G,ops,nnz

configs=ops_total=error_checks=0
for p in (2,3,5,7):
    for t in (4,8,16,32,64):
        for s in range(1,min(t,5)+1):
            for _ in range(3):
                while True:
                    B=[[rng.randrange(p) for _ in range(t)] for _ in range(s)]
                    if rank(B,p)==s: break
                M,C,G,ops,nnz=prepare(B,p)
                configs+=1; ops_total+=ops
                # Exact expected transformed support for uniformly placed one-coordinate error.
                assert sum(sum(x!=0 for x in row) for row in C)==nnz
                for _ in range(3):
                    E=[[0]*t for _ in range(s)]
                    for row in E:
                        for i in rng.sample(range(t),max(1,t//4)): row[i]=rng.randrange(1,p)
                    X=[[(x+y)%p for x,y in zip(a,b)] for a,b in zip(B,E)]
                    R=mul(X,C,p); assert mul(R,G,p)==X
                    # Concentrate actual direction by changing a single witness, and restore.
                    for x,row in zip(X,R):
                        if not any(row): continue
                        i=next(j for j,a in enumerate(row) if a); H=[z[:] for z in G]
                        for j,a in enumerate(row):
                            if j!=i and a:
                                lam=a*pow(row[i],-1,p)%p
                                H[i]=[(v+lam*w)%p for v,w in zip(H[i],H[j])]
                        assert [row[i]*v%p for v in H[i]]==x
                        for j,a in enumerate(row):
                            if j!=i and a:
                                lam=a*pow(row[i],-1,p)%p
                                H[i]=[(v-lam*w)%p for v,w in zip(H[i],H[j])]
                        assert H==G; error_checks+=1
# Verify uniformity of the accepted center/error pair for the first-hit rule
# by exhaustive enumeration of two-center codebooks on a small vector space.
quant_checks=0
for p,t,u in ((2,3,1),(3,2,1)):
    V=list(product(range(p),repeat=t)); ball=[e for e in V if sum(bool(x) for x in e)<=u]
    counts=Counter()
    for x in V:
        for book in product(V,repeat=2):
            for c in book:
                e=tuple((a-b)%p for a,b in zip(x,c))
                if e in ball:
                    counts[c,e]+=1; break
            quant_checks+=1
    assert len(counts)==len(V)*len(ball) and len(set(counts.values()))==1
# Check the support generating polynomial against explicit projective directions.
poly_checks=0
for p,t in ((2,3),(2,5),(3,3),(5,3)):
    counts=Counter()
    for v in product(range(p),repeat=t):
        if next((x for x in v if x),0)==1: counts[sum(bool(x) for x in v)-1]+=1
    assert all(counts[s-1]==comb(t,s)*(p-1)**(s-1) for s in range(1,t+1))
    poly_checks+=1
print('partial preparations:',configs,'elementary operations:',ops_total,'correction/restoration checks:',error_checks)
print('exhaustive quantizer trials:',quant_checks,'support polynomial checks:',poly_checks)
print('all assertions passed')
