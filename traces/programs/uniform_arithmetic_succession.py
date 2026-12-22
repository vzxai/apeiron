#!/usr/bin/env python3
"""Finite witnesses for uniform tree schedules and one-digit history lifts.
No dependencies. These checks corroborate, not replace, the proofs.
"""
from collections import deque, Counter
from math import ceil, floor, log2


def inverse(rounds):
    return [[(i,j,-a) for i,j,a in layer] for layer in reversed(rounds)]


def tree(r,b,arity,p):
    parent=[-1]+[(i-1)//arity for i in range(1,b)] + [(i-b)%b for i in range(b,r)]
    height=[0]*r
    level=[0]*r
    for i in range(1,r):
        level[i]=level[parent[i]]+1
    for i in range(r-1,0,-1):
        v=parent[i]
        height[v]=max(height[v],height[i]+1)
    def pack(edges):
        groups={}
        for i,j,a in edges:
            if a:
                groups.setdefault(j,[]).append((i,j,a))
        return [[v[k] for v in groups.values() if k<len(v)]
                for k in range(max(map(len,groups.values()),default=0))]
    core={}
    for i in range(1,b):
        core.setdefault(level[i],[]).append(i)
    rounds=[]
    for lev in sorted(core):
        rounds+=pack((i,parent[i],p**height[parent[i]]-p**(height[parent[i]]-height[i])) for i in core[lev])
    rounds+=pack((i,parent[i],p**height[parent[i]]) for i in range(b,r))
    for lev in sorted(core,reverse=True):
        rounds+=pack((i,parent[i],p**(height[parent[i]]-height[i])) for i in core[lev])
    internals=sum(x>0 for x in height[1:])
    assert sum(map(len,rounds))==r-1+internals
    return rounds,height[0],internals


def apply(n,mod,rounds):
    # column storage, sparse updates not necessary for these small witnesses
    C=[[int(i==j) for i in range(n)] for j in range(n)]
    count=0
    for layer in rounds:
        used=set()
        for i,j,a in layer:
            assert i!=j and i not in used and j not in used and a%mod
            used.update((i,j))
            C[j]=[(x+a*y)%mod for x,y in zip(C[j],C[i])]
            count+=1
    return C,count


def schedule(r,p,T,extra_digits=0):
    L=log2(r+1)
    b=min(r,max(1,ceil(r/T)))
    a=max(2,floor(T/L))
    G,H,I=tree(r,b,a,p)
    d=2*H+1+extra_digits
    assert d>=3
    mod=p**(d+1)
    # For the second half install Q^{-1}, where Q=G^transpose.
    R=[[(j+r,i+r,-v) for i,j,v in layer] for layer in G]
    z=p**(d-2*H)
    alpha11=z
    alpha10=p**(d-H)-z
    alpha01=alpha10
    alpha00=p**d-alpha10-alpha01-alpha11
    bridge=lambda c: [[(0,r,c)]]
    rounds=bridge(alpha00)+G+bridge(alpha10)+R+bridge(alpha11)+inverse(G)+bridge(alpha01)+inverse(R)
    C,w=apply(2*r,mod,rounds)
    assert w==4*r+4*I
    for j,col in enumerate(C):
        assert col==[int(i==j)+(p**d if i<r<=j else 0) for i in range(2*r)]
    assert w-(4*r-2)<=4*b-2
    return b,a,d,w,len(rounds)


def lifted_group(p,a,n):
    """Old ring is Z/p^a. Lift each nonzero allowed old coefficient canonically."""
    m=p**(a+1); old=p**a
    letters=[(i,j,c) for i in range(n) for j in range(n) for c in range(p,old,p)]
    ident=tuple(int(i==j) for j in range(n) for i in range(n))
    seen={ident}; todo=deque([ident])
    while todo:
        v=todo.popleft()
        for i,j,c in letters:
            z=list(v)
            for k in range(n):
                z[j*n+k]=(v[j*n+k]+c*v[i*n+k])%m
            z=tuple(z)
            if z not in seen:
                seen.add(z);todo.append(z)
    fibers=Counter(tuple(x%old for x in v) for v in seen)
    expected=p**(n*n-(p==2 and a==2))
    assert len(fibers)==p**((a-1)*n*n)
    assert set(fibers.values())=={expected}
    kernel=[v for v in seen if tuple(x%old for x in v)==ident]
    if p==2 and a==2:
        assert all(sum((v[i*n+i]-1)//old for i in range(n))%2==0 for v in kernel)
    return len(seen),len(fibers),expected


def main():
    cases=work=0
    for p in [2,3,5]:
        for r in [4,5,7,8,11,16,23,32,47,64]:
            L=log2(r+1)
            for T in sorted({L,2*L, r**.5+L, r/3, r}):
                if T<L: continue
                for delta in [0,2]:
                    b,a,d,w,D=schedule(r,p,T,delta)
                    cases+=1;work+=w
    print('tree schedules:',cases,'elementary modifications:',work)
    for r,T in [(64,log2(65)),(128,log2(129)**1.5),(256,log2(257)**2),(256,256**.5),(512,log2(513))]:
        b,a,d,w,D=schedule(r,2,T)
        print('example:',r,round(T,2),b,a,d,w,D)
    for p,a,n in [(2,2,1),(2,2,2),(2,3,1),(2,3,2),(2,4,1),(3,2,1),(3,2,2),(3,3,1),(5,2,1)]:
        print('lift:',p,a,n,*lifted_group(p,a,n))
    print('all assertions passed')

if __name__=='__main__': main()
