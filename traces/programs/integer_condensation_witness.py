#!/usr/bin/env python3
"""Exact finite checkpoint inventory/packing and exchange certificates.
Standard library only. Sizes beyond K can be replaced by distinct rigid
size-K components whenever T_K >= floor(n/K), so the bounded DP is exact.
The experiment corroborates finite exchange inequalities, not the asymptotic proof.
"""
from collections import Counter
from itertools import combinations, permutations, product, combinations_with_replacement
from math import factorial, prod, exp, log
import heapq


def inventory(s,b):
    edges=list(combinations(range(s),2)); states=set(); histories=0
    for tree in combinations(edges,s-1):
        seen={0}
        for _ in range(s):
            for i,j in tree:
                if i in seen or j in seen: seen.update((i,j))
        if len(seen)!=s: continue
        for order in permutations(tree):
            for orient in product((0,1),repeat=s-1):
                ops=[(j,i) if d else (i,j) for (i,j),d in zip(order,orient)]
                for labels in combinations_with_replacement(range(b),s-1):
                    cols=[1<<i for i in range(s)]; profile=[]; pos=0
                    for q in range(b):
                        while pos<len(ops) and labels[pos]==q:
                            i,j=ops[pos];cols[j]^=cols[i];pos+=1
                        profile.append(tuple(sorted(cols)))
                    states.add(tuple(profile));histories+=1
    nstates=len(states)
    maps=[tuple(sum(1<<p[i] for i in range(s) if v>>i&1) for v in range(1<<s)) for p in permutations(range(s))]
    inv=Counter()
    while states:
        profile=next(iter(states))
        orb={tuple(tuple(sorted(mp[v] for v in cols)) for cols in profile) for mp in maps}
        assert orb<=states
        inv[factorial(s)//len(orb)]+=1;states.difference_update(orb)
    assert sum(count*(factorial(s)//a) for a,count in inv.items())==nstates
    return inv,histories,nstates


def marginals(orders,limit):
    heap=[(a,i,1) for i,a in enumerate(orders)];heapq.heapify(heap)
    costs=[1];chosen=[]
    for _ in range(limit):
        value,i,j=heapq.heappop(heap);chosen.append(i)
        costs.append(costs[-1]*value);heapq.heappush(heap,(orders[i]*(j+1),i,j+1))
    return costs,chosen


def build_dp(invs,N):
    orders={s:list(inv.elements()) for s,inv in invs.items()}
    marg={s:marginals(a,N//s) for s,a in orders.items()}
    dp={(0,0):(1,())}
    for s in sorted(invs):
        new={};g=marg[s][0]
        for (c,u),(v,counts) in dp.items():
            for r in range((N-u)//s+1):
                key=(c+r,u+s*r);val=v*g[r]
                if key not in new or val<new[key][0]:new[key]=(val,counts+(r,))
        dp=new
    return dp,orders,marg


def critical(b):
    lo,hi=0.,log(2)
    for _ in range(80):
        x=(lo+hi)/2
        if 2-exp(x)>x*(2*b+exp(x)):lo=x
        else:hi=x
    tau=(lo+hi)/2
    rho=tau*(2-exp(tau))**(b+1)*exp(-b*tau)
    return rho,b/(2*b+exp(tau))


def main():
    histories=states=0;checks=0;cases=0;full=0;details=[]
    for b,K,N in [(1,5,200),(2,4,200),(3,4,200)]:
        invs={}
        for s in range(1,K+1):
            inv,h,l=inventory(s,b);invs[s]=inv;histories+=h;states+=l
            print('inventory',b,s,dict(sorted(inv.items())),flush=True)
        assert invs[K][1]>=N//K
        assert invs[1]=={1:1} and invs[2]=={1:b}
        dp,orders,marg=build_dp(invs,N)
        rho,wc=critical(b)
        for n in range(10,N+1,10):
            for w in sorted(set(int(n*q/20) for q in range(1,20))):
                c=n-w
                value,used,counts=min((dp[c,u][0],u,dp[c,u][1]) for u in range(c,n+1) if (c,u) in dp)
                occ={s:Counter(marg[s][1][:r]) for s,r in enumerate(counts,1)}
                assert value==prod(a**occ[s][i]*factorial(occ[s][i]) for s in orders for i,a in enumerate(orders[s]))
                A=occ[1][0];Bs=[occ[2][i] for i in range(b)];cases+=1
                if A>min(Bs)+1: assert used==n;full+=1
                for B in Bs:
                    for s in range(3,K+1):
                        for i,a in enumerate(orders[s]):
                            m=occ[s][i]
                            # Remove s-1 pair copies; insert one size-s and s-2 singles.
                            if B>=s-1:
                                assert a*(m+1)*prod(range(A+1,A+s-1))>=prod(range(B-s+2,B+1));checks+=1
                            # Reverse exchange: remove one size-s and s-2 singles.
                            if m and A>=s-2:
                                assert prod(range(B+1,B+s))>=a*m*prod(range(A-s+3,A+1));checks+=1
                if n==N and w in (int(n*.4),int(n*.6),int(n*.8)):
                    details.append((b,n,w,counts,A,Bs,round(sum(Bs)/b/A,6) if A else None,round(rho,6),round(wc,6)))
    print('histories',histories,'labeled profiles',states,'exact optima',cases,'exchange comparisons',checks,'strict size-saturation checks',full)
    for x in details:print('example',x)
    print('all assertions passed')

if __name__=='__main__':main()
