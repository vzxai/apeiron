"""Exact forest slack frontier; stdlib verification and random unrestricted probes.
All reliabilities are integer numerators over D, all scores use D**t.
"""
from itertools import product, combinations
from random import Random
from math import prod
from heapq import heapify, heappop, heappush

D=10

def trees(n):
    for seq in product(range(n), repeat=n-2):
        deg=[1]*n
        for a in seq: deg[a]+=1
        h=[i for i in range(n) if deg[i]==1]; heapify(h)
        E=[]
        for a in seq:
            b=heappop(h); E.append((a,b)); deg[a]-=1
            if deg[a]==1: heappush(h,a)
        E.append((heappop(h),heappop(h)))
        yield E

def matching_loss(r,S,d):
    vals=sorted((r[i] for i in S if i!=0),reverse=True)
    assert 2*d<=len(vals)
    return sum((r[0]-x)*y for x,y in zip(vals[:d], vals[-d:])) if d else 0

def fixed(r,S,k):
    j=(len(S)-1)//2
    if k<j: return None
    d=max(0,2*j-int(0 in S and j>0)-k)
    return matching_loss(r,S,d)

def candidates(r,q):
    n=len(r)
    for j in range(min((n-1)//2,q)+1):
        for u in range(q-j+1):
            for z in (0,1):
                size=2*j+1-z
                if size>n-1: continue
                d=max(0,2*j-int(z and j>0)-(q-u))
                if 2*d>size: continue
                # select d highest non-hub, other positions weakest
                S=tuple(range(1,1+d))+tuple(range(n-(size-d),n))
                assert len(set(S))==size and 0 not in S
                if z: S=(0,)+S
                yield S,u,d

def corr(r,a,S,U,loss):
    t=len(r)+len(a)
    even=(D*sum(a)+r[0]*sum(r[1:])-loss)*D**(t-2)
    odd=prod(r[i] for i in S)*prod(a[i] for i in U)*D**(t-len(S)-len(U))
    return even-odd

def global_formula(r,a,q):
    return max(corr(r,a,S,range(u),matching_loss(r,S,d))
               for S,u,d in candidates(r,q) if u<=len(a))

def exhaustive_trees():
    rng=Random(193)
    ct=checks=0
    for n in range(2,7):
        # compute minimum tau for every odd S using all subsets of edges
        info=[]
        for E in trees(n):
            tau=[n]*(1<<n)
            for mask in range(1<<(n-1)):
                bd=0
                for k,(i,j) in enumerate(E):
                    if mask>>k&1: bd^=(1<<i)|(1<<j)
                for a in range(n):
                    x=bd^(1<<a)
                    tau[x]=min(tau[x],mask.bit_count())
            info.append((E,tau)); ct+=1
        for z in range(8):
            r=sorted([rng.randrange(D+1) for _ in range(n)],reverse=True)
            star=r[0]*sum(r[1:]); opt={}
            for E,tau in info:
                loss=star-sum(r[i]*r[j] for i,j in E)
                for m in range(1,1<<n):
                    if m.bit_count()%2==0:continue
                    for k in range(tau[m],n):
                        opt[m,k]=min(opt.get((m,k),10**9),loss)
            for m in range(1,1<<n):
                if m.bit_count()%2==0:continue
                S=[i for i in range(n) if m>>i&1]
                for k in range(n):
                    f=fixed(r,S,k)
                    assert opt.get((m,k))==f,(r,S,k,f,opt.get((m,k)))
                    checks+=1
    return ct,checks

def exhaustive_selection():
    rng=Random(194); tests=0
    for _ in range(250):
        n=rng.randrange(2,11); t=n+rng.randrange(5)
        r=sorted([rng.randrange(D+1) for _ in range(n)],reverse=True)
        a=sorted(rng.randrange(D+1) for _ in range(t-n))
        for q in range(t-1):
            brute=max(corr(r,a,S,range(u),fixed(r,S,q-u))
                      for j in range(min((n-1)//2,q)+1)
                      for S in combinations(range(n),2*j+1)
                      for u in range(min(q-j,len(a))+1))
            fast=global_formula(r,a,q)
            assert brute==fast,(r,a,q,brute,fast)
            tests+=1
    return tests

def probe_histories():
    # Random histories, including births, neutral operations, withdrawals.
    # Compare fixed-odd endpoint to exact forest optimum (stronger than global objective).
    rng=Random(195); count=slack=0; gaps=[]
    for _ in range(100000):
        n=rng.randrange(3,12); t=n+rng.randrange(5)
        r=sorted([rng.randrange(D+1) for _ in range(n)],reverse=True)
        a=sorted(rng.randrange(D+1) for _ in range(t-n))
        mask=(1<<n)-1; B=[1<<i for i in range(t)]
        q=rng.randrange(1,max(2,t-1)); W=n-1+q
        for step in range(W):
            odds=[i for i,x in enumerate(B) if (x&mask).bit_count()%2]
            rem=W-step
            if len(odds)-1==rem:
                i,j=rng.sample(odds,2)
            else:
                # Bias toward withdrawals and neutrals, allow births with slack
                i,j=rng.sample(range(t),2)
                if len(odds)>1 and rng.random()<.5: i,j=rng.sample(odds,2)
                new=len(odds)+(0 if j not in odds else (1 if i not in odds else -1))
                if new-1>rem-1 and len(odds)>1:
                    i,j=rng.sample(odds,2)
                elif new-1>rem-1:
                    j=rng.choice([i for i in range(t) if i not in odds]); i=rng.choice([i for i in range(t) if i!=j])
            B[i]^=B[j]
        odd=[x for x in B if (x&mask).bit_count()%2]
        if len(odd)!=1: continue
        v=odd[0]; S=[i for i in range(n) if v>>i&1]; U=[i for i in range(t-n) if v>>(n+i)&1]
        k=q-len(U); j=(len(S)-1)//2
        assert k>=j
        count+=1
        if not(j<k<2*j-int(0 in S)):continue
        slack+=1
        vals=r+a
        actual=sum((-1 if (x&mask).bit_count()%2 else 1)*prod(vals[i] for i in range(t) if x>>i&1)*D**(t-x.bit_count()) for x in B)
        f=corr(r,a,S,U,fixed(r,S,k))
        if actual>f:
            gaps.append((r,a,W,B,v,actual,f,global_formula(r,a,q)))
            print('FIXED GAP',gaps[-1],flush=True)
            break
    return count,slack,gaps

def targeted():
    rng=Random(196); count=slack=0; gaps=[]
    for _ in range(100000):
        n=rng.randrange(6,16); t=n+rng.randrange(4)
        r=sorted([rng.randrange(D+1) for _ in range(n)],reverse=True)
        a=sorted(rng.randrange(D+1) for _ in range(t-n))
        # Generate a star-biased forest by successive odd withdrawals, then
        # perturb even relationships and accumulate the sole odd direction.
        B=[1<<i for i in range(t)]; root=rng.randrange(n)
        order=[i for i in range(n) if i!=root]; rng.shuffle(order)
        available=set(range(n))
        for i in order:
            available.remove(i)
            j=0 if 0 in available and rng.random()<.7 else rng.choice(sorted(available))
            B[i]^=B[j]
        q=rng.randrange(3,min(n+1,9)); mask=(1<<n)-1
        for z in range(q):
            j=rng.choice([i for i in range(t) if i!=root])
            i=root if rng.random()<.8 else rng.choice([i for i in range(t) if i!=j])
            B[i]^=B[j]
        v=B[root]; S=[i for i in range(n) if v>>i&1]; U=[i for i in range(t-n) if v>>(n+i)&1]
        k=q-len(U); j=(len(S)-1)//2
        assert k>=j
        count+=1
        if not(j<k<2*j-int(0 in S)):continue
        slack+=1
        vals=r+a
        actual=sum((-1 if (x&mask).bit_count()%2 else 1)*prod(vals[i] for i in range(t) if x>>i&1)*D**(t-x.bit_count()) for x in B)
        f=corr(r,a,S,U,fixed(r,S,k))
        if actual>f:
            gaps.append((r,a,n-1+q,B,v,actual,f,global_formula(r,a,q)))
            print('TARGETED FIXED GAP',gaps[-1],flush=True)
            break
    return count,slack,gaps

if __name__=='__main__':
    print('trees, fixed-S checks:',exhaustive_trees(),flush=True)
    print('global sorting checks:',exhaustive_selection(),flush=True)
    print('random histories (one odd, slack, gaps):',probe_histories(),flush=True)
    print('targeted histories (one odd, slack, gaps):',targeted(),flush=True)
