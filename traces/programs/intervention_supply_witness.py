#!/usr/bin/env python3
"""Independent checks of lift-optimized support length and preparation cost.
Only stdlib. Distances are computed by BFS in actual finite groups, not by
using the formula being checked. No application or runtime is modified.
"""
from collections import deque
from itertools import product
from random import Random


def distances(gens, mods):
    zero = (0,) * len(mods)
    steps = set()
    for v in gens:
        for a in range(1, max(mods)):
            w = tuple(a*x % m for x,m in zip(v,mods))
            if w != zero: steps.add(w)
    ds = {zero:0}; queue = deque([zero])
    while queue:
        v = queue.popleft()
        for w in steps:
            u = tuple((x+y)%m for x,y,m in zip(v,w,mods))
            if u not in ds:
                ds[u] = ds[v]+1; queue.append(u)
    return ds


def formula_data(p, exps, cols):
    result = []
    for t in range(max(exps)):
        I = [i for i,e in enumerate(exps) if e>t]
        P = [tuple(v[i]%p for i in I) for v in cols]
        zero = (0,)*len(I); syndrome = {zero:0}; girth = float('inf')
        for c in product(range(p), repeat=len(cols)):
            w = sum(a!=0 for a in c)
            s = tuple(sum(a*v[i] for a,v in zip(c,P))%p for i in range(len(I)))
            syndrome[s] = min(syndrome.get(s,float('inf')),w)
            if w and s==zero: girth=min(girth,w)
        result.append((I,syndrome,girth))
    return result


def predicted(x,p,exps,data):
    if not any(x): return 0
    h=0
    while all(a%p**(h+1)==0 for a in x): h+=1
    I,syn,_=data[h]
    xi=tuple(x[i]//p**h%p for i in I)
    return min(syn[xi],data[h-1][2] if h else float('inf'))


def exhaustive_lifts(p,exps,cols):
    mods=tuple(p**e for e in exps)
    options=[]
    for c in cols:
        options.append(list(product(*(range(a%p,m,p) for a,m in zip(c,mods)))))
    best={}; cases=0
    for gens in product(*options):
        ds=distances(gens,mods)
        assert len(ds)==__import__('math').prod(mods)
        for x,d in ds.items(): best[x]=min(best.get(x,d),d)
        cases+=1
    data=formula_data(p,exps,cols)
    for x,d in best.items(): assert d==predicted(x,p,exps,data),(p,exps,cols,x,d,predicted(x,p,exps,data))
    return cases,len(best)


def add4(a,b,m):
    mask=(1<<m)-1
    return (a^b)^(((a&b)&mask)<<m)


def dist4(gens,m):
    N=1<<(2*m); ds=[-1]*N; ds[0]=0; q=deque([0]); steps=set()
    for g in gens:
        h=add4(g,g,m); steps.update((g,h,add4(g,h,m)))
    steps.discard(0)
    while q:
        x=q.popleft()
        for s in steps:
            y=add4(x,s,m)
            if ds[y]<0: ds[y]=ds[x]+1; q.append(y)
    assert min(ds)>=0
    return ds


def check_duplicate(gens,m):
    ds=dist4(gens,m)
    d=((gens[0]^gens[-1])>>m)>>1
    worst=0
    for y in range(1<<m):
        actual=ds[y<<m]
        expected=min(y.bit_count(),2+((y>>1)^d).bit_count())
        assert actual==expected,(gens,m,y,actual,expected)
        worst=max(worst,actual)
    assert worst==m-d.bit_count()//2
    return worst


def check_preparation(m):
    # All lifts encoded by the m upper bits for each labelled generator.
    # Each edge is an actual one-source p-multiple generator edit.
    n=m+1; mask=(1<<m)-1; init=tuple([1<<i for i in range(m)]+[1])
    ds={0:0}; queue=deque([0]); best={}
    while queue:
        state=queue.popleft(); cost=ds[state]
        gens=tuple(v|(((state>>(i*m))&mask)<<m) for i,v in enumerate(init))
        worst=check_duplicate(gens,m)
        best[cost]=min(best.get(cost,worst),worst)
        for i in range(n):
            for j in range(n):
                bit=(1<<(j if j<m else 0))<<(i*m)
                nxt=state^bit
                if nxt not in ds: ds[nxt]=cost+1;queue.append(nxt)
    assert len(ds)==1<<(m*n)
    best_so_far=m
    for cost in range(max(best)+1):
        best_so_far=min(best_so_far,best[cost])
        assert best_so_far==m-min(cost,m-1)//2
    return len(ds),max(best)+1


def main():
    fixtures=[
        (2,(2,2),((1,0),(0,1),(1,0))),
        (2,(2,2),((1,0),(0,1),(1,1))),
        (2,(3,1),((1,0),(1,1))),
        (2,(3,2,1),((1,0,0),(1,1,0),(1,0,1))),
        (2,(2,1),((1,0),(0,1))),
        (3,(2,1),((1,0),(1,1))),
        (3,(2,2),((1,0),(0,1),(1,1))),
    ]
    total_lifts=total_targets=0
    for p,es,vs in fixtures:
        a,b=exhaustive_lifts(p,es,vs);total_lifts+=a;total_targets+=b
        print('lift family',p,es,'lifts',a,'targets',b)
    print('TOTAL lift configurations',total_lifts,'target minima',total_targets)
    configs=targets=0
    for m in range(1,7):
        for d in range(1<<(m-1)):
            gens=[1<<i for i in range(m)]+[1|(d<<(m+1))]
            check_duplicate(gens,m);configs+=1;targets+=1<<m
    print('canonical duplicate configurations',configs,'direct distances',targets)
    rng=Random(20261219);samples=0
    for m in range(2,6):
        for _ in range(30):
            gens=[(1<<i)|(rng.randrange(1<<m)<<m) for i in range(m)]
            gens.append(1|(rng.randrange(1<<m)<<m))
            check_duplicate(gens,m);samples+=1
    print('additional random full lift configurations',samples)
    for m in range(1,4):
        configs,budgets=check_preparation(m)
        print('preparation graph',m,'vertices',configs,'budgets',budgets)
    print('All checks passed.')

if __name__=='__main__': main()
