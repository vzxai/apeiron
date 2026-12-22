#!/usr/bin/env python3
"""Exact small checkpoint inventories and entropy comparison.
No external packages. For n<=47 the size>=4 relaxation is exact
when b=1, since 11 distinct rigid size-four types suffice.
"""
from itertools import permutations, product, combinations, combinations_with_replacement
from collections import Counter
from math import factorial, prod


def relabel(v, p):
    return sum(1 << p[i] for i in range(len(p)) if v >> i & 1)


def perm_profile(profile, p):
    return tuple(tuple(sorted(relabel(v,p) for v in cols)) for cols in profile)


def tree_inventory(s,b=1):
    edges=list(combinations(range(s),2)); ps=list(permutations(range(s)))
    types={}; histories=0
    for tree in combinations(edges,s-1):
        seen={0}
        for _ in range(s):
            for i,j in tree:
                if i in seen or j in seen: seen.update((i,j))
        if len(seen)!=s: continue
        for order in permutations(tree):
            for orientation in product((0,1),repeat=s-1):
                ops=[(j,i) if rev else (i,j) for (i,j),rev in zip(order,orientation)]
                for labels in combinations_with_replacement(range(1,b+1),s-1):
                    cols=[1<<i for i in range(s)]; checkpoints=[]
                    for q in range(1,b+1):
                        for (i,j),l in zip(ops,labels):
                            if l==q: cols[j]^=cols[i]
                        checkpoints.append(tuple(sorted(cols)))
                    profile=tuple(checkpoints)
                    orbit=[perm_profile(profile,p) for p in ps]
                    key=min(orbit); a=orbit.count(profile)
                    if key in types: assert types[key]==a
                    types[key]=a; histories+=1
    return Counter(types.values()),histories


def marginal_product(orders,c):
    return prod(sorted(a*j for a in orders for j in range(1,c+1))[:c])


def relaxed_opt(n,w,orders3):
    c=n-w; best=None; arg=[]
    g=[marginal_product(orders3,z) for z in range(c+1)]
    for x in range(c+1):
        for y in range(c-x+1):
            for z in range(c-x-y+1):
                v=c-x-y-z
                if x+2*y+3*z+4*v>n: continue
                cost=factorial(x)*factorial(y)*g[z]
                if best is None or cost<best: best=cost;arg=[(x,y,z,v)]
                elif cost==best: arg.append((x,y,z,v))
    return best,arg


def main():
    inventories={}; histories=0
    for s in range(1,5):
        inv,h=tree_inventory(s);inventories[s]=inv;histories+=h
        print('size',s,'automorphism inventory',dict(sorted(inv.items())))
    assert inventories[1]=={1:1} and inventories[2]=={1:1}
    assert inventories[3]=={1:2,2:2}
    assert inventories[4][1]==11
    orders3=list(inventories[3].elements())
    checks=0; first=None
    for n in range(2,32):
        assert n//4<=inventories[4][1]
        for w in range(n+1):
            rig=relaxed_opt(n,w,[1,1]); all_=relaxed_opt(n,w,orders3)
            assert all_[0]<=rig[0];checks+=1
            if all_[0]<rig[0] and first is None: first=(n,w,rig,all_)
    assert first==(31,14,(8709120,[(9,3,4,1),(9,4,2,2)]),(7741440,[(8,4,5,0)]))
    print('labeled histories enumerated',histories)
    print('exact unrestricted/rigid budget comparisons',checks)
    print('first strict gap',first)
    print('all assertions passed')

if __name__=='__main__':main()
