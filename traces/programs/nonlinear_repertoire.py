"""Finite verification of nonlinear equivariant quotients (no external libraries)."""
from itertools import product
from collections import Counter
from math import prod

def prime_powers(n):
    out=[]; p=2
    while p*p<=n:
        a=1
        while n%p==0: n//=p; a*=p
        if a>1: out.append(a)
        p+=1
    if n>1: out.append(n)
    return out

def model(moduli):
    elements=list(product(*(range(n) for n in moduli)))
    ids={x:i for i,x in enumerate(elements)}; N=len(elements)
    add=[[ids[tuple((a+b)%m for a,b,m in zip(x,y,moduli))] for y in elements] for x in elements]
    return elements,add

def subgroups(add):
    N=len(add); seen={1}; todo=[1]
    for H in todo:
        for x in range(1,N):
            if H>>x&1: continue
            hx=H; z=x
            while z:
                for h in range(N):
                    if H>>h&1: hx|=1<<add[z][h]
                z=add[z][x]
            if hx not in seen: seen.add(hx); todo.append(hx)
    return sorted(seen)

def exact_quotient(add,source):
    """Process actual source orbits, either discard to fixed point or map to a coset orbit."""
    N=len(add); full=(1<<N)-1; subs=subgroups(add)
    dp={full:1}
    for H in source:
        nd=dict(dp)
        for K in subs:
            if K==full or H&K!=H: continue
            cost=N//K.bit_count()
            for L,v in dp.items():
                X=L&K; nd[X]=min(nd.get(X,10**20),v+cost)
        dp=nd
    return dp.get(1), len(subs)

def cyclic_partition(N,r):
    pp=prime_powers(N)
    if not pp: return 1
    costs=[]
    def rec(i,bins):
        if i==len(pp): costs.append(1+sum(bins)); return
        for j in range(len(bins)):
            b=bins[:]; b[j]*=pp[i]; rec(i+1,b)
        if len(bins)<r: rec(i+1,bins+[pp[i]])
    rec(0,[])
    return min(costs)

if __name__=='__main__':
    checks=0
    # Exact orbit DP versus prime-power partition for a cyclic group with r regular orbits.
    for N in range(2,64):
        _,add=model((N,))
        for r in range(1,len(prime_powers(N))+2):
            ans,_=exact_quotient(add,[1]*r)
            assert ans==cyclic_partition(N,r),(N,r,ans)
            checks+=1
    print('cyclic regular-orbit budget checks:',checks)
    checks=0
    for mods in [(2,2),(2,2,2),(2,4),(3,3),(3,9),(2,2,3),(4,4),(2,3,5),(2,4,3)]:
        _,add=model(mods); pp=[p for n in mods for p in prime_powers(n)]
        ans,ns=exact_quotient(add,[1]*len(pp))
        assert ans==1+sum(pp),(mods,ans)
        print('abelian',mods,'subgroups',ns,'minimum states',ans)
        checks+=1
    print('abelian unrestricted-bound checks:',checks)
    # A faithful 3-dimensional C2 x C2 shear action with no free orbit.
    elements,add=model((2,2)); unused=set(product(range(2),repeat=3)); source=[]
    while unused:
        x,y,z=next(iter(unused)); orbit={(x,y,z^(a*x)^(b*y)) for a,b in elements}
        unused-=orbit
        H=sum(1<<i for i,(a,b) in enumerate(elements) if not ((a*x)^(b*y)))
        source.append(H)
    assert 1 not in source
    ans,_=exact_quotient(add,source)
    assert ans==5
    print('shear orbit stabilizer orders:',sorted(h.bit_count() for h in source),'minimum states',ans)
    # Field modules with one or two copies: N=2^delta-1, number of free orbits.
    for delta in (2,3,4,6,8):
        Q=2**delta; N=Q-1
        vals=[]
        for copies in (1,2):
            F=(Q**copies-1)//N
            vals.append((copies,F,cyclic_partition(N,min(F,len(prime_powers(N))))))
        print('field degree',delta,vals)
    print('all assertions passed')
