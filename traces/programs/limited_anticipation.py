"""Mathematical witness for batch acquisition and exact finite lookahead.
No external dependencies. Run: python limited_anticipation.py
"""
from itertools import product, combinations
from collections import deque
from functools import lru_cache
from fractions import Fraction
import random


def rank(rows, p):
    a = [list(x) for x in rows]
    if not a:
        return 0
    k = 0
    for j in range(len(a[0])):
        i = next((i for i in range(k,len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[k], a[i] = a[i], a[k]
        q = pow(a[k][j], -1, p)
        a[k] = [q*x%p for x in a[k]]
        for i in range(k+1,len(a)):
            q = a[i][j]
            if q:
                a[i] = [(x-q*y)%p for x,y in zip(a[i],a[k])]
        k += 1
        if k == len(a):
            break
    return k


def prepare(B,p):
    """Reduce independent request rows to singleton support by column additions.
    Maintain the inverse changes to the actual witness basis, checking B'=B G^-1.
    """
    s,t = len(B),len(B[0])
    assert rank(B,p)==s
    a = [list(x) for x in B]
    g = [[int(i==j) for j in range(t)] for i in range(t)]
    ops = 0
    def col(j,i,c):
        nonlocal ops
        c %= p
        assert i!=j and c
        for row in a:
            row[j] = (row[j]+c*row[i])%p
        # B <- B E_ij(c), G <- E_ij(-c) G
        g[i] = [(x-c*y)%p for x,y in zip(g[i],g[j])]
        ops += 1
    piv=[]
    for j in range(t):
        if rank([[a[i][q] for i in range(s)] for q in piv+[j]],p)>len(piv):
            piv.append(j)
        if len(piv)==s:
            break
    assert len(piv)==s
    # Group all nonzero nonpivot columns. Equal-pattern subtraction makes zeros.
    reps={tuple(a[i][j] for i in range(s)):j for j in piv}
    nonzero=sum(any(a[i][j] for i in range(s)) for j in range(t))
    for j in range(t):
        if j in piv:
            continue
        v=tuple(a[i][j] for i in range(s))
        if not any(v):
            continue
        if v in reps:
            col(j,reps[v],-1)
        else:
            reps[v]=j
    group_ops=ops
    # Diagonalize pivot submatrix by column elimination, swapping labels, not columns.
    # For row i choose an unused column with nonzero entry. All unused columns
    # have zero entries in earlier rows. Clear all other pivot columns in row i.
    ordered=[]
    unused=piv[:]
    for i in range(s):
        j=next(j for j in unused if a[i][j])
        unused.remove(j); ordered.append(j)
        inv=pow(a[i][j],-1,p)
        for l in piv:
            if l!=j and a[i][l]:
                col(l,j,-a[i][l]*inv)
    # Each remaining nonpivot representative can now be cleared in <=s additions.
    for j in range(t):
        if j not in piv:
            for i,k in enumerate(ordered):
                if a[i][j]:
                    col(j,k,-a[i][j]*pow(a[i][k],-1,p))
    assert all(sum(bool(x) for x in row)==1 for row in a)
    for i in range(s):
        j=ordered[i]
        assert [(a[i][j]*z)%p for z in g[j]]==list(B[i])
    assert group_ops<=nonzero-s
    assert ops<=nonzero-s+s*(s-1)+s*(p**s-1)
    return ops,group_ops,nonzero


def normalize(v,p):
    q=pow(next(x for x in v if x),-1,p)
    return tuple(q*x%p for x in v)


def exact_model(p,t,L,ells):
    lines=sorted({normalize(v,p) for v in product(range(p),repeat=t) if any(v)})
    k=len(lines); lid={v:i for i,v in enumerate(lines)}
    bases=[S for S in combinations(range(k),t) if rank([lines[i] for i in S],p)==t]
    bid={S:i for i,S in enumerate(bases)}
    init=bid[tuple(sorted(lid[tuple(int(i==j) for j in range(t))] for i in range(t))) ]
    adj=[]
    for S in bases:
        nei=set()
        for i in S:
            for j in S:
                if i==j:continue
                for c in range(1,p):
                    v=normalize(tuple((x+c*y)%p for x,y in zip(lines[i],lines[j])),p)
                    nei.add(bid[tuple(sorted((set(S)-{i})|{lid[v]}))])
        adj.append(nei)
    dist=[]
    for i in range(len(bases)):
        d=[-1]*len(bases);d[i]=0;q=deque([i])
        while q:
            j=q.popleft()
            for l in adj[j]:
                if d[l]<0:d[l]=d[j]+1;q.append(l)
        assert min(d)>=0
        dist.append(d)
    service=[[j for j,S in enumerate(bases) if a in S] for a in range(k)]
    vals=[]; states=0
    for ell in ells:
        @lru_cache(None)
        def V(n,queue):
            # integer sum over all unseen suffixes, after taking optimal expectation
            if n==0:return (0,)*len(bases)
            count=k**(n-len(queue))
            if n>len(queue):
                vv=[V(n-1,queue[1:]+(a,)) for a in range(k)]
                tail=[sum(v[j] for v in vv) for j in range(len(bases))]
            else:tail=V(n-1,queue[1:])
            return tuple(min(count*dist[i][j]+tail[j] for j in service[queue[0]]) for i in range(len(bases)))
        num=sum(V(L,q)[init] for q in product(range(k),repeat=min(ell,L)))
        val=Fraction(num,k**L)
        mu=Fraction(t*p**(t-1),k)-1
        assert val>=L*mu/ell
        if ell==1:assert val==L*mu
        if vals:assert val<=vals[-1]
        vals.append(val);states+=V.cache_info().currsize
    return len(bases),states,vals


def main():
    rng=random.Random(20261219)
    configs=operations=0
    for p in [2,3,5,7]:
        for t in [4,8,16,32,64,128,256]:
            # Include larger-than-logarithmic batches for correctness checks.
            for s in sorted({1,2,min(4,t),min(7,t),min(t, max(1,(t.bit_length()-1)//2))}):
                for _ in range(4):
                    while True:
                        B=[[rng.randrange(p) for j in range(t)] for i in range(s)]
                        if rank(B,p)==s:break
                    w,_,_=prepare(B,p);configs+=1;operations+=w
    print('Independent batch configurations:',configs)
    print('Elementary witness operations:',operations)
    print('Exact finite lookahead (total expected work):')
    for p,t,L,ells in [(2,2,6,[1,2,3,4,5,6]),(3,2,5,[1,2,3,4,5]),(2,3,6,[1,2,3,4])]:
        b,states,vals=exact_model(p,t,L,ells)
        print(f'p={p} t={t} L={L}, bases={b}, DP states={states}:')
        print(' ',[(ell,str(v),round(float(v),6)) for ell,v in zip(ells,vals)])
    print('All assertions passed.')

if __name__=='__main__':main()
