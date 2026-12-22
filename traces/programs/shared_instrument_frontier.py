"""Finite BFS witness for common preparation of rank-one instruments.
No external dependencies. Columns encode coefficients of all requested lines.
Each edge is an invertible elementary column addition, the inverse of a
permitted change of witness basis. BFS therefore minimizes preparation work.
"""
from collections import deque
from itertools import product


def frontier_formula(s, ds, P):
    return max(sum(max(0,s+d-1-P) for d in ds), s+sum(ds)-1-P, 0)


def encode(v,p):
    return sum(x*p**i for i,x in enumerate(v))


def initial_columns(p,s,ds):
    k=len(ds)
    # All coefficients nonzero; vary them reproducibly across coordinates.
    cols=[tuple(((1+i%(p-1))*(1+j%(p-1)))%p for j in range(k)) for i in range(s)]
    for j,d in enumerate(ds):
        for i in range(d):
            cols.append(tuple(1+(i+j)%(p-1) if l==j else 0 for l in range(k)))
    return tuple(encode(v,p) for v in cols)


def exhaustive(p,s,ds, start=None, expected=None):
    k=len(ds); n=s+sum(ds); start=initial_columns(p,s,ds) if start is None else start
    digits=[tuple((v//p**i)%p for i in range(k)) for v in range(p**k)]
    weight=[sum(a!=0 for a in v) for v in digits]
    add=[[[encode(tuple((a+l*b)%p for a,b in zip(x,y)),p)
            for y in digits] for x in digits] for l in range(1,p)]
    q=deque([start]); seen={start:0}; best=sum(weight[v] for v in start)-k
    by_depth={0:best}; goal=n-1 if expected is None else len(expected)-1
    while q:
        state=q.popleft(); dep=seen[state]
        if dep==goal: continue
        for i in range(n):
            if not state[i]: continue
            for j in range(n):
                if i==j: continue
                for table in add:
                    val=table[state[j]][state[i]]
                    if val==state[j]: continue
                    new=state[:j]+(val,)+state[j+1:]
                    if new in seen: continue
                    seen[new]=dep+1; q.append(new)
                    cost=sum(weight[v] for v in new)-k
                    by_depth[dep+1]=min(by_depth.get(dep+1,10**9),cost)
    result=[]
    for P in range(goal+1):
        best=min(best,by_depth.get(P,10**9)); result.append(best)
        assert best==(frontier_formula(s,ds,P) if expected is None else expected[P]), (p,s,ds,P,best)
    return len(seen),result


def actual_construction(p,s,ds,P):
    # Use explicit rows of the witness basis and explicit desired coefficients.
    # This construction works for arbitrary nonzero coefficients in shared and
    # private parts provided shared coefficients are proportional across requests.
    # Here use a common shared sum, with varying private coefficients.
    k=len(ds); n=s+sum(ds)
    rows=[[int(i==j) for j in range(n)] for i in range(n)]
    targets=[]; begin=s
    for j,d in enumerate(ds):
        v=[1+(i%(p-1)) if i<s else 0 for i in range(n)]
        for i in range(d): v[begin+i]=1+(i+j)%(p-1)
        targets.append(v); begin+=d
    # Coefficient rows relative to current witness basis; elementary changes
    # to witness rows update these by inverse elementary column additions.
    coeff=[v[:] for v in targets]; count=0
    def add(i,j,l):
        nonlocal count
        assert i!=j and l%p
        rows[i]=[(a+l*b)%p for a,b in zip(rows[i],rows[j])]
        for v in coeff: v[j]=(v[j]-l*v[i])%p
        count+=1
    # Prepare a normalized partial common sum at row 0.
    for i in range(1,min(s,P+1)):
        add(0,i,1+i%(p-1))
    if P>=s-1:
        begin=s
        for j,d in enumerate(ds):
            if count>=P: break
            # On the first private row, produce common sum plus its own term.
            # Then gather other private terms into that row. Every operation
            # reduces this target's coefficient support by one.
            a=coeff[j][begin]
            add(begin,0,pow(a,-1,p))
            for i in range(1,d):
                if count>=P: break
                add(begin,begin+i,coeff[j][begin+i]*pow(a,-1,p)%p)
            begin+=d
    for target,v in zip(targets,coeff):
        reconstructed=[sum(v[i]*rows[i][j] for i in range(n))%p for j in range(n)]
        assert reconstructed==target
    actual=sum(sum(a!=0 for a in v)-1 for v in coeff)
    assert actual==frontier_formula(s,ds,P),(p,s,ds,P,actual)
    assert count<=P
    return count


def main():
    configs=[]
    for p,limit in [(2,5),(3,4),(5,3)]:
        for s in range(1,limit):
            for k in range(1,min(3,limit-s)+1):
                for ds in product(range(1,limit), repeat=k):
                    if s+sum(ds)<=limit: configs.append((p,s,ds))
    states=checks=0
    for p,s,ds in configs:
        z,res=exhaustive(p,s,ds); states+=z; checks+=len(res)
    direct=ops=0
    for p in (2,3,5,7):
        for s in range(1,8):
            for ds in ((1,),(1,1),(2,1),(3,2,1),(2,2,2,2)):
                for P in range(s+sum(ds)+2):
                    ops+=actual_construction(p,s,ds,P); direct+=1
    print('BFS configurations:',len(configs),'visited coefficient states:',states,'budget comparisons:',checks)
    print('Actual construction configurations:',direct,'elementary operations:',ops)
    for seed,expected in [((4,4,1,3),[4,2,1,0]),((4,7,1,3),[4,3,2,1,0])]:
        z,res=exhaustive(3,2,(1,1),seed,expected)
        print('Ternary comparison:',seed,'states:',z,'frontier:',res)
    print('All assertions passed')

if __name__=='__main__': main()
