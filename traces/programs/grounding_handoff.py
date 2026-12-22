"""Exact finite checks of sliding-window grounding over F_2.
No dependencies. Enumerates flags independently of witness streams, then
checks distinguishability by iterative pair refinement on common legal inputs.
"""
from itertools import combinations
from math import prod

def extend(S, v):
    return S | frozenset(x ^ v for x in S)

def flags(m):
    level = [(frozenset([0]),)]
    for _ in range(m-1):
        level = list({f+(extend(f[-1],v),) for f in level
                      for v in range(1,1<<m) if v not in f[-1]})
    return sorted(level, key=lambda f: tuple(tuple(sorted(s)) for s in f))

def witness(S,m):
    ds=[d for d in range(1,1<<m) if all((d&x).bit_count()%2==0 for x in S)]
    assert len(ds)==1
    return ds[0]

def check(m):
    fs=flags(m); ix={f:i for i,f in enumerate(fs)}
    assert len(fs)==prod((1<<j)-1 for j in range(1,m+1))
    out=[witness(f[-1],m) for f in fs]
    trans=[{v:ix[(frozenset([0]),)+tuple(extend(s,v) for s in f[:-1])] 
            for v in range(1,1<<m) if v not in f[-1]} for f in fs]
    for i,t in enumerate(trans):
        for v,j in t.items():
            assert (out[i]&v).bit_count()%2==1
            assert (out[j]&v).bit_count()%2==0
    # Initially distinguish different outputs (one common legal input exists).
    # For other pairs, mark when a common legal transition leads to a marked pair.
    pairs=list(combinations(range(len(fs)),2))
    marked={p for p in pairs if out[p[0]]!=out[p[1]]}
    hist=[len(marked)]
    while len(marked)<len(pairs):
        new=set()
        for i,j in pairs:
            if (i,j) in marked: continue
            for v in trans[i].keys() & trans[j].keys():
                a,b=trans[i][v],trans[j][v]
                if tuple(sorted((a,b))) in marked:
                    new.add((i,j));break
        assert new
        marked.update(new);hist.append(len(marked))
    print(f'm={m}: flags={len(fs)}, transitions={sum(map(len,trans))}, pairs={len(pairs)}, cumulative distinguishable={hist}, bits={(len(fs)-1).bit_length()}')
    return len(fs),sum(map(len,trans)),len(pairs)

if __name__=='__main__':
    totals=[0,0,0]
    for m in range(2,5):
        totals=[a+b for a,b in zip(totals,check(m))]
    print('Totals:',totals)
