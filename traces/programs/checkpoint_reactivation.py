from itertools import permutations, combinations_with_replacement
from math import factorial

# Canonical first-appearance words on a tree, with supplier before receiver.
def words(s):
    if s == 1:
        yield ()
        return
    def rec(word, used, parts):
        if len(word) == s-1:
            if used == s: yield tuple(word)
            return
        for i in range(min(s,used+1)):
            v=max(used,i+1)
            for j in range(min(s,v+1)):
                if i==j or parts[i]==parts[j]: continue
                w=max(v,j+1)
                p=tuple(parts[i] if x==parts[j] else x for x in parts)
                yield from rec(word+[(i,j)],w,p)
    yield from rec([],0,tuple(range(s)))

def profile(s,word,times,b):
    cols=[1<<i for i in range(s)]; out=[]; l=0
    for q in range(b):
        while l<len(word) and times[l]==q:
            i,j=word[l]; cols[j]^=cols[i]; l+=1
        out.append(tuple(sorted(cols)))
    return tuple(out)

def row_maps(s):
    out=[]
    for p in permutations(range(s)):
        masks=[0]*(1<<s)
        for x in range(1,1<<s):
            bit=x&-x; masks[x]=masks[x^bit]|1<<p[bit.bit_length()-1]
        out.append(masks)
    return out

def canon_rigid(prof,maps):
    best=prof; fixed=0
    for mp in maps:
        other=tuple(tuple(sorted(mp[x] for x in cols)) for cols in prof)
        if other==prof:
            fixed+=1
            if fixed>1:return None
        if other<best:best=other
    return best

# Unique perfect matching, transitive reduction, checkpoint and local ordering.
def decode(prof,s):
    aligned=[]
    for obs in prof:
        m=[p for p in permutations(obs) if all(p[i]>>i&1 for i in range(s))]
        assert len(m)==1; aligned.append(m[0])
    final=aligned[-1]
    dep={(i,j) for i in range(s) for j in range(s) if i!=j and final[j]>>i&1}
    reach=set(dep)
    for k in range(s):
        for i in range(s):
            for j in range(s):
                if (i,k) in reach and (k,j) in reach:reach.add((i,j))
    edges={(i,j) for i,j in reach if not any((i,k) in reach and (k,j) in reach for k in range(s))}
    times={(i,j):next(q for q,cols in enumerate(aligned) if cols[j]>>i&1) for i,j in edges}
    turns={(i,j,k):bool(final[k]>>i&1) for i,j in edges for jj,k in edges if jj==j}
    return edges,times,turns

def inventory(s,b,maps,ws):
    seen=set(); checked=0; decoded=0
    for word in ws:
        for times in combinations_with_replacement(range(b),len(word)):
            p=profile(s,word,times,b)
            key=canon_rigid(p,maps); checked+=1
            if key is not None:seen.add(key)
            if s<=3 or checked%71==0:
                es,ts,turns=decode(p,s)
                assert es==set(word)
                assert ts==dict(zip(word,times))
                pos={e:i for i,e in enumerate(word)}
                assert all(flag==(pos[i,j]<pos[j,k]) for (i,j,k),flag in turns.items())
                decoded+=1
    return len(seen),checked,decoded

def pack(n,counts):
    c=0
    for s,a in enumerate(counts,1):
        z=min(a,n//s); n-=z*s;c+=z
    return c

def main():
    counts={b:[] for b in (1,2,3,4)}; total=dec=0
    for s in range(1,6):
        maps=row_maps(s); ws=list(words(s))
        print('size',s,'words',len(ws),flush=True)
        for b in counts:
            a,ch,d=inventory(s,b,maps,ws)
            counts[b].append(a);total+=ch;dec+=d
            print(' b',b,'types',a,'checked',ch,'decoded',d,flush=True)
    print('total',total,'decoded',dec)
    for b,a in counts.items():
        print('inventory',b,a)
        print('work n=2..16', [n-pack(n,a) for n in range(2,17)])
    for b in counts:
        for n in range(2,17):
            m=n//2; threshold=m if n%2 else max(1,m-2)
            assert (n-pack(n,counts[b])==m)==(b>=threshold)
    for s in range(2,6):
        maps=row_maps(s)
        unique={key for w in words(s) if (key:=canon_rigid(profile(s,w,tuple(range(s-1)),s-1),maps)) is not None}
        expected=2**(s-1)*s**(s-2)*factorial(s-1)//factorial(s)
        assert len(unique)==expected,(s,len(unique),expected)
        print('distinct times',s,len(unique))
if __name__=='__main__':main()
