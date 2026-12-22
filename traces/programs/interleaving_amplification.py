from itertools import combinations, product
from math import ceil, log2

K = [(1,4,10,13),(1,5,8,10),(1,5,10,12),(1,8,10,13),(4,5,10,13),(5,10,12,13)]
K = [tuple(sorted(b,key=lambda x:(x%4,x))) for b in K]
I = (1,2,4,8)
P = (1,4,2,8)
G = (7,2,4,8)
SPECIAL = {(0,3),(1,2),(4,5)}

def act(A,x):
    y=0
    for i,a in enumerate(A):
        if x>>i&1: y ^= a
    return y

def mul(A,B): return tuple(act(A,x) for x in B)

def inv(A): return tuple(next(x for x in range(1<<len(A)) if act(A,x)==1<<i) for i in range(len(A)))

def image_diff(A): return {act(A,x)^x for x in range(1<<len(A))}

def lift(B): return tuple(sorted((B[0]^48, *B[1:],16,32)))

X = [(1,4,7,10),(5,8,10,11),(1,10,12,15),(8,10,11,13),(4,5,7,10),(10,12,13,15)]
Y = [(4,10,11,13),(1,8,10,15),(5,10,11,12),(1,7,8,10),(4,10,13,15),(5,7,10,12)]
X,Y = [{lift(tuple(sorted(b,key=lambda x:(x%4,x)))) for b in S} for S in (X,Y)]
# Original zero pattern is the first column after sorting by active pattern.

def active(x,m): return x & sum(51<<(6*j) for j in range(m))

def step(S,a,c,m):
    out=set()
    for B in S:
        pairs=[(i,j) for i,x in enumerate(B) for j,y in enumerate(B) if i!=j and active(x,m)==a and active(y,m)==c]
        assert pairs
        for i,j in pairs:
            out.add(tuple(sorted(B[:j]+(B[j]^B[i],)+B[j+1:])))
    return out

assert all(len({act(b,x) for x in range(16)})==16 for b in K)
for i,j in combinations(range(6),2):
    g=mul(inv(K[i]),K[j]); p2=mul(mul(inv(g),P),g)
    if (i,j) in SPECIAL:
        assert g==G and image_diff(g)==image_diff(P) and g!=P
    else:
        assert p2!=P and mul(P,p2)==mul(p2,P)
        assert all(len(image_diff(h))==2 for h in (P,p2,mul(P,p2)))
print('15 local relative-pair certificates passed')
# Check that the fixed anchor change conjugates every relative operator, preserves P.
E=(49,2,4,8,16,32) # e_1+e_5+e_6
PP=(*P,16,32)
assert mul(E,PP)==mul(PP,E)
for i,j in combinations(range(6),2):
    b0=mul((*K[i],16,32),E); b1=mul((*K[j],16,32),E)
    assert mul(inv(b0),b1)==mul(mul(E,(*mul(inv(K[i]),K[j]),16,32)),E)
print('15 lifted conjugation identities passed')

INIT={lift(b) for b in K}
assert step(INIT,2,1,1)==X|Y and len(X|Y)==12 and X.isdisjoint(Y)
PATHS=[((1,48),(16,49),(32,33),(2,3)),((3,48),(16,51),(32,35),(2,1))]
for S,path in zip((X,Y),PATHS):
    for a,c in path: S=step(S,a,c,1)
    assert len(S)==1
print('lifted branch endpoints verified')

def join(blocks): return tuple(sorted(x<<(6*j) for j,B in enumerate(blocks) for x in B))
# All combinations of feedback branches, with every hidden choice enumerated.
transitions=0; leaves=0
for m in range(1,5):
    init={join(bs) for bs in product(INIT,repeat=m)}
    frontier=[init]
    for j in range(m):
        nxt=[]
        for S in frontier:
            S=step(S,2<<(6*j),1<<(6*j),m); transitions+=1
            for loc,path in zip((X,Y),PATHS):
                branch={B for B in S if tuple(x>>(6*j) for x in B if x.bit_length()>6*j and x.bit_length()<=6*(j+1)) in loc}
                assert len(branch)*2==len(S)
                for a,c in path:
                    branch=step(branch,a<<(6*j),c<<(6*j),m); transitions+=1
                nxt.append(branch)
        frontier=nxt
    assert len(frontier)==2**m and all(len(S)==1 for S in frontier)
    leaves+=len(frontier)
    print(f'{m} copies: {len(init)} initial instruments, {len(frontier)} terminal branches')
print(f'{transitions} actual successor-set transitions; {leaves} terminal branches; all passed')
