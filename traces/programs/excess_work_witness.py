"""Finite checks of tree preparation and the two-edge local obstruction.
Python standard library only. Run: python excess_work_witness.py
"""
from itertools import permutations, product
from random import Random


def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]

def apply(M, op, mod):
    i,j,a=op
    for row in M:
        row[j]=(row[j]+a*row[i])%mod

def inverse(ops,mod):
    return [(i,j,-a%mod) for i,j,a in reversed(ops)]

def gather(r,b,p):
    # Heap on b core vertices, leaves evenly attached.
    children=[[] for _ in range(r)]
    for u in range(1,b): children[(u-1)//2].append(u)
    for u in range(b,r): children[(u-b)%b].append(u)
    ht=[0]*r
    for v in reversed(range(r)):
        if children[v]: ht[v]=1+max(ht[u] for u in children[v])
    pre=[]; post=[]
    for v in range(r):
        for u in children[v]:
            a=p**ht[v]-p**(ht[v]-ht[u])
            if a: pre.append((u,v,a))
    for v in reversed(range(r)):
        for u in children[v]: post.append((u,v,p**(ht[v]-ht[u])))
    return pre+post,ht[0],children

def tree_check(r,b,p,d):
    mod=p**(d+1); n=2*r
    G,H,children=gather(r,b,p)
    assert d>=2*H+1
    S=eye(r)
    for op in G: apply(S,op,mod)
    for v in range(r):
        descendants=[]; stack=list(children[v])
        while stack:
            u=stack.pop(); descendants.append(u); stack.extend(children[u])
        h=0; level=[v]
        while any(children[u] for u in level):
            level=[w for u in level for w in children[u]]; h+=1
        assert [S[u][v] for u in range(r)]==[1 if u==v else p**h if u in descendants else 0 for u in range(r)]
    # Q = G^transpose on target block. Prefix target action Q^-1.
    Q=[(j+r,i+r,a) for i,j,a in reversed(G)]
    a11=p**(d-2*H); a10=p**(d-H)-a11; a01=a10
    a00=p**d-a10-a01-a11
    ops=[(0,r,a00)]+G+[(0,r,a10)]+inverse(Q,mod)+[(0,r,a11)]+inverse(G,mod)+[(0,r,a01)]+Q
    assert len(ops)==4*r+4*b-4
    M=eye(n)
    for op in ops: apply(M,op,mod)
    expected=eye(n)
    for i in range(r):
        for j in range(r,n): expected[i][j]=p**d
    assert M==expected
    return len(ops)


def local_checks():
    # Directed 4-cycle, u=0,v=1,w=2, with possible returns through 3.
    # E=0->1 and F=1->2 each occur twice, at equal valuation and opposite
    # leading residues. Other edges may occur once or twice. Test the
    # local lemma's premises directly, not by assuming a tree.
    rng=Random(1206); cases=0; premises=0; noncross=0
    for p,d in [(2,3),(2,4),(3,3),(3,4)]:
        mod=p**(d+1)
        for _ in range(18000):
            a,b=rng.randint(1,d-1),rng.randint(1,d-1)
            if a+b>=d: continue
            A=p**a*rng.randrange(1,p); B=p**b*rng.randrange(1,p)
            A2=(-A+p**(a+1)*rng.randrange(p**(d-a)))%mod
            B2=(-B+p**(b+1)*rng.randrange(p**(d-b)))%mod
            ops=[(0,1,A),(0,1,A2),(1,2,B),(1,2,B2)]
            for i,j in [(2,3),(3,0)]:
                for k in range(rng.randrange(3)):
                    ops.append((i,j,p*rng.randrange(1,p**d)))
            rng.shuffle(ops); M=eye(4)
            for op in ops: apply(M,op,mod)
            cases+=1
            # final coefficients on u->v and u->w must be divisible by p^d
            if M[0][1]%p**d or M[0][2]%p**d: continue
            premises+=1
            labs=[i for i,j,c in ops if i in (0,1)]
            assert labs not in ([0,1,0,1],[1,0,1,0])
            noncross+=1
            # If t=3, u->t is either zero or a times v->t (mod ring).
            # Use the actual first E coefficient, if E encloses F.
            first=next(c for i,j,c in ops if i==0)
            factor=first if labs==[0,1,1,0] else 0
            assert M[0][3]==factor*M[1][3]%mod
    return cases,premises,noncross

if __name__=='__main__':
    total=work=0
    for p in (2,3,5):
        for r in range(4,33):
            for b in range(1,r//2+1):
                d=2*(b.bit_length())+1
                work+=tree_check(r,b,p,d); total+=1
    print('tree configurations',total,'operations',work)
    print('local checks (sampled, premises, noncross)',local_checks())
