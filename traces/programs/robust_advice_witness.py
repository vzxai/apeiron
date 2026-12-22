#!/usr/bin/env python3
"""Exact finite checks for explicit Hamming advice and robust witness preparation.
Python standard library only. Run: python robust_advice_witness.py
All vectors/matrices are over a prime field. The tests are deterministic.
"""
from itertools import product
from random import Random
from math import log2


def projective_columns(p, h):
    for i in range(h):
        for tail in product(range(p), repeat=h-i-1):
            yield (0,)*i + (1,) + tail


def dot(a, b, p):
    return sum(x*y for x,y in zip(a,b)) % p


def row_times(a, M, p):
    return tuple(sum(x*M[i][j] for i,x in enumerate(a) if x) % p
                 for j in range(len(M[0])))


def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


class HammingBlock:
    def __init__(self, p, h):
        self.p, self.h = p, h
        self.cols = list(projective_columns(p,h))
        self.m = len(self.cols)
        self.parity = [self.cols.index(tuple(int(i==j) for j in range(h)))
                       for i in range(h)]
        self.info = [j for j in range(self.m) if j not in self.parity]
        self.lookup = {tuple(a*x % p for x in v):(j,a)
                       for j,v in enumerate(self.cols) for a in range(1,p)}
        assert len(self.lookup)==p**h-1

    def syndrome(self, x):
        return tuple(sum(a*v[i] for a,v in zip(x,self.cols)) % self.p
                     for i in range(self.h))

    def encode(self, x):
        c = list(x)
        syn = self.syndrome(x)
        if any(syn):
            j,a = self.lookup[syn]
            c[j] = (c[j]-a)%self.p
        return tuple(c[j] for j in self.info)

    def decode(self, msg):
        c=[0]*self.m
        for j,a in zip(self.info,msg): c[j]=a
        syn=self.syndrome(c)
        for i,j in enumerate(self.parity): c[j]=(-syn[i])%self.p
        return tuple(c)


class Quantizer:
    def __init__(self,p,t,u):
        assert 1<=u<=t
        h=1
        while u*((p**(h+1)-1)//(p-1))<=t: h+=1
        self.p,self.t,self.u,self.h=p,t,u,h
        self.block=HammingBlock(p,h)
        self.m=self.block.m
        self.info=t-u*h
        assert self.m*u<=t and self.info>=0

    def encode(self,x):
        out=[]
        for i in range(self.u):
            out.extend(self.block.encode(x[i*self.m:(i+1)*self.m]))
        out.extend(x[self.u*self.m:])
        assert len(out)==self.info
        return tuple(out)

    def decode(self,msg):
        d=self.m-self.h
        out=[]
        for i in range(self.u): out.extend(self.block.decode(msg[i*d:(i+1)*d]))
        out.extend(msg[self.u*d:])
        assert len(out)==self.t
        return tuple(out)


def pivots_of_columns(B,p):
    """Greedy column-basis selection, with echelon vectors."""
    s,t=len(B),len(B[0])
    basis={}; P=[]
    for j in range(t):
        v=[B[i][j] for i in range(s)]
        for k,w in sorted(basis.items()):
            a=v[k]
            if a: v=[(x-a*y)%p for x,y in zip(v,w)]
        if any(v):
            k=next(i for i,x in enumerate(v) if x)
            a=pow(v[k],-1,p)
            basis[k]=[a*x%p for x in v]
            P.append(j)
    return P


def solve_coeff(B,P,v,p):
    """Express v in independent columns of B, by Gaussian elimination."""
    r=len(P); s=len(B)
    if not r:
        assert not any(v)
        return []
    A=[[B[i][j] for j in P]+[v[i]] for i in range(s)]
    for k in range(r):
        j=next(i for i in range(k,s) if A[i][k])
        A[k],A[j]=A[j],A[k]
        z=pow(A[k][k],-1,p)
        A[k]=[x*z%p for x in A[k]]
        for i in range(s):
            if i!=k and A[i][k]:
                a=A[i][k]; A[i]=[(x-a*y)%p for x,y in zip(A[i],A[k])]
    assert all(not any(row) for row in A[r:])
    return [A[k][-1] for k in range(r)]


def robust_prepare(B,p,G=None):
    """Return C, inverse-transformed witness basis, pivots, reps, operations.
    B is an arbitrary coefficient matrix in the supplied inherited basis G.
    C starts at identity; B C is maintained by actual column operations.
    G is maintained by inverse elementary row operations, without copying in use.
    """
    s,t=len(B),len(B[0]); A=[list(row) for row in B]
    C=eye(t); G=eye(t) if G is None else [list(row) for row in G]
    P=pivots_of_columns(B,p); PS=set(P)
    groups={}
    for j in range(t):
        v=tuple(B[i][j] for i in range(s))
        if j not in PS and any(v): groups.setdefault(v,[]).append(j)
    ops=[]
    def add(i,j,a):
        # C <- C (I+a E_ij), G <- (I-a E_ij) G.
        assert i!=j and a%p
        a%=p
        for row in A: row[j]=(row[j]+a*row[i])%p
        for row in C: row[j]=(row[j]+a*row[i])%p
        G[i]=[(x-a*y)%p for x,y in zip(G[i],G[j])]
        ops.append((i,j,a))
    reps=[]
    for v,js in groups.items():
        for k in range(len(js)-1,0,-1): add(js[k-1],js[k],-1)
        reps.append(js[0])
    for v,js in groups.items():
        for i,a in zip(P,solve_coeff(B,P,v,p)):
            if a: add(i,js[0],-a)
    r=len(P); g=len(reps)
    assert len(ops)<=t+r*g
    assert g<=p**r-1
    assert all(A[i][j]==0 for i in range(s) for j in range(t) if j not in PS)
    assert all(sum(x!=0 for x in C[i])<=2 for i in range(t) if i not in PS)
    exc=PS|set(reps)
    assert all(C[i][j]==0 for i in PS for j in range(t) if j not in exc)
    assert all(tuple(A[i])==row_times(B[i],C,p) for i in range(s))
    return C,G,P,reps,ops


def correction_restore(xcoeff,G,target,p):
    """Actually perform one acquisition's witness changes and undo them."""
    a=list(xcoeff); i=next(j for j,z in enumerate(a) if z)
    before=tuple(G[i]); ops=[]
    inv=pow(a[i],-1,p)
    for j,z in enumerate(a):
        if j==i or not z: continue
        lam=z*inv%p
        G[i]=[(x+lam*y)%p for x,y in zip(G[i],G[j])]
        ops.append((j,lam))
    assert tuple(a[i]*x%p for x in G[i])==tuple(target)
    for j,lam in reversed(ops):
        G[i]=[(x-lam*y)%p for x,y in zip(G[i],G[j])]
    assert tuple(G[i])==before
    return 2*len(ops)


def test_blocks():
    count=0
    for p,h in [(2,1),(2,2),(2,3),(3,1),(3,2),(5,1),(5,2),(7,1)]:
        B=HammingBlock(p,h); fibers={}
        for x in product(range(p),repeat=B.m):
            msg=B.encode(x); c=B.decode(msg)
            assert not any(B.syndrome(c))
            assert sum(a!=b for a,b in zip(x,c))<=1
            assert len(msg)==B.m-h
            fibers[msg]=fibers.get(msg,0)+1; count+=1
        assert len(fibers)==p**(B.m-h)
        assert set(fibers.values())=={p**h}
    return count


def test_quantizers(rng):
    count=0
    for p in (2,3,5,7):
        for t in (1,2,3,7,16,31,64,127,256):
            for u in sorted({1,max(1,t//7),max(1,t//2),t}):
                Q=Quantizer(p,t,u)
                for _ in range(12):
                    x=tuple(rng.randrange(p) for _ in range(t))
                    msg=Q.encode(x); c=Q.decode(msg)
                    assert len(msg)==t-u*Q.h
                    assert sum(a!=b for a,b in zip(x,c))<=u
                    assert Q.encode(c)==msg
                    count+=1
    return count


def test_preparations(rng):
    cases=ops=checks=restore=0
    for p in (2,3,5,7):
        for t in (4,8,16,32,64,128):
            for s in sorted({1,min(2,t),min(4,t)}):
                for mode in range(4):
                    if mode==0: B=[[0]*t for _ in range(s)]
                    elif mode==1: B=[[rng.randrange(p) for _ in range(t)] for _ in range(s)]
                    elif mode==2:
                        v=[rng.randrange(p) for _ in range(s)]
                        B=[[v[i] if j%5 else 0 for j in range(t)] for i in range(s)]
                    else:
                        templates=[tuple(rng.randrange(p) for _ in range(s)) for _ in range(4)]
                        cs=[rng.choice(templates) for _ in range(t)]
                        B=[list(row) for row in zip(*cs)]
                    C,G,P,reps,word=robust_prepare(B,p)
                    cases+=1; ops+=len(word)
                    for _ in range(16):
                        i=rng.randrange(s); e=[0]*t
                        if _==0: pos=P  # deliberately concentrate error on pivots
                        elif _==1: pos=list(range(t))
                        else: pos=rng.sample(range(t),rng.randrange(t+1))
                        for j in pos: e[j]=rng.randrange(1,p)
                        x=tuple((a+b)%p for a,b in zip(B[i],e))
                        a=row_times(x,C,p)
                        assert sum(z!=0 for z in a)<=2*len(pos)+len(P)+len(reps)
                        assert row_times(a,G,p)==x
                        checks+=1
                        if any(x):
                            restore+=correction_restore(a,G,x,p)
    return cases,ops,checks,restore


def test_end_to_end(rng):
    cases=total_batches=total_requests=total_work=0
    for p in (2,3,5,7):
        for t in (8,16,32,64):
            for u in sorted({max(1,t//max(1,int(log2(t)/log2(p)))),max(1,t//2)}):
                Q=Quantizer(p,t,u)
                s=1
                while p**(s+1)<=u: s+=1
                L=t+3; G=eye(t); work=0; msglen=0
                # Arbitrary, nonuniform requests, including repeated requests.
                reqs=[]
                for j in range(L):
                    if j%4==0 and reqs: x=reqs[-1]
                    else:
                        x=tuple(rng.randrange(p) for _ in range(t))
                        if not any(x): x=(1,)+(0,)*(t-1)
                    reqs.append(x)
                # Maintain coefficient map T from original basis to current basis.
                T=eye(t)
                for start in range(0,L,s):
                    xs=reqs[start:start+s]
                    coords=[row_times(x,T,p) for x in xs]
                    msgs=[Q.encode(x) for x in coords]
                    B=[Q.decode(msg) for msg in msgs]
                    C,G,P,reps,word=robust_prepare(B,p,G)
                    T=[list(row_times(row,C,p)) for row in T]
                    work+=len(word); msglen+=sum(map(len,msgs)); total_batches+=1
                    for x,a in zip(xs,coords):
                        a=row_times(a,C,p)
                        assert sum(z!=0 for z in a)<=2*u+len(P)+len(reps)
                        work+=correction_restore(a,G,x,p)
                        total_requests+=1
                assert msglen==L*(t-u*Q.h)
                assert work <= ((L+s-1)//s)*(t+s*(p**s-1))+2*L*(2*u+s+p**s-1)
                cases+=1; total_work+=work
    return cases,total_batches,total_requests,total_work



def test_noisy_frontier():
    """Independent exact BFS and enumeration of every possible error vector."""
    states=checks=transcripts=0
    for t in range(2,6):
        initial=tuple(1<<i for i in range(t))
        seen={initial}; frontier={initial}
        probs=[(0,1),(1,10),(1,4),(2,5),(1,2)]
        distributions=[]
        for a,d in probs:
            dist=[]
            for e in range(1<<t):
                k=e.bit_count()
                dist.append((((1<<t)-1)^e,a**k*(d-a)**(t-k)))
            distributions.append(dist)
        best=[None]*len(probs)
        for P in range(t):
            for C in frontier:
                states+=1
                supports=[sum((x&c).bit_count()%2 for c in C) for x in range(1<<t)]
                for i,dist in enumerate(distributions):
                    val=sum(supports[x]*prob for x,prob in dist)
                    if best[i] is None or val<best[i]: best[i]=val
                    transcripts+=len(dist)
            for i,(a,d) in enumerate(probs):
                expected=t*(d-a)*d**(t-1)-P*(d-a)*(d-2*a)*d**(t-2)
                assert best[i]==expected,(t,P,a,d,best[i],expected)
                checks+=1
            if P+1<t:
                nxt=set()
                for C in frontier:
                    for i in range(t):
                        for j in range(t):
                            if i==j: continue
                            D=list(C); D[j]^=D[i]; D=tuple(D)
                            if D not in seen: nxt.add(D)
                seen.update(nxt); frontier=nxt
    return states,checks,transcripts


def main():
    rng=Random(20261219)
    print('exhaustive Hamming block vectors:',test_blocks())
    print('product quantization round trips:',test_quantizers(rng))
    cases,ops,checks,restore=test_preparations(rng)
    print('arbitrary-rank preparations:',cases)
    print('elementary preparation operations:',ops)
    print('adversarial/mixed residual comparisons:',checks)
    print('correction/restoration elementary operations:',restore)
    cases,batches,requests,work=test_end_to_end(rng)
    print('end-to-end sequence configurations:',cases)
    print('end-to-end batches:',batches)
    print('end-to-end exact services:',requests)
    print('end-to-end preparation/correction/restoration operations:',work)
    states,checks,transcripts=test_noisy_frontier()
    print('exact noisy-frontier BFS states:',states)
    print('exact noisy-frontier budget comparisons:',checks)
    print('enumerated noise outcomes:',transcripts)
    print('All assertions passed.')

if __name__=='__main__': main()
