"""Exact monotone-transfer verifier for eight-band subset-sum gadgets.
No numerical approximations or guessed reachability.  Run with Python 3.
The compiler itself never enumerates capacities; the verifier does so for
small instances.  The projected SAT reduction is checked independently.
"""
from itertools import product
from collections import Counter

PAIRS = [(0,1),(2,3),(4,5)]
PRIMES = (2,3,5,7,11,13,17,19)
K=323; J=6289

class Compiler:
    def __init__(self):
        self.base=[0]*8; self.events=[]; self.live=PAIRS[0]; self.M=0
    def obs(self, coords, relative):
        coords=tuple(coords)
        assert len(set(coords))==len(coords) and relative>=0
        self.events.append((coords,relative+sum(self.base[i] for i in coords)))
    def reset(self,coords,value):
        for i in coords:
            self.obs((i,),value); self.base[i]+=value
    def add(self,w):
        assert w>0
        start=len(self.events)
        W=1<<(w-1).bit_length(); r=W.bit_length()-1
        A,D=[p for p in PAIRS if p!=self.live]
        self.obs(A,1)
        width=1
        for _ in range(r):
            a,b=A; d,e=D
            self.obs((a,6),width); self.obs((a,7),width)
            self.obs((6,7,d),2*width); self.obs(D,2*width)
            self.obs((6,7,d),2*width)
            self.obs((a,6),width); self.obs((a,7),width); self.obs(A,width)
            self.reset((*A,6,7),width)
            A,D=D,A; width*=2
        assert width==W
        z,zb=A; y,yb=D
        self.obs(D,w); self.obs((y,zb,6),W); self.obs((yb,z,7),W)
        self.obs(D,w); self.obs(A,W)
        self.reset((*A,6,7),W)
        x,xb=self.live; d,db=A; M=self.M
        self.obs((xb,yb,d),M+w); self.obs(A,M+w)
        self.obs((xb,yb,d),M+w); self.obs(self.live,M); self.obs(D,w)
        self.reset(self.live,M); self.reset(D,w)
        self.live=A; self.M+=w
        assert len(self.events)-start==19+12*r
        return W
    def restrict(self,lo,hi):
        assert 0<=lo<=hi<=self.M
        x,xb=self.live
        self.obs((x,6),hi); self.obs((xb,7),self.M-lo)
        self.obs(self.live,self.M); self.reset((6,7),self.M)
    def expected(self,S):
        x,xb=self.live; ret=set()
        for val in S:
            a=self.base.copy(); a[x]+=val; a[xb]+=self.M-val
            ret.add(tuple(a))
        return ret

def step(states,coords,target,N):
    out=set()
    for state in states:
        left=target-sum(state[i] for i in coords)
        if left<0: continue
        a=list(state)
        def visit(j,left):
            i=coords[j]
            if j==len(coords)-1:
                if left<=N-state[i]:
                    a[i]=state[i]+left; out.add(tuple(a))
                return
            for d in range(min(left,N-state[i])+1):
                a[i]=state[i]+d; visit(j+1,left-d)
        visit(0,left)
    return out

def verify(weights,window=None):
    c=Compiler(); states={(0,)*8}; S={0}; peak=1; steps=0
    N=(2*len(weights)+20)*sum(weights)
    for w in weights:
        old=len(c.events); c.add(w)
        for coords,target in c.events[old:]:
            states=step(states,coords,target,N); peak=max(peak,len(states)); steps+=1
        S=S|{v+w for v in S}
        assert states==c.expected(S),(weights,w,len(states),len(S))
    if window:
        old=len(c.events); c.restrict(*window)
        for coords,target in c.events[old:]:
            states=step(states,coords,target,N); peak=max(peak,len(states)); steps+=1
        S={v for v in S if window[0]<=v<=window[1]}
        assert states==c.expected(S)
    for coords,_ in c.events:
        j=1
        for i in coords: j*=PRIMES[i]
        assert j<=J
        assert {i for i,p in enumerate(PRIMES) if j%p==0}==set(coords)
        assert {i for i,p in enumerate(PRIMES) if j%p==0 and j//p<=K}==set(coords)
    assert all(max(a)<=N for a in states)
    return steps,peak,len(states)

def sat_weights(n,clauses,projected):
    """Digits: variable columns then clause columns, base 10.
    Tag true choices of projected variables; unique tag per projected assignment.
    Return weights, target lower/upper endpoints."""
    B=1<<len(projected); tag={v:1<<j for j,v in enumerate(projected)}
    ws=[]
    for v in range(1,n+1):
        for truth in (False,True):
            z=10**(v-1)
            for j,clause in enumerate(clauses):
                z+=sum(l==(v if truth else -v) for l in clause)*10**(n+j)
            ws.append(B*z+(tag.get(v,0) if truth else 0))
    for j in range(len(clauses)):
        ws.extend((B*10**(n+j),2*B*10**(n+j)))
    t=sum(10**i for i in range(n))+sum(4*10**(n+j) for j in range(len(clauses)))
    return ws,B*t,B*t+B-1

def satcheck(n,clauses,proj):
    ws,lo,hi=sat_weights(n,clauses,proj)
    S={0}
    for w in ws: S|={x+w for x in S}
    actual={x-lo for x in S if lo<=x<=hi}
    expect=set()
    for bits in product((0,1),repeat=n):
        if all(any(bits[abs(l)-1]==(l>0) for l in c) for c in clauses):
            expect.add(sum(bits[v-1]<<j for j,v in enumerate(proj)))
    assert actual==expect
    return len(actual)

if __name__=='__main__':
    tests=[((1,),None),((2,),None),((3,),None),((5,),None),((1,2,3),None),((2,3,2),(2,5)),((2,2),(1,1)),((1,3,4),(3,5))]
    total=0
    for ws,win in tests:
        result=verify(ws,win); total+=result[0]
        print(ws,win,'events, peak, final =',result,flush=True)
    formulas=[(2,[(1,2)],(1,)),(2,[(1,),(-1,)],(1,)),(3,[(1,-2,3),(-1,2)],(1,3)),(3,[(1,2,3)],(1,2,3)),(2,[(1,),(2,)],()),(3,[(1,1,-2),(-3,)],(1,2))]
    for n,cl,pr in formulas:
        print('Projected SAT:',n,cl,pr,'count=',satcheck(n,cl,pr))
    print('Total exact transfer events:',total,'; assertions passed')
