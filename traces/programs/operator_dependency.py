from itertools import product
from random import Random
from collections import Counter

def subsets(n): return range(1<<n)
def down(t): return sum(1<<s for s in range(t+1) if s&t==s)
def policies(n):
    return [i for i in range(1,1<<(1<<n),2) if all(not(i>>t&1) or i&down(t)==down(t) for t in subsets(n))]
def maxima(I,n):
    return [t for t in subsets(n) if I>>t&1 and not any(t!=u and t&u==t and I>>u&1 for u in subsets(n))]
def covered(I,n):
    full=(1<<n)-1
    return sum(1<<t for t in subsets(n) if I>>t&1 or I>>(full^t)&1)
# operator = (generation policy, exercise policy, effect policy, generation prerequisites, exercise prerequisites)
def avoiding(R,t,ops):
    while True:
        S=R
        for a,(G,L,J,P,Q) in enumerate(ops):
            if not (G>>t&1) and P&R==P: S|=1<<a
        if S==R:return R
        R=S

def required(n,R,ops):
    full=(1<<n)-1; D=0
    for t in subsets(n):
        if t==0:continue
        C=avoiding(R,t,ops)
        for a,(G,L,J,P,Q) in enumerate(ops):
            # Self prerequisites for generation are excluded by model.
            if P&C==P and t in maxima(G,n):D|=1<<t
            if C>>a&1 and Q&C==Q:
                if t in maxima(L,n):D|=1<<t
                if J>>t&1 and not(J>>(full^t)&1) and not(L>>t&1):D|=1<<t
    return D

def machine(n,ops):
    pol=policies(n); m=len(ops)
    states=list(product(pol,range(1<<m))); ix={s:i for i,s in enumerate(states)}
    obs=[]; transitions=[]
    for I,R in states:
        row=[ix[I|K,R] for K in pol]; gen=ex=0
        for a,(G,L,J,P,Q) in enumerate(ops):
            b=1<<a
            g=not(R&b) and G&I==G and P&R==P
            e=bool(R&b) and L&I==L and Q&R==Q
            if g:gen|=b
            if e:ex|=b
            row.extend([ix[I,R|b] if g else -1,ix[I&J,R] if e else -1,ix[I,R&~b] if R&b else -1])
        obs.append((R,covered(I,n),gen,ex)); transitions.append(row)
    return states,obs,transitions

def classify(items):
    d={}; return [d.setdefault(i,len(d)) for i in items]
def refine(obs,trans):
    c=classify(obs); depth=0; layers=[c]
    while True:
        d=classify((c[i],tuple(c[j] if j>=0 else -1 for j in row)) for i,row in enumerate(trans))
        if d==c:return layers,depth
        c=d;depth+=1;layers.append(c)

def verify(n,ops):
    states,obs,trans=machine(n,ops)
    layers,depth=refine(obs,trans)
    ds=[required(n,R,ops) for R in range(1<<len(ops))]
    cert=classify((R,covered(I,n),I&ds[R]) for I,R in states)
    assert cert==layers[-1],(n,ops,depth,len(set(cert)),len(set(layers[-1])))
    # Directly verify newly necessary bits are supplied on production.
    count=0
    for R in range(1<<len(ops)):
        for a,(G,L,J,P,Q) in enumerate(ops):
            if not R>>a&1 and P&R==P:
                assert (ds[R|1<<a]&~ds[R])&~G==0
                count+=1
    return len(states),depth,count

def random_ops(n,m,rng):
    pol=policies(n)
    return [(rng.choice(pol),rng.choice(pol),rng.choice(pol),rng.randrange(1<<m)&~(1<<a),rng.randrange(1<<m)&~(1<<a)) for a in range(m)]

def chain(m):
    n=4; I0=down(12)|down(1)|down(2); I1=down(12)|down(3)
    full=(1<<(1<<n))-1
    ops=[(down(5) if a==0 else 1,1,down(3) if a==m-1 else full,0 if a==0 else 1<<(a-1),0) for a in range(m)]
    states,obs,trans=machine(n,ops); layers,depth=refine(obs,trans)
    i=states.index((I0,0)); j=states.index((I1,0))
    sep=next(d for d,c in enumerate(layers) if c[i]!=c[j])
    assert sep==m+2,(m,sep)
    return len(states),sep

if __name__=='__main__':
    rng=Random(731); counts=Counter()
    for n,m,trials in [(2,1,125),(2,2,120),(3,2,120),(3,3,100),(4,2,30),(4,3,15)]:
        for _ in range(trials):
            states,depth,updates=verify(n,random_ops(n,m,rng))
            counts['systems']+=1;counts['states']+=states;counts['updates']+=updates;counts['max_depth']=max(counts['max_depth'],depth)
        print(n,m,trials,dict(counts),flush=True)
    for m in range(1,6):print('chain',m,chain(m),flush=True)
