"""Exact persistent-jurisdiction certificate and independent refinement.
Policies are bitsets indexed by vocabulary bitmasks. Python standard library.
"""
from itertools import product
from random import Random

class Model:
    def __init__(self,n):
        self.n=n; self.v=1<<n; self.X=self.v-1; self.full=(1<<self.v)-1
        self.down=[sum(1<<u for u in range(self.v) if u&t==u) for t in range(self.v)]
        self.policies=[p for p in range(1,self.full+1,2) if all(not(p>>t&1) or self.down[t]&p==self.down[t] for t in range(self.v))]
        self.idx={p:i for i,p in enumerate(self.policies)}
        self.maxima={p:sum(1<<t for t in range(self.v) if p>>t&1 and not any(t!=u and t&u==t and p>>u&1 for u in range(self.v))) for p in self.policies}
        self.B={p:sum(1<<t for t in range(self.v) if not(p>>t&1 or p>>(self.X^t)&1)) for p in self.policies}
        self.grants=[[self.idx[p|g] for g in self.policies] for p in self.policies]
    def retained(self,ops,R):
        r=0
        for i,(g,l,j) in enumerate(ops):
            present=bool(R>>i&1)
            r |= self.maxima[g] # dissolution can re-expose any generation guard
            r |= self.maxima[l] & (~g if not present else self.full)
            mask=l if present else g|l
            r |= sum(1<<t for t in range(self.v) if j>>t&1 and not(j>>(self.X^t)&1) and not(mask>>t&1))
        return r
    def cert(self,p,R,ops):
        return R,self.B[p],p&self.retained(ops,R)
    def machine(self,ops):
        states=list(product(self.policies,range(1<<len(ops))))
        ids={s:i for i,s in enumerate(states)}
        obs=[]; succ=[]
        for p,R in states:
            gen=tuple(i for i,(g,l,j) in enumerate(ops) if not R>>i&1 and p&g==g)
            exe=tuple(i for i,(g,l,j) in enumerate(ops) if R>>i&1 and p&l==l)
            obs.append((R,self.B[p],gen,exe))
            row=[ids[(self.policies[k],R)] for k in self.grants[self.idx[p]]]
            for i,(g,l,j) in enumerate(ops):
                row.extend([ids[(p,R|(1<<i))] if i in gen else -1,
                            ids[(p&j,R)] if i in exe else -1,
                            ids[(p,R&~(1<<i))] if R>>i&1 else -1])
            succ.append(row)
        return states,obs,succ

def classes(values):
    d={}; out=[]
    for v in values:
        if v not in d: d[v]=len(d)
        out.append(d[v])
    return out

def verify(model,ops):
    states,obs,succ=model.machine(ops)
    c=classes(obs); depth=0
    while True:
        new=classes((c[i],tuple(c[j] if j>=0 else -1 for j in row)) for i,row in enumerate(succ))
        if c==new: break
        c=new; depth+=1
    predicted=classes(model.cert(p,R,ops) for p,R in states)
    assert c==predicted,(model.n,ops,depth)
    assert depth<=3
    return depth,len(states),len(set(c))

def main():
    rng=Random(82731)
    for n in (2,3,4):
        m=Model(n); ps=m.policies
        configurations=[]
        if n==2:
            configurations.extend((a,) for a in product(ps,repeat=3))
            configurations.extend(tuple(tuple(rng.choice(ps) for _ in range(3)) for _ in range(2)) for _ in range(120))
        else:
            configurations.extend(tuple(tuple(rng.choice(ps) for _ in range(3)) for _ in range(r)) for r in (1,2) for _ in range(160 if n==3 else 35))
        ds=[]; states=0
        for ops in configurations:
            d,num,_=verify(m,ops); ds.append(d); states+=num
        print(f'n={n} configurations={len(configurations)} state_instances={states} max_depth={max(ds)}')
    m=Model(4)
    # a=1,b=2,c=4,d=8; same two-step guarded witness,
    # now production is a distinct persistent transition.
    p0=m.down[12]|m.down[1]|m.down[2]; p1=p0|m.down[3]
    ops=((m.down[5],1,m.down[3]),)
    states,obs,succ=m.machine(ops); ids={s:i for i,s in enumerate(states)}
    a,b=ids[(p0,0)],ids[(p1,0)]
    c=classes(obs); trace=[]
    for depth in range(4):
        trace.append(c[a]==c[b])
        c=classes((c[i],tuple(c[j] if j>=0 else -1 for j in row)) for i,row in enumerate(succ))
    assert trace==[True,True,True,False]
    assert verify(m,ops)[0]==3
    print('Sharp witness, equivalent at depths 0,1,2,3:',trace)
    # A produced operator can expose a bit masked by its generation guard.
    m=Model(3); p0=m.down[6]; p1=p0|m.down[1]
    ops=((m.down[3],1,m.down[1]),)
    assert m.cert(p0,0,ops)==m.cert(p1,0,ops)
    assert m.cert(p0,1,ops)!=m.cert(p1,1,ops)
    verify(m,ops)
    print('Guard-masking witness verified before and after operator production.')

if __name__=='__main__': main()
