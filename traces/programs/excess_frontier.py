from itertools import product
from math import ceil

def inv(word, mod):
    return [(i,j,-a%mod) for i,j,a in reversed(word)]

def power2(x):
    return 1 << (max(1,x)-1).bit_length()

def layers(n,k,h):
    R=power2(n); h=min(R,power2(h))
    assert h**k*n>=R*R or h==R
    a=[h]; left=R//h
    for _ in range(k-2):
        v=min(h,left); a.append(v); left//=v
    b=left
    assert b<=h
    # Stage 0 coordinates x1,...,x(k-1),u; stage 1 drops x1 and adds v.
    sizes=a+[b]
    src=list(product(*[range(z) for z in sizes]))
    middle=list(product(*[range(z) for z in a[1:]],range(b),range(b)))
    M=len(middle); assert M<=n
    maps=[{x:i for i,x in enumerate(src)}]+[{x:i for i,x in enumerate(middle)} for _ in range(k-1)]+[{x:i for i,x in enumerate(src)}]
    edges=[[] for _ in range(k)]
    for x in src[:n]:
        for v in range(b):
            y=x[1:]+(v,)
            edges[0].append((maps[0][x],maps[1][y]))
    for j in range(1,k-1):
        for x in middle:
            for v in range(a[j]):
                y=x[:j-1]+(v,)+x[j:]
                edges[j].append((maps[j][x],maps[j+1][y]))
    for x in src[:n]:
        for u in range(b):
            y=x[1:-1]+(u,x[-1])
            edges[-1].append((maps[-2][y],maps[-1][x]))
    # Count actual path multiplicities over the integers.
    for i in range(n):
        v={i:1}
        for ed in edges:
            w={}
            for a0,b0 in ed:
                w[b0]=w.get(b0,0)+v.get(a0,0)
            v=w
        assert [v.get(j,0) for j in range(n)]==[1]*n
    return edges,M,h

def exact_block(S,T,scratch,k,h,p,alpha,mod):
    n=max(len(S),len(T)); assert len(S)==len(T)==n
    if n==1: return [(S[0],T[0],alpha%mod)]
    edges,M,h=layers(n,k,h)
    assert len(scratch)>=(k-1)*M
    ids=[S]+[scratch[j*M:(j+1)*M] for j in range(k-1)]+[T]
    words=[]
    for j,ed in enumerate(edges):
        coef=p if j<k-1 else alpha//p**(k-1)
        words.append([(ids[j][a],ids[j+1][b],coef%mod) for a,b in ed])
    X=words[0]; F=sum(words[1:-1],[]); Z=words[-1]
    Q=F+Z+inv(F,mod)
    return X+Q+inv(X,mod)+inv(Q,mod)

def apply(n,word,mod):
    cols=[{i:1} for i in range(n)]
    for i,j,a in word:
        assert a%mod and i!=j
        for k,v in list(cols[i].items()):
            t=(cols[j].get(k,0)+a*v)%mod
            if t: cols[j][k]=t
            else: cols[j].pop(k,None)
    return cols

def check(n,word,mod,S,T,alpha):
    cols=apply(n,word,mod)
    expected=[{j:1} for j in range(n)]
    for j in T:
        for i in S: expected[j][i]=alpha%mod
    assert cols==expected

def groups(r,b):
    return [[i for i in range(r) if i%b==j] for j in range(b)]

def preparation(r,b,d,p,h):
    mod=p**(d+1); gs=groups(r,b); S=[g[0] for g in gs]; T=[r+i for i in S]
    scratch=[i for i in range(2*r) if i not in S+T]
    G=[(i,g[0],p) for g in gs for i in g[1:]]
    Q=[(r+g[0],r+i,p) for g in gs for i in g[1:]]
    a=p**(d-2); c=p**(d-1)-a; z=p**d-2*p**(d-1)+a
    def block(alpha):
        if d==3: return [(i,j,alpha%mod) for i in S for j in T]
        return exact_block(S,T,scratch,d-2,h,p,alpha,mod)
    # Current diagonal state (G^x,Q^-y); each cross block adds G^x B Q^y after final restoration.
    return block(z)+G+block(c)+inv(Q,mod)+block(a)+inv(G,mod)+block(c)+Q

def main():
    count=work=0
    for p in (2,3,5):
        for d in range(3,8):
            for r in (4,7,12,23,40,65):
                for b in range(1,min(9,r//(d-1))+1):
                    h=power2(max(2,ceil(r/b)))
                    word=preparation(r,b,d,p,h)
                    check(2*r,word,p**(d+1),range(r),range(r,2*r),p**d)
                    count+=1; work+=len(word)
    print('verified full preparations',count,'elementary operations',work)
    count=work=0
    for p in (2,3):
        for k in range(2,6):
            for n in range(2,23):
                R=power2(n)
                for h in (2,4,8,16,32):
                    if h>R or h**k*n<R*R: continue
                    mod=p**(k+3); alpha=(p+1)*p**k
                    S=list(range(n)); T=list(range(n,2*n)); scratch=list(range(2*n,(k+1)*n))
                    word=exact_block(S,T,scratch,k,h,p,alpha,mod)
                    check((k+1)*n,word,mod,S,T,alpha)
                    count+=1;work+=len(word)
    print('verified exact lower-valuation blocks',count,'elementary operations',work)
if __name__=='__main__': main()
