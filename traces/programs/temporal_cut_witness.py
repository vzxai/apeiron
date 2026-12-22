from itertools import product
import random, time

def space_data(m):
    def join(a,b):
        va=[i for i in range(1<<m) if a>>i&1]
        vb=[i for i in range(1<<m) if b>>i&1]
        return sum(1<<i for i in {x^y for x in va for y in vb})
    S={1}
    for x in range(1,1<<m):
        S |= {join(a,1|(1<<x)) for a in list(S)}
    S=sorted(S,key=lambda a:(a.bit_count(),a))
    idx={a:i for i,a in enumerate(S)}
    J=[[idx[join(a,b)] for b in S] for a in S]
    dims=[a.bit_count().bit_length()-1 for a in S]
    sub=[[i for i,a in enumerate(S) if a&~b==0] for b in S]
    return S,J,dims,sub

def cuts(U,D,J,dim):
    T=len(U); rr=[]
    for t in range(T+1):
        b=h=r=0
        for j in range(t,T):
            b=J[b][U[j]]; bh=J[b][h]
            r+=dim[J[bh][D[j]]]-dim[bh]
            h=J[h][D[j]]
        rr.append(r)
    return rr

def test_schedule(U,D,data):
    S,J,dim,sub=data
    rr=cuts(U,D,J,dim)
    dp=dim.copy()
    for u,d in zip(reversed(U),reversed(D)):
        dp=[max(dim[i],min(dp[j] for j in sub[J[i][u]])) if S[d]&~S[J[i][u]]==0 else 999 for i in range(len(S))]
    assert min(dp)==max(rr),(U,D,rr,min(dp))
    reachable={i for i in range(len(S)) if dim[i]==rr[0]}
    for t,(u,d) in enumerate(zip(U,D)):
        reachable={j for i in reachable if S[d]&~S[J[i][u]]==0 for j in sub[J[i][u]] if dim[j]==rr[t+1]}
        assert reachable,(U,D,rr,t)

start=time.time(); results=[]
for m in (2,3):
    data=space_data(m); n=len(data[0]); count=0
    for u1,d1,u2,d2 in product(range(n),repeat=4):
        test_schedule([u1,u2],[d1,d2],data); count+=1
    results.append((m,n,count)); print(results[-1],flush=True)
data=space_data(4); rng=random.Random(20261219)
for k in range(3000):
    T=rng.randrange(3,8)
    U=[rng.randrange(len(data[0])) for _ in range(T)]
    D=[rng.randrange(len(data[0])) for _ in range(T)]
    test_schedule(U,D,data)
results.append((4,len(data[0]),3000)); print(results[-1],flush=True)
print('all checks passed; seconds',round(time.time()-start,2))
