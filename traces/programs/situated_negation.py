"""Exact finite verification of situated nonmonotonicity compression.
A family is a bitset of histories, each history itself a bitset of n facts.
No dependencies beyond the Python standard library.
"""
def prepare(n):
    hs=range(1<<n)
    rows=[]
    for s in sorted(hs,key=int.bit_count):
        lo=[]; hi=[]
        for h in hs:
            lo.append(sum(1<<g for g in hs if g & ~h == 0 and (g^h)&s==0))
            hi.append(sum(1<<g for g in hs if h & ~g == 0 and (g^h)&s==0))
        rows.append((s,s.bit_count(),lo,hi))
    return rows


def levels(f,n,rows):
    L=[0]*(n+1); U=[0]*(n+1)
    for s,k,lo,hi in rows:
        for h in range(1<<n):
            bit=1<<h
            if f&bit:
                if f&lo[h]==bit: L[k]|=bit
                if f&hi[h]==bit: U[k]|=bit
    for k in range(1,n+1):
        L[k]|=L[k-1]; U[k]|=U[k-1]
    return [(a,b) for a,b in zip(L,U)]


def image(f,n,x,insert):
    out=0
    for h in range(1<<n):
        if f>>h&1: out|=1<<((h|x) if insert else (h&~x))
    return out


def probe_signature(f,n,rows,k):
    # Universal failure of complement of downset; possible success of upset.
    return tuple((bool(f&lo[h]),bool(f&hi[h]))
                 for s,j,lo,hi in rows if j<=k for h in range(1<<n))


def verify(n):
    rows=prepare(n); end=1<<(1<<n); maxk=n//2
    cache=[None]+[levels(f,n,rows) for f in range(1,end)]
    distinct=[set() for _ in range(maxk+1)]
    checks=updates=0
    for f in range(1,end):
        for k in range(maxk+1):
            l,u=cache[f][k]; rep=l|u
            distinct[k].add(rep)
            assert cache[rep][k]==(l,u)
            assert probe_signature(f,n,rows,k)==probe_signature(rep,n,rows,k)
            checks+=1
            if k==maxk: assert rep==f
            if n<=3:
                for i in range(n):
                    for ins in (False,True):
                        assert cache[image(f,n,1<<i,ins)][k]==cache[image(rep,n,1<<i,ins)][k]
                        updates+=1
    print('n=',n,'families=',end-1,'distinct=',[len(x) for x in distinct],
          'response checks=',checks,'update checks=',updates,flush=True)
    return checks,updates


def strict_witness(h):
    n=2*h; rows=prepare(n)
    base=sum(1<<g for g in range(1<<n) if g.bit_count() in (h-1,h+1))
    mids=[g for g in range(1<<n) if g.bit_count()==h]
    families=[base|sum(1<<mids[i] for i in range(len(mids)) if mask>>i&1)
              for mask in range(1<<len(mids))] if len(mids)<=6 else [base,*(base|1<<g for g in mids)]
    for f in families:
        lev=levels(f,n,rows)
        assert lev[h-1][0]|lev[h-1][1]==base
        assert lev[h][0]|lev[h][1]==f
    print('strict depth',h,'optional histories',len(mids),'families checked',len(families),flush=True)

if __name__=='__main__':
    for n in (2,3,4): verify(n)
    for h in (1,2,3): strict_witness(h)
