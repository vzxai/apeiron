"""Check depth-3 clean-chain lemma and grouped four-configuration constructions.
No dependencies outside the Python standard library.
"""
from itertools import permutations, product
from collections import Counter


def words(counts, prefix=()):
    if not sum(counts):
        yield prefix
    else:
        for i,c in enumerate(counts):
            if c:
                q=list(counts); q[i]-=1
                yield from words(q,prefix+(i,))


def chains():
    tested=valid=0
    for p in (2,3,5):
        for g in range(1,5):
            for w in words((2,2,g)):
                for gc in product(range(1,p),repeat=g):
                    # Products over F_p count leading coefficients on paths.
                    # E,F each have two opposite leading coefficients.
                    s=[0,0,0]; z=[1,0,0,0]; y=[1,0,0]
                    for label in w:
                        a= (1 if s[label]==0 else -1) if label<2 else gc[s[2]]
                        s[label]+=1
                        z[label+1]=(z[label+1]+a*z[label])%p
                        if label>=1:
                            y[label]=(y[label]+a*y[label-1])%p
                    tested+=1
                    if z[2]==y[2]==0:
                        valid+=1
                        assert z[3]==0,(p,w,gc,z,y)
    return tested,valid


def group_build(r,b,p,d):
    n=2*r; mod=p**(d+1)
    cols=[{i:1} for i in range(n)]
    work=depth=0
    def layer(ops):
        nonlocal work,depth
        if not ops:return
        used=set()
        for i,j,a in ops:
            assert i!=j and i not in used and j not in used
            used.update((i,j)); assert a%p==0 and a%mod
            for k,v in list(cols[i].items()):
                z=(cols[j].get(k,0)+a*v)%mod
                if z:cols[j][k]=z
                else:cols[j].pop(k,None)
        work+=len(ops);depth+=1
    def schedule(ops):
        rounds=[]; touched=[]
        for i,j,a in ops:
            for l,s in zip(rounds,touched):
                if i not in s and j not in s:
                    l.append((i,j,a));s.update((i,j));break
            else:
                rounds.append([(i,j,a)]);touched.append({i,j})
        for l in rounds:layer(l)
    groups=[list(range(i,r,b)) for i in range(b)]
    src=[g[0] for g in groups]; tgt=[r+g[0] for g in groups]
    def switch_s(sign):schedule([(i,g[0],sign*p) for g in groups for i in g[1:]])
    # Current target action Q^{-1} for configuration 1, hence row Q in final product.
    def switch_t(sign):schedule([(r+g[0],r+i,-sign*p) for g in groups for i in g[1:]])
    def cross(a):
        a%=mod
        if d==3:
            for k in range(b):layer([(src[i],tgt[(i+k)%b],a) for i in range(b)])
        else:
            # all-ones cross block of valuation >=2 using one root as hub
            h=src[0]; assert a% (p*p)==0
            c=a//p
            schedule([(i,h,p) for i in src[1:]])
            schedule([(h,j,c) for j in tgt])
            schedule([(i,h,-p) for i in src[1:]])
            schedule([(h,j,a-c) for j in tgt])
    a11=p**(d-2);a10=p**(d-1)-a11;a01=a10;a00=p**d-a10-a01-a11
    cross(a00);switch_s(1);cross(a10);switch_t(1);cross(a11);switch_s(-1);cross(a01);switch_t(-1)
    for j,col in enumerate(cols):
        expected={j:1}
        if j>=r:expected.update({i:p**d for i in range(r)})
        assert col==expected,(r,b,p,d,j,col)
    expect=4*(r-b)+4*(b*b if d==3 else 4*b-2)
    assert work==expect
    return work,depth

if __name__=='__main__':
    print('local histories, qualifying:',chains())
    count=work=0
    for p in (2,3,5):
        for d in (3,4,5):
            for r in range(2,25):
                for b in range(1,r+1):
                    w,t=group_build(r,b,p,d);count+=1;work+=w
    print('construction cases:',count,'elementary modifications:',work)
    for r in (16,64,256):
        b=int(r**.5)
        for d in (3,4):print('r,b,d,work,depth:',r,b,d,*group_build(r,b,2,d))
