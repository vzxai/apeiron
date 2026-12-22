"""Finite checks for exact restricted preparation profiles and three-request separation."""
from itertools import combinations_with_replacement, product
from math import comb


def rank(xs):
    piv = {}
    for x in xs:
        while x:
            j = x.bit_length()-1
            if j in piv: x ^= piv[j]
            else:
                piv[j] = x
                break
    return len(piv)


def gaussian(k,j):
    a=b=1
    for i in range(j):
        a *= (1 << (k-i))-1
        b *= (1 << (j-i))-1
    return a//b


def count(t,k):
    return sum((-1)**(k-j)*2**((k-j)*(k-j-1)//2)*gaussian(k,j)*comb(t+(1<<j)-1,(1<<j)-1) for j in range(k+1))


def mult(xs,k):
    return tuple(xs.count(a) for a in range(1<<k))


def support(xs,u):
    return sum((x&u).bit_count()%2 for x in xs)


def recover(xs,k):
    t=len(xs)
    coeff=[t-2*support(xs,u) for u in range(1<<k)]
    return tuple(sum((-1)**((u&a).bit_count()%2)*coeff[u] for u in range(1<<k))//(1<<k) for a in range(1<<k))


def successors(xs,k):
    out=set()
    for i in range(len(xs)):
        for j in range(len(xs)):
            if i==j: continue
            ys=list(xs); ys[j]^=ys[i]
            out.add(mult(ys,k))
    return out


def quotient_successors(m):
    out=set()
    for a,na in enumerate(m):
        for b,nb in enumerate(m):
            if not na or not nb or (a==b and na<2): continue
            z=list(m); z[b]-=1; z[a^b]+=1
            out.add(tuple(z))
    return out


def extensions(m,k):
    # Append one new labeled request coordinate, quotienting by old position permutations.
    total=0
    for split in product(*(range(n+1) for n in m)):
        xs=[]
        for a,n in enumerate(m):
            xs += [a]*(n-split[a])+[a+(1<<k)]*split[a]
        total+=rank(xs)==k+1
    return total


def support_set(block):
    return sum(1<<i for i in block)


def family(s,d):
    # Three requests, rank three; same ambient t after zero padding.
    assert s>=1 and d>=1
    t=4*s+3*d
    shared=list(range(s)); private=[list(range(s+i*(s+d),s+(i+1)*(s+d))) for i in range(3)]
    A=[support_set(shared+P) for P in private]
    pair=[list(range(i*s,(i+1)*s)) for i in range(3)]
    priv=[list(range(3*s+i*d,3*s+(i+1)*d)) for i in range(3)]
    B=[support_set(pair[0]+pair[1]+priv[0]),support_set(pair[0]+pair[2]+priv[1]),support_set(pair[1]+pair[2]+priv[2])]
    assert rank(A)==rank(B)==3
    for i in range(3):
        assert A[i].bit_count()==B[i].bit_count()==2*s+d
        for j in range(i):
            assert (A[i]&A[j]).bit_count()==(B[i]&B[j]).bit_count()==s
            assert (A[i]^A[j]).bit_count()==(B[i]^B[j]).bit_count()==2*(s+d)
    assert (A[0]^A[1]^A[2]).bit_count()==4*s+3*d
    assert (B[0]^B[1]^B[2]).bit_count()==3*d
    def realize(blocks, requests, costs):
        witnesses=[1<<i for i in range(t)]; W=0
        def add(i,j):
            nonlocal W
            assert i!=j
            witnesses[i]^=witnesses[j]; W+=1
        roots=[]
        for block in blocks:
            root=block[0]; roots.append(root)
            for j in block[1:]: add(root,j)
        for P,donors,req in requests:
            root=P[0]
            for j in P[1:]: add(root,j)
            for j in donors: add(root,roots[j])
            assert witnesses[root]==req
        assert W==costs and rank(witnesses)==t
        assert all(req in witnesses for _,_,req in requests)
        return W
    wa=realize([shared],[(private[i],[0],A[i]) for i in range(3)],4*s+3*d-1)
    wb=realize(pair,[(priv[i],inds,B[i]) for i,inds in enumerate([[0,1],[0,2],[1,2]])],3*s+3*d)
    return wa,wb


def main():
    profiles=trans=ext=0
    for t in range(1,7):
        for k in range(min(t,3)+1):
            seen=0
            for xs0 in combinations_with_replacement(range(1<<k),t):
                if rank(xs0)!=k: continue
                xs=list(xs0); m=mult(xs,k); seen+=1; profiles+=1
                assert recover(xs,k)==m
                assert successors(xs,k)==quotient_successors(m); trans+=1
                if t<=5:
                    from math import prod
                    assert extensions(m,k)==prod(n+1 for n in m)-(1<<k); ext+=1
            assert seen==count(t,k),(t,k,seen,count(t,k))
    cases=0; ops=0
    for s in range(1,21):
        for d in range(1,6):
            a,b=family(s,d); cases+=1; ops+=a+b
    print('full-rank profiles / inverse Walsh checks:',profiles)
    print('exact successor-set checks:',trans)
    print('one-step extension-fiber checks:',ext)
    print('three-request construction cases:',cases)
    print('elementary witness operations:',ops)
    print('sample s=2,d=1:',family(2,1))
    print('all assertions passed')
if __name__=='__main__': main()
