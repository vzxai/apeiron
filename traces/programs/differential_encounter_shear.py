from itertools import product, combinations
from random import Random


def span(vs, p, n):
    basis = {}
    for v in vs:
        x = [a % p for a in v]
        for i in range(n):
            if not x[i]: continue
            if i in basis:
                a = x[i]
                x = [(u-a*w)%p for u,w in zip(x,basis[i])]
            else:
                a = pow(x[i], -1, p)
                basis[i] = tuple(a*u%p for u in x)
                break
    return frozenset(tuple(sum(c*b[i] for c,b in zip(cs,basis.values()))%p for i in range(n)) for cs in product(range(p), repeat=len(basis)))


def act(vs, c, mods):
    return tuple(sum(x*v[j] for x,v in zip(c,vs))%m for j,m in enumerate(mods))


def supp(c): return sum(1<<i for i,x in enumerate(c) if x)


def reduce(c,p): return tuple(x%p for x in c)


def order_threshold(x, mods, p, j):
    return all((p**j*a)%m==0 for a,m in zip(x,mods))


def direct_records(vs,p,e,mods):
    n=len(vs); R=p**e
    records = [{mask:set() for mask in range(1<<n)} for j in range(e+1)]
    for c in product(range(R),repeat=n):
        x=act(vs,c,mods); mask=supp(c)
        for j in range(e+1):
            if order_threshold(x,mods,p,j): records[j][mask].add(reduce(c,p))
    # A supported relation may use any subset of its stated support.
    for j in range(e+1):
        for i in range(n):
            for mask in range(1<<n):
                if mask>>i&1: records[j][mask] |= records[j][mask^(1<<i)]
    return records


def local_line(vs,p,e,mods,j,mask,i):
    n=len(vs); R=p**e
    qmods=tuple(max(1,m//p**j) for m in mods)
    ids=[h for h in range(n) if mask>>h&1 and h!=i]
    others=[vs[h] for h in ids]
    # Enumerate the unchanged supported subgroup, retaining one coefficient lift.
    lifts={}
    for c in product(range(R),repeat=len(ids)):
        lifts.setdefault(act(others,c,qmods),c)
    y=tuple(a%m for a,m in zip(vs[i],qmods))
    for t in range(e+1):
        z=tuple(p**t*a%m for a,m in zip(y,qmods))
        if z in lifts: break
    c=[0]*n
    c[i]=p**t%R
    for h,a in zip(ids,lifts[z]): c[h]=-a%R
    return reduce(c,p)


def small_checks():
    rng=Random(714); counts=[0,0,0,0]
    configs=[(2,2,(4,2),3,18),(2,3,(8,4,2),3,20),(2,3,(8,8,2),4,12),(3,2,(9,3),3,12)]
    for p,e,mods,n,reps in configs:
        R=p**e; rank=len(mods)
        for _ in range(reps):
            # Standard generators, with additional random generators. These need not all have maximal order:
            # the shear and local relation lemmas themselves do not require that assumption.
            vs=[tuple(int(i==j) for j in range(rank)) for i in range(rank)]
            vs += [tuple(rng.randrange(m) for m in mods) for _ in range(n-rank)]
            rng.shuffle(vs); vs=tuple(vs)
            i=rng.randrange(n); a=rng.randrange(1,e)
            gamma=tuple(rng.randrange(R) for _ in range(n)); w=act(vs,gamma,mods)
            new=list(vs); new[i]=tuple((x+p**a*y)%m for x,y,m in zip(vs[i],w,mods)); new=tuple(new)
            oldr=direct_records(vs,p,e,mods); newr=direct_records(new,p,e,mods)
            shear=[{mask:set() for mask in range(1<<n)} for j in range(e+1)]
            for c in product(range(R),repeat=n):
                tc=tuple((x+p**a*c[i]*g)%R for x,g in zip(c,gamma))
                y=act(vs,tc,mods)
                assert y==act(new,c,mods)
                for j in range(e+1):
                    if order_threshold(y,mods,p,j): shear[j][supp(c)].add(reduce(c,p))
                counts[1]+=1
            for j in range(e+1):
                for h in range(n):
                    for mask in range(1<<n):
                        if mask>>h&1: shear[j][mask] |= shear[j][mask^(1<<h)]
                for mask in range(1<<n):
                    assert shear[j][mask]==newr[j][mask]
                    counts[2]+=1
                    if mask>>i&1:
                        base=oldr[j][mask^(1<<i)]
                        for v,r in ((vs,oldr),(new,newr)):
                            line=local_line(v,p,e,mods,j,mask,i)
                            assert span(list(base)+[line],p,n)==r[j][mask]
                            counts[3]+=1
            counts[0]+=1
    return counts


def rank_bits(xs):
    piv={}
    for x in xs:
        while x:
            i=x.bit_length()-1
            if i in piv: x^=piv[i]
            else: piv[i]=x; break
    return len(piv)


def example_direct(vs,mods,max_b):
    n=len(vs); out=[]; seen=[set() for _ in range(4)]
    for b in range(1,max_b+1):
        for J in combinations(range(n),b):
            selected=[vs[i] for i in J]
            for cs in product(range(1,8),repeat=b):
                x=act(selected,cs,mods)
                bit=sum((v&1)<<i for i,v in enumerate(x))
                if not bit: continue
                for j in range(1,4):
                    if order_threshold(x,mods,2,j): seen[j].add(bit)
        out.append(tuple(rank_bits(seen[j]) for j in range(1,4)))
    return out


def fan_checks():
    rows=[]
    for s in range(1,5):
        m=s+2; mods=(8,)*m+(2,)*s; rank=m+s
        basis=[tuple(int(i==j) for j in range(rank)) for i in range(rank)]
        # a0, a_i, a0+a_i+z_i, h
        vs=[basis[0]]
        for i in range(1,s+1):
            vs += [basis[i],tuple(x+y+z for x,y,z in zip(basis[0],basis[i],basis[m+i-1]))]
        vs += [basis[m-1]]
        new=list(vs); new[0]=tuple(x+2*y for x,y in zip(vs[0],basis[m-1]))
        # Direct exact enumeration through b=3 for every fan size; b=4 for small fans.
        budget=4 if s<=2 else 3
        old_d=example_direct(vs,mods,budget); new_d=example_direct(new,mods,budget)
        assert old_d[:2]==[(0,0,rank)]*2 and new_d[:2]==old_d[:2]
        assert old_d[2]==(s,s,rank) and new_d[2]==(0,s,rank)
        if budget==4: assert old_d[3]==new_d[3]==(s,s,rank)
        # Explicit order-two lift after edit, checked for each fan even when b=4 not enumerated.
        for i in range(s):
            c=[0]*len(vs); c[0]=-1; c[2*i+1]=-1; c[2*i+2]=1; c[-1]=2
            assert act(new,c,mods)==basis[m+i]
        rows.append((s,old_d,new_d))
    return rows

if __name__=='__main__':
    print('Models, coefficient-shear comparisons, supported-kernel comparisons, local-line comparisons:',small_checks())
    for row in fan_checks(): print('Fan:',row)
    print('All assertions passed.')
