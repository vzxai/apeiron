from itertools import combinations_with_replacement, product
from collections import Counter, defaultdict
from fractions import Fraction


def parity(x): return x.bit_count() & 1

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


def profile(xs, mask, shift=0):
    return tuple(Counter((x >> shift)&mask for x in xs).get(i, 0) for i in range(mask+1))


def check(k,l,c,t):
    # R first k coordinates, S last l, overlap c.
    d=k+l-c; am=(1<<k)-1; bm=(1<<l)-1; sh=k-c
    groups=defaultdict(set); profiles=probes=updates=0; ambiguous=0
    for xs in combinations_with_replacement(range(1<<d), t):
        if rank(xs)!=d: continue
        profiles+=1
        ma=profile(xs,am); mb=profile(xs,bm,sh)
        cells={a:[i for i,x in enumerate(xs) if x&am==a] for a in range(am+1) if ma[a]}
        occ=sorted(cells); signature=[]
        for v in range(1,bm+1):
            bits=[parity((x>>sh)&bm&v) for x in xs]
            q=sum(bits)
            # Only a spanning path on occupied populations needed for reconstruction.
            diffs=[]
            for a,b in zip(occ,occ[1:]):
                vals=[]
                for A,B in [(a,b),(b,a)]:
                    actual=Fraction(sum((bits[i]^bits[j])-bits[j] for i in cells[A] for j in cells[B]),ma[A]*ma[B])
                    pa=Fraction(sum(bits[i] for i in cells[A]),ma[A]); pb=Fraction(sum(bits[j] for j in cells[B]),ma[B])
                    assert actual==pa*(1-2*pb)
                    vals.append(actual); signature.append(actual); probes+=1
                diffs.append(vals[0]-vals[1])
            offsets=[Fraction(0)]
            for diff in diffs: offsets.append(offsets[-1]-diff)
            base=(q-sum(ma[a]*x for a,x in zip(occ,offsets)))/t
            for a,off in zip(occ,offsets):
                assert (base+off)*ma[a]==sum(bits[i] for i in cells[a])
        key=(ma,mb); sig=tuple(signature)
        assert sig not in groups[key]
        groups[key].add(sig)
        # Exhaust all individual outcomes, verify joint transition and branch counts.
        for a in occ:
            for b in occ:
                pairs=[(i,j) for i in cells[a] for j in cells[b] if i!=j]
                if not pairs: continue
                types=Counter(((xs[i]>>sh)&bm,(xs[j]>>sh)&bm) for i,j in pairs)
                joint=set(); marg=set(); joint_pred=set(); marg_pred=set()
                for i,j in pairs:
                    ys=list(xs); ys[j]^=ys[i]
                    assert rank(ys)==d
                    joint.add(tuple(sorted(ys))); marg.add(profile(ys,bm,sh))
                for (s,r),mult in types.items():
                    # Full pattern uniquely determined by compatible R and S restrictions.
                    X=next(x for x in xs if x&am==a and (x>>sh)&bm==s)
                    Y=next(x for x in xs if x&am==b and (x>>sh)&bm==r)
                    i=xs.index(X); j=next(j for j,x in enumerate(xs) if x==Y and j!=i)
                    ys=list(xs); ys[j]^=ys[i]
                    joint_pred.add(tuple(sorted(ys))); marg_pred.add(profile(ys,bm,sh))
                    count=sum(1 for i in cells[a] if (xs[i]>>sh)&bm==s)*sum(1 for j in cells[b] if (xs[j]>>sh)&bm==r)
                    if a==b and s==r: count-=sum(1 for i in cells[a] if (xs[i]>>sh)&bm==s)
                    assert count==mult
                assert joint==joint_pred and marg==marg_pred
                assert len(marg)==sum(s!=0 for s,r in types)+int(any(s==0 for s,r in types))
                assert len(joint)==sum(a!=0 or s!=0 for s,r in types)+int(any(a==0 and s==0 for s,r in types))
                updates+=1; ambiguous+=len(joint)>1
    return profiles,probes,updates,ambiguous,len(groups),sum(len(x)>1 for x in groups.values())

if __name__=='__main__':
    total=[0]*6
    for args in [(1,1,0,t) for t in range(2,8)]+[(1,2,0,t) for t in range(3,6)]+[(2,2,1,t) for t in range(3,6)]+[(2,2,0,4)]:
        out=check(*args); print(args,out,flush=True)
        total=[x+y for x,y in zip(total,out)]
    print('TOTAL',total)
