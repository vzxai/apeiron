"""Exact monotone-transfer verification of selective deletion (8 bands).
No derived recurrence is used by transfer(). Standard library only.
"""
from itertools import product
from math import isqrt, prod

X=(0,1); P=(2,3); Q=(4,5); C=(6,7)

def transfer(states, ids, target, cap):
    out=set()
    def distribute(a, ids, n):
        if not ids:
            if n==0: out.add(tuple(a))
            return
        i,*rest=ids
        for z in range(min(n,cap-a[i])+1):
            a[i]+=z
            distribute(a,rest,n-z)
            a[i]-=z
    for a in states:
        n=target-sum(a[i] for i in ids)
        if n>=0: distribute(list(a),list(ids),n)
    return out

def word(r, flags):
    W=2**r; M=W-1; base=[0]*8
    events=[]; checkpoints=[]
    def emit(ids, relative):
        ids=tuple(ids)
        events.append((ids, relative+sum(base[i] for i in ids)))
    def reset(i, v):
        emit((i,),v);base[i]+=v
    emit(X,M)
    for t,delta in enumerate(flags):
        a,b=P; d,e=Q; c,h=C
        emit((a,b),1)
        w=1
        for _ in range(r):
            emit((a,c),w);emit((a,h),w)
            emit((c,h,d),2*w);emit((d,e),2*w)
            emit((c,h,d),2*w);emit((a,c),w);emit((a,h),w)
            emit((a,b),w)
            for i in (a,b,c,h): reset(i,w)
            a,b,d,e=d,e,a,b;w*=2
        emit((X[0],b,c),W+t-delta)
        emit((X[1],a,h),W+M-t-delta)
        emit(X,M);emit((a,b),W)
        for i in (a,b): reset(i,W)
        for i in (c,h): reset(i,M+W)
        checkpoints.append((len(events),tuple(base)))
    assert len(events)==1+len(flags)*(12*r+9)
    return events,checkpoints

def verify(r, flags):
    W=2**r; M=W-1; cap=3*W*W
    events, checkpoints=word(r, flags)
    states={(0,)*8}; peak=1; checks=0; survivors=set(range(W))
    targets=dict(checkpoints); index=0
    for step,(ids,target) in enumerate(events,1):
        states=transfer(states,ids,target,cap);peak=max(peak,len(states))
        if step in targets:
            if flags[index]: survivors.discard(index)
            base=targets[step]
            expected={(x,M-x)+base[2:] for x in survivors}
            assert states==expected,(r,flags,step,states,expected)
            checks+=1;index+=1
    return frozenset(states),peak,checks,len(events)

def main():
    # Exhaustive full words for W=2 and 4; several W=8 words.
    total=checks=steps=0; maximum=0
    for r in (1,2,3):
        W=2**r
        flags_list=list(product((0,1),repeat=W)) if r<=2 else [tuple([0]*W),tuple([1]*W),tuple(i%2 for i in range(W)),tuple(int(i!=3) for i in range(W))]
        sets=set(); peaks=[]
        for flags in flags_list:
            st,peak,ck,n=verify(r,flags)
            sets.add(st);peaks.append(peak);checks+=ck;steps+=n;total+=1
        assert len(sets)==len(flags_list)
        maximum=max(maximum,max(peaks))
        print(f'W={W}: words={len(flags_list)}, distinct final sets={len(sets)}, maximum intermediate={max(peaks)}',flush=True)
    # Incidence for all subsets used by word; P auxiliary prime for read-only.
    active=(2,3,5,7,11,13,17,19)
    events,_=word(3,[0]*8)
    K=max(prod(active[i] for i in ids)//active[h] for ids,_ in events for h in ids)
    P=K+1
    while any(P%d==0 for d in range(2,isqrt(P)+1)): P+=1
    J=max(P*max(active),max(prod(active[i] for i in ids) for ids,_ in events))
    for ids,_ in events:
        j=prod(active[i] for i in ids)
        assert {i for i,p in enumerate(active) if j%p==0 and j//p<=K}==set(ids)
        assert {i for i,p in enumerate(active) if j%p==0}==set(ids)
    for i,p in enumerate(active):
        j=P*p
        assert {h for h,v in enumerate(active) if j%v==0}=={i}
        assert not any(j%v==0 and j//v<=K for v in active)
    print(f'total words={total}, full transfer steps={steps}, cycle checks={checks}, peak={maximum}; K={K}, P={P}, J={J}')

if __name__=='__main__': main()
