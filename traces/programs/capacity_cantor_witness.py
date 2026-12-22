#!/usr/bin/env python3
"""Exact finite verification of a fixed-band Cantor capacity construction.

An event increments only the specified coordinates, monotonically, and
observes their resulting sum.  No approximation or external packages.
"""
from itertools import combinations
from math import prod

# 0,1 and 2,3 are alternating value/complement pairs.
# 4,5,6 are copy complements; 7,8 are the digit/complement pair.
D = 9


def bounded_compositions(total, caps):
    if not caps:
        if total == 0:
            yield ()
        return
    lo = max(0, total - sum(caps[1:]))
    hi = min(caps[0], total)
    for k in range(lo, hi + 1):
        for suffix in bounded_compositions(total-k, caps[1:]):
            yield (k,) + suffix


def transfer(states, subset, residual, cap):
    out = set()
    for a in states:
        remaining = residual - sum(a[i] for i in subset)
        if remaining < 0:
            continue
        for e in bounded_compositions(remaining, [cap-a[i] for i in subset]):
            z = list(a)
            for i,k in zip(subset,e):
                z[i] += k
            out.add(tuple(z))
    return out


def stages(r):
    """Yield each stage's observation word and exact predicted set."""
    base = [0]*D
    M = 0
    values = {0}
    inp, out = (0,1),(2,3)
    copies = (4,5,6)
    f,g = 7,8
    for _ in range(r):
        a,abar = inp
        d,dbar = out
        events = []
        digit = ((f,g),base[f]+base[g]+1)
        copy_events = [((a,c),base[a]+base[c]+M) for c in copies]
        middle = (copies+(f,d),sum(base[c] for c in copies)+base[f]+base[d]+3*M+1)
        output = ((d,dbar),base[d]+base[dbar]+3*M+1)
        input_check = ((a,abar),base[a]+base[abar]+M)
        events += [digit]+copy_events+[middle,output,middle]+copy_events+[input_check,digit]
        # Reset the no-longer-needed coordinates to fixed new baselines.
        for i in inp+copies+(f,g):
            base[i] += 1 if i in (f,g) else M
            events.append(((i,),base[i]))
        M = 3*M+1
        values = {3*x+bit for x in values for bit in (0,1)}
        predicted = set()
        for x in values:
            row = base.copy()
            row[d] += x
            row[dbar] += M-x
            predicted.add(tuple(row))
        yield events,predicted,values,out
        inp,out = out,inp


def exhaustive(r):
    # The same prescribed cap is used throughout the whole word.
    cap = 3**r
    states = {(0,)*D}
    transitions = 0
    peak = 1
    for events,predicted,values,out in stages(r):
        for subset,residual in events:
            states = transfer(states,subset,residual,cap)
            transitions += 1
            peak = max(peak,len(states))
        assert states == predicted, (r,states^predicted)
    return transitions,peak,len(states)


def ap_free(values):
    return all((x+z)%2 or (x+z)//2 not in values for x,z in combinations(sorted(values),2))


def check_divisor_repertoire():
    primes=(2,3,5,7,11,13,17,19,23)
    J=prod(primes)
    K=J//2
    # Every subset can be observed and incremented using its product layer.
    for mask in range(1,1<<D):
        wanted={i for i in range(D) if mask>>i&1}
        layer=prod(primes[i] for i in wanted)
        observed={i for i,p in enumerate(primes) if layer%p==0}
        eligible={i for i,p in enumerate(primes) if layer%p==0 and layer//p<=K}
        assert wanted==observed==eligible
    return J,K


if __name__=='__main__':
    print('r events peak_states final_states')
    for r in range(1,4):
        print(r,*exhaustive(r),flush=True)
    for r in range(1,11):
        _,points,values,_=list(stages(r))[-1]
        assert len(points)==len(values)==2**r
        assert max(max(a) for a in points)<=3**r
        assert ap_free(values)
    print('AP-free and capacity-bound checks: r=1..10')
    print('Divisor repertoire J,K:',check_divisor_repertoire())
    print('All assertions passed.')
