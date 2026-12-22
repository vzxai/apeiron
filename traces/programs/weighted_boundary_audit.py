from fractions import Fraction
from random import Random
from math import log, comb

# Cut after event b when b is congruent to the offset modulo m.
def cutset(intervals,m,offset):
    return {i for i,(l,r) in enumerate(intervals) if any(b%m==offset for b in range(l,r))}

def verify_offsets():
    rng=Random(20261220)
    checks=0
    for E in (10,30,100):
        for _ in range(30):
            intervals=[]
            for layer in range(4):
                points=sorted(rng.sample(range(E),rng.randrange(2,E+1)))
                intervals.extend(zip(points,points[1:]))
            for m in (1,2,3,5,11,23):
                counts=[0]*len(intervals)
                for u in range(m):
                    for i in cutset(intervals,m,u): counts[i]+=1
                for (l,r),c in zip(intervals,counts):
                    assert c==min(m,r-l)
                    checks+=1
                # Exact weighted comparison using rational surrogate weights.
                weights=[Fraction(1+(r-l)%7,3) for l,r in intervals]
                expected=sum(w*Fraction(min(m,r-l),m) for w,(l,r) in zip(weights,intervals))
                actual=sum(sum(weights[i] for i in cutset(intervals,m,u)) for u in range(m))/m
                assert expected==actual
    return checks

def verify_adversary():
    # Every slow gap of length 2m+1 must cross a boundary of any
    # partition into blocks of <=m events. Check all partitions for small m.
    checks=0
    for m in range(1,5):
        E=2*m+2
        for mask in range(1<<(E-1)):
            cuts=[i for i in range(E-1) if mask>>i&1]
            bounds=[-1]+cuts+[E-1]
            if max(b-a for a,b in zip(bounds,bounds[1:]))<=m:
                assert any(0<=b<2*m+1 for b in cuts)
                checks+=1
    return checks

if __name__=='__main__':
    print('exact row deletion probabilities:',verify_offsets())
    print('admissible adversarial partitions:',verify_adversary())
    for m in (8,16,32,64,128,256):
        d=2*m+1
        print(f'm={m:3d}  forced_weight_per_event={log(1+d)/d:.8f}  m_times={m*log(1+d)/d:.6f}')
