"""Exact finite witnesses for the p-adic rectangular work-depth construction.
Standard library only. Every round is checked for disjoint positions; the
actual column operations are exercised modulo p**(d+1).
"""
from itertools import product
from math import ceil, log2


def build_network(r, d, h):
    R = 1 << (r-1).bit_length()
    assert 2 <= h <= R and h & (h-1) == 0 and h**d*r >= R*R
    L, H = R.bit_length()-1, h.bit_length()-1
    exps = [H]
    remaining = L-H
    for _ in range(d-2):
        z = min(H, remaining)
        exps.append(z)
        remaining -= z
    b = 1 << remaining
    radices = [1 << e for e in exps]
    assert b <= h
    size = {f'{side}{i}': a for side in 'st' for i,a in enumerate(radices)}
    size.update(sB=b, tB=b)
    source = [f's{i}' for i in range(d-1)]+['sB']
    target = [f't{i}' for i in range(d-1)]+['tB']
    keys = [source]
    changes = [('s0','tB')]+[(f's{i}',f't{i}') for i in range(1,d-1)]+[('sB','t0')]
    for remove, add in changes:
        keys.append(sorted([k for k in keys[-1] if k!=remove]+[add]))
    # Endpoints use the canonical coordinate order (not the sorted order).
    keys[-1]=target
    layers=[]
    for i, ks in enumerate(keys):
        states=list(product(*(range(size[k]) for k in ks)))
        if i in (0,d): states=states[:r]
        assert len(states)<=r
        layers.append(states)
    edges=[]
    for i,(remove,add) in enumerate(changes):
        dest={x:j for j,x in enumerate(layers[i+1])}
        E=[]
        for j,x in enumerate(layers[i]):
            state=dict(zip(keys[i],x))
            del state[remove]
            for v in range(size[add]):
                state[add]=v
                y=tuple(state[k] for k in keys[i+1])
                if y in dest: E.append((j,dest[y]))
        assert len(E)<=R*b
        edges.append(E)
    # Check unique path, over the integers, not just modulo p.
    for i in range(r):
        counts={i:1}
        for E in edges:
            nxt={}
            for a,z in E:
                if a in counts: nxt[z]=nxt.get(z,0)+counts[a]
            counts=nxt
        assert counts==dict.fromkeys(range(r),1)
    return edges,R,b,max(map(len,layers[1:-1]))


def color(ops):
    rounds=[]
    busy=[]
    for i,j,a in ops:
        for k,s in enumerate(busy):
            if i not in s and j not in s:
                rounds[k].append((i,j,a));s.update((i,j));break
        else:
            rounds.append([(i,j,a)]);busy.append({i,j})
    return rounds


def inverse(rounds,mod):
    return [[(i,j, (pow(1+a,-1,mod)-1)%mod if i==j else -a%mod)
             for i,j,a in R] for R in reversed(rounds)]


def verify(r,d,h,p):
    edges,R,b,width=build_network(r,d,h)
    mod=p**(d+1)
    S=color([(i,r+j,p) for i,j in edges[-1]])
    assert len(S)<=h
    for E in reversed(edges[:-1]):
        G=color([(i,j,p) for i,j in E])
        assert len(G)<=4*h-1
        S=G+S+inverse(G,mod)+inverse(S,mod)
    W=sum(map(len,S))
    D=len(S)
    # Bound by expanding the nested commutator; loose uniform constants.
    assert W <= (3*(1<<(d-1))-2)*R*b
    assert D <= (9*(1<<(d-1))-8)*h
    N=2*r
    cols=[[int(i==j) for i in range(N)] for j in range(N)]
    for rnd in S:
        busy=set()
        for i,j,a in rnd:
            assert i not in busy and j not in busy
            busy.update((i,j))
            assert 0<a<mod and a%p==0
            cols[j]=[(x+a*y)%mod for x,y in zip(cols[j],cols[i])]
    for j,col in enumerate(cols):
        assert col==[int(i==j)+(p**d if i<r<=j else 0) for i in range(N)]
    assert W*D**(d-1)*d>=r*r
    return W,D,width


def main():
    count=work=0
    for p in (2,3):
        for d in range(2,6):
            for r in (2,3,4,5,7,8,11,16,23,32,48,64):
                R=1<<(r-1).bit_length()
                for h in (1<<i for i in range(1,R.bit_length())):
                    if h**d*r<R*R: continue
                    W,D,width=verify(r,d,h,p)
                    count+=1;work+=W
    print('Verified configurations:',count,'elementary modifications:',work)
    print('p d r h work depth intermediate_width')
    for p,d,r,h in [(2,2,64,8),(2,3,64,4),(2,3,64,8),(2,3,128,8),(2,4,256,4),(2,4,256,8),(3,3,64,4)]:
        print(p,d,r,h,*verify(r,d,h,p))
    print('All assertions passed.')

if __name__=='__main__':main()
