"""Verify paired crossings and work/depth constructions over Z/8.
Standard library only. Does not implement any application.
"""
from random import Random
from math import isqrt, ceil


def identity(n):
    return [[int(i == j) for i in range(n)] for j in range(n)]  # columns


def step(cols, i, j, a):
    cols[j] = [(y + a*x) % 8 for x,y in zip(cols[i], cols[j])]


def inverse(a, i, j):
    return (-a) % 8 if i != j else (pow(1+a, -1, 8)-1) % 8


def check_chords(rng):
    checks = 0
    for n in range(2, 8):
        for trial in range(250):
            labels = [(rng.randrange(n),rng.randrange(n)) for _ in range(rng.randrange(1,20))]
            endpoints = list(range(2*len(labels)))
            rng.shuffle(endpoints)
            pairs = [sorted(endpoints[2*a:2*a+2]) for a in range(len(labels))]
            word = [None]*len(endpoints)
            for (i,j),(a,b) in zip(labels,pairs):
                word[a]=(i,j,rng.choice((2,6)))
                word[b]=(i,j,rng.choice((2,6)))
            cols = identity(n)
            for args in word: step(cols,*args)
            hist = [[0]*n for _ in range(n)]
            for a,(i,j) in enumerate(labels):
                l,r = pairs[a]
                for b in range(a):
                    k,h = labels[b]; u,v=pairs[b]
                    if l<u<r<v or u<l<v<r:
                        if j==k: hist[h][i]^=1
                        if h==i: hist[j][k]^=1
            visited=set(labels)
            for j in range(n):
                for i in range(n):
                    assert (cols[j][i]-int(i==j))%4==0
                    if (i,j) not in visited:
                        assert (cols[j][i]-int(i==j))%8==4*hist[j][i]
            checks+=1
    return checks


def color_degree_two(edges):
    # Each non-loop edge has at most two adjacent edges (multigraph).
    colors=[[],[],[]]; used=[set(),set(),set()]
    for i,j in edges:
        for c in range(3):
            if i not in used[c] and j not in used[c]:
                colors[c].append((i,j,2)); used[c].update((i,j)); break
        else: raise AssertionError('not a degree-two graph')
    return [x for x in colors if x]


def groups(r,b):
    return [list(range(a*r//b,(a+1)*r//b)) for a in range(b)]


def parallel_plan(r,b):
    assert 1<=b<=isqrt(r)
    parts=groups(r,b); a=ceil(r/b)
    # h_(g,c) = parts[g][c].  One source hub for each pair of groups.
    gather=[]
    for shift in range(a):
        edges=[]
        for part in parts:
            if shift<len(part):
                edges.extend((part[(c+shift)%len(part)],part[c]) for c in range(b))
        gather.extend(color_degree_two(edges))
    distribute=[]
    for shift in range(a):
        round_=[]
        for c,part in enumerate(parts):
            if shift>=len(part): continue
            for g in range(b):
                round_.append((parts[g][c],r+part[(g+shift)%len(part)],2))
        if round_: distribute.append(round_)
    def inv(rounds):
        return [[(i,j,inverse(a,i,j)) for i,j,a in rd] for rd in reversed(rounds)]
    return gather+distribute+inv(gather)+inv(distribute)


def check_plan(r,b):
    cols=identity(2*r)
    rounds=parallel_plan(r,b)
    W=0
    for rd in rounds:
        used=set()
        for i,j,a in rd:
            assert i not in used and j not in used
            used.update((i,j)); assert a in (2,4,6)
            step(cols,i,j,a); W+=1
    for j,col in enumerate(cols):
        assert col==[int(i==j)+4*int(i<r<=j) for i in range(2*r)]
    D=len(rounds)
    assert W==4*r*b
    assert D<=8*ceil(r/b)
    assert r*r<=max(1,0.5+D/8)*W
    assert r*r<=r*(D*D/8+D)
    return W,D


def main():
    print('paired-crossing histories:',check_chords(Random(20261219)))
    configurations=0; operations=0
    for r in list(range(1,41))+[49,64,81,100,121,144]:
        for b in range(1,isqrt(r)+1):
            W,D=check_plan(r,b); configurations+=1; operations+=W
    print('parallel configurations:',configurations)
    print('elementary operations verified:',operations)
    for r in [16,64,144]:
        for b in [1,isqrt(r)]:
            W,D=check_plan(r,b)
            print(f'r={r}, blocks={b}: work={W}, depth={D}')
    print('all assertions passed')

if __name__=='__main__': main()
