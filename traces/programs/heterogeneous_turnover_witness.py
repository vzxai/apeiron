"""Finite mathematical witness: heterogeneous turnover (standard library only)."""
from itertools import permutations
from collections import deque

FIXTURES = {3: [0, 1, 2, 5, 4, 6, 3, 7], 4: [1, 12, 15, 4, 5, 7, 2, 6, 0, 14, 11, 3, 8, 9, 10, 13], 5: [15, 17, 27, 21, 25, 16, 9, 10, 7, 20, 11, 30, 5, 4, 31, 12, 13, 29, 19, 23, 2, 0, 8, 1, 14, 24, 18, 26, 6, 28, 22, 3], 6: [21, 31, 62, 25, 14, 47, 10, 63, 56, 48, 46, 40, 0, 32, 28, 5, 15, 11, 37, 57, 12, 34, 45, 23, 22, 16, 30, 61, 27, 7, 20, 4, 13, 52, 41, 9, 43, 60, 44, 39, 6, 49, 38, 8, 2, 17, 36, 24, 29, 19, 58, 18, 50, 51, 59, 35, 54, 55, 26, 53, 1, 3, 42, 33], 7: [21, 83, 63, 13, 97, 46, 34, 37, 50, 85, 114, 2, 80, 81, 28, 104, 36, 35, 26, 15, 116, 110, 117, 11, 52, 84, 113, 3, 30, 68, 65, 69, 47, 58, 61, 12, 111, 39, 103, 45, 49, 32, 74, 38, 102, 127, 0, 120, 8, 93, 9, 108, 53, 55, 115, 76, 77, 123, 78, 94, 1, 119, 72, 57, 62, 48, 118, 86, 99, 66, 44, 33, 31, 56, 20, 24, 75, 98, 22, 96, 89, 16, 90, 5, 91, 19, 101, 10, 88, 40, 71, 4, 105, 109, 82, 42, 54, 100, 29, 121, 18, 79, 124, 25, 95, 27, 6, 125, 70, 92, 14, 64, 122, 112, 126, 41, 17, 23, 73, 7, 60, 87, 107, 43, 51, 59, 106, 67]}

def linkage(p, r):
    out = set()
    for i in range(r):
        for x in range(1 << r):
            if x & (1 << i):
                continue
            d = p[x] ^ p[x ^ (1 << i)]
            if d and d & (d-1) == 0:
                out.add((i,d.bit_length()-1))
    return out

def route(p, r, cap, extra=()):
    n=1<<r
    cols = [tuple((x>>i)&1 for x in range(n)) for i in range(r)]
    cols += [tuple((p[x]>>i)&1 for x in range(n)) for i in range(r)]
    cols += [tuple((f>>x)&1 for x in range(n)) for f in extra]
    start=n-1
    goal=start<<r
    memo={}
    def sufficient(z):
        if z not in memo:
            inds=[i for i in range(len(cols)) if z>>i&1]
            memo[z]=len({tuple(cols[i][x] for i in inds) for x in range(n)})==n
        return memo[z]
    pred={start:None}
    q=deque([start])
    while q:
        z=q.popleft()
        if z==goal:
            path=[]
            while z is not None:
                path.append(z)
                z=pred[z]
            return path[::-1]
        for i in range(len(cols)):
            y=z^(1<<i)
            if y not in pred and y.bit_count()<=cap and sufficient(y):
                pred[y]=z
                q.append(y)
    return None

def disjoint_matching_construction(r):
    n=1<<r
    p=[None]*n
    used_x=set()
    used_y=set()
    def pair(used,i):
        for x in range(n):
            y=x^(1<<i)
            if x not in used and y not in used:
                used.update((x,y))
                return x,y
        raise AssertionError("no free edge")
    for i in range(r):
        for j in range(r):
            x,xx=pair(used_x,i)
            y,yy=pair(used_y,j)
            p[x]=y
            p[xx]=yy
    for x,y in zip(sorted(set(range(n))-used_x), sorted(set(range(n))-used_y)):
        p[x]=y
    return p

def main():
    for r in (2,3):
        total=0
        for p in permutations(range(1<<r)):
            total+=len(linkage(p,r))==r*r
        assert total=={2:0,3:384}[r]
        print("exhaustive permutations",r,"full linkage",total)
    for r,p in FIXTURES.items():
        assert sorted(p)==list(range(1<<r))
        assert len(linkage(p,r))==r*r
        assert route(p,r,2*r-1) is None
        assert route(p,r,2*r) is not None
        print("fixed witness",r,"peak",2*r)
    p=FIXTURES[3]
    good=[f for f in range(256) if route(p,3,4,(f,)) is not None]
    assert len(good)==20
    assert 30 in good
    path=route(p,3,4,(30,))
    print("single bridge functions",len(good),"example path",path)
    for r in range(8,13):
        p=disjoint_matching_construction(r)
        assert sorted(p)==list(range(1<<r))
        assert len(linkage(p,r))==r*r
        print("matching construction",r,"full linkage",r*r)

if __name__=="__main__":
    main()
