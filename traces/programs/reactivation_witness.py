from itertools import permutations, combinations
from math import factorial, ceil, log2

# Columns as integers; elementary additions act on the right.
def permute_col(x,p):
    return sum(1<<p[i] for i in range(len(p)) if (x>>i)&1) | (x & ~((1<<len(p))-1))

def profile(cols,p):
    return tuple(sorted(permute_col(x,p) for x in cols))

def run(n,ops):
    cols=[1<<i for i in range(n)]
    out=[]
    for i,j in ops:
        cols[j]^=cols[i]
        out.append(tuple(cols))
    return out

def tree_ops(parent):
    return [(a,i) for i,a in enumerate(parent) if a>=0]

def code(parent):
    children=[[] for _ in parent]
    for i,a in enumerate(parent):
        if a>=0: children[a].append(i)
    def rec(i):
        cs=[rec(j) for j in children[i]]
        return '('+''.join(sorted(c for c,r in cs))+')', all(r for c,r in cs) and len({c for c,r in cs})==len(cs)
    return rec(0)

def gadget(bits):
    # spine of len(bits)+5 vertices, each first len(bits) has a rigid 4-node decoration
    l=len(bits); par=[-1]+list(range(l+4))
    for i,b in enumerate(bits):
        root=len(par); par.append(i)
        if b==0: par.extend([root,root+1,root+2])
        else: par.extend([root,root,root+2])
    return par

def main():
    tests=0; perms_checked=0
    for n in range(2,9):
        ps=list(permutations(range(n)))
        for w in range(n//2+1):
            ops=[(2*i,2*i+1) for i in range(w)]
            seq=run(n,ops)
            transcripts={tuple(profile(c,p) for c in seq) for p in ps}
            assert len(transcripts)==factorial(n)//factorial(n-2*w)
            if w:
                final={profile(seq[-1],p) for p in ps}
                assert len(final)==factorial(n)//(factorial(n-2*w)*factorial(w))
            tests+=1;perms_checked+=len(ps)
        seq=run(n,[(i,i+1) for i in range(n-1)])
        assert len({profile(seq[-1],p) for p in ps})==factorial(n)
        tests+=1;perms_checked+=len(ps)
    # Verify component type rigidity and distinctness, independently from shape count.
    from itertools import product
    shapes=0
    for l in range(1,9):
        cs=set()
        for bits in product((0,1),repeat=l):
            par=gadget(bits); c,r=code(par)
            assert len(par)==5*l+5 and r and c not in cs
            cs.add(c); shapes+=1
            cols=run(len(par),tree_ops(par))[-1]
            # Path supports recover each parent by maximal strict inclusion.
            for i,x in enumerate(cols):
                sub=[j for j,y in enumerate(cols) if j!=i and y&x==y]
                assert (max(sub,key=lambda j:cols[j].bit_count()) if sub else -1)==par[i]
    print('exact transcript / terminal checks:',tests,'permutations evaluated:',perms_checked)
    print('distinct rigid tree constructions:',shapes)
    # exhaustive BFS for n <= 5: shortest word to trivial moving permutation stabilizer
    from collections import deque
    for n in range(2,6):
        start=tuple(1<<i for i in range(n)); ps=list(permutations(range(n)))
        # unordered endpoints suffice here; row permutation automorphism independent of column labels
        seen={start}; q=deque([(start,0)])
        while q:
            c,d=q.popleft()
            if all(profile(c,p)!=c for p in ps[1:]):
                print('first rigid pure-moving terminal n=',n,'work=',d,'states discovered=',len(seen));break
            for i in range(n):
                for j in range(n):
                    if i==j:continue
                    z=list(c);z[j]^=z[i];z=tuple(sorted(z))
                    if z not in seen:seen.add(z);q.append((z,d+1))
if __name__=='__main__':main()
