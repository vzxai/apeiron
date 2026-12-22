from itertools import product
from random import Random
from collections import deque
from dataclasses import dataclass

@dataclass(frozen=True)
class Command:
    E: tuple
    J: int
    F: tuple
    # Positive/negative guard represented as interval [G,K], or arbitrary table.
    G: int = 0
    K: int = 0
    truth: frozenset | None = None
    def enabled(self, I):
        return I in self.truth if self.truth is not None else (
            self.G & ~I == 0 and I & ~self.K == 0)

class Lattice:
    def __init__(self, n):
        self.n = n
        self.N = 1 << n
        self.full = (1 << self.N) - 1
        self.down = [sum(1 << s for s in range(self.N) if s & ~t == 0)
                     for t in range(self.N)]
        self.up = [sum(1 << s for s in range(self.N) if t & ~s == 0)
                   for t in range(self.N)]
        self.policies = [i for i in range(1, self.full+1, 2)
                         if all(not(i >> t & 1) or self.down[t] & ~i == 0
                                for t in range(self.N))]
        self.idx = {p:i for i,p in enumerate(self.policies)}
        self.lo = [self.down[t] & ~(1 << t) for t in range(self.N)]
        self.hi = [self.full ^ self.up[t] for t in range(self.N)]
        self.contexts = {t:[i for i in self.policies if self.lo[t] & ~i == 0
                            and i & ~self.hi[t] == 0]
                         for t in range(1,self.N)}
        self.grants = [tuple(self.idx[i | j] for j in self.policies)
                       for i in self.policies]
        self.obs = [self.uncovered(i) for i in self.policies]
    def uncovered(self, I):
        return sum(1 << t for t in range(self.N)
                   if not (I & ((1 << t) | (1 << (self.N-1-t)))))
    def avoid(self, mask):
        out = self.full
        while mask:
            bit = mask & -mask
            mask ^= bit
            out &= ~self.up[bit.bit_length()-1]
        return out
    def ideal(self, *sets):
        out = 1
        for s in sets:
            out |= self.down[s]
        return out


def partition(keys):
    seen = {}
    return tuple(seen.setdefault(k,len(seen)) for k in keys)


def full_refinement(L, m, commands):
    """Independent verifier: complete policy/configuration transition system."""
    p = len(L.policies)
    observations = []
    transitions = []
    for r in range(m):
        for i,I in enumerate(L.policies):
            enabled = tuple(r in a.E and a.enabled(I) for a in commands)
            observations.append((r,L.obs[i],enabled))
            transitions.append(tuple(r*p+j for j in L.grants[i]) + tuple(
                a.F[r]*p+L.idx[I & a.J] if e else -1
                for a,e in zip(commands,enabled)))
    colors = partition(observations)
    depth = 0
    while True:
        new = partition((colors[i],tuple(colors[j] if j>=0 else -1 for j in row))
                        for i,row in enumerate(transitions))
        if new == colors:
            return colors,depth
        colors = new
        depth += 1


def edge_reachability(L,m,commands):
    """Exact for arbitrary Boolean guards, using only single-vocabulary edges."""
    live = set()
    for t,contexts in L.contexts.items():
        bit = 1 << t
        reverse = {(r,I):[] for r in range(m) for I in contexts}
        seeds = set()
        for r in range(m):
            for I in contexts:
                upper = I | bit
                node = (r,I)
                if L.uncovered(I) != L.uncovered(upper):
                    seeds.add(node)
                # Generating all one-vocabulary extensions suffices for grants.
                for s in range(1,L.N):
                    b = 1 << s
                    if not I & b and L.lo[s] & ~I == 0 and L.hi[t] & b:
                        reverse[r,I|b].append(node)
                for a in commands:
                    if r not in a.E:
                        continue
                    e0,e1 = a.enabled(I),a.enabled(upper)
                    if e0 != e1:
                        seeds.add(node)
                    elif e0 and a.J & bit:
                        reverse[a.F[r],I & a.J].append(node)
        queue = deque(seeds)
        while queue:
            node = queue.popleft()
            for prev in reverse[node]:
                if prev not in seeds:
                    seeds.add(prev)
                    queue.append(prev)
        live.update((r,t,I) for r,I in seeds)
    return live


def add_maximal(family, I):
    if any(I & ~j == 0 for j in family):
        return False
    family.difference_update([j for j in family if j & ~I == 0])
    family.add(I)
    return True


def symbolic(L,m,commands):
    """Mixed conjunctive guards: propagate only maximal live contexts."""
    assert all(a.truth is None for a in commands)
    result = {}
    for t in range(1,L.N):
        bit = 1 << t
        lo,hi = L.lo[t],L.hi[t]
        fam = [set() for _ in range(m)]
        for r in range(m):
            # Complement absent: the immediate cut observation differs.
            B = hi & L.avoid(1 << (L.N-1-t))
            if lo & ~B == 0:
                add_maximal(fam[r],B)
            # Command availability differs at the largest admissible context.
            for a in commands:
                if r not in a.E:
                    continue
                M = hi & a.K
                if lo & ~M == 0 and a.enabled(M) != a.enabled(M|bit):
                    add_maximal(fam[r],M)
        changed = True
        while changed:
            changed = False
            for r in range(m):
                for a in commands:
                    if r not in a.E or not (a.J & bit) or not (a.K & bit):
                        continue
                    for B in tuple(fam[a.F[r]]):
                        M = hi & a.K & L.avoid(a.J & ~B)
                        if (lo | a.G) & ~M == 0:
                            changed |= add_maximal(fam[r],M)
        for r in range(m):
            result[r,t] = frozenset(fam[r])
    return result


def expand(L, maxima):
    return {(r,t,I) for (r,t),Bs in maxima.items() for I in L.contexts[t]
            if any(I & ~B == 0 for B in Bs)}


def closure(L,r,I,live,reverse=False):
    while True:
        for t in (range(L.N-1,0,-1) if reverse else range(1,L.N)):
            bit = 1 << t
            if not I & bit and L.lo[t] & ~I == 0 and (r,t,I) not in live:
                I |= bit
                break
        else:
            return I


def verify(L,m,commands):
    p=len(L.policies)
    colors,depth=full_refinement(L,m,commands)
    live=edge_reachability(L,m,commands)
    count=0
    for t,contexts in L.contexts.items():
        for r in range(m):
            for I in contexts:
                assert ((r,t,I) in live)==(colors[r*p+L.idx[I]]!=colors[r*p+L.idx[I|(1<<t)]])
                count+=1
    keys=[]
    for r in range(m):
        for I in L.policies:
            c=closure(L,r,I,live)
            assert c==closure(L,r,I,live,True)
            keys.append((r,c))
    assert partition(keys)==colors
    size=0
    if all(a.truth is None for a in commands):
        maxima=symbolic(L,m,commands)
        assert expand(L,maxima)==live
        size=sum(map(len,maxima.values()))
    return m*p,count,len(live),size,depth,len(set(colors))


def fmt(L,I):
    return '{'+','.join(''.join(chr(97+j) for j in range(L.n) if t>>j&1) or '-' for t in range(L.N) if I>>t&1)+'}'


def witness(L):
    base=L.ideal(12,10,1) # cd, bd, a
    t,u=3,5 # ab, ac
    states=[base,base|1<<t,base|1<<u,base|1<<t|1<<u]
    a=Command((0,),L.full,(0,),L.ideal(t),L.avoid(1<<u))
    colors,_=full_refinement(L,1,[a])
    assert len({L.uncovered(I) for I in states})==1
    cs=[colors[L.idx[I]] for I in states]
    assert len(set(cs))==3 and cs[2]==cs[3]
    live=edge_reachability(L,1,[a])
    assert (0,t,base) in live and (0,t,base|1<<u) not in live
    print('Witness relative classes:',partition(cs))
    print('Witness closures:',[fmt(L,closure(L,0,I,live)) for I in states])
    print('Witness maximal T contexts:',[fmt(L,B) for B in sorted(symbolic(L,1,[a])[0,t])])
    return verify(L,1,[a])


def sample_command(L,m,rng,boolean=False):
    E=tuple(r for r in range(m) if rng.randrange(4)!=0)
    F=tuple(rng.randrange(m) for r in range(m))
    J=rng.choice(L.policies)
    if boolean:
        truth=frozenset(I for I in L.policies if rng.randrange(2))
        return Command(E,J,F,truth=truth)
    G=rng.choice(L.policies)
    # Sample K containing G for nontrivial mixed guards most of the time.
    candidates=[I for I in L.policies if G & ~I == 0]
    K=rng.choice(candidates) if rng.randrange(5) else rng.choice(L.policies)
    if rng.randrange(3)==0:
        K=L.full
    return Command(E,J,F,G,K)


def run():
    rng=Random(20261217)
    totals=[0]*7
    for n in (2,3,4):
        L=Lattice(n)
        print('n=',n,'policies=',len(L.policies),'cover contexts=',sum(map(len,L.contexts.values())),flush=True)
        configs=[(1,2,100,40),(2,3,65,30),(3,4,25,15)][n-2]
        _,m,mixed,boolean=configs
        for is_boolean,num in [(False,mixed),(True,boolean)]:
            data=[]
            for k in range(num):
                commands=[sample_command(L,m,rng,is_boolean) for _ in range(1+k%4)]
                data.append(verify(L,m,commands))
            s=[sum(row[i] for row in data) for i in range(4)]
            d=max(row[4] for row in data)
            print(' ', 'Boolean' if is_boolean else 'mixed', 'systems',num,'states/edges/live/maxima',s,'max refinement depth',d,flush=True)
            totals[0]+=num
            for i in range(4):totals[i+1]+=s[i]
            totals[5]=max(totals[5],d)
            totals[6]+=sum(row[5] for row in data)
        if n==4:
            print('witness stats:',witness(L),flush=True)
    print('TOTAL systems/states/edge checks/live edges/maxima/depth/classes',totals,flush=True)

if __name__=='__main__':
    run()
