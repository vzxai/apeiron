from itertools import product
from random import Random


def universe(n):
    x = (1 << n) - 1
    allv = (1 << (x + 1)) - 1
    down = [sum(1 << t for t in range(x + 1) if t & ~s == 0)
            for s in range(x + 1)]
    ideals = [p for p in range(1, allv + 1, 2)
              if all(not (p >> s & 1) or down[s] & ~p == 0
                     for s in range(x + 1))]
    return x, allv, down, ideals


def maximal(g, x):
    return sum(1 << t for t in range(x+1) if g >> t & 1
               and not any(t != u and t & ~u == 0 and g >> u & 1
                           for u in range(x+1)))


def uncovered(p, x):
    return sum(1 << t for t in range(x+1)
               if not (p >> t & 1) and not (p >> (x ^ t) & 1))


def retained(rules, x):
    R = 0
    for g,j in rules:
        R |= maximal(g, x)
        R |= sum(1 << t for t in range(x+1)
                 if j >> t & 1 and not (j >> (x ^ t) & 1)
                 and not (g >> t & 1))
    return R


def labels(signatures):
    seen = {}
    return tuple(seen.setdefault(s, len(seen)) for s in signatures)


def verify(n, configurations):
    x, allv, down, ideals = universe(n)
    ids = {p:i for i,p in enumerate(ideals)}
    B = [uncovered(p,x) for p in ideals]
    grants = [tuple(ids[p | g] for g in ideals) for p in ideals]
    maxround = 0
    classes = []
    for rules in configurations:
        R = retained(rules,x)
        pred = labels((b,p & R) for p,b in zip(ideals,B))
        # Independent Moore-machine refinement. Disabled labels are observable.
        avail = [tuple(g & ~p == 0 for g,j in rules) for p in ideals]
        moves = [tuple(ids[p & j] if enabled else -1
                       for (g,j),enabled in zip(rules,a))
                 for p,a in zip(ideals,avail)]
        part = labels(zip(B,avail))
        rounds = 0
        while True:
            new = labels((part[i], tuple(part[j] for j in grants[i]),
                          tuple(part[j] if j >= 0 else -1 for j in moves[i]))
                         for i in range(len(ideals)))
            if new == part:
                break
            part = new
            rounds += 1
        assert part == pred, (n,rules,part,pred)
        maxround = max(maxround,rounds)
        classes.append(len(set(part)))
    return len(ideals), len(configurations), maxround, min(classes), max(classes)


def main():
    rng = Random(271828)
    for n in [2,3,4]:
        x, allv, down, ideals = universe(n)
        single = list(product(ideals, repeat=2))
        if n == 4:
            single = rng.sample(single, 160)
        configs = [(g,j) for g,j in single]
        configs = [(rule,) for rule in configs]
        configs += [tuple(rng.choice(single) for _ in range(k))
                    for k in (2,3,4) for _ in range(30)]
        configs += [()]
        print(n, verify(n, configs))
    x,allv,d,ideals = universe(4)
    I = d[12] | d[1] | d[2]  # cd, a, b
    I2 = I | d[3]            # add ab
    G,J = d[5],d[3]          # guard ac, restrict to ab
    assert uncovered(I,x)==uncovered(I2,x)
    assert G & ~I and G & ~I2
    for K in ideals:
        assert uncovered(I|K,x)==uncovered(I2|K,x)
        assert (G & ~(I|K)==0)==(G & ~(I2|K)==0)
    assert uncovered(I|G,x)==uncovered(I2|G,x)
    assert uncovered((I|G)&J,x)!=uncovered((I2|G)&J,x)
    print('Two-step witness: validated')
    x,allv,d,ideals = universe(3)
    I,I2 = d[6], d[6]|d[1]
    rules = [(d[3],d[1])]
    R=retained(rules,x)
    assert uncovered(I,x)==uncovered(I2,x) and I&R==I2&R
    assert uncovered(I&d[1],x)!=uncovered(I2&d[1],x)
    print('Guard masks an otherwise observable orientation: validated')
    x,allv,d,ideals = universe(2)
    I,I2 = allv ^ (1<<x), allv
    assert uncovered(I,x)==uncovered(I2,x)
    assert (allv&~I)!=0 and (allv&~I2)==0
    assert uncovered(I,x)!=uncovered(I2&1,x)
    print('Full-vocabulary authority visible through a guard: validated')

def exponential_guard():
    for n in (2,4,6):
        x=(1<<n)-1; h=n//2
        low=sum(1<<t for t in range(x+1) if t.bit_count()<h)
        targets=[t for t in range(x+1) if t.bit_count()==h and t&1]
        G=low|sum(1<<t for t in targets)
        profiles=set(); checks=0
        for mask in range(1<<len(targets)):
            I=low|sum(1<<(t if mask>>i&1 else x^t)
                      for i,t in enumerate(targets))
            assert uncovered(I,x)==0
            profile=tuple(G&~(I|(G^(1<<t)))==0 for t in targets)
            assert profile==tuple(bool(mask>>i&1) for i in range(len(targets)))
            profiles.add(profile); checks+=len(targets)
        print('Guard family:', n,len(targets),len(profiles),checks)

if __name__=='__main__':
    main()
    exponential_guard()
