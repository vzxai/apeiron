"""Exact finite witness: individual viability is not shared-state viability.
Python 3, standard library only. Sets are bit masks; no floating point.
"""
from itertools import combinations


def bitset(*items):
    return sum(1 << (i - 1) for i in items)


def show(mask, n):
    return ''.join(str(i+1) for i in range(n) if mask >> i & 1) or '{}'


def model(n, edges):
    X = (1 << n) - 1
    letters = [1 << i for i in range(n)]
    N = letters.copy()
    for i, j in edges:
        N[i-1] |= letters[j-1]
        N[j-1] |= letters[i-1]
    NH = [0] * (X+1)
    for H in range(X+1):
        for i, x in enumerate(letters):
            if H & x:
                NH[H] |= N[i]
    def admissible(H, U):
        return not (H & ~U or U & ~NH[H])
    return X, letters, N, NH, admissible


def individual_viability(family, X, letters, admissible):
    R = {(H, U) for U in family for H in range(X+1)
         if admissible(H, U)}
    initial = len(R)
    sizes = [initial]
    while True:
        new = {(H, U) for H, U in R
               if all(any(not ((U | x) & ~V) and (H | x, V) in R
                          for V in family) for x in letters)}
        if new == R:
            return R, sizes
        R = new
        sizes.append(len(R))


def antichain(items):
    items = set(items)
    return frozenset(a for a in items
                     if not any(b != a and not (b & ~a) for b in items))


def check_certificate(states, transitions, letters, admissible):
    """A state is (U, minimal possible histories). Check all local conditions."""
    assert (0, frozenset({0})) in states
    checks = 0
    for i, (U, A) in enumerate(states):
        assert A and A == antichain(A)
        assert all(admissible(a, U) for a in A)
        for x in letters:
            V, B = states[transitions[i, x]]
            assert not ((U | x) & ~V)
            assert all(any(not (b & ~(a | x)) for b in B) for a in A)
            checks += 1
    return checks


def counterexample():
    n = 6
    edges = [(1,2),(1,4),(2,5),(4,5),(3,6)]
    X, letters, N, NH, admissible = model(n, edges)
    family = (0, 3, 24, 27, 36, 47, 55, 60, 63)
    R, sizes = individual_viability(family, X, letters, admissible)
    assert {H for H,U in R} == set(range(X+1))
    assert (0,0) in R
    U, x = bitset(1,2), bitset(3)
    for H in (bitset(1), bitset(2)):
        assert [V for V in family if admissible(H,V)] == [U]
        assert (H,U) in R
    individual = [{V for V in family if not ((U|x)&~V)
                   and (H|x,V) in R}
                  for H in (bitset(1),bitset(2))]
    assert individual == [{bitset(1,2,3,4,6)}, {bitset(1,2,3,5,6)}]
    assert not set.intersection(*individual)
    # Verify the threshold graph is realized by coordinate 2-planes in F^7.
    kernels = [{1,2},{2,3},{5,6},{4,1},{3,4},{5,7}]
    expected = {tuple(sorted(e)) for e in edges}
    actual = {(i+1,j+1) for i,j in combinations(range(n),2)
              if 2-len(kernels[i]&kernels[j]) <= 1}
    assert actual == expected
    print('Counterexample: 6 kernels, 9 permitted envelopes')
    print('Viability relation sizes:', sizes)
    print('Histories surviving:', len({H for H,U in R}), '/', X+1)
    print('Forced singleton envelope:', show(U,n))
    print('Viable successors after 3:',
          [[show(V,n) for V in sorted(vs)] for vs in individual])
    print('Common successor: none')
    # Split just the forced envelope, retaining all nine output envelopes.
    # Index order: empty, 12a, 12b, 45, 1245, 36, A, B, C, full.
    pair = lambda a,b: bitset(a,b)
    states = [
        (0,frozenset({0})),
        (bitset(1,2),frozenset({bitset(1)})),
        (bitset(1,2),frozenset({bitset(2)})),
        (bitset(4,5),frozenset({bitset(4),bitset(5)})),
        (bitset(1,2,4,5),frozenset(pair(a,b) for a in (1,2) for b in (4,5))),
        (bitset(3,6),frozenset({bitset(3),bitset(6)})),
        (bitset(1,2,3,4,6),frozenset(pair(1,b) for b in (3,6))),
        (bitset(1,2,3,5,6),frozenset(pair(2,b) for b in (3,6))),
        (bitset(3,4,5,6),frozenset(pair(a,b) for a in (4,5) for b in (3,6))),
        (X,frozenset(bitset(a,b,c) for a in (1,2) for b in (4,5) for c in (3,6)))
    ]
    table = [
        [1,2,5,3,3,5],
        [1,1,6,4,4,6],
        [2,2,7,4,4,7],
        [4,4,8,3,3,8],
        [4,4,9,4,4,9],
        [6,7,5,8,8,5],
        [6,6,6,6,9,6],
        [7,7,7,9,7,7],
        [9,9,8,8,8,8],
        [9,9,9,9,9,9],
    ]
    transitions={(i,x):table[i][j] for i in range(len(states)) for j,x in enumerate(letters)}
    checks=check_certificate(states,transitions,letters,admissible)
    assert set(U for U,A in states)==set(family)
    print('Split-envelope repair:',len(states),'states;',checks,'transitions verified')


def pentagon():
    n=5
    edges=[(1,2),(2,3),(3,4),(4,5),(5,1)]
    X, letters, N, NH, admissible=model(n,edges)
    states=[(0,frozenset({0}))]
    states += [(U,frozenset({x})) for U,x in zip(N,letters)]
    pairs = [x|y for i,x in enumerate(letters) for y in letters[i+1:]
             if not (N[i]&y)]
    states += [(X,frozenset(pairs))]
    transitions={}
    for i,(U,A) in enumerate(states):
        for j,x in enumerate(letters):
            transitions[i,x] = j+1 if i==0 else (i if U&x else n+1)
    count=check_certificate(states,transitions,letters,admissible)
    reach={(0,0)}
    while True:
        new=reach|{(transitions[i,x],H|x) for i,H in reach for x in letters}
        if new==reach: break
        reach=new
    assert len(reach)==42
    assert all(admissible(H,states[i][0]) for i,H in reach)
    assert all(antichain(H for j,H in reach if j==i)==A
               for i,(U,A) in enumerate(states))
    print('Pentagon: certificate verified for',count,'state-letter transitions')
    print('Reachable state-history pairs:',len(reach))
    print('Total minimal-history representatives:',sum(len(A) for U,A in states))


if __name__=='__main__':
    counterexample()
    pentagon()
