import sympy as s
from functools import lru_cache
from itertools import product
from collections import Counter

t=s.symbols('t')
I=s.eye(4); Z=s.zeros(4)
j=s.Matrix([[0,-1],[1,0]]); q=s.diag(1,-1)
A=s.kronecker_product(j,s.eye(2)); B=s.kronecker_product(q,j); C=A*B

def block(a,b,c,d): return a.row_join(b).col_join(c.row_join(d))
roots=[block(Z,t*U,U.T,Z) for U in [I,A,B]]
Y0=block(Z,-t*C,C,Z); G=s.diag(I,-I)
# Inherited basis weights for each of four obstructed copies.
w=[0,1,1,1,0,0,0,1]
wp=[0,1,1,1,0,0,0,0]
# Direct sum sandwich pairing works for equal graded lattices too.
def pair_operator(pairs,m):
    Y=s.zeros(8*m)
    for a,b in pairs:
        Y[8*a:8*a+8,8*b:8*b+8]=t*G
        Y[8*b:8*b+8,8*a:8*a+8]=G
    return Y

def integral(Y,weights):
    return all(s.cancel(Y[i,j]*t**(weights[j]-weights[i])).is_polynomial(t) for i,j in Y.todok())

def preserves(Y,F,m):
    return all(Y[8*i:8*i+8,8*j:8*j+8]==s.zeros(8) for j in F for i in range(m) if i not in F)

boundaries=[{0,1},{0,2}]
for pairs in [[(0,1),(2,3)],[(0,2),(1,3)]]:
    Y=pair_operator(pairs,4)
    assert Y**2==t*s.eye(32)
    assert all(Y*s.diag(*([S]*4))+s.diag(*([S]*4))*Y==s.zeros(32) for S in roots)
    assert integral(Y,w*4)
    print('pairs',pairs,'preserved boundaries',[preserves(Y,F,4) for F in boundaries])
Y=s.diag(*([Y0]*4))
assert integral(Y,wp*4)
assert all(preserves(Y,F,4) for F in boundaries)
print('four individual length-one enlargements: verified')
# Independently brute-force pair/singleton choices with arbitrary signatures and types.
# A singleton costs 1 if obstructed, 0 otherwise. A same-signature pair costs 0.
@lru_cache(None)
def optimum(items):
    if not items: return 0
    sig,bad=items[0]; rest=items[1:]
    vals=[bad+optimum(rest)]
    for k,(sig2,_) in enumerate(rest):
        if sig==sig2: vals.append(optimum(rest[:k]+rest[k+1:]))
    return min(vals)
count=0
for m in range(1,6):
    for items in product(product(range(4),range(2)),repeat=m):
        pred=sum(len(cell)%2 for sig in range(4) if (cell:=[b for s0,b in items if s0==sig]) and all(cell))
        assert optimum(tuple(sorted(items)))==pred
        count+=1
print('pairing configurations checked',count)
