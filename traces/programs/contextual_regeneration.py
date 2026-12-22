"""Exact rational experiments for contextual regeneration.
Run with Python 3 and SymPy. No inputs or external data needed.
"""
from itertools import combinations
import random
import sympy as s

x = s.symbols('x')

def jet(n, q, p):
    return s.Matrix(n, q, lambda i,j: s.prod(range(i-j+1,i+1))*p**(i-j) if i>=j else 0)

def rank(A):
    return A.to_DM().rank()

def independent_rows(A):
    _, rows = A.T.rref()
    return A.extract(list(rows), range(A.cols))

def root_bound(B, n):
    B = independent_rows(B)
    r = B.rows
    if not r:
        return 0
    p = s.Poly((B*jet(n,r,x)).to_DM().det().as_expr(), x, domain=s.QQ)
    assert not p.is_zero
    if p.degree() == 0:
        return 0
    return int(s.ceiling(1+max(abs(a/p.LC()) for a in p.all_coeffs()[1:])))

class Regenerator:
    def __init__(self,n):
        self.n,self.q,self.bound=n,0,0
    def encounter(self,A,M):
        assert A.cols == M.cols == self.n
        B=A.col_join(M)
        c=rank(A)
        r=rank(B)-c
        if r:
            self.q=max(self.q,c+r)
            self.bound=max(self.bound,root_bound(B,self.n))
        return jet(self.n,self.q,self.bound+1)

def contextual_image_rank(A,M,W):
    return rank(A.col_join(M)*W)-rank(A*W)

def test_streams():
    rng=random.Random(273)
    checks=0
    results=[]
    for n in (3,5,7,9):
        regen=Regenerator(n)
        history=[]
        for step in range(10):
            cap = n if n == 9 else n-1
            c=rng.randrange(cap)
            r=rng.randrange(1,cap-c+1)
            # Independent rows from a random invertible matrix, so
            # the ranks of A and B are known before generating W.
            while True:
                basis=s.Matrix(n,n,lambda i,j:rng.randrange(-3,4))
                if rank(basis)==n:
                    break
            A=basis[:c,:]
            M=basis[c:c+r,:]
            history.append((A,M,r,c))
            W=regen.encounter(A,M)
            assert rank(W)==regen.q==max(a+b for _,_,a,b in history)
            for oldA,oldM,oldr,_ in history:
                assert contextual_image_rank(oldA,oldM,W)==oldr
                checks+=1
        results.append((n,regen.q,regen.bound))
    return checks,results

def test_history_probes(m=8):
    # M_j has rank q; C_j forces an exact q-plane and distinguishes
    # whether M_j belongs to the previously encountered history.
    pair_checks=0
    histories=0
    for n,q in ((2,1),(3,2),(5,2),(6,4)):
        e=s.eye(n)
        prefix=[e[:,i] for i in range(q-1)]
        measurements=[]
        probes=[]
        enlargements=[]
        for j in range(1,m+1):
            M=s.Matrix.vstack(*[v.T for v in prefix],e[:,q-1].T+j*e[:,q].T)
            C=s.Matrix.hstack(*prefix,-j*e[:,q-1]+e[:,q])
            W=s.Matrix.hstack(C,e[:,q-1])
            assert rank(M)==rank(C)==q and rank(W)==q+1
            measurements.append(M); probes.append(C); enlargements.append(W)
        table=[]
        for j,C in enumerate(probes):
            flags=[]
            for i,M in enumerate(measurements):
                observed=rank(M*C)
                assert observed==q-int(i==j)
                assert rank(M*enlargements[j])==q
                flags.append(observed==q)
                pair_checks+=1
            table.append(flags)
        for mask in range(1<<m):
            for j in range(m):
                feasible=all(table[j][i] for i in range(m) if mask & (1<<i))
                assert feasible == (not bool(mask & (1<<j)))
                histories+=1
    return pair_checks,histories

if __name__=='__main__':
    checks,states=test_streams()
    pair_checks,histories=test_history_probes()
    print('Contextual image checks:',checks)
    print('Final states (ambient dimension, generated dimension, bound):',states)
    print('Exact measurement/probe pairs:',pair_checks)
    print('History/probe decisions:',histories)
