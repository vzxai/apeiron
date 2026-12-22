"""Exact arbitrary-depth boundary witness. Requires SymPy."""
import itertools
import sympy as s
I=s.eye(2); j=s.Matrix([[0,-1],[1,0]]); c=s.diag(1,-1)

def blocks(n, entries):
    A=s.zeros(2*n)
    for (i,k),v in entries.items(): A[2*i:2*i+2,2*k:2*k+2]=v
    return A

def vec(A): return A.reshape(A.rows*A.cols,1)

def centralizer(ops):
    n=ops[0].rows
    X=s.Matrix(n,n,s.symbols('x:'+str(n*n)))
    mat,_=s.linear_eq_to_matrix([v for A in ops for v in X*A-A*X],list(X))
    return [v.reshape(n,n) for v in mat.nullspace()]

def intersect(basis, ops):
    if not ops: return basis
    cols=[s.Matrix.vstack(*[vec(X*M-M*X) for M in ops]) for X in basis]
    mat=s.Matrix.hstack(*cols)
    return [sum((a*X for a,X in zip(v,basis)),s.zeros(basis[0].rows)) for v in mat.nullspace()]

def make(k,h):
    n=k+2; last=k+1
    J=s.diag(*([j]*n)); Id=s.eye(2*n)
    r=[blocks(n,{(0,h):c}) for h in range(1,n)]
    plus=r[:k]; minus=[r[a]-r[h-1] for a in range(h-1)]+r[h:]
    bp=[Id,J]+[v for X in plus for v in (X,J*X)]
    bm=[Id,J]+[v for X in minus for v in (X,J*X)]
    probes=[blocks(n,{**{(h,h):(2 if h==a else 3)*I for h in range(n)},(0,a):-c}) for a in range(1,k+1)]
    # An explicit family whose centralizer is B_plus.
    ops=[blocks(n,{(last,last):I}),blocks(n,{(0,last):I}),
         blocks(n,{**{(h,h):-j for h in range(1,k+1)},(0,0):j,(last,last):j})]
    ops += [blocks(n,{(last,h):I}) for h in range(1,k+1)]
    # Rational coordinate change on lower slots with row-space mapping:
    # first k rows of its inverse span the minus radical coefficients.
    T=s.zeros(k+1)
    rows=[]
    for a in range(h-1):
        row=s.zeros(1,k+1); row[a]=1; row[h-1]=-1; rows.append(row)
    for a in range(h,k+1):
        row=s.zeros(1,k+1); row[a]=1; rows.append(row)
    row=s.zeros(1,k+1); row[h-1]=1; rows.append(row)
    T=s.Matrix.vstack(*rows)
    g=s.diag(I,s.kronecker_product(T.inv(),I))
    om=[g*A*g.inv() for A in ops]
    return J,bp,bm,probes,ops,om

def same_span(a,b):
    A=s.Matrix.hstack(*map(vec,a)); B=s.Matrix.hstack(*map(vec,b))
    return A.rank()==B.rank()==A.row_join(B).rank()

def run(k):
    cnt=0
    for h in range(1,k+1):
        J,bp,bm,probes,op,om=make(k,h)
        assert same_span(bp,centralizer(op))
        assert same_span(bm,centralizer(om))
        for mask in range(1<<k):
            subset=[i for i in range(k) if mask>>i&1]
            selected=[probes[i] for i in subset]
            for sign,basis in [(1,bp),(-1,bm)]:
                result=intersect(basis,selected)
                survives=any(X[1,0]!=0 for X in result)
                expected=sign==1 or not set(range(h)).issubset(subset)
                assert survives==expected
                assert len(result)==(2+2*(k-len(subset)) if expected else 1+2*(k-len(subset)+1))
                if survives:
                    A=next(X for X in result if X[1,0]!=0)
                    A=(A-A[0,0]*s.eye(A.rows))/A[1,0]
                    assert A*A==-s.eye(A.rows)
                cnt+=1
    print(f'k={k}: {cnt} intersections; all {k} distinguishing depths verified',flush=True)
    return cnt

if __name__=='__main__':
    print('Total intersections:',sum(run(k) for k in range(1,6)))
