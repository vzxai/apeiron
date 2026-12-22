import sympy as s
I=s.eye(4); J=s.Matrix([[0,-1],[1,0]]); A=s.kronecker_product(J,s.eye(2)); B=s.kronecker_product(s.diag(1,-1),J); C=A*B
v=s.eye(4)[:,0]; basis=s.Matrix.hstack(v,A*v,B*v,C*v)
Di=s.Matrix.hstack(*[L*A*v for L in (I,A,B,C)])*basis.inv()
Dj=s.Matrix.hstack(*[L*B*v for L in (I,A,B,C)])*basis.inv()
assert Di**2==Dj**2==-I and Di*Dj+Dj*Di==s.zeros(4)
for D in (Di,Dj):
    assert all(D*L==L*D for L in (A,B))
t=s.symbols('t'); z=s.zeros(4)
def root(U): return z.row_join(t*U).col_join(U.T.row_join(z))
roots=[root(U) for U in (I,A,B)]; Y0=root(-C)
weights=[0,1,1,1,0,0,0,1]
def companion(p):
    return s.Matrix(len(p)-1,len(p)-1,lambda i,j: (1 if i==j+1 else 0) if j<len(p)-2 else -p[i])
def polynomial_coeff_mat(M,degree): return M.applyfunc(lambda a:s.expand(a).coeff(t,degree))
def rel(A,m):
    w=weights*m
    return s.Matrix(A.rows,A.cols,lambda i,j:s.expand(A[i,j]*t**(w[j]-w[i])))
for d in [2,7]:
  for e in [1,2,3]:
    x=s.symbols('x'); p=s.Poly((x*x+d)**e,x); M=companion(list(reversed(p.all_coeffs()))); m=2*e
    V=M*M+d*s.eye(m); assert V**e==s.zeros(m)
    F=M*sum((s.binomial(s.Rational(-1,2),k)*(-V/d)**k for k in range(e)),s.zeros(m))
    assert F**2==-d*s.eye(m) and F*M==M*F
    if d==2:
      q=s.kronecker_product(F/2,Di+Dj); assert q*q==s.eye(4*m)
      # order is multiplicity then internal upper/lower
      Y=s.kronecker_product(F/2,Y0*s.diag(Di+Dj,Di+Dj))
    else: Y=s.kronecker_product(s.eye(m),Y0)
    assert Y**2==t*s.eye(8*m)
    for S in roots:
      T=s.kronecker_product(s.eye(m),S); assert Y*T+T*Y==s.zeros(8*m)
    cross=s.kronecker_product(M,s.eye(8)); assert Y*cross==cross*Y
    RY=rel(Y,m); rank=polynomial_coeff_mat(RY,-1).rank()
    assert all(s.expand(a*t).is_polynomial(t) for a in RY)
    assert rank==(0 if d==2 else m)
    print('d',d,'e',e,'rank',8*m,'pole rank',rank,flush=True)
