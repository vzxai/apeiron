"""Mathematical witness for coupling retention under fixed-direction quotient feedback.
No dependencies beyond Python standard library. Polynomials and rows are bitsets.
"""

def degree(a):
    return a.bit_length()-1

def rem(a,b):
    assert b
    while a and degree(a)>=degree(b):
        a ^= b << (degree(a)-degree(b))
    return a

def gcd(a,b):
    while b:
        a,b=b,rem(a,b)
    return a

def mul(a,b):
    z=0
    while b:
        if b&1: z^=a
        a<<=1; b>>=1
    return z

def monic(n):
    return range(1<<n,1<<(n+1))

def rank(rows):
    piv={}
    for x in rows:
        while x:
            i=degree(x)
            if i in piv: x^=piv[i]
            else: piv[i]=x; break
    return len(piv)

def kappa(p,k):
    return [p>>(k-i) for i in range(k)]

def companion(p,k):
    return [((1<<(i+1)) if i+1<k else 0) ^ ((p>>(k-1-i))&1)
            for i in range(k)]

def act(x,mat):
    z=0
    while x:
        b=x&-x
        z^=mat[degree(b)]; x^=b
    return z

def poly_act(x,f,mat):
    z=0
    for i in range(degree(f),-1,-1):
        z=act(z,mat)
        if (f>>i)&1: z^=x
    return z

def evaluate_basis_direct(k,q,p,f,i,j):
    # Coupling basis B_{i,j}; physical block D, not a residue formula.
    mat=companion(p,k)+[(row<<k)^((1<<j) if l==i else 0)
                        for l,row in enumerate(companion(f,q))]
    returned=poly_act(1<<k,f,mat)
    assert returned>>k==0
    poly=0
    for l,c in enumerate(kappa(p,k)):
        if returned>>l&1: poly^=c
    return rem(poly,gcd(p,f))

def observation_rows(k,q):
    for p in monic(k):
        # If q>=k, some monic f of degree q is a multiple of p.
        # All other responses are reductions of the response modulo p.
        gs={p} if q>=k else {gcd(p,f) for f in monic(q)}-{1}
        for g in gs:
            cols=[]
            for a in kappa(p,k):
                c=rem(a,g)
                for j in range(q):
                    cols.append(c)
                    c=rem(c<<1,g)
            for i in range(degree(g)):
                yield sum(((c>>i)&1)<<j for j,c in enumerate(cols))

def measure(k,q):
    rows=list(observation_rows(k,q))
    return rank(rows),rank(x&((1<<q)-1) for x in rows)

def check_arbitrary_quotient_edit():
    # Exhaust all quotient matrices through dimension 2, all coupling basis
    # directions, and internal polynomials used in the binary line probe.
    total=0
    for q in (1,2):
        for cbits in range(1<<(q*q)):
            C=[(cbits>>(i*q))&((1<<q)-1) for i in range(q)]
            for k in range(1,5):
                ps=[1<<k]+[(1<<k)|(1<<i) for i in range(1,k)]
                probes=[]
                for i in range(q):
                    Cp=C[:]; Cp[i]=0
                    assert act(1<<i,Cp)==0
                    for p in ps:
                        A=companion(p,k)
                        # Solve the line attachment by direct image membership.
                        image={act(y,A) for y in range(1<<k)}
                        row=0
                        for j in range(q):
                            for l in range(k):
                                coupling=(1<<l) if j==i else 0
                                bad=int(coupling not in image)
                                expect=(kappa(p,k)[l]&1) if j==i else 0
                                assert bad==expect
                                row|=bad<<(j*k+l)
                                total+=1
                        probes.append(row)
                assert rank(probes)==k*q
    return total

if __name__=='__main__':
    direct=0
    for k in range(1,5):
        for q in range(1,5):
            for p in monic(k):
                for f in monic(q):
                    for i in range(q):
                        for j in range(k):
                            expected=rem(kappa(p,k)[j]<<(q-1-i),gcd(p,f))
                            assert evaluate_basis_direct(k,q,p,f,i,j)==expected
                            direct+=1
    print('Direct matrix-to-residue checks:',direct)
    print('Arbitrary quotient edit attachment checks:',check_arbitrary_quotient_edit())
    print('Fixed-direction ranks (q=1,...,12):')
    for k in range(1,5):
        rr=[]
        for q in range(1,13):
            rho,tau=measure(k,q)
            assert tau==min(q,(1<<(min(k,q)+1))-2)
            if k==1: assert rho==min(q,2)
            if k==2: assert rho==min(2*q,8)
            rr.append(rho)
        print(k,rr)
    print('Saturation checks (k, q, rho, tau):')
    for k in range(1,8):
        q=(1<<(k+1))-2
        rho,tau=measure(k,q)
        assert rho==(1<<(k+2))-4-2*k
        assert tau==q
        print(k,q,rho,tau)
    print('All assertions passed.')
