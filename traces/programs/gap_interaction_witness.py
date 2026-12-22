from fractions import Fraction as Q
from itertools import product
from math import comb, exp, log, floor

# Store exp(F) exactly; log-Mobius differences become rational products.
def gain(d,y):
    return 1+y*(1-(1+y)**(-d))

def gap_weight(w,y):
    ans=Q(1); seen=False; d=0
    for j in w:
        if j==1:
            if seen: ans*=gain(d,y)
            seen=True; d=0
        elif seen: d+=1
    return ans

def predicted(w,y):
    if len(w)<3 or w[0]!=1 or w[-1]!=1: return Q(1)
    h=w[1:-1].count(1); n=w[1:-1].count(2)
    ans=Q(1)
    for j in range(n+1):
        e=(-1)**(h+n-j)*comb(n,j)
        ans*=gain(j,y)**int(e)
    return ans

def checks():
    words=0; trunc=0; repeated=0
    for y in (Q(1,2),Q(2,3)):
        # Exact multiplicative Mobius inversion, grouped by subset size.
        for n in range(9):
            for w in product((1,2),repeat=n):
                levels=[Q(1) for _ in range(n+1)]
                # Aggregate subword multiplicities instead of repeated rational powers.
                counts={}
                for mask in range(1<<n):
                    u=tuple(w[i] for i in range(n) if mask>>i&1)
                    counts[u]=counts.get(u,0)+1
                for u,m in counts.items():
                    levels[len(u)]*=predicted(u,y)**m
                whole=Q(1)
                for g in levels: whole*=g
                target=gap_weight(w,y)
                assert whole==target,(w,y)
                words+=1
                running=Q(1)
                for r,g in enumerate(levels):
                    running*=g
                    if r<2: continue
                    ratio=target/running if r%2==0 else running/target
                    assert 1<=ratio<=(1+y)**comb(n,r+1),(w,r,y)
                    trunc+=1
        # Repeated layer: exact coefficients of the material partition for n events.
        # Coarsened costs 1 and 2, y=weight of lower band.
        z=y*y
        for n in range(1,9):
            # Compare counts for physical material up to 30: each total T has
            # comb(T+n-1,n-1) residual increment words and one vector per split.
            direct=[0]*31
            for T in range(31):
                for a in range(T+1):
                    c=a+2*(T-a)
                    if c<=30: direct[c]+=comb(T+n-1,n-1)
            # (1-y)^-n/(1-y) - y(1-y^2)^-n/(1-y)
            expected=[]
            for k in range(31):
                expected.append(comb(k+n,n)-sum(comb(j+n-1,n-1) for j in range((k+1)//2)))
            assert direct==expected,(n,direct,expected)
            repeated+=len(direct)
    print('exact words:',words,'truncation checks:',trunc,'repeated-layer coefficient checks:',repeated)

def diagnostic():
    for y in (0.5,0.9):
        a=y/(1+y); b=1/(1+y); tau=-log(b); beta=-log(a)/tau
        print('gap y',y,'beta',beta)
        for n in (32,256,2048,16384):
            L=log(n)/tau; theta=L-floor(L)
            # Use log1p for small b**ell.
            from math import log1p
            s=sum(exp(ell*log(a)+n*log1p(-b**ell))/ell for ell in range(1,300))
            lattice=sum(exp(beta*tau*(theta-j)-exp(tau*(theta-j))) for j in range(-100,101))
            print(n, 'scaled', round(s*n**beta*L,8), 'periodic',round(lattice,8))
if __name__=='__main__':
    checks(); diagnostic()
