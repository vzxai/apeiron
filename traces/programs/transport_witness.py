"""Finite mathematical check of cyclic presentation costs; no UI/runtime."""
from itertools import product

def cyclic_distance(a,b,n):
    z=(a-b)%n
    return min(z,n-z)

def examine(m):
    n=2*m
    best_diameter=best_edge_sum=best_edge_max=10**9
    product_count=0
    product_best=10**9
    checked=0
    for bits in product((0,1), repeat=m-1):
        # Fix the base label at 0; global label swap changes no costs.
        s=[0]+[i+m*b for i,b in enumerate(bits,1)]
        diameter=max(cyclic_distance(a,b,n) for a in s for b in s)
        edges=[cyclic_distance(s[i],s[(i+1)%m],n) for i in range(m)]
        best_diameter=min(best_diameter,diameter)
        best_edge_sum=min(best_edge_sum,sum(edges))
        best_edge_max=min(best_edge_max,max(edges))
        # Generator +1 acts on the hidden label by these bits.
        cocycle=[((s[i]+1-s[(i+1)%m])%n)//m for i in range(m)]
        assert all((s[i]+1-s[(i+1)%m])%m==0 for i in range(m))
        assert sum(cocycle)%2==1
        assert edges==[1 if x==0 else m-1 for x in cocycle]
        if len(set(cocycle))==1:
            product_count+=1
            product_best=min(product_best,sum(edges))
        checked+=1
    assert best_diameter==best_edge_max==m-1
    assert best_edge_sum==2*m-2
    assert product_count==(m%2)
    if product_count: assert product_best==m*(m-1)
    return checked,best_diameter,best_edge_sum,product_count

if __name__=='__main__':
    total=0
    print('m  presentations  diameter  adjacent-total  product-presentations')
    for m in range(2,14):
        vals=examine(m); total+=vals[0]
        print(m,*vals)
    print('Total',total,'presentations; all assertions passed.')
