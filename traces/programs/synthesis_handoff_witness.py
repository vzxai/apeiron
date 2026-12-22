"""Finite mathematical witness. Not an execution-substrate implementation.
Two local cell semantics (table selection and Boolean polynomial evaluation).
The active 16-cell converter computes successor descriptors, including its own.
A fixed host schedule provisions cells and coefficient banks and checks results.
"""
from itertools import permutations, combinations, product
from math import factorial, comb


def cell_eval(code, a, b, mode):
    if mode == 'table':
        return (code >> (a + 2*b)) & 1
    c0,c1,c2,c3 = [(code >> i) & 1 for i in range(4)]
    return c0 ^ (c1 & a) ^ (c2 & b) ^ (c3 & a & b)


def make_controller():
    gates=[]
    def nand(a,b):
        gates.append((a,b,7))  # NAND truth table, mask order 00,10,01,11
        return 3+len(gates)
    def xor(a,b):
        p=nand(a,b)
        q=nand(a,p)
        r=nand(b,p)
        return nand(q,r)
    c1=xor(0,1)
    c2=xor(0,2)
    c3=xor(xor(c1,2),3)
    return tuple(gates), (0,c1,c2,c3)


def eval_controller(K, bits, mode):
    gates,outputs=K
    wires=list(bits)
    for a,b,code in gates:
        wires.append(cell_eval(code,wires[a],wires[b],mode))
    return tuple(wires[i] for i in outputs)


def transform4(p):
    a,b,c,d=p
    return a,a^b,a^c,a^b^c^d


def successor_controller(K, mode):
    gates,outputs=K
    new=[]
    for a,b,code in gates:
        bits=tuple((code>>i)&1 for i in range(4))
        newbits=eval_controller(K,bits,mode)
        new.append((a,b,sum(v<<i for i,v in enumerate(newbits))))
    return tuple(new),outputs


def transform_bank(bank, d, s, K, mode):
    # Fixed public address schedule. All actual coefficient XORs are executed
    # by the active controller (not by a host conversion function).
    out=list(bank)
    for i in range(d):
        for mask in range(1<<d):
            if mask & (1<<i):
                low,high=out[mask^(1<<i)],out[mask]
                result=0
                for j in range(s):
                    p=(low>>j&1,high>>j&1,0,0)
                    result |= eval_controller(K,p,mode)[1]<<j
                out[mask]=result
    return tuple(out)


def eval_bank(bank, z, mode):
    if mode=='table':
        return bank[z]
    result=0
    sub=z
    while True:
        result ^= bank[sub]
        if sub==0:
            return result
        sub=(sub-1)&z


def path_repair(k, perm, ij):
    i,j=ij
    inv=[0]*k
    for a,b in enumerate(perm): inv[b]=a
    def path(start):
        v=start; mask=0
        while True:
            mask |= 1<<v
            v=k+perm[v] if v<k else inv[v-k]
            mask |= 1<<v
            if v>=k and v-k in ij: return mask
            v=(v+k)%(2*k)
    p,q=path(i),path(j)
    assert not p&q
    return p if p.bit_count()<=q.bit_count() else q


def valid_repair(k, perm, ij, g):
    i,j=ij
    for a,b in enumerate(perm):
        if (g>>a^g>>(k+b))&1: return False
    for a in range(k):
        if a not in ij and ((g>>a^g>>(k+a))&1): return False
    return ((g>>i^g>>j)&1)==1 and ((g>>(k+i)^g>>(k+j))&1)==1


def source_bank(k):
    ps=list(permutations(range(k)))
    es=list(combinations(range(k),2))
    pbits=(len(ps)-1).bit_length()
    ebits=(len(es)-1).bit_length()
    d=pbits+ebits
    bank=[0]*(1<<d)
    for i,p in enumerate(ps):
        for j,e in enumerate(es):
            z=i+(j<<pbits)
            g=path_repair(k,p,e)
            assert valid_repair(k,p,e,g)
            optimum=min(h.bit_count() for h in range(1<<(2*k)) if valid_repair(k,p,e,h))
            assert g.bit_count()==optimum
            bank[z]=g
    return d,tuple(bank),len(ps)*len(es)


def main():
    total_inputs=total_opt=total_generations=total_controller_checks=0
    for k in (2,3,4,5):
        d,reference,valid=source_bank(k)
        total_opt+=valid
        bank=reference
        K=make_controller()
        mode='table'
        for gen in range(6):
            for p in product((0,1), repeat=4):
                assert eval_controller(K,p,mode)==transform4(p)
                total_controller_checks+=1
            # Install both independently represented successors from the active K.
            newbank=transform_bank(bank,d,2*k,K,mode)
            newK=successor_controller(K,mode)
            newmode='anf' if mode=='table' else 'table'
            # No calls to path_repair or to the predecessor controller in
            # the successor evaluations. The reference is test-only.
            bank,K,mode=newbank,newK,newmode
            for z,expected in enumerate(reference):
                assert eval_bank(bank,z,mode)==expected
                total_inputs+=1
            total_generations+=1
        print(f'k={k} N={2*k} address_bits={d} valid_repairs={valid} addresses={1<<d} transfers=6 cells={len(K[0])}')
    print(f'optimal_repairs_checked={total_opt} successor_input_checks={total_inputs} transfers={total_generations} controller_input_checks={total_controller_checks}')
    print('ALL ASSERTIONS PASSED')

if __name__=='__main__': main()
