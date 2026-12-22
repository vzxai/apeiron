from itertools import combinations, product
from random import Random
from collections import Counter

class Model:
    def __init__(self,n):
        self.n=n; self.pairs=list(combinations(range(n),2)); self.idx={p:i for i,p in enumerate(self.pairs)}
    def bit(self,a,b):
        return 0 if a==b else 1<<self.idx[tuple(sorted((a,b)))]
    def join(self,rels):
        edges=0
        for r in rels: edges|=r
        parent=list(range(self.n))
        def root(x):
            while parent[x]!=x:
                parent[x]=parent[parent[x]]; x=parent[x]
            return x
        rem=edges
        while rem:
            bit=rem&-rem; rem-=bit
            a,b=self.pairs[bit.bit_length()-1]; parent[root(a)]=root(b)
        return sum(1<<i for i,(a,b) in enumerate(self.pairs) if root(a)==root(b))
    def principal(self,e,fs):
        if e[0]==e[1]:return 0
        todo=[tuple(sorted(e))]; seen=set(todo); edges=0
        while todo:
            a,b=todo.pop(); edges|=self.bit(a,b)
            for f in fs:
                u,v=sorted((f[a],f[b]))
                if u!=v and (u,v) not in seen: seen.add((u,v)); todo.append((u,v))
        return self.join([edges])
    def below(self,a,b): return a&b==a
    def irreducibles(self,principals):
        vals=set(principals)-{0}; result={}
        for p in sorted(vals,key=lambda x:x.bit_count()):
            low=self.join(q for q in vals if q!=p and self.below(q,p))
            if low!=p: result[p]=low
        return result
    def basis(self,tab,js):
        groups={j:[] for j in js}
        for j,low in js.items():
            work=low
            for e,p in tab.items():
                if p==j and not self.below(self.bit(*e),work):
                    groups[j].append(e); work=self.join([work,self.bit(*e)])
            assert work==j
        return groups
    def count_blocks(self,p):
        return self.n-sum(any(p&self.bit(a,b) for a in range(b)) for b in range(self.n))
    def old(self,fs):
        tab={e:self.principal(e,fs) for e in self.pairs}
        js=self.irreducibles(tab.values()); groups=self.basis(tab,js)
        return tab,js,groups
    def update(self,fs,js,groups,g):
        # No old all-pairs principal table is needed by this update.
        image_cache={}; demands={}
        for j,edges in groups.items():
            images=[]
            for a,b in edges:
                e=tuple(sorted((g[a],g[b])))
                if e not in image_cache: image_cache[e]=self.principal(e,fs)
                images.append(image_cache[e])
            demands[j]=self.join(images)
        def close(p):
            done=set()
            while True:
                ready={j for j in js if j not in done and self.below(j,p)}
                if not ready: return p
                done|=ready; p=self.join([p]+[demands[j] for j in ready])
        images={j:close(j) for j in js}
        newjs=self.irreducibles(images.values())
        # Construct query and path bases solely from inherited path edges.
        query={}; path={}
        for j,low in newjs.items():
            work=low; path[j]=[]
            for p,edges in groups.items():
                if images[p]!=j: continue
                for e in edges:
                    if not self.below(self.bit(*e),work):
                        path[j].append(e); work=self.join([work,self.bit(*e)])
            assert work==j
            query[j]=path[j][0]
        return close,images,newjs,query,path,len(image_cache)

def policies(n):
    return [p for p in range(1,1<<(1<<n),2) if all(not(p>>t&1) or all(p>>s&1 for s in range(1<<n) if s&t==s) for t in range(1<<n))]

def random_map(rng,ps,infl):
    return tuple(rng.choice([j for j,q in enumerate(ps) if not infl or p&q==p]) for p in ps)

def main():
    rng=Random(1729); stats=Counter(); witness=None; decrease=None
    for n,number in [(2,180),(3,60)]:
        ps=policies(n); M=Model(len(ps))
        for trial in range(number):
            infl=trial%3!=0
            fs=[random_map(rng,ps,infl) for _ in range(1+trial%3)]
            g=random_map(rng,ps,infl)
            old,js,groups=M.old(fs)
            close,images,newjs,query,path,calls=M.update(fs,js,groups,g)
            fresh={e:M.principal(e,fs+[g]) for e in M.pairs}
            assert all(close(p)==fresh[e] for e,p in old.items())
            assert newjs==M.irreducibles(fresh.values())
            assert all(fresh[e]==j for j,e in query.items())
            assert all(fresh[e]==j for j,edges in path.items() for e in edges)
            assert all(len(edges)==M.count_blocks(newjs[j])-M.count_blocks(j) for j,edges in path.items())
            old_path=sum(map(len,groups.values())); new_path=sum(map(len,path.values()))
            assert len(newjs)<=len(js) and new_path<=old_path
            if infl: assert len(newjs)==new_path
            stats['systems']+=1; stats['pair_checks']+=len(fresh); stats['old_path_edges']+=old_path; stats['image_principal_calls']+=calls; stats['new_path_edges']+=new_path
            stats['strict_query_decrease']+=len(newjs)<len(js); stats['strict_path_decrease']+=new_path<old_path
            stats['inflationary' if infl else 'general']+=1
            for j,hj in images.items():
                if hj not in newjs and hj!=close(js[j]) and witness is None:
                    witness=(n,ps,fs,g,j,hj,close(js[j]),len(js),len(newjs))
            if decrease is None and len(newjs)<len(js) and infl: decrease=(n,ps,fs,g,len(js),len(newjs),old_path,new_path)
    print(dict(stats)); print('reducible image not equal to image of own lower cover:',witness); print('inflationary decrease witness:',decrease)
    # Non-inflationary separation: 5-cycle, identity inherited system.
    M=Model(5); fs=[tuple(range(5))]; g=(1,2,3,4,0)
    old,js,groups=M.old(fs); close,images,newjs,query,path,calls=M.update(fs,js,groups,g)
    print('cycle',len(js),sum(map(len,groups.values())),len(newjs),sum(map(len,path.values())))
    assert (len(newjs),sum(map(len,path.values())))==(1,4)
if __name__=='__main__':main()
