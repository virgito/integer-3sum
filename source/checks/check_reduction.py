"""Small direct oracle for Sections 3.1 and 3.2. Python 3.10+, no packages.

Deliberately use redundant projected color coordinates to force errors.
This checks the carry split, failure systems and count/identifier peeling.
It uses direct convolution, searches for injective addresses, and takes
all projective lines for isolation. It does not test the asymptotic
constructions of Lemmas 3.3 and 3.4.
"""
from collections import Counter, defaultdict, deque
from itertools import product
from random import Random

if not __debug__:
    raise ValueError("Run with assertions on")
p=13
base=p//4
def digits(a,m):
    return tuple(a//base**i%base for i in range(m))
def add(a,b):
    return tuple((x+y)%p for x,y in zip(a,b))
def sub(a,b):
    return tuple((x-y)%p for x,y in zip(a,b))
def bucket(seed,w):
    x,y=w[:2]
    return (x+seed*y)%p if seed<p else y

def peel(left,right,targets,projected,stats):
    # Start from direct counts and identifier sums. Use only those
    # two statistics and the inverse maps from then on.
    seeds=range(p+1)
    inverse={projected[a]:a for a in left}
    ID={b:i+1 for i,b in enumerate(sorted(right))}
    rev={i:b for b,i in ID.items()}
    cc,ss=Counter(),Counter()
    exact=set()
    for a,b,c in product(left,right,targets):
        if add(projected[a],projected[b])==projected[c]:
            exact.add((a,b,c))
            for seed in seeds:
                cell=c,seed,bucket(seed,projected[b])
                cc[cell]+=1
                ss[cell]+=ID[b]
    queue=deque(k for k in cc if cc[k]==1)
    got=set()
    while queue:
        cell=queue.popleft()
        if cc[cell]!=1:
            stats['stale']+=1
            continue
        c=cell[0]
        b=rev[ss[cell]]
        a=inverse[sub(projected[c],projected[b])]
        assert (a,b,c) not in got
        got.add((a,b,c))
        for seed in seeds:
            key=c,seed,bucket(seed,projected[b])
            cc[key]-=1
            ss[key]-=ID[b]
            if cc[key]==1:
                queue.append(key)
                stats['new_singletons']+=1
    assert got==exact and not any(cc.values()) and not any(ss.values())
    return got

def test(seed,stats):
    rng=Random(seed)
    n=22
    x,y,z=[[rng.randrange(-17,18) for _ in range(n)] for _ in range(3)]
    alpha,beta=[[rng.randint(-4,4) for _ in range(n)] for _ in range(2)]
    expected=[sum(a*b for i,a in zip(x,alpha) for j,b in zip(y,beta) if i+j==k) for k in z]
    X,Y=Counter(),Counter()
    for i,a in zip(x,alpha):
        X[i-min(x)]+=a
    for j,b in zip(y,beta):
        Y[j-min(y)]+=b
    targets=[k-min(x)-min(y) for k in z]
    m=1
    while base**m<=max(X)+max(Y):
        m+=1
    aa={digits(i,m):a for i,a in X.items()}
    bb={digits(j,m):b for j,b in Y.items()}
    out=Counter()
    for edges in product((0,1),repeat=m-1):
        carry=(0,*edges,0)
        cc={}
        for k in set(targets):
            if not 0<=k<=max(X)+max(Y):
                continue
            c=tuple(s+base*carry[i+1]-carry[i] for i,s in enumerate(digits(k,m)))
            if all(0<=s<=2*base-2 for s in c):
                cc[c]=k
        if not cc:
            continue
        for _ in range(5000):
            mat=[[rng.randrange(p) for _ in range(m)] for _ in range(2)]
            projected={}
            for w in set(aa)|set(bb)|set(cc):
                q,t=(sum(c*x for c,x in zip(row,w))%p for row in mat)
                projected[w]=q,t,(q-t)%p
            if all(len({projected[w] for w in V})==len(V) for V in [aa,bb,cc]):
                break
        else:
            raise AssertionError("No trial projection found")
        stats['products']+=1
        sums=Counter()
        for a,b in product(aa,bb):
            sums[add(projected[a],projected[b])]+=aa[a]*bb[b]
        union=set()
        for i in range(m):
            for u,v in product(range(base),repeat=2):
                left=[a for a in aa if a[i]==u]
                right=[b for b in bb if b[i]==v]
                targets_i=[c for c in cc if c[i]!=u+v]
                found=peel(left,right,targets_i,projected,stats)
                stats['repeat_reports']+=len(found & union)
                union.update(found)
        truth={(a,b,c) for a,b,c in product(aa,bb,cc)
               if add(projected[a],projected[b])==projected[c] and add(a,b)!=c}
        assert union==truth
        stats['false_triples']+=len(union)
        for a,b,c in union:
            sums[projected[c]]-=aa[a]*bb[b]
        for c,k in cc.items():
            out[k]+=sums[projected[c]]
    assert [out[k] for k in targets]==expected

if __name__=="__main__":
    stats=Counter()
    for seed in range(40):
        test(seed,stats)
    print("40 seeds, 880 target positions")
    print(dict(sorted(stats.items())))
    assert min(stats[k] for k in ["repeat_reports","false_triples","new_singletons","stale"])>0
    print("PASS")
