"""Finite oracle for the identities of Sections 4 and 5. Python 3.10+, no packages.

This is a toy product cover, not the paper's encoding or a speed test.
In F_3 every field sign is visible.  Each offset and each of the two
color pieces is scalar.  Their widths here are for testing identities only.

Block I encodes t by (t,t+1,t+2), block II encodes (q,xi,y) by
(q,xi-a,Y,Z) where y=Y-Z-a.  Here a names a table.  Each block's
F_3^2 action rotates a triple by its first coordinate and ignores the
second, so nontrivial stabilizers occur at every word.  The second triple
is (xi-a,Y,Z).  Both tables can cover a point.  The source preimage
depends on the row. Raw noncanonical completions are deliberately kept.
"""
from collections import Counter, defaultdict
from itertools import product
from random import Random

if not __debug__:
    raise ValueError("Run with assertions on")
F = range(3)
A = list(product(F, repeat=2))
delta = [d for d in product(A, repeat=2) if d != ((0, 0), (0, 0))]
T = range(2)
P = list(product(F, repeat=4))
SHIFT = (0, 0)
def rot(v, k):
    return v[k:] + v[:k]
def decode(a, t, q, v):
    i, Y, Z = v
    return (q, t, (i+a)%3, (Y-Z-a)%3)
def covers(a, p):
    return a == 1 or p[2] != p[3]
def owner(p):
    return int(p[2] == p[3])
def canonical(a, p):
    q,t,i,y = p
    Z = (i*(q+y)+a)%3
    return ((i-a)%3, (y+Z+a)%3, Z)
def position(v):
    # Unique preferred lift, including constant words.
    w = min(rot(v,k) for k in F)
    return w, next(k for k in F if rot(w,k)==v)
def preferred(t, tt, v, vv):
    o, i = position(v)
    oo, ii = position(vv)
    assert o == oo
    return (((tt-t)%3,0), ((ii-i)%3,0))
def coset(l, h):
    return h[:l]       # Level 1 fixes the rotation. Level 2 fixes both.
def key(a,p,l,m):
    o,i=position(canonical(a,p))
    return p[0],o,coset(l,(p[1],0)),coset(m,(i,0))
def coeff(d):
    # J=2, s=2, cutoff=1; every nonzero displacement is live.
    def diff(h):
        return (1, int(h[0]==0)-1, int(h==SHIFT)-int(h[0]==0))
    return sum(x*y for i,x in enumerate(diff(d[0]))
               for j,y in enumerate(diff(d[1])) if i+j<=1)
def dot(s,p):
    return sum(a*b for a,b in zip(s,p))%3
def minus(p,q):
    return tuple((a-b)%3 for a,b in zip(p,q))
def neg(p):
    return tuple(-a%3 for a in p)
def scan_flags():
    # Also check support and liveness for larger cutoffs and zero components.
    for s in range(1,6):
        for levels in product((None,0,1,2,3),repeat=s): # J=4
            poly=Counter({0:1})
            for l in levels:
                if l is not None:
                    for k,n in list(poly.items()):
                        poly[k+l+1]-=n
            value=0
            for cap in range(4*s+1):
                value+=poly[cap]
                if all(l is None for l in levels):
                    assert value==1
                elif sum(l or 0 for l in levels)<cap-s:
                    assert value==0

def raw_rows(a, h):
    for q,i,Y,Z in P:
        v=i,Y,Z
        p=decode(a,0,q,v)
        if h==SHIFT and (not covers(a,p) or canonical(a,p)!=v):
            continue  # Section 7.1, zero block requires the actual inverse.
        yield q,v,rot(v,h[0])

# The prefix contraction counts raw words with multiplicity.  Each table
# entry is a product of two local counts.  No color data appear here.
def local_tables():
    left={}
    right={}
    for h in A:
        left[h]=[(d,b,t) for d,b,t in product(F,repeat=3)
                 if (d-b)%3==(t+h[0])%3]
        for a in T:
            right[a,h]=Counter()
            for q,v,vv in raw_rows(a,h):
                _,_,i,_=decode(a,0,q,v)
                _,_,j,y=decode(a,0,q,vv)
                for c2 in F:
                    right[a,h][(q-y)%3,(j+c2)%3,y,c2,q,i]+=1
    # Sum products after fixing global liveness.
    C=Counter()
    for a,(g,h) in product(T,delta):
        for d,b,t in left[g]:
            for (x,c1,y,c2,q,i),n in right[a,h].items():
                C[x,d,c1,y,b,c2,q,t,i]+=n
    return C
def instance(seed,C):
    rng=Random(seed)
    f,h,z=[{i:rng.choice(A) for i in A} for _ in range(3)]
    W,U=[{i:rng.choice([-3,-1,0,1,2,4]) for i in A} for _ in range(2)]
    def colors(row):
        L=lambda q,t: (row[0]*q+row[1]*t)%3
        red={(x,d):(f[x,d][0]+L(x,d))%3 for x,d in A}
        blue={(y,b):(-h[y,b][0]-L(y,-b)-row[2])%3 for y,b in A}
        want={(q,t):(z[q,t][0]+L(q,t)+row[2])%3 for q,t in A}
        return red,blue,want
    def contracted(row):
        if row is not None:
            red,blue,want=colors(row)
        all_hits=eq_hits=eq_relaxed=0
        for (x,d,c1,y,b,c2,q,t,i),n in C.items():
            if row is not None and i != want[q,t]:
                continue
            same=(x+y)%3==q and (d-b)%3==t
            if same and c2==0:
                eq_relaxed+=n
            if (c2==0 if row is None else (red[x,d],blue[y,b])==(c1,c2)):
                all_hits+=n
                eq_hits+=n*same
        return all_hits-eq_hits,eq_relaxed

    # Independently compute two-address demands by actual raw completions.
    # A right record guesses the sum of the hidden symbols, if any.
    demands=Counter()
    views=set()
    for a,(g,k) in product(T,delta):
        for q,v,vv in raw_rows(a,k):
            for t in F:
                p=decode(a,t,q,v)
                pp=decode(a,(t+g[0])%3,q,vv)
                qq,tt,j,y=pp
                hidden=k[0] or None
                visible=tuple(x if m!=hidden else 0 for m,x in enumerate(v))
                views.add((a,g,k,q,t,visible))
                for b in F:
                    x,d=(qq-y)%3,(tt+b)%3
                    demands[q,t,(p[2]-z[q,t][0])%3,qq,tt,
                            (j-f[x,d][0]-h[y,b][0])%3]+=1
    def direct(row):
        p=e=0
        for (q,t,i,qq,tt,j),n in demands.items():
            if row is None or dot(row,(q,t,1))==i:
                if (q,t)==(qq,tt):
                    e+=n
                elif row is None or dot(row,(qq,tt,1))==j:
                    p+=n
        return p,e
    def counts(row):
        assert direct(row)==contracted(row)
        wanted=colors(row)[2] if row is not None else None
        v=sum(3*(3 if k[0] else 1) for a,g,k,q,t,w in views
              if row is None or (w[0]+a)%3==wanted[q,t])
        return (v,*direct(row))
    v0,p0,e0=counts(None)
    choices={row:counts(row) for row in product(F,repeat=3)}
    def score(row):
        v,p,e=choices[row]
        return 3*v*p0*e0+9*p*v0*e0+3*e*v0*p0
    row=min(choices,key=score)
    assert score(row)<=3*v0*p0*e0
    red,blue,want=colors(row)
    # Actual split keys (8), including the two forced guesses.
    left=defaultdict(list)
    right=defaultdict(list)
    for a,(g,k) in product(T,delta):
        for x,d in A:
            for hidden in (F if k[0] else [0]):
                v1=tuple(hidden if j==k[0] and k[0]!=0 else 0 for j in F)
                w1=rot(v1,k[0])
                r1=decode(0,0,0,w1)
                Q1=minus(r1,decode(0,0,0,v1))
                for guess in F:
                    key0=a,g,k,hidden,guess,x,d,(red[x,d]-r1[2])%3
                    left[key0].append((x,d,Q1,v1))
    for a,g,k,q,t,v0raw in views:
        p0raw=decode(a,t,q,v0raw)
        if p0raw[2]!=want[q,t]:
            continue
        pp0=decode(a,(t+g[0])%3,q,rot(v0raw,k[0]))
        Q0=minus(pp0,p0raw)
        qq,tt,j,y=pp0
        for b in F:
            for guess in (F if k[0] else [0]):
                key0=a,g,k,guess,sum(v0raw)%3,(qq-y)%3,(tt+b)%3,(j+blue[y,b])%3
                right[key0].append((q,t,y,b,Q0,v0raw))
    assert sum(map(len,right.values()))==choices[row][0]
    assert sum(len(left[k])*len(r) for k,r in right.items())<=sum(choices[row][1:])
    # Equivalent to sorted runs. Subtract equal points before enumerating.
    # Most left keys already determine the left record. Coalesce
    # identical frequency tables across keys for all 81 suffix trials.
    runs=Counter()
    for k in left.keys() & right.keys():
        ll=tuple(sorted((f[x,d][1],Q1) for x,d,Q1,_ in left[k]))
        rr=tuple(sorted(((z[q,t][1]-h[y,b][1])%3,neg(Q0)) for q,t,y,b,Q0,_ in right[k]))
        runs[ll,rr]+=1
    def reports(s):
        out=0
        at={p:dot(s,p) for p in P}
        for (ll,rr),times in runs.items():
            l=[((w+at[v])%3,v) for w,v in ll]
            r=[((w+at[v])%3,v) for w,v in rr]
            L,R=Counter(t for t,_ in l),Counter(t for t,_ in r)
            E,G=Counter(l),Counter(r)
            out+=times*(sum(n*R[t] for t,n in L.items())-sum(n*G[t] for t,n in E.items()))
        return out
    s=min(P,key=reports)
    # For this tiny experiment emit by brute force to check the two-count method.
    hits=[]
    for k in left.keys() & right.keys():
        for ll,rr in product(left[k],right[k]):
            x,d,Q1,_=ll
            q,t,y,b,Q0,_=rr
            if Q1!=neg(Q0) and (f[x,d][1]+dot(s,Q1)+h[y,b][1]+dot(s,Q0))%3==z[q,t][1]:
                hits.append((k,ll,rr))
    assert len(hits)==reports(s)
    assert 3*len(hits)<=sum(choices[row][1:])
    # Compare signed read by key against unrestricted direct offset sums.
    tables=Counter()
    terms=[(1,0,1),(0,1,1),(0,0,-1)]
    expected=Counter()
    for (x,d),(y,b) in product(A,repeat=2):
        q,t=(x+y)%3,(d-b)%3
        p=q,t,(red[x,d]-blue[y,b])%3,y
        if all((f[x,d][j]+h[y,b][j])%3==z[q,t][j] for j in range(2)):
            expected[q,t,y]+=W[x,d]*U[y,b]
        for a in T:
            if covers(a,p):
                suffix=(f[x,d][1]+h[y,b][1]+dot(s,p))%3
                for l,m,_ in terms:
                    tables[a,l,m,key(a,p,l,m),suffix]+=W[x,d]*U[y,b]
    got=Counter()
    for q,t,y in product(F,repeat=3):
        p=q,t,want[q,t],y
        a=owner(p)
        for l,m,sign in terms:
            got[q,t,y]+=sign*tables[a,l,m,key(a,p,l,m),(z[q,t][1]+dot(s,p))%3]
    stats=Counter(raw=len(hits),dirty=sum(got[k]!=expected[k] for k in got))
    seen=set()
    for (a,g,k,*_), (x,d,Q1,v1), (q,t,y,b,Q0,v0raw) in hits:
        v=tuple((r+l)%3 for r,l in zip(v0raw,v1))
        vv=rot(v,k[0])
        p=decode(a,t,q,v)
        pp=decode(a,(t+g[0])%3,q,vv)
        assert pp!=p and minus(pp,p)==minus(Q0,neg(Q1))
        assert pp==((x+y)%3,(d-b)%3,(red[x,d]-blue[y,b])%3,y)
        assert (f[x,d][1]+h[y,b][1]+dot(s,minus(pp,p)))%3==z[q,t][1]
        stats['equal_address']+=int(p[:2]==pp[:2])
        if not covers(a,p) or not covers(a,pp) or v!=canonical(a,p) or vv!=canonical(a,pp):
            stats['noncanonical']+=1
            continue
        if a!=owner(p):
            stats['unowned_receiver']+=1
            continue
        if (g,k)!=preferred(t,pp[1],v,vv):
            stats['nonpreferred']+=1
            continue
        assert (p,pp,b) not in seen
        seen.add((p,pp,b))
        if coeff((g,k)):
            stats['corrections']+=1
            stats['unowned_donor']+=int(a!=owner(pp))
        got[q,t,p[3]]-=coeff((g,k))*W[x,d]*U[y,b]
    assert got==expected
    return stats

if __name__=="__main__":
    scan_flags()
    C=local_tables()
    total=Counter()
    for seed in range(8):
        result=instance(seed,C)
        total.update(result)
    print("8 seeds, 216 offset cells, 27 affine prefix choices and 81 suffix choices per seed")
    print("reports and diagnostics",dict(sorted(total.items())))
    assert min(total[k] for k in ("equal_address","noncanonical","nonpreferred",
                                  "dirty","unowned_donor","unowned_receiver"))>0
    print("PASS")
