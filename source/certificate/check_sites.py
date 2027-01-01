"""Check the final scaled laws directly, including every entropy margin."""
from model import *
def loghi(x):return hi(x)
def image(p,w):
    return sum(1 << j for i,j in enumerate(p) if w >> i & 1)

def orbits(aff):
    maps = list(aff(False))
    assert len(set(map(tuple,maps))) == 432
    assert all(sorted(p) == list(range(9)) for p in maps)
    assert set(map(tuple,aff(True))) <= set(map(tuple,maps))
    todo = set(range(512))
    groups = []
    while todo:
        m = min(todo)
        orbit = {image(p,m) for p in maps}
        assert orbit <= todo and m in orbit
        assert all({image(p,x) for p in maps} == orbit for x in orbit)
        assert all(x.bit_count() == m.bit_count() for x in orbit)
        groups.append(sorted(orbit))
        todo -= orbit
    assert len(groups) == 14 and sum(map(len,groups)) == 512
    print("affine orbit sizes", [len(o) for o in groups])
    return groups

classes=orbits(aff)
codes=json.loads((here/'rows.json').read_text())
def words(i):
    return [x for x in range(512) if not (x&masks[i])]
def reshape(fam,idx):
    # Normalize integer multipliers separately within each row weight.
    rho=[]
    for i,I in enumerate(masks):
        adj=codes[idx][i]
        ww=words(i)
        assert len(adj)==len(ww) and all(type(x)==int and abs(x)<10**6 for x in adj)
        z={x:10**9+a for x,a in zip(ww,adj)}
        denom=Counter()
        for x in ww:denom[x.bit_count()]+=z[x]
        r={x:Q(z[x],denom[x.bit_count()]) for x in ww}
        assert all(sum(r[x] for x in ww if x.bit_count()==k)==1 for k in denom)
        rho.append(r)
    prob=[Q(0)]*512
    loss=Q()
    for I,m,J,rr,R in zip(masks,fam.mass,fam.joint,rho,fam.rows):
        k=I.bit_count()
        for w,v in rr.items():
            a=w.bit_count()
            loss+=m*R[a]*v*loghi(v*comb(9-k,a))
        for x in range(512):
            w=x&~I
            b=(x&I).bit_count()
            prob[x]+=m*J[w.bit_count()][b]*rr[w]/(fam.M*comb(k,b))
    assert sum(prob)==1 and min(prob)>0
    assert all(sum(prob[x] for x in range(512) if x.bit_count()==j)==p
               for j,p in enumerate(fam.distribution))
    orbit=[sum(prob[x] for x in c) for c in classes]
    q=fam.M*sum(p*loglo(512*p/len(c)) for p,c in zip(orbit,classes))
    return rho,orbit,loss,q

# The same three local expressions as in Correlated Sites, with new row masses.
def view(fam,rho,alt,y,same=False,trial=False):
    gain=sum(m*t*loglo(x/t) for m,p,q in zip(fam.mass,fam.types,alt) for t,x in zip(p,q))
    if trial:
        assert fam is B0 and not same
        gain+=sum(m*t*loglo(x) for m,r,p in zip(fam.mass,B0.densities,fam.types)
                  for t,x in zip(p,r))
    for i,I in enumerate(masks):
        @lru_cache(None)
        def local(j,e,a):
            k=masks[j].bit_count()
            d=k-e
            h=I.bit_count()-d
            prob=sum(alt[j][a+r]*comb(d,r)/comb(k,a+r) for r in range(d+1))
            if not trial:return prob
            return 2**e*sum(alt[j][a+r]*comb(d,r)/comb(k,a+r)
                       *Q(comb(h,b),2**h)*B0.densities[i][r+b]
                       for b in range(h+1) for r in range(d+1))
        freq=Counter()
        for j,J in enumerate(masks):
            if same and j!=i:continue
            for P in aff(same):
                mixed=image(P,J)&~I
                freq[j,mixed]+=Q(1,9) if same else fam.mass[j]*y[j]/(432*fam.M*y[i])
        for w,r in rho[i].items():
            V=sum(c*local(j,z.bit_count(),(w&z).bit_count()) for (j,z),c in freq.items())
            gain+=fam.mass[i]*fam.rows[i][w.bit_count()]*r*loglo(1/V)
    return gain

def donor(rho):
    # Only the joint weight law is checked on the receiver.
    # The independent donor frame has a fixed product of scores on every hit.
    obj=json.loads((here/'donor.json').read_text())
    e,z=[[[Q(t) for t in row] for row in obj[k]] for k in ['source','total']]
    assert all(x>0 for mat in [e,z] for rr in mat for x in rr)
    amount=sum(m*p*loglo(e[i][b]*z[i][w+b])
               for i,(m,L) in enumerate(zip(A.mass,A.joint))
               for w,row in enumerate(L) for b,p in enumerate(row))
    byword={}
    for O in classes:
        k=O[0].bit_count()
        # A uniform affine transform of a fixed word is uniform in its class.
        ratio=sum(m*z[i][k]*sum(e[i][(x&I).bit_count()] for x in O)
                  for i,(m,I) in enumerate(zip(A.mass,masks)))/(A.M*len(O))
        for x in O:byword[x]=ratio
    for i,(m,L,I) in enumerate(zip(A.mass,A.joint,masks)):
        means=Counter()
        for x in range(512):
            w=x&~I
            b=(x&I).bit_count()
            means[w.bit_count(),b]+=rho[i][w]*byword[x]/comb(I.bit_count(),b)
        for a,row in enumerate(L):
            for b,p in enumerate(row):
                amount-=m*p*loghi(means[a,b])
    return amount

def check(fam,index):
    C=fam
    assert 0<C.H<C.g and 0<C.T<C.u<C.v and 0<C.ell<C.u
    assert len(C.mass)==len(C.joint)==len(C.Y)==4 and min(C.mass+C.Y)>0
    C.distribution=[Q()]*10
    R=S=r=s=I=eq=ren=Q()
    for i,(J,m,W,P) in enumerate(zip(C.joint,C.mass,C.rows,C.types)):
        k=masks[i].bit_count()
        assert len(J)==10-k and all(len(row)==k+1 and min(row)>0 for row in J)
        assert sum(W)==sum(P)==1
        for w,row in enumerate(J):
            for b,t in enumerate(row):
                C.distribution[w+b]+=m*t/C.M
                I+=m*t*loglo(t/(W[w]*P[b]))
        r+=m*sum(t*loglo(1/t) for t in W)
        s+=m*sum(t*loglo(1/t) for t in P)
        R+=m*sum(t*loglo(Q(comb(9-k,j))/t) for j,t in enumerate(W))
        S+=m*sum(t*loglo(Q(comb(k,j))/t) for j,t in enumerate(P))
        eq+=m*loglo(9/(1+8*Q(2)**(-((2*(9-k)+2)//3))))
        ren+=m*loglo(Q(4**(9-k),comb(2*(9-k),9-k)))
    for t in [C.alt1,C.alt2]+([C.alt3] if C is B0 else []):
        assert len(t)==4 and all(len(a)==len(p) and sum(a)==1 and min(a)>0 for a,p in zip(t,C.types))
    if C is B0:
        assert len(C.trial_y)==len(C.densities)==4 and min(C.trial_y)>0
        assert all(len(a)==len(p) and min(a)>0 for a,p in zip(C.densities,C.types))
    rho,orbit,loss,q=reshape(C,index)
    R-=loss
    # Each weighted sum uses total mass below one, and each binary log
    # has error below 2^-77. Pay 10^-20 on each combined inequality.
    O=view(C,rho,C.alt1,C.Y,True)
    V=view(C,rho,C.alt2,C.Y)
    E=donor(rho) if C is A else view(C,rho,C.alt3,C.trial_y,trial=True)
    X=1+C.ell
    margins=dict(row=R+C.T-X,source=S-I-C.g,row_count=r-C.H,
          source_count=s-I-C.H,renyi=ren-C.H,credit=q-C.credit,
          fixed=3*C.M-C.v+C.T-C.credit,coincidence=eq-C.v+C.T,
          private=1-C.H-C.v,
          view_unchanged=X+C.g-(R+S+C.v-O),
          view_changed=X+C.g-(C.T+R+S+C.v-V),
          completion_unchanged=1+X-(R+C.F+C.v),
          completion_changed=1+X-(C.T+R+S-(I if C is A else 0)+C.v-E))
    assert 0<C.M<1 and C.credit>0
    print("part", "AB"[index])
    show("masses",*C.mass)
    show("T g ell H v credit",C.T,C.g,C.ell,C.H,C.v,C.credit)
    for name,margin in margins.items():show(name,margin)
    assert min(margins.values())>Q("1e-20")
check(A,0)
check(B0,1)
show("u, ell, g, T, H, B, v, credit, D",u,ell,g,T,H,B,v,credit,D)
show("X, Y, L, suffix",X,Z,L,u-ell)
print("PASS scaled laws")
