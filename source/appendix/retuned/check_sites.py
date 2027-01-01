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
def reshape(fam):
    # Normalize integer multipliers separately within each row weight.
    rho=[]
    for i,I in enumerate(masks):
        adj=codes[i]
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
def view(fam,rho,alt,y,same=False):
    gain=sum(m*t*loglo(x/t) for m,p,q in zip(fam.mass,fam.types,alt) for t,x in zip(p,q))
    for i,I in enumerate(masks):
        @lru_cache(None)
        def local(j,e,a):
            k=masks[j].bit_count()
            d=k-e
            h=I.bit_count()-d
            prob=sum(alt[j][a+r]*comb(d,r)/comb(k,a+r) for r in range(d+1))
            return prob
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

def check(fam):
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
    for t in [C.alt1,C.alt2]:
        assert len(t)==4 and all(len(a)==len(p) and sum(a)==1 and min(a)>0 for a,p in zip(t,C.types))
    rho,orbit,loss,q=reshape(C)
    R-=loss
    # Each weighted sum uses total mass below one, and each binary log
    # has error below 2^-77. Pay 10^-20 on each combined inequality.
    O=view(C,rho,C.alt1,C.Y,True)
    V=view(C,rho,C.alt2,C.Y)
    X=1+C.ell
    margins=dict(row=R+C.T-X,source=S-I-C.g,row_count=r-C.H,
          source_count=s-I-C.H,renyi=ren-C.H,credit=q-C.credit,
          fixed=3*C.M-C.v+C.T-C.credit,coincidence=eq-C.v+C.T,
          private=1-C.H-C.v,
          view_unchanged=X+C.g-(R+S+C.v-O),
          view_changed=X+C.g-(C.T+R+S+C.v-V),
          completion_unchanged=1+X-(R+C.F+C.v),
    )
    assert 0<C.M<1 and C.credit>0

    show("masses",*C.mass)
    show("T g ell H v credit",C.T,C.g,C.ell,C.H,C.v,C.credit)
    for name,margin in margins.items():show(name,margin)
    assert min(margins.values())>Q("1e-20")
    assert margins["row"]>Q("1e-13")+Q("1e-20")

show("u, ell, g, T, H, B, v, credit, D",u,ell,g,T,H,B,v,credit,D)
show("X, Y, L, suffix",X,Z,L,u-ell)
check(A)
print("PASS scaled laws")
def prob(i,w,s):
    r,y,c,z=A.scores[i]
    k=masks[i].bit_count()
    n=9-k
    return r**(w*(n-w))*y**(s*(k-s))*c**(s*(n-w)+(k-s)*w)
assert len(A.scores)==4 and all(0<min(row) and max(row[:3])<=1 for row in A.scores)
mean=constant=Q(0)
for i,(mass,J) in enumerate(zip(A.mass,A.joint)):
    constant+=mass*loglo(A.scores[i][3])
    mean+=sum(mass*p*loglo(prob(i,w,s)) for w,row in enumerate(J) for s,p in enumerate(row))
kappa=-2*mean
mom=Q(0)
for orbit in classes:
    avg=Q(0)
    for i,(I,mi) in enumerate(zip(masks,A.mass)):
        avg+=A.scores[i][3]*mi*sum(prob(i,(w&~I).bit_count(),(w&I).bit_count()) for w in orbit)
    mom+=Q(len(orbit),512)*(avg/(A.M*len(orbit)))**2
saving=2*(constant+mean)-A.M*hi(mom)
show("cover cost",kappa)
show("changed-tag saving",saving)
show("changed-tag completion margin",2+ell-(B+v-saving))
assert 2+ell-(B+v-saving)>Q('1e-14')
lower,upper=qs('.395 .55')
assert 0<kappa<Q('.015')
left=1+upper+kappa+v+T
right=B-lower+u-ell+kappa+v
show("regular left before flag",left)
show("regular right after prefix, before flag",right)
assert max(left,right)<Q('1.997')
def hidden(i,j,r,same):
    counts=Counter((i&~image(P,j)).bit_count() for P in aff(same))
    return sum(n*r**h for h,n in counts.items())/sum(counts.values())
def hiddenmoment(r,y):
    O=sum(m*hi(hidden(i,i,r,True)) for i,m in zip(masks,A.mass))
    C=sum(m*hi(sum(n*z*hidden(i,j,r,False) for n,z,j in zip(A.mass,y,masks))/(A.M*t))
        for m,t,i in zip(A.mass,y,masks))
    return max(Q(0),v-T+O,v+C)
for edge,trial in [(lower,Q('.99')),(upper,Q('1.01'))]:
    margin=2+ell-B-hiddenmoment(trial,[Q(1)]*4)+edge*loglo(trial)
    show("outside interval, completion margin",edge,margin)
    assert margin>Q('.00015')
fallback=1-D+T+hiddenmoment(Q(2),qs("1 1.521134 2.370638 2.997747"))
show("fallback left",fallback)
assert fallback<Q('1.68')
rates={"answer":2-u,"projection":1+u,"correction":2-D,"equal reports":B+kappa-D,
       "regular":max(left,right)-D,"view scan":2-u+ell-D,
       "displacement and tag":v+T,"scalar":X*root_upper(Q(4,3)), "fallback":fallback}
for name,value in rates.items():show(name,value)
assert B+kappa<2
assert max(rates.values())==2-D<ceiling
print("PASS cover and correction bounds")
