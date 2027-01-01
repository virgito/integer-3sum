"""Independent trajectory certificate calculation. Python 3.10+, standard library.
Run python3 -B independent/trajectory.py [directory containing the three JSON files].
The adjacent ../retuned directory is the default. No project imports."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
from math import isqrt,comb
from collections import Counter
from functools import lru_cache
import json
if not __debug__: raise RuntimeError("enable assertions")
import sys
assert len(sys.argv)<=2
root=Path(sys.argv[1]) if len(sys.argv)==2 else Path(__file__).resolve().parents[1]/'retuned'
if (root/'retuned').is_dir(): root=root/'retuned'
def read(f): return json.loads((root/(f+'.json')).read_text())
def rat(x):
    if isinstance(x,dict): return {k:rat(v) for k,v in x.items()}
    if isinstance(x,list): return [rat(y) for y in x]
    if isinstance(x,str) and x in ['A','C','base','early','late','wide']: return x
    return Q(x)
def dec(x,n=25,up=False):
    # Round toward minus infinity by default
    x=Q(x);unit=10**n
    y=-((-x*unit)//1) if up else (x*unit)//1
    return f'{"-" if y<0 else ""}{abs(y)//unit}.{abs(y)%unit:0{n}d}'
def upper(x):return dec(x,up=True)
def margins(reserve=Q(0), **kwargs):
    for k,x in kwargs.items():
        assert x>Q('1e-24'),(k,x)
        print(k,dec(x-reserve))
law=rat(read('laws'))
tab=rat(read('witness'))
raw=read('rows')
g,ell,T,H,v,credit=(law[k] for k in ['g','ell','T','H','v','credit'])
M=sum(law['mass']);u=1-g;B=T+9*M;X=1+ell
D=tab['D'];eta=Q('5e-14')
assert D==Q('.185460520001') and tab['ceiling']==Q('1.81453948')
assert 0<D<u<v<1 and 0<ell<u<Q(1,2) and 0<T<u and 0<H<g and H+T<1
Y=B-v+D-credit
assert u+ell+H<X<Y and B<2
print('X, Y, suffix',dec(X),dec(Y),dec(u-ell))
# Independent binary logs. For z <= 1/3, sum z^(2j+1)/(2j+1), j=0..33.
# Omitted tail <= 3^-69 / (69 * (1-1/9)). All discarded floors
# in this fixed-point calculation cost < 10^4 / 10^50.
GRID=10**50
def atanh(z):
    assert 0<=z<=Q(1,3)
    n=z*GRID//1; nn=n*n; curr=n; agg=0
    for j in range(34):
        agg+=curr//(2*j+1)
        curr=(curr*nn)//(GRID**2)
    return agg
assert Q(1,3**69)/69*Q(9,8)+Q(10**4,GRID)<Q('1e-33')
ln2half=atanh(Q(1,3))
@lru_cache(None)
def lg(x):
    x=Q(x); assert x>0
    k=0
    while x<1: k-=1;x*=2
    while x>=2: k+=1;x/=2
    return k+Q(atanh((x-1)/(x+1)),ln2half)
# Absolute log error < 10^-31. Fewer than 100 unit-weight
# combinations per tested margin, hence 10^-24 reserve is ample.
def entropy(vals):return sum(-x*lg(x) for x in vals)
def sites():
    # Retain a conservative extra log-error reserve in printed site bounds.
    log_error=Q('1e-28')
    def site_margin(**kwargs):
        margins(reserve=log_error,**kwargs)
    I=[1,11,79,95]
    pairs=list(product(range(3),repeat=2))
    def perm(A,B,C,D,T1,T2):
        return [3*((A*i+B*j+T1)%3)+((C*i+D*j+T2)%3) for i,j in pairs]
    # Enumerate the matrices by permutation testing (no determinant).
    frames=[]
    for m in product(range(3),repeat=4):
        if len(set(perm(*m,0,0)))==9:frames.extend(perm(*m,*w) for w in pairs)
    trans=[perm(1,0,0,1,*w) for w in pairs]
    assert len(frames)==432 and len(trans)==9
    def action(f,w):return sum(1<<f[i] for i in range(9) if (w>>i)&1)
    classid=[min(action(f,w) for f in frames) for w in range(512)]
    count=Counter(classid); assert len(count)==14
    mass=law['mass'];J=law['joint'];scores=law['scores'];ys=law['Y']
    assert len(mass)==len(J)==len(raw)==len(scores)==len(ys)==4 and min(mass+ys)>0 and 0<M<1
    R=S=Fs=info=hR=hS=eq=kap=exp=0
    orbit=Counter();classes=[];tile=Counter()
    for i,(mask,m,joint,rawrow) in enumerate(zip(I,mass,J,raw)):
        k=mask.bit_count();n=9-k
        assert len(joint)==n+1 and all(len(row)==k+1 and min(row)>0 for row in joint)
        roww=[sum(row) for row in joint];srcw=[sum(col) for col in zip(*joint)]
        assert sum(roww)==sum(srcw)==1
        hR+=m*entropy(roww); hS+=m*entropy(srcw)
        hw=entropy(roww)+entropy(srcw)-entropy(sum(joint,[]));info+=m*hw
        S+=m*(entropy(srcw)+sum(z*lg(comb(k,i)) for i,z in enumerate(srcw)))
        eq+=m*(lg(9)-lg(1+8*Q(1,2)**((2*n+2)//3)))
        Fs+=m*k
        wrds=[w for w in range(512) if not(w&mask)]
        assert len(rawrow)==len(wrds) and all(isinstance(a,int) and a>-(10**9) for a in rawrow)
        adj={w:c+10**9 for w,c in zip(wrds,rawrow)}
        rho={w:Q(vv,sum(c for j,c in adj.items() if j.bit_count()==w.bit_count())) for w,vv in adj.items()}
        pr={w:rho[w]*roww[w.bit_count()] for w in wrds}
        R+=m*entropy(pr.values()); classes.append((pr,srcw))
        assert sum(pr.values())==1
        r,y,c,z=scores[i]; assert 0<min(r,y,c,z) and max(r,y,c)<=1
        def survival(a,b):return r**(a*(n-a))*y**(b*(k-b))*c**(a*(k-b)+b*(n-a))
        for a,row in enumerate(joint):
            for b,p in enumerate(row):
                L=lg(survival(a,b)); kap-=2*m*p*L;exp+=2*m*p*(lg(z)+L)
        for word,o in enumerate(classid):
            row=word&~mask;aa=row.bit_count();bb=(word-row).bit_count()
            orbit[o]+=m/M*joint[aa][bb]*rho[row]/comb(k,bb)
            tile[o]+=m/M*z*survival(aa,bb)/count[o]
    assert sum(orbit.values())==1
    gamma=M*sum(p*lg(512*p/count[o]) for o,p in orbit.items())
    Qsecond=sum(Q(c,512)*tile[o]**2 for o,c in count.items())
    saving=exp-M*lg(Qsecond)
    print('kappa, S',upper(kap+log_error),dec(saving-log_error))
    assert R+T-X-log_error>Q("1e-13")
    site_margin(row=R+T-X,source=S-info-g,row_count=hR-H,source_count=hS-info-H,
            orbit=gamma-credit,fixed=3*M-(v-T)-credit,identical=eq-v+T,distinct=1-H-v,
            completion_same=2+ell-R-Fs-v,completion_changed=2+ell-B-v+saving,
            left=Q('1.997')-(1+Q('.55')+kap+v+T),right=Q('1.997')-(B-Q('.395')+kap+v+u-ell),
            equal=2-B-kap)
    assert 0<kap-log_error and kap+log_error<Q('.014940') and saving-log_error>Q('.0000238879')
    def averaging(same):
        weights=law['alt1' if same else 'alt2']
        if same:mix=[Q(1)]*4
        else:mix=ys
        ans=0
        for i,(pr,srcw) in enumerate(classes):
            assert sum(weights[i])==1 and len(weights[i])==len(srcw) and min(weights[i])>0
            ans-=sum(mass[i]*p*lg(p/q) for p,q in zip(srcw,weights[i]))
            terms=Counter()
            for j in ([i] if same else range(4)):
                frame=trans if same else frames
                f0=Q(1,len(frame))*(1 if same else mass[j]*mix[j]/M/mix[i])
                jmask=Counter(action(f,I[j]) for f in frame)
                for mask,nf in jmask.items():
                    free=mask&I[i]
                    visible=mask^free
                    k=mask.bit_count();n=free.bit_count()
                    for a in range(visible.bit_count()+1):
                        terms[visible,a]+=nf*f0*sum(Q(comb(n,b),comb(k,b+a))*weights[j][a+b] for b in range(n+1))
            vis={z for z,r in terms}
            for w,p in pr.items():
                mean=sum(terms[z,(w&z).bit_count()] for z in vis)
                ans-=mass[i]*p*lg(mean)
        return ans
    site_margin(view_same=X+g-R-S-v+averaging(True),view_changed=X+g-T-R-S-v+averaging(False))
    for level,a in [(Q('.395'),Q('.99')),(Q('.55'),Q('1.01')),(None,Q(2))]:
        mix=[Q(1)]*4 if level is not None else [Q(1),Q('1.521134'),Q('2.370638'),Q('2.997747')]
        same=changed=Q(0)
        for i,J0 in enumerate(I):
            def avg(j,fr):
                return sum(a**((J0&~action(f,I[j])).bit_count()) for f in fr)/len(fr)
            same+=mass[i]*lg(avg(i,trans))
            changed+=mass[i]*lg(sum(mass[j]*mix[j]/(M*mix[i])*avg(j,frames) for j in range(4)))
        L=max(0,v-T+same,v+changed)
        if level is None:site_margin(fallback=Q('1.68')-(1+T+L-D))
        else:site_margin(tail=2+ell-B-L+level*lg(a)-Q('.00015'))
sites()
# Independent corner check. All nonlinear upper bounds use a decimal grid.
from itertools import combinations
unit=10**43
def supq(x):
    return Q(-((-x*unit)//1),unit)
def sqrthi(x):
    q=Q(isqrt((x*unit**2)//1),unit)
    if q*q<x:q+=Q(1,unit)
    assert q*q>=x
    return q
a=X-(u+ell+H)/2;b=Y-H/2;c=X-(u+ell)/2
E=(u+ell)/2;R=H/2
assert 0<abs(c-b)<a<b+c and X>=2*(E+R) and H<Y
def norm(x,y):
    # orthogonal decomposition with first basis vector length b
    h=(b*b+c*c-a*a)/(2*b)
    return sqrthi((b*x+h*y)**2+(c*c-h*h)*y*y)
def mm(x,y,z):
    assert min(x,y,z)>=0
    if min(x,y,z)==0:return x+y+z
    # Upper bound on both branches. Difference from x+y
    # is (x*y - z*(x+y))^2 / (4*x*y*z).
    return supq((x*y+y*z+x*z)**2/(4*x*y*z))
z=tab['center'];assert z==[Q('.97085'),Q('1.338959'),Q('.98936')] and 2*max(z)<sum(z)
Z,g0,cap,h0,ymin,ymax=[tab[k] for k in ('zeta','g0','cap','H0','Ymin','Ymax')]
assert [Z,g0,cap,h0,ymin,ymax]==list(map(Q,'.1965 .038 .00291 .0355 .30 .45'.split()))
t=1-Z
assert h0<cap/g0 and h0<t*(1-ymax)
# Fourth exception. If rA+rC >= 1-g0, simple transport suffices.
# Project the BA and BC edges onto A and C. AC >= .7(rA+rC).
def cosine(i,j):
    k=3-i-j
    return (z[k]**2-z[i]**2-z[j]**2)/(2*z[i]*z[j])
assert cosine(0,2)<=0 and max(cosine(0,1),cosine(2,1))<=-Q('.65')
assert Q('.7')**2<Q('.5')
assert X<=Q('1.248') and Y<=Q('1.68')
assert X-Y*Q('.85')/Q('.65')<0
direct=X*(1-g0)+Y*(1-Q('.85')*(1-g0))/Q('.65')
common=Q('1.248')*(1-g0)+Q('1.68')*(1-Q('.85')*(1-g0))/Q('.65')
assert direct<=common<Q('1.672') and common+u-ell<2-D
print('direct with common width caps and suffix <=',upper(common+u-ell))
print('small deletion direct transport plus suffix <=',upper(direct+u-ell))

# First bound the response over the union of all response scales.
# If that maximum is below Hcut, bound the maximum on the restricted
# union of scales used by rows whose upper endpoint is below Hcut.
# Other rows can use Hcut directly as a consequence of the first bound.
Lcut,Hcut=Q('.03154'),Q('.03288')
Ylo,Yhi=Q('.34'),Q('.445')
def xbound(y,l):
    q=t*(1-y)
    assert 0<l<q<1
    return (1-q)/(q-l)
def tie_threshold(l,x):
    assert h0/2<l<=h0
    return (2*l-h0)*x/(1+(h0-l)*x)
def tilt_k(vv):
    assert vv>0
    return t*vv/(Z*(1+vv))
xlo,xhi=xbound(Ylo,Lcut),xbound(Yhi,Hcut)
assert Q('.94')<xlo<xhi<Q('1.35')
print('core response ratio bounds',dec(xlo),upper(xhi))
early,late,mu=Q('.025'),Q('.064'),Q('.18')
def trajectories():
    # p_j and min(p_i,p_B) >= g0 in the main case.
    # Check each closed bin of the attaining ratio x = Delta/d.
    tie=small=positive=large=Q(100)
    ratio=Q(0)
    for k in range(94,135):
        xm,xp=Q(k,100),Q(k+1,100)
        aa=Q('.0273')*xm
        assert early<=aa<late
        tie=min(tie,tie_threshold(Lcut,xm)-aa)
        # z >= (1+1/(l*x)) e_a. For e_a >= eps, e_early<=e_a
        # leaves the required mu*d charge at early.
        gap=1/(Hcut*xp)-1/tilt_k(early)
        assert gap>0
        large=min(large,gap)
        eps=mu*cap/gap
        assert eps>0 and gap*eps==mu*cap
        # Otherwise bound e_late directly as a multiple of e_a.
        cc=((late-aa)+1/(1+aa)-1/(1+late))/g0
        D0=1-cc*eps*(1+aa)/(aa*aa)
        assert cc>0 and D0>0
        positive=min(positive,D0)
        mult=(late/aa)**2*(1+aa)/(1+late)/D0
        small=min(small,1+1/(Hcut*xp)-(1+1/tilt_k(late))*mult)
        ratio=max(ratio,(1+1/tilt_k(late))*mult/(1+1/(Hcut*xp)))
    print('maximum growth-test ratio <=',upper(ratio))
    margins(no_tie_41=tie,early_coefficient=large,growth_denominator=positive,late_margin=small)
trajectories()
def projected(r,trial,z0):
    # Project each actual edge onto its trial direction with a
    # pre-certified common normalization, retaining all signs.
    val=Q()
    for i,j in combinations(range(3),2):
        k=3-i-j
        p,q=trial[i]*z0[i],trial[j]*z0[j]
        x,y=r[i]*z0[i],r[j]*z0[j]
        dot=(z[k]**2-z[i]**2-z[j]**2)/(2*z[i]*z[j])
        assert abs(dot)<1 and min(p,q)>0
        val+=(p*x+q*y-dot*(p*y+q*x))/sqrthi(p*p+q*q-2*dot*p*q)
    return val/2
corners=list(product([Q(0),Q(1)],repeat=3))
vals={}
for num,case in enumerate(tab['exceptions']):
    x,y,h,r0,r1,K,W=case
    assert 0<=h<=E and min(K,W)>=0
    trial=[r0,r1,Q('1.1')-r0-r1]
    def ev(r):
        F=projected(r,trial,[1,1,1]); U=r[1]+(t-projected(r,trial,[t,1,t]))/Z
        P=Q(0)
        P+=a*r[0]+norm(x-1,y)*r[1]+norm(x,y-1)*r[2]+(E-h)*(r[0]+r[2])
        P+=mm(norm(x,y),h,R)+K*(1-F)
        return P+W*[g0-1+r[1]+r[2],g0-1+r[0]+r[1],U-cap][num]+u-ell
    vals['exception '+str(num)]=max(map(ev,corners))
assert len(vals)==3 and len(tab['static'])==2
vals['direct']=direct+u-ell
assert sorted(row['side'] for row in tab['static'])==['A','C']
modes=Counter(row['mode'] for row in tab['responses'])
assert set(modes)=={'wide','C','base','early','late'}
assert modes['wide']==2 and modes['C']==modes['base']==1
def cover(mode,side,ll,hh):
    ints=sorted((r['lo'],r['hi']) for r in tab['responses'] if r['mode']==mode and r['side']==side)
    assert ints and ints[0][0]==ll and ints[-1][1]==hh
    for (_,d1),(d2,_) in zip(ints,ints[1:]):
        assert d1==d2
    return ints
cover('wide','A',Hcut,h0)
cover('wide','C',Q('.0317'),h0)
cover('C','C',Lcut,Hcut)
cover('base','A',0,Lcut)
assert cover('early','A',Lcut,Hcut)==cover('late','A',Lcut,Hcut)
jmargin=1; weightmargin=1; den=1; rowcount=0
for family in ['static','responses']:
    for row in tab[family]:
        side=row['side'];assert side in ['A','C'];lo,hi=row['lo'],row['hi']
        r0,r1,K,W=row['trial'];assert min(K,W)>=0 and 0<=lo<hi
        trial=[r0,r1,Q('1.1')-r0-r1]
        Zsc=[t,1,t];gamma=opp=Q(0)
        mode=row['mode'] if family=='responses' else 'static'
        if mode=='static':
            assert lo==h0 and hi>=cap/g0
            s=h0*Z/(t+Z*cap/g0)
            assert 0<s<Z and h0>s*cap/g0 and t*s/(h0-s*cap/g0)==Z
            Zsc[0 if side=='A' else 2]=t/(1-s)
        elif mode=='base':
            assert W==0 and lo==0
        else:
            assert 0<lo<hi<=h0
            v0=row['opposite']
            assert v0=={'early':early,'late':late,'C':early,'wide':Q('.019')}[mode]
            if mode in ['early','late']:
                assert side=='A' and Lcut<=lo<hi<=Hcut
            else:
                x0=xbound(ymin if mode=='wide' else Ylo,lo)
                jmargin=min(jmargin,tie_threshold(lo,x0)-v0)
            opp=tilt_k(v0)
            assert opp>=lo/(1-lo)
            gamma=1+opp-opp*(1/lo-(mu if mode=='early' else 0))
            assert gamma<=0
            Zsc[2 if side=='A' else 0]=t/(1+v0)
        steps=row['scales']
        assert len(steps)>0 and sum(r[4] for r in steps)==R
        h=sum(q[3] for q in steps)
        assert 0<h<=E
        moves=[]; oldx=oldy=oldscale=Q(0);Mtheta=Q(0)
        for y,x1,x2,d,w in reversed(steps):
            assert oldscale<y<1 and min(d,w)>0
            if family=='responses':
                assert ymin<=y<=ymax
                if hi<Hcut:assert Ylo<=y<=Yhi
            scale=1/(t*(1-y));den=min(den,1-hi*scale)
            assert hi*scale<1
            theta=scale*(1-hi)/(1-scale*hi)
            G=mm(norm(x1-oldx,x2-oldy),d,w)
            # Move B in the original order with the *old* weight.
            moves.append(((y-oldscale)*norm(oldx-1,oldy)+y*w,G,y,theta))
            Mtheta+=y*G*theta
            oldx,oldy,oldscale=x1,x2,y
        weightmargin=min(weightmargin,Mtheta-Z*gamma*W)
        def ev(r):
            F=projected(r,trial,[1,1,1]); U=r[1]+(t-projected(r,trial,[t,1,t]))/Z
            P=Q(0)
            P+=a*r[0]+(E-h)*(r[0]+r[2])+norm(oldx,oldy-1)*r[2]
            P+=(1-oldscale)*norm(oldx-1,oldy)*r[1]
            for amt,G,y,theta in moves:
                P+=amt*r[1]+G*(1-y*r[1]+y*theta*U)
            # Charge d+opp*(1-rB+d-d/lo+mu*d) on the raised-fee rows.
            slack=t+Z*r[1]-projected(r,trial,Zsc)-Z*(opp*(1-r[1])+gamma*U)
            return P+K*(1-F)+W*slack+u-ell
        label=' '.join((mode,side,dec(lo,6),dec(hi,6)))
        assert label not in vals
        vals[label]=max(map(ev,corners));rowcount+=len(steps)
assert len(vals)==4+len(tab['responses'])+len(tab['static'])
for branch in ['exception','static','wide','base','C','early','late']:
    worst=max((key for key in vals if key.split()[0]==branch),key=vals.get)
    print(worst,upper(vals[worst]))
best=max(vals,key=vals.get);upperprice=vals[best]
assert rowcount==1464 and len(vals)==66
assert upperprice<=Q("1.814539468931454396")
assert (2-D+eta)*(1+eta)+2*eta<=Q("1.814539479999240727")
print('rows, scales, worst case',len(vals),rowcount,best)
print('signed with suffix <=',upper(upperprice))
print('correction',dec(2-D))
print('implementation <=',upper((2-D+eta)*(1+eta)+2*eta))
margins(signed=2-D-upperprice,zetaDen=den,other_width=jmargin,beforeU=weightmargin,
        dimensions=2-D-max(X,Y)-u+ell,
        overall=tab['ceiling']-(2-D+eta)*(1+eta)-2*eta,
        scalar=2-D-X*sqrthi(Q(4,3)),
        array=2-D-max(1+u,2-u))
print('PASS')

