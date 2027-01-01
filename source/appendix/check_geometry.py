"""Directed certificate for the B payment argument. Pass the directory name as argument."""
import sys
from math import isqrt
from pathlib import Path
sys.path.insert(0, str(Path(sys.argv[1]).resolve()))
from model import Q, data, X, Z as Y, L, H, u, ell, D, ceiling
if not __debug__:raise RuntimeError("Use assertions")
tab=data("witness.json")
z=tuple(map(Q,tab['center']))
Z,g0,cap,H0,ymin,ymax = (Q(tab[k]) for k in
    ['zeta','g0','cap','H0','Ymin','Ymax'])
assert Q(tab['D'])==D and Q(tab['ceiling'])==ceiling
assert len(z)==3 and min(z)>0 and 2*max(z)<sum(z)
assert 0<Z<1 and 0<cap<g0<1 and 0<H0<cap/g0<1
t=1-Z
assert 0<ymin<=ymax<1
Tmin=1/(t*(1-ymin))
Tmax=1/(t*(1-ymax))
assert Tmax*H0<1
assert (Z,H0,cap,g0,ymin,ymax)==tuple(map(Q,(".1965",".0355",".00291",".038",".30",".45")))
assert D==Q(".185460520001") and ceiling==Q("1.81453948")
assert z==tuple(map(Q,(".97085","1.338959",".98936")))
# Excluding a small loss at B via the direct transport estimate
cosine=lambda i,j,k:(z[k]**2-z[i]**2-z[j]**2)/(2*z[i]*z[j])
assert cosine(0,2,1)<=0 and max(cosine(0,1,2),cosine(1,2,0))<=-Q(".65")
assert 2*Q(".7")**2<=1 and X<=Q("1.248") and Y<=Q("1.68")
assert Q("1.248")-Q("1.68")*Q(".85")/Q(".65")<0
direct=Q("1.248")*(1-g0)+Q("1.68")*(1-Q(".85")*(1-g0))/Q(".65")
assert direct<Q("1.672") and direct+u-ell<2-D
# Common parameters for the main comparison
lc,hc,cy,dy,early,late,mu=map(Q,(".03154",".03288",".34",".445",".025",".064",".18"))
assert ymin<=cy<=dy<=ymax and H0/2<lc<hc<H0
def xs(y,l):
    f=t*(1-y)
    assert f>l
    return (1-f)/(f-l)
def until(l,x):
    assert 2*l>H0 and l<H0
    return (2*l-H0)*x/(1+(H0-l)*x)
def gain(s):return t*s/(Z*(1+s))
assert Q(".94")<=xs(cy,lc)<=xs(dy,hc)<=Q("1.35")
# All positive responses have the same maximizing input if any reaches lc.
x0,xstar,xmax=xs(ymin,0),xs(ymin,lc),xs(ymax,H0)
assert lc*xstar/(H0*xmax)>Q(".533")
assert 1-(1-lc/H0)*xmax/x0>Q(".803")
assert H0/(H0+lc)<Q(".530")
print("full interval share and payment comparisons passed")
def curvature():
    ratios=[]
    for k in range(94,135):
        xm,xp=Q(k,100),Q(k+1,100)
        a=Q(".0273")*xm
        assert 0<early<a<late and a<until(lc,xm)
        gap=1/(hc*xp)-1/gain(early)
        assert gap>0
        eps=mu*cap/gap
        C=(late-a+1/(1+a)-1/(1+late))/g0
        den=1-C*(1+a)*eps/(a*a)
        assert den>0
        growth=(late/a)**2*(1+a)/((1+late)*den)
        ratios.append((1+1/gain(late))*growth/(1+1/(hc*xp)))
        assert ratios[-1]<=1
    return max(ratios)
E,R=L/2,H/2
a,b,c=X-E-R,Y-R,X-E
assert min(a,b,c)>0 and abs(b-c)<a<b+c and 2*(E+R)<=X and H<=Y
flat=(1,1,1)
anchor=(1-Z,1,1-Z)
grid=10**35
def sqrtup(t):
    assert t>=0
    v=Q(isqrt(t.numerator*grid**2//t.denominator)+1,grid)
    assert v*v>=t
    return v
def norm(x,y):
    return sqrtup((b*x)**2+(c*y)**2+(b*b+c*c-a*a)*x*y)
def mm(x,y,z):
    p,q,r=sorted((x,y,z),reverse=True)
    assert r>=0
    if r*(p+q)<=p*q:return p+q
    return p+q+(r*(p+q)-p*q)**2/(4*p*q*r)
def report(x):
    v=10**18
    n=-(-x.numerator*v//x.denominator)
    return f'{n//v}.{n%v:018d}'
def support(arms,trial,multipliers,weight):
    assert weight>=0 and min(multipliers)>0 and min(trial)>0
    v=[x*y for x,y in zip(trial,multipliers)]
    for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
        cs=(z[k]**2-z[i]**2-z[j]**2)/(2*z[i]*z[j])
        assert -1<cs<1
        length=sqrtup(v[i]**2+v[j]**2-2*cs*v[i]*v[j])
        for p,q in [(i,j),(j,i)]:
            arms[p]-=weight*multipliers[p]*(v[p]-v[q]*cs)/(2*length)
def residual(arms):return sum(max(v,0) for v in arms)
def exception(case,row):
    x,y,h,pa,pb,K,W=map(Q,row)
    assert 0<=h<=E and min(K,W)>=0
    trial=pa,pb,Q('1.1')-pa-pb
    arms=[a+E-h,norm(x-1,y),norm(x,y-1)+E-h]
    cost=mm(norm(x,y),h,R)+K
    support(arms,trial,flat,K)
    if case in (0,1):
        arms[2 if case==0 else 0]+=W
        arms[1]+=W
        cost+=W*(g0-1)
    elif case==2:
        arms[1]+=W
        cost+=W*((1-Z)/Z-cap)
        support(arms,trial,anchor,W/Z)
    else:
        raise ValueError("exception index")
    return cost+residual(arms)+u-ell

def chain(row,static):
    pa,pb,K,W=map(Q,row['trial'])
    assert min(K,W)>=0 and row['side'] in ('A','C')
    lo,hi=map(Q,(row['lo'],row['hi']))
    assert 0<=lo<hi<1
    trial=pa,pb,Q('1.1')-pa-pb
    gamma=coef=Q(0)
    if static:
        assert lo==H0 and hi>=cap/g0
        s=lo*Z/(t+Z*cap/g0)
        assert 0<s<Z and s*cap<lo*g0
        assert t*s/(lo-s*cap/g0)==Z
    elif lo==0:
        s=Q(0)
        assert W==0 and row["mode"]=="base" and hi==lc
    else:
        assert H0/2<lo<H0 and hi<=H0
        s=Q(row["opposite"])
        coef=gain(s)
        mode=row["mode"]
        if mode in ("wide","C"):
            x0=xs(ymin if mode=="wide" else cy,lo)
            assert 0<s<until(lo,x0) and coef>=lo/(1-lo)
        else:
            assert mode in ("early","late") and lc<=lo<hi<=hc
            assert s==(early if mode=="early" else late)
        gamma=1+coef-coef*(1/lo-(mu if mode=="early" else 0))
        assert gamma<=0
    tilt=list(anchor)
    if coef:tilt[2 if row['side']=='A' else 0]=t/(1+s)
    else:tilt[0 if row['side']=='A' else 2]=t/(1-s)
    seq=[tuple(map(Q,r)) for r in row['scales']]
    assert len(seq)>0
    h=sum(r[3] for r in seq)
    assert h<=E and sum(r[4] for r in seq)==R
    arms=[a+E-h,Q(0),norm(seq[0][1],seq[0][2]-1)+E-h]
    M=Q(0)
    prev=1
    cost=K
    for (y,x1,x2,d,w),(_,n1,n2,_,_) in zip(seq,seq[1:]+[(0,0,0,0,0)]):
        assert 0<y<prev and min(d,w)>0
        T=1/((1-y)*(1-Z))
        if not static:
            assert ymin<=y<=ymax
            if hi<hc:assert cy<=y<=dy
        assert T*hi<1
        theta=T*(1-hi)/(1-T*hi)
        G=mm(norm(x1-n1,x2-n2),d,w)
        G=Q(-(-G.numerator*grid//G.denominator),grid)
        # Raise G before expanding the nonnegative bound on the diagonal.
        cost+=G
        arms[1]+=(prev-y)*norm(x1-1,x2)+y*w-y*G
        M+=y*G*theta
        prev=y
    # Add W times the tilted penalty, then use d <= U.
    anchor_weight=M/Z-W*gamma
    assert anchor_weight>=0
    arms[1]+=prev*b+Z*(anchor_weight+W*(1+coef))
    cost+=(anchor_weight+W)*t-W*Z*coef
    support(arms,trial,flat,K)
    support(arms,trial,anchor,anchor_weight)
    support(arms,trial,tilt,W)
    return cost+residual(arms)+u-ell

# The outer maximum uses all response scales. The inner maximum uses
# just those in [cy,dy]. A chain with hi<hc may only use the latter.
assert len(tab['exceptions'])==3
assert sorted(r['side'] for r in tab['static'])==['A','C']
rows=tab["responses"]
group=lambda k:[r for r in rows if r['mode']==k]
assert len(group("base"))==1 and Q(group("base")[0]["lo"])==0
assert sorted(r["side"] for r in group("wide"))==["A","C"]
for r in group("wide"):
    assert 0<Q(r["lo"])<=hc and Q(r["hi"])==H0
assert len(group("C"))==1
r=group("C")[0]
assert r["side"]=="C" and Q(r["lo"])==lc and Q(r["hi"])==hc
def intervals(k):
    prev=lc
    out=[]
    for r in group(k):
        assert r["side"]=="A" and Q(r["lo"])==prev
        prev=Q(r["hi"])
        out.append(prev)
    assert prev==hc
    return out
assert intervals("early")==intervals("late")
assert len(rows)==sum(len(group(k)) for k in ["base","wide","C","early","late"])
print("direct via median with suffix <=",report(direct+u-ell))
print("41 intervals, maximum growth test ratio <=",report(curvature()))
prices=[]
def check(label,value):
    prices.append(value)
    print(label,'with suffix <=',report(value))

for i,k in enumerate(('low deletion A','low deletion C','large deficit')):
    check(k,exception(i,tab['exceptions'][i]))
for key in ('static','responses'):
    for row in tab[key]:
        label=' '.join([row.get('mode',key),row['side'] if Q(row['lo']) else 'both',row['lo'],row['hi']])
        check(label,chain(row,key=='static'))
print('rows',len(prices),'maximum',report(max(prices)))
print('chain steps',sum(len(r['scales']) for r in rows+tab['static']))
assert len(prices)==65 and sum(len(r['scales']) for r in rows+tab['static'])==1464
assert max([direct+u-ell,max(X,Y)+u-ell]+prices)<=Q('1.814539468931454396')<2-D
eta=Q('5e-14')
total=(2-D+eta)*(1+eta)+2*eta
assert total<=Q('1.814539479999240727')<ceiling
print('correction',report(2-D))
print('including implementation <=',report(total))
print('verified ceiling',report(ceiling))
