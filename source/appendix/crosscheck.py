"""Supplementary decimal audit. Run in Python 3.11+.
Independent of the interval programs. This diagnostic does not certify rounding.
"""
import json
from decimal import Decimal as D, getcontext
from fractions import Fraction
from itertools import combinations, product
from math import comb
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
getcontext().prec = 70
here = Path(__file__).resolve().parent
def data(name):
    return json.loads((here / 'retuned' / (name+'.json')).read_text())
def q(x):
    f = Fraction(x)
    return D(f.numerator)/f.denominator
def unpack(row):
    return list(map(q,row))
def lg(x):
    return D(x).ln()/D(2).ln()
def close(a,b):
    assert abs(a-b)<D('1e-56'), (a,b)
def entropy(ps):
    return -sum(p*lg(p) for p in ps if p)

law = data('laws')
table = data('witness')
mass = unpack(law['mass'])
g,H,T,ell,v,credit = unpack([law[k] for k in ('g','H','T','ell','v','credit')])
delta = q(table['D'])
M = sum(mass)
B = T+9*M
X,Y = 1+ell,B-v+delta-credit
suffix = 1-g-ell
article = (here.parent/'appendix.tex').read_text()
for x in mass+[g,H,T,ell,v,credit,delta,B]:
    assert f'{x:.15f}'.lstrip('0') in article
# Build the affine action by closure under translations, a shear and a swap.
points = list(product(range(3),repeat=2))
def generated(n):
    unit = tuple(range(9))
    generators = [tuple(3*(u%3)+(w%3) for x,y in points
                        for u,w in [op(x,y)]) for op in
                  (lambda x,y:(x+1,y),lambda x,y:(x,y+1),
                   lambda x,y:(x+y,y),lambda x,y:(y,x))[:n]]
    group = {unit}
    todo = [unit]
    while todo:
        p = todo.pop()
        for a in generators:
            b = tuple(p[i] for i in a)
            if b not in group:
                group.add(b)
                todo.append(b)
    return sorted(group)
def move(w,p):
    return sum(1<<p[i] for i in range(9) if w & (1<<i))
translations,affine = generated(2),generated(4)
assert len(translations)==9 and len(affine)==432
orbits = []
todo = set(range(512))
while todo:
    w = min(todo)
    block = sorted({move(w,p) for p in affine})
    todo.difference_update(block)
    orbits.append(block)
assert list(map(len,orbits))==[1,9,36,12,72,72,54,72,12,54,72,36,9,1]
masks = (1,11,79,95)
R = S = conditional = counts = mean = const = D(0)
raw = [D(0)]*512
scored = [D(0)]*512
rows,columns = [],[]
for m,mask,joint,adjust,scores in zip(mass,masks,law['joint'],data('rows'),law['scores']):
    j = [unpack(row) for row in joint]
    k = mask.bit_count()
    cols = list(map(sum,zip(*j)))
    columns.append(cols)
    ps = list(map(sum,j))
    close(sum(ps),1)
    counts += m*sum(p*entropy([z/p for z in row]) for p,row in zip(ps,j))
    conditional += m*sum(z*lg(comb(k,s)) for row in j for s,z in enumerate(row))
    S += m*(entropy(cols)+sum(z*lg(comb(k,s)) for s,z in enumerate(cols)))
    ws = [w for w in range(512) if w&mask==0]
    z = {w:D(10**9+c) for w,c in zip(ws,adjust)}
    pt = {w:ps[w.bit_count()]*z[w]/sum(z[b] for b in ws if b.bit_count()==w.bit_count()) for w in ws}
    rows.append(pt)
    close(sum(pt.values()),1)
    R += m*entropy(pt.values())
    a,b,c,d = unpack(scores)
    const += m*lg(d)
    for w in range(512):
        r,s = (w&~mask).bit_count(),(w&mask).bit_count()
        pr = j[r][s]*pt[w&~mask]/(ps[r]*comb(k,s))
        raw[w] += m*pr/M
        # Multiply exactly one score factor per disagreeing unordered pair.
        factors = (a,c,b)
        val = D(1)
        for i,h in combinations(range(9),2):
            if ((w>>i)^(w>>h))&1:
                val *= factors[((mask>>i)&1)+((mask>>h)&1)]
        scored[w] += m*d*val/M
        mean += m*pr*lg(val)
close(sum(raw),1)
orbit_credit = moment = D(0)
for block in orbits:
    prob = sum(raw[w] for w in block)
    orbit_credit += M*prob*lg(512*prob/len(block))
    moment += sum(scored[w] for w in block)**2/(512*len(block))
saving = 2*(const+mean)-M*lg(moment)
assert -2*mean<D('.014940') and saving>D('.0000238879')

def agreement(same):
    group = translations if same else affine
    alt = [unpack(vs) for vs in law['alt1' if same else 'alt2']]
    y = unpack(law['Y'])
    gain = sum(m*p*lg(t/p) for m,ps,ts in zip(mass,columns,alt) for p,t in zip(ps,ts))
    for i,mask in enumerate(masks):
        mix = {}
        for j,J in enumerate(masks):
            if same and j!=i:
                continue
            weight = (D(1) if same else mass[j]*y[j]/(M*y[i]))/len(group)
            for p in group:
                K = move(J,p)
                mix[K] = mix.get(K,0)+weight
        # Tabulate the full source law on each mask, then restrict to the overlap.
        probabilities = {w:D(0) for w in rows[i]}
        for K,weight in mix.items():
            j = [m.bit_count() for m in masks].index(K.bit_count())
            marginal = {}
            for word in range(512):
                if word&~K:
                    continue
                a = word.bit_count()
                key = word&~mask
                marginal[key] = marginal.get(key,0)+alt[j][a]/comb(K.bit_count(),a)
            for w in probabilities:
                probabilities[w] += weight*marginal[w&K]
        gain -= mass[i]*sum(p*lg(probabilities[w]) for w,p in rows[i].items())
    return gain
margins = (R+T-X,counts+conditional-g,counts-H,orbit_credit-credit,
           X+g-R-S-v+agreement(True),X+g-T-R-S-v+agreement(False),2+ell-B-v+saving)
for value,bound in zip(margins,unpack(['1.00109e-13','9.81207e-14','9.90970e-14',
                                      '1.00109e-13','4.06576e-13','4.00520e-13','5.01598e-13'])):
    assert value>bound
    assert f'{bound:.5E}'.split('E')[0] in article
    print('Margin',f'{value:.14E}')
print('Cover cost and saving',f'{-2*mean:.20f}',f'{saving:.20f}')

# Independent numerical evaluation of the geometric inequalities.
def add(p,r):
    return p[0]+r[0],p[1]+r[1]
def sub(p,r):
    return p[0]-r[0],p[1]-r[1]
def mult(x,p):
    return x*p[0],x*p[1]
def dot(p,r):
    return p[0]*r[0]+p[1]*r[1]
def length(p):
    return dot(p,p).sqrt()
def price(x,y,z):
    p,q,r = sorted([x,y,z])
    if p*(q+r)<=q*r:
        return r+q
    return (x*y+y*z+x*z)**2/(4*x*y*z)
def support(trial,factors):
    p,b = trial
    test = (p,b,D('1.1')-p-b)
    sides = [mult(f,e) for f,e in zip(factors,unit)]
    pts = [mult(x,e) for x,e in zip(test,sides)]
    # A vertex is incident with two edges. Project both unit tangents.
    def outward(i,j):
        v = sub(pts[i],pts[j])
        return mult(1/length(v),v)
    return [dot(e,add(outward(i,i-1),outward(i,(i+1)%3)))/2 for i,e in enumerate(sides)]

E,R = (ell+1-g)/2,H/2
a,b,c = X-E-R,Y-R,X-E
U = (b,D(0))
h = (b*b+c*c-a*a)/(2*b)
V = (h,(c*c-h*h).sqrt())
close(length(sub(U,V)),a)
def point(x,y):
    return add(mult(x,U),mult(y,V))
z1,z2,z3 = unpack(table['center'])
cos = (z3*z3-z1*z1-z2*z2)/(2*z1*z2)
e1,e2 = (D(1),D(0)),(cos,(1-cos*cos).sqrt())
unit = (e1,e2,mult(-1/z3,add(mult(z1,e1),mult(z2,e2))))
close(length(unit[2]),1)
Z,g0,cap = unpack([table[k] for k in ('zeta','g0','cap')])
t = 1-Z
flat,anchor = (1,1,1),(t,1,t)
def cube(cost):
    return max(cost(*r) for r in product((D(0),D(1)),repeat=3))+suffix
def inner(p,r):
    return sum(w*x for w,x in zip(p,r))
def single(i,params):
    x,y,h,p,q,K,W = unpack(params)
    Q = point(x,y)
    base = support((p,q),flat)
    star = support((p,q),anchor)
    def cost(A,B,C):
        arm = (a+E-h)*A+length(sub(U,Q))*B+(length(sub(V,Q))+E-h)*C
        test = (B+C+g0-1,A+B+g0-1,B+(t-inner(star,(A,B,C)))/Z-cap)[i]
        return arm+price(length(Q),h,R)+K*(1-inner(base,(A,B,C)))+W*test
    return cube(cost)
def chain(row):
    mode = row.get('mode','static')
    side = 0 if row['side']=='A' else 2
    p1,p2,K,W = unpack(row['trial'])
    lo,hi = unpack([row['lo'],row['hi']])
    tilt = list(anchor)
    gain = gamma = D(0)
    if mode=='static':
        tilt[side] = t/(1-lo*Z/(t+Z*cap/g0))
    elif mode!='base':
        s = q(row['opposite'])
        tilt[2-side] = t/(1+s)
        gain = t*s/(Z*(1+s))
        gamma = 1+gain-gain*(1/lo-(D('.18') if mode=='early' else 0))
    base,star,other = [support((p1,p2),m) for m in (flat,anchor,tilt)]
    seq = [unpack(vs) for vs in row['scales']]
    close(sum(r[4] for r in seq),R)
    h = sum(r[3] for r in seq)
    assert 0<h<=E
    steps = []
    current = (D(0),D(0))
    position = 0
    for y,x1,x2,d,w in reversed(seq):
        assert position<y<1
        target = point(x1,x2)
        move_B = (y-position)*length(sub(current,U))+w*y
        G = price(length(sub(current,target)),d,w)
        theta = (1-hi)/(t*(1-y)-hi)
        steps.append((move_B,G,y,theta))
        current,position = target,y
    assert sum(G*y*theta for _,G,y,theta in steps)>=Z*W*gamma
    def cost(A,B,C):
        r = (A,B,C)
        Dstar = (t+Z*B-inner(star,r))/Z
        value = (a+E-h)*A+(length(sub(current,V))+E-h)*C
        value += B*(1-position)*length(sub(current,U))
        for dist,G,y,theta in steps:
            value += B*dist+G*(1-y*B+y*theta*Dstar)
        value += K*(1-inner(base,r))
        value += W*(t+Z*B-Z*gain*(1-B)-inner(other,r)-gamma*Z*Dstar)
        return value
    return cube(cost)
results = [('direct',D('1.248')*(1-g0)+D('1.68')*(1-D('.85')*(1-g0))/D('.65')+suffix)]
results.extend(('single',single(i,r)) for i,r in enumerate(table['exceptions']))
for row in table['static']+table['responses']:
    results.append((row.get('mode','static'),chain(row)))
groups = ['direct','single','static','wide','base','C','early','late']
upper = ['1.800907018417','1.814533399334','1.814534757172','1.814539234897',
         '1.814539385155','1.814537478407','1.814539438336','1.814539468932']
for tag,n,limit in zip(groups,[1,3,2,2,1,1,28,28],upper):
    vals = [v for g,v in results if g==tag]
    assert len(vals)==n and max(vals)<D(limit) and limit in article
    print(tag,n,f'{max(vals):.24f}')
logs = [D(s.split()[-1]) for s in (here/'replay.txt').read_text().splitlines()
        if 'suffix <=' in s][:66]
assert len(results)==len(logs)==66
for (_,v),w in zip(results,logs):
    assert 0 <= w-v < D('1e-18')
best = max(v for _,v in results)
eta = D('5e-14')
total = (1+eta)*(max(best,2-delta)+eta)+2*eta
assert best<D('1.814539468931454396')<2-delta
assert total<=D('1.814539479999240727')<D(table['ceiling'])
print('Implementation',total,'slack',D(table['ceiling'])-total)
print('PASS decimal cross-check')
