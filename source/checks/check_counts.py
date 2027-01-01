#!/usr/bin/env python3
"""Independent finite numerical audit of Sections 6-8. Python 3.10+.

Run python3 check_counts.py PATH/TO/certificate. Uses 60-digit Decimal
arithmetic with nearest rounding, as a cross-check, not an interval proof.
Reads the witness JSON and the literal 'points' list. Does not execute or
import any verifier. Reconstructs the affine group from ordered affine bases.
"""
import ast
import json
import sys
from collections import Counter, defaultdict
from decimal import Decimal as D, getcontext
from functools import cache
from math import comb
from pathlib import Path

getcontext().prec = 60
if len(sys.argv) != 2:
    raise SystemExit("Usage: python3 check_counts.py PATH/TO/certificate")
base = Path(sys.argv[1])
def dec(s):
    top, sep, bottom = str(s).partition("/")
    return D(top) / D(bottom or 1)
def data(name):
    def convert(x):
        if isinstance(x, list):
            return [convert(y) for y in x]
        if isinstance(x, dict):
            return {k: convert(v) for k, v in x.items()}
        return dec(x)
    return convert(json.loads((base / (name + '.json')).read_text()))

parts, adjustments, scores = (data(f) for f in ("laws", "rows", "donor"))
points, = (ast.literal_eval(s.value)
           for s in ast.parse((base / 'check_moments.py').read_text()).body
           if isinstance(s, ast.Assign) and isinstance(s.targets[0], ast.Name)
           and s.targets[0].id == 'points')
shares = [D('.47978'), D('.52022')]
def mix(key):
    return sum(a*p[key] for a,p in zip(shares,parts))
two = D(2)
@cache
def lg(x):
    return D(x).ln()/two.ln()
@cache
def exp2(x):
    return (x*two.ln()).exp()
def entropy(probs):
    return -sum(x*lg(x) for x in probs)
def margin(name,x,check=True):
    print(f"{name:29} {x: .15E}")
    if check:
        assert x > 0
def close(x,y):
    assert abs(x-y)<D('1e-50'), (x,y)

# Point labels are a*3+b. Start with a base point and two independent vectors.
def add(p,q):
    return 3*((p//3 + q//3)%3)+(p%3 + q%3)%3
def mul(a,p):
    return (0,p,add(p,p))[a]
plane = range(9)
affine = [[add(o,add(mul(p//3,u),mul(p%3,v))) for p in plane]
          for o in plane for u in plane if u for v in plane
          if v not in (0,u,mul(2,u))]
translations = [[add(p,b) for p in plane] for b in plane]
assert len({tuple(t) for t in affine}) == 432
def image(x,t):
    return sum(1<<t[a] for a in plane if x & (1<<a))
words = range(512)
orbits = {min(image(x,t) for t in affine): None for x in words}
for x in orbits:
    orbits[x] = {image(x,t) for t in affine}
assert len(orbits) == 14 and sum(map(len,orbits.values())) == 512
print("Orbit sizes", [len(c) for c in orbits.values()])
masks = (1,11,79,95)
k = list(map(int.bit_count,masks))
classes = range(4)
pullbacks = [[Counter(image(I,t) for t in group) for I in masks]
             for group in (translations,affine)]
@cache
def nu(n,j):
    return D(comb(n,j)) / (1<<n)

def check_part(q,P,uniform=False):
    def emit(name,value):
        if not uniform or name.startswith(("views", "completions")):
            margin(name,value,check=not uniform)
    print("\nPart", "AB"[q])
    m,J = P['mass'],P['joint']
    M = P['M'] = sum(m)
    P['B'] = P['T'] + 9*M
    R = P['R'] = [list(map(sum,L)) for L in J]
    p = P['p'] = [list(map(sum,zip(*L))) for L in J]
    F = sum(m[i]*k[i] for i in classes)
    rho, raw = [],[]
    row,src,row_w,src_w,info = [D(0)]*5
    for i,I in enumerate(masks):
        close(sum(R[i]),1)
        xlist = [x for x in words if x&I==0]
        z = dict(zip(xlist, (D(10**9) + (0 if uniform else a) for a in adjustments[q][i]), strict=True))
        den = defaultdict(int)
        for x in xlist:
            den[x.bit_count()] += z[x]
        r = {x:z[x]/den[x.bit_count()] for x in xlist}
        rho.append(r)
        law = []
        for W in words:
            x = W & ~I
            b = (W&I).bit_count()
            law.append(J[i][x.bit_count()][b]*r[x]/comb(k[i],b))
        close(sum(law),1)
        raw.append(law)
        # Calculate information directly on row and source PATTERNS.
        xmass,ymass = defaultdict(int),defaultdict(int)
        for W in words:
            xmass[W&~I] += law[W]
            ymass[W&I] += law[W]
        hr,hs = entropy(xmass.values()),entropy(ymass.values())
        row += m[i]*hr
        src += m[i]*hs
        info += m[i]*(hr+hs-entropy(law))
        row_w += m[i]*entropy(R[i])
        src_w += m[i]*entropy(p[i])
    total = [sum(m[i]*raw[i][W] for i in classes) for W in words]
    credit = D(0)
    for orbit in orbits.values():
        x = sum(total[W] for W in orbit)
        credit += x*lg(512*x/(M*len(orbit)))
    X,g,T,H,v = (1+P['ell'],P['g'],P['T'],P['H'],P['v'])
    emit("R+T-X",row+T-X)
    emit("S-I-g",src-info-g)
    emit("h_R-H",row_w-H)
    emit("h_S-I-H",src_w-info-H)
    emit("orbit credit excess",credit-P['credit'])
    emit("fixed words",3*M+T-v-P['credit'])
    emit("same raw row (paper)",T-v-sum(m[i]*lg((1+8*two**(-((2*(9-k[i])+2)//3)))/9)
                                          for i in classes))
    # Also compute this saving exactly by string equality on the row positions.
    exact = sum(m[i]*lg(D(9*512)/sum(1 for t in translations for W in words
                      if ((image(W,t)^W)&~I)==0)) for i,I in enumerate(masks))
    emit("same raw row (direct)",T-v+exact)
    emit("private",1-H-v)
    emit("collision entropy", -H-sum(m[i]*lg(sum(nu(9-k[i],a)**2
                    for a in range(10-k[i]))) for i in classes))

    def view(which):
        alt = P['alt'+str(which)]
        same,complete = which==1,which==3
        y = None if same else P['trial_y' if complete else 'Y']
        # Pay inverse trial probability directly instead of entropy + divergence.
        cost = -sum(m[i]*r*lg(alt[i][b]/comb(k[i],b)) for i in classes
                    for b,r in enumerate(p[i]))
        if complete:
            cost -= sum(m[i]*r*lg(P['densities'][i][b]) for i in classes
                        for b,r in enumerate(p[i]))
        for i,I in enumerate(masks):
            byrow = defaultdict(int)
            for j in ([i] if same else classes):
                probs = [z/comb(k[j],b) for b,z in enumerate(alt[j])]
                ratio = D(1)/9 if same else m[j]*y[j]/(M*y[i]*432)
                for U,cnt in pullbacks[not same][j].items():
                    # Each view repeats 2^h times over full words. For B completions
                    # the product of 2^(k_j-k_i) is one on the class quotas.
                    scale = ratio*cnt*two**(k[j]-k[i] if complete else -(I&~U).bit_count())
                    for W in words:
                        z = probs[(W&U).bit_count()]
                        if complete:
                            z *= P['densities'][i][(W&I).bit_count()]
                        byrow[W&~I] += scale*z
            cost += m[i]*sum(R[i][x.bit_count()]*r*lg(byrow[x])
                             for x,r in rho[i].items())
        return cost
    emit("views, unchanged", X+g-row-v-view(1))
    emit("views, changed", X+g-row-v-T-view(2))
    emit("completions, unchanged", X+1-row-v-F)
    if q==1:
        extra = view(3)
    else:
        # Average over actual random donor masks instead of the orbit formula.
        avg = [D(0)]*512
        for j in classes:
            for U,cnt in pullbacks[1][j].items():
                scale = m[j]*cnt/(M*432)
                for W in words:
                    avg[W] += scale*scores['source'][j][(W&U).bit_count()]*scores['total'][j][W.bit_count()]
        extra = src-info
        for i,I in enumerate(masks):
            bypair = defaultdict(int)
            for W in words:
                bypair[(W&~I).bit_count(),(W&I).bit_count()] += raw[i][W]*avg[W]
            for (w,b),z in bypair.items():
                a = J[i][w][b]
                extra += m[i]*a*lg(z/(a*scores['source'][i][b]*scores['total'][i][w+b]))
    emit("completions, changed",X+1-row-v-T-extra)

for q,p in enumerate(parts):
    check_part(q,p)

# For the entropy factors, maximize the entropy/divergence objective at
# the tilted law, and evaluate the objective itself (rather than K).
@cache
def price(n,beta,t):
    q = [nu(n,x) for x in range(n+1)]
    r = [exp2(lg(x)*(1-beta*t/(1+t))) for x in q]
    z = [a/sum(r) for a in r]
    kl = sum(a*lg(a/b) for a,b in zip(z,q))
    return exp2(beta*t*entropy(z)-(1+t-beta*t)*kl)

def overlap(i,j,kind):
    if kind == 0:
        return [(masks[i],1)]
    return pullbacks[kind-1][j].items()

def moments(P,kind,y,local):
    # Kinds: zero displacement, same tag nonzero displacement, changed tag.
    mass = P['mass']
    ans = 0
    for i,I in enumerate(masks):
        value = 0
        for j in (classes if kind==2 else [i]):
            den = [1,9,432][kind]
            score = sum(freq*local(i,j,U) for U,freq in overlap(i,j,kind))/D(den)
            if kind==2:
                score *= mass[j]*y[j]/(P['M']*y[i])
            value += score
        ans += mass[i]*lg(value)
    return ans

T,v,B,ell = map(mix,('T','v','B','ell'))
u = 1-mix('g')
D0 = D('.1854339532977')
cstar = 2-v-T-D('2e-9')
start = D('.30')
keys = [(q,i,d) for q in (0,1) for i in classes for d in range(k[i]+1)]
assert len(keys)==38 and points[0][2]==''.join(str(int(d!=k[i])) for q,i,d in keys)
def quad(n,x):
    return ((2*x-n)**2-n)//2

def check_endpoint(index,alpha,directions,settings):
    t,*y = map(dec,settings.split())
    assert len(y)==4 and min(y)>0 and 0<t*alpha<D('.5')
    z=t*alpha
    a_star = alpha*(1-shares[0]*parts[0]['H'])+(1-alpha)*(B-T+u-ell)
    terms = [D(0)]*3
    improved = D(0)
    for q,P in enumerate(parts):
        @cache
        def factor(i,d):
            h = k[i]-d
            r = exp2(t*(2*alpha-1)*h)
            if directions[q,i,d]:
                r *= price(d,alpha,t)
                if q==0:
                    r *= price(9-k[i],alpha,t)
            else:
                r *= price(h,1-alpha,t)
                if q==0:
                    r *= price(9-h,alpha,t)
            return r
        for b in range(3):
            terms[b] += shares[q]*moments(P,b,y,lambda i,j,U: factor(i,(masks[i]&U).bit_count()))
        if alpha!=D('.4370'):
            continue
        # Transcribed from the two endpoint witnesses. Average the tilt
        # over all 512 words for one representative mask of each overlap.
        if q==0:
            coef = ([-1887,-2838,-4363,-5633,0,5824,4396,3873] if index==1 else
                    [-1864,-2619,-4340,-5610,0,5716,3927,3419])
        else:
            coef = [512,531,528,506,0,6315,5003,4603]
        coef = [D(a)/10**6 for a in coef]
        adj = sum(P['mass'][i]*coef[i+shift]*sum(pr*quad(len(law)-1,x) for x,pr in enumerate(law))
                  for shift,key in ((0,'R'),(4,'p')) for i,law in enumerate(P[key]))
        memo = {}
        def tilted(i,j,U,full):
            I = masks[i]
            d = (I&U).bit_count()
            key = (i,j,d,full)
            if key not in memo:
                h = k[i]-d
                left = directions[q,i,d]
                total = D(0)
                for W in words:
                    w,l,r = (W&~I).bit_count(),(W&I&U).bit_count(),(W&U).bit_count()
                    score = coef[i]*quad(9-k[i],w)+coef[j+4]*quad(k[j],r)
                    if left:
                        likelihood = nu(d,l)*(nu(9-k[i],w) if full else 1)
                    else:
                        likelihood = nu(9-h,w+l) if full else D(1)
                    total += exp2(score-z*lg(likelihood))
                hidden = 1 if left else price(h,1-alpha,t)
                memo[key] = total/512*hidden*exp2(t*(2*alpha-1)*h)
            return memo[key]
        zero = moments(P,2,y,lambda i,j,U: tilted(i,j,U,False))-adj
        if q==0:
            zero += z*P['H']
            full = moments(P,2,y,lambda i,j,U: tilted(i,j,U,True))-adj
            print(f"    A full {full:.16g}, zero {zero:.16g}")
            zero = max(full,zero)
        improved += shares[q]*zero
    def gap(C):
        return 2+ell-B-max(terms[0],v-T+terms[1],v+C)-t*(a_star-cstar)
    if alpha==D('.4370'):
        print(f"    without the visible tilt {gap(terms[2]):.15E}")
        terms[2] = improved
    s = gap(terms[2])
    margin(f"endpoint {index+1}, alpha {alpha}",s)
    assert s > D('2.3e-8')

print("\nExceptional completions, savings before the 2.3e-8 reserve")
first, second = points[1][2], points[2][2]
assert [i for i in range(len(first)) if first[i] != second[i]] == [4]
assert first[4] == '1' and second[4] == '0'
for ix,(left,right,bits,one,two_spec) in enumerate(points):
    assert D(left)==start<D(right) and set(bits)=={'0','1'}
    dirs = dict(zip(keys,map(int,bits),strict=True))
    assert all(not dirs[q,i,k[i]] for q in range(2) for i in classes)
    check_endpoint(ix,D(left),dirs,one)
    check_endpoint(ix,D(right),dirs,two_spec)
    start=D(right)
assert start==1
hidden = lambda i,j,U: two**(masks[i]&~U).bit_count()
y_tail = list(map(D,"1 1.521134 2.370638 2.997747".split()))
m0,m1,m2 = (sum(a*moments(P,b,y_tail,hidden) for P,a in zip(parts,shares)) for b in range(3))
fallback=1-D0+max(T+m0,v+m1,v+T+m2)
assert fallback<D('1.677')
print(f"Fallback left rate            {fallback:.17f}")
print("All checked inequalities hold in this numerical cross-check.")

print("\nSensitivity experiment only. Uniform rows at each weight, all other data fixed.")
print("A negative margin means the corresponding estimate misses its target.")
for q,p in enumerate(parts):
    check_part(q,p,uniform=True)
