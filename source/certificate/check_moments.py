"""Endpoint certificates for the profile bounds."""
from model import *

prefix=X*root_upper(Q(4,3))+u-ell
points=[
  ("0.3","0.4","10111011111011111101011101111101111110","0.383886 1.000000 0.891985 0.814778 0.788281","0.079310 1.000000 0.981606 0.969174 0.966114"),
  ("0.4","0.4370","10111011110011111001011001111001111000","0.083026 1.000000 0.980757 0.967836 0.964759","0.039 1.0 0.9919914 0.9872689 0.9865801"),
  ("0.4370","0.5","10110011110011111001011001111001111000","0.039 1.0 0.9919918 0.9872685 0.9865792","0.063712 1.000000 0.990454 0.987548 0.988762"),
  ("0.5","0.6","10110011100011110001011001110001110000","0.070775 1.000000 0.989428 0.986270 0.987622","0.137466 1.000000 0.991753 1.002949 1.013803"),
  ("0.6","1","10110011000011100001010001100001100000","0.167778 1.000000 0.990425 1.003918 1.016917","0.450000 1.000000 1.181264 1.475506 1.655059"),
]
def hi(x):return -loglo(1/Q(x))
def power(a):
    v0=Q(int(2**float(a)*10**12)+3,10**12)
    assert loglo(v0)>=a
    return v0
@lru_cache(None)
def overlap(i,j,same):
    return Counter((i&sum(1<<p[t] for t in range(9) if (j>>t)&1)).bit_count()
                   for p in aff(same))
keys=[(i,d) for i in masks for d in range(i.bit_count()+1)]
def threshold(alpha,spec,word):
    t,*y=qs(spec)
    assert len(y)==4 and min(y)>0 and 0<t and 2*t*alpha<1
    opt=dict(zip([(z,i,d) for z in (True,False) for i,d in keys],word))
    @lru_cache(None)
    def cost(n,b):
        value=sum(power((1-b*t/(1+t))*hi(Q(comb(n,l),2**n))) for l in range(n+1))
        return (1+t)*hi(value)
    @lru_cache(None)
    def local(i,d,part):
        h=i.bit_count()-d
        if opt[part,i,d]=='1':
            value=cost(d,alpha)+(cost(9-i.bit_count(),alpha) if part else 0)
        else:
            value=cost(h,1-alpha)+(cost(9-h,alpha) if part else 0)
        return power(t*(2*alpha-1)*h+value)
    def F(i,j,same,part):
        counts=overlap(i,j,same)
        return sum(n*local(i,d,part) for d,n in counts.items())/sum(counts.values())
    def restrained(part,data):
        row=first if part else second
        mass,M=data.mass,data.M
        second_endpoint=word==points[2][2]
        assert t==Q(".039")
        vals=([[-1887,-2838,-4363,-5633,0,5824,4396,3873],
               [512,531,528,506,0,6315,5003,4603]],
              [[-1864,-2619,-4340,-5610,0,5716,3927,3419],
               [512,531,528,506,0,6315,5003,4603]])[second_endpoint][not part]
        s,p=qs(" ".join(map(str,vals[:4]))),qs(" ".join(map(str,vals[4:])))
        s=[x/10**6 for x in s]
        p=[x/10**6 for x in p]
        def U(n,x):return ((2*x-n)**2-n)//2
        def mean(v):return sum(c*U(len(v)-1,x) for x,c in enumerate(v))
        adj=sum(m*(r*mean(w)+b*mean(z)) for m,r,b,w,z in
                zip(mass,s,p,row.rows,row.types))
        @lru_cache(None)
        def weight(n,k):
            return power(t*alpha*hi(Q(2**n,comb(n,k))))
        @lru_cache(None)
        def tilt(i,j,w,z):
            return power(s[i]*U(9-masks[i].bit_count(),w)+p[j]*U(masks[j].bit_count(),z))
        def meanfactor(i,j,full):
            I,J=masks[i],masks[j]
            out=Q()
            for d,freq in overlap(I,J,False).items():
                h=I.bit_count()-d
                e=J.bit_count()-d
                n=9-I.bit_count()
                left=opt[part,I,d]=='1'
                avg=Q()
                for x in range(e+1):
                    for r in range(n-e+1):
                        for l in range(d+1):
                            w,z=x+r,x+l
                            if left:
                                price=weight(d,l)*(weight(n,w) if full else 1)
                            else:
                                price=weight(9-h,w+l) if full else 1
                            avg+=comb(e,x)*comb(n-e,r)*comb(d,l)*price*tilt(i,j,w,z)
                b=Q() if left else cost(h,1-alpha)
                out+=freq*avg*power(t*(2*alpha-1)*h+b)/2**(n+d)
            return out/432
        def value(full):
            return -adj+sum(m*hi(sum(n*z*meanfactor(i,j,full)
                for j,(n,z) in enumerate(zip(mass,y)))/(M*r))
                for i,(m,r) in enumerate(zip(mass,y)))
        if part:
            full=value(True)
            zero=value(False)+t*alpha*data.H
            show("A full, zero after restoring common factor",full,zero)
            return max(full,zero)
        return value(False)
    O=C=Z0=Q(0)
    for part,mu,data in [(True,shareA,A),(False,1-shareA,B0)]:
        mass,M=data.mass,data.M
        Z0+=mu*sum(m*hi(local(i,i.bit_count(),part)) for i,m in zip(masks,mass))
        O+=mu*sum(m*hi(F(i,i,True,part)) for i,m in zip(masks,mass))
        C+=mu*sum(m*hi(sum(n*z*F(i,j,False,part) for j,n,z in zip(masks,mass,y))/(M*r))
                  for i,m,r in zip(masks,mass,y))
    cap=2-v-T-cap_slack
    base=alpha*(1-shareA*A.H)+(1-alpha)*(B-T+u-ell)
    if alpha==Q(".4370"):
        C=shareA*restrained(True,A)+(1-shareA)*restrained(False,B0)
    charge=B+max(Z0,v-T+O,v+C)+t*(base-cap)
    return 2+ell-charge
prev=Q('.30')
assert points[0][2]==2*''.join('1' if d<i.bit_count() else '0' for i,d in keys)
worst=Q(1)
for l,r,word,a,b in points:
    assert Q(l)==prev<Q(r) and len(word)==2*len(keys) and set(word)=={'0','1'}
    assert all(bit=='0' for bit,(i,d) in zip(word,keys*2) if i.bit_count()==d)
    lo,upper_gap=threshold(Q(l),a,word),threshold(Q(r),b,word)
    show("endpoint savings "+l+" "+r,lo,upper_gap)
    worst=min(worst,lo,upper_gap)
    prev=Q(r)
show('raw tail savings',worst)
assert prev==1 and worst>Q('0.000000023')
mid=2-D-cap_slack/2

# Unreplicated fallback left entries use raw hidden strings.
@lru_cache(None)
def hidden_mean(i,j,same):
    cnt=overlap(i,j,same)
    return sum(n*2**(i.bit_count()-d) for d,n in cnt.items())/Q(sum(cnt.values()))
y0=qs("1 1.521134 2.370638 2.997747")
O0=C0=Q(0)
for mu,data in [(shareA,A),(1-shareA,B0)]:
    mass,M=data.mass,data.M
    O0+=mu*sum(m*hi(hidden_mean(i,i,True)) for i,m in zip(masks,mass))
    C0+=mu*sum(m*hi(sum(n*r*hidden_mean(i,j,False) for j,n,r in zip(masks,mass,y0))/(M*t))
       for i,m,t in zip(masks,mass,y0))
fallback=1-D+max(T,v+O0,v+T+C0)
show("fallback left",fallback)
assert fallback<mid


rates={"answer":2-u,"projection":1+u,"correction":2-D,"equal reports":B-D,
       "regular":2-D-cap_slack,"view scan":2-u+ell-D,
       "displacement and tag":v+T,"scalar":X*root_upper(Q(4,3)), "fallback":fallback}
for name,value in rates.items():show(name,value)
assert max(rates.values())==2-D<ceiling
assert fallback<Q("1.677") and rates["scalar"]<Q("1.441")
print("PASS moment and correction bounds")
