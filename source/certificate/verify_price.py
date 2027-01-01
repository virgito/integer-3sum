"""Second verifier, using the closed form in Rank and Recovery, Section 4.
Accepts rational strings. All radicals are rounded outwards at 40 decimal
places. This program does not import the search or check_geometry.
"""
from fractions import Fraction as Q
from math import isqrt

DEN = 10**40

def up(x):
    return Q(-(-x.numerator*DEN//x.denominator), DEN)

def root(x):
    assert x>=0
    n=isqrt(x.numerator*DEN**2//x.denominator)
    return Q(n+1,DEN)

def matrix(*args):
    h,d,r=sorted(args)
    assert h>=0
    return d+r+(max(0,h*(d+r)-d*r)**2/(4*h*d*r) if h else 0)

def envelope(u,ell,H,Y,obj):
    E,R=(u+ell)/2,H/2
    X=1+ell
    a,b,c=X-E-R,Y-R,X-E
    assert 2*(E+R)<=X and H<=Y and abs(b-c)<a<b+c and min(a,b,c)>0
    def norm(x,y):
        return root((b*x)**2+(c*y)**2+(b*b+c*c-a*a)*x*y)
    z=list(map(Q,obj["center"]))
    tau=Q(obj["tau"])
    assert 0<tau<1 and min(z)>0 and 2*max(z)<sum(z) and len(z)==3
    t=1-tau
    cuts=list(map(Q,obj["cuts"]))
    assert cuts[0]==1 and len(cuts)==len(obj["records"])
    ans=[]
    for k,row in enumerate(obj["records"]):
        lo=cuts[k]
        items=list(map(Q,row))
        assert len(items)%5==1 and len(items)>=6
        x,y,h,i,j,xi=items[:6]
        assert 0<=h<=E and xi>=0
        if k+1==len(cuts):
            assert len(items)==6
        else:
            hi=cuts[k+1]
            assert hi>lo
        # D is called bonus in this verifier to avoid collision with flag D.
        bonus=tau*xi*lo/2
        K=xi
        payment=Q(0)
        A,B,C=a+E-h,0,E-h
        hr,wr=h,R
        last=Q(1)
        n=0
        for start in range(6,len(items),5):
            s,xx,yy,v,w=items[start:start+5]
            assert 0<s<last and min(v,w)>0
            al=1-t*(1-s)
            assert 0<al*hi<1
            lam=(1-al)/((1-al*hi)*(1-al*lo))
            G=matrix(norm(xx-x,yy-y),v,w)
            # Directed interval upper endpoints. Exact K,bonus are no
            # farther than n/DEN from the respective endpoints below.
            K+=up(s*G*lam/tau)
            bonus+=up(s*G*lam*al*lo*hi/2)
            payment+=up((1-s)*G)
            n+=1
            B+=(last-s)*norm(1-x,-y)+s*w
            C+=(last-s)*norm(-x,1-y)+s*v
            hr-=v
            wr-=w
            last,x,y=s,xx,yy
        assert min(hr,wr)>=0
        B+=last*norm(1-x,-y)+bonus
        C+=last*norm(-x,1-y)+bonus
        bound=payment+matrix(norm(x,y)+bonus,hr,wr)+K-2*(bonus-Q(n,DEN))
        v=[i,j,Q(11,10)-i-j]
        assert min(v)>0
        f=[0,0,0]
        for l in range(3):
            i,j=(l+1)%3,(l+2)%3
            cos=(z[l]**2-z[i]**2-z[j]**2)/(2*z[i]*z[j])
            dist=root(v[i]**2+v[j]**2-2*v[i]*v[j]*cos)
            f[i]+=(v[i]-cos*v[j])/(2*dist)
            f[j]+=(v[j]-cos*v[i])/(2*dist)
        f[0]*=t
        assert min(f)>0
        bound+=sum(max(0,p-(K-Q(n,DEN))*q) for p,q in zip((A,B,C),f))
        ans.append(bound+u-ell)
    assert max(ans)>=max(X,Y)+u-ell
    return max(ans)
