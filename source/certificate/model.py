"""Scaled rational witnesses. All strict tests are on rational bounds."""
from fractions import Fraction as Q
from math import comb,isqrt
from pathlib import Path
from types import SimpleNamespace
from functools import lru_cache
from collections import Counter
from itertools import product
import json
if not __debug__: raise RuntimeError('enable assertions')
here=Path(__file__).resolve().parent
def data(file):
    return json.loads((here/file).read_text())
def show(label,*args):
    print(label,*(f"{float(x):.16g}" for x in args))
def qs(s):return tuple(map(Q,s.split()))
def read(x):
    if isinstance(x,list):return list(map(read,x))
    if isinstance(x,dict):return SimpleNamespace(**{k:read(v) for k,v in x.items()})
    return Q(x)

A,B0=read(data('laws.json'))
shareA=Q(".47978")
D=Q(".1854339532977")
ceiling=Q("1.814566046703")
cap_slack=Q("0.000000002")
masks=(1,11,79,95)
for obj in (A,B0):
    obj.M=sum(obj.mass)
    obj.B=obj.T+9*obj.M
    obj.F=sum(x*i.bit_count() for x,i in zip(obj.mass,masks))
    obj.u=1-obj.g
    obj.rows=[[sum(r) for r in t] for t in obj.joint]
    obj.types=[[sum(r) for r in zip(*t)] for t in obj.joint]
first,second=A,B0
def mix(k):return shareA*getattr(A,k)+(1-shareA)*getattr(B0,k)
u,ell,H,T,B,v,credit,F,g=[mix(z) for z in 'u ell H T B v credit F g'.split()]
assert 0<shareA<1 and 0<T<u<v<1 and 0<ell<u<Q(1,2) and 0<D<u and 0<H<g
X,Z,L=1+ell,B-v+D-credit,u+ell
assert L+H<X<Z and B<2
def root_upper(x):
    d=10**25
    return Q(isqrt(x.numerator*d*d//x.denominator)+1,d)
def loglo(x):
    """Truncated binary logarithm with downward normalized squaring."""
    assert isinstance(x,Q) and x>0
    e=x.numerator.bit_length()-x.denominator.bit_length()
    y=x/(Q(2)**e)
    if y<1:e-=1;y*=2
    assert 1<=y<2
    unit=1<<232
    m=int(y*unit)
    for _ in range(78):
        m=m*m//unit
        e*=2
        if m>=2*unit:m//=2;e+=1
    return Q(e,1<<78)
def hi(x):return -loglo(1/Q(x))
def aff(same):
    for a,b,c,d,f,g0 in product(range(3),repeat=6):
        if (a*d-b*c)%3==0 or (same and (a,b,c,d)!=(1,0,0,1)):
            continue
        yield [3*((a*i+b*j+f)%3)+((c*i+d*j+g0)%3) for i,j in product(range(3),repeat=2)]
