"""Outward spectral bound, adapted from Rank and Recovery/check_geometry.py.
All decimal records are converted to rational numbers, with a dyadic
upper bound for each norm and for the signed chord coefficients.
"""
import json
from model import u,ell,H,L,X,Z as Y,D,ceiling
from collections import defaultdict
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from sys import argv

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
def root(x):
    """Dyadic upper square root, 100 fraction bits."""
    assert x >= 0
    den = 1 << 100
    y = Q(isqrt(x.numerator*den**2 // x.denominator) + 1, den)
    assert y*y >= x and (y-Q(1, den))**2 <= x
    return y


def mm(*sides):
    z, y, x = sorted(sides)
    assert z >= 0
    if z*(x+y) <= x*y:
        return x+y
    return (x*y + y*z + z*x)**2 / (4*x*y*z)


def show(x):
    p = 10**18
    y = -(-x.numerator*p // x.denominator)
    return f"{y//p}.{y%p:018d}"


with open(argv[1] if len(argv)>1 else Path(__file__).with_name("prices.json")) as source:
    par=json.load(source)
def up(x):
    den=1<<110
    return Q(-(-x.numerator*den//x.denominator),den)

assert X >= L+H and Y >= H and 0 < ell < u
a, b, c = X-(L+H)/2, Y-H/2, X-L/2
assert abs(b-c) < a < b+c
z, tau = list(map(Q, par['center'])), Q(par['tau'])
assert len(z)==3
t = 1-tau
assert 0 < t < 1 and 2*max(z) < sum(z) and min(z) > 0


def distance(p, q=(0, 0)):
    i, j = p[0]-q[0], p[1]-q[1]
    return root(i*(i+j)*b*b + j*(i+j)*c*c - i*j*a*a)


def cost(row, lo, hi):
    # Each variable in 'expr' represents a distance, a price or the constant 1.
    i0, j0, reserve, xa, xb, xi = row[:6]
    assert 0 <= reserve <= L/2 and xi >= 0
    assert (len(row)-6)%5 == 0
    assert (len(row)>6) if hi else (len(row)==6)
    assert lo >= 1 and (hi is None or hi > lo)
    transfers = [row[k:k+5] for k in range(6, len(row), 5)]
    points = [(i0, j0)] + [(i, j) for _, i, j, _, _ in transfers]
    point = points[-1]
    expr = defaultdict(Q)
    expr['s_A'], expr['s_B'], expr['s_C'] = distance(point), reserve, H/2
    expr['r_A'], expr['r_C'] = L/2-reserve, L/2-reserve
    # Traverse the actual inward moves, from q_m to q_0.
    prev = Q(0)
    for k in reversed(range(len(transfers))):
        sigma, i, j, y, w = transfers[k]
        assert point == (i, j) and prev < sigma < 1 and min(y, w) > 0
        expr['r_B'] += (sigma-prev)*distance(point, (1, 0)) + sigma*w
        expr['r_C'] += (sigma-prev)*distance(point, (0, 1)) + sigma*y
        expr['s_B'] -= y
        expr['s_C'] -= w
        charge = mm(y, w, distance(point, points[k]))
        # Chord from its endpoints. Check the identity with the closed form.
        alpha = 1-t*(1-sigma)
        assert 0 < alpha*hi < 1
        def curve(x):
            return (1-alpha)*x/(1-alpha*x)
        slope = (curve(hi)-curve(lo))/(hi-lo)
        intercept = curve(lo)-slope*lo
        assert intercept == -slope*alpha*lo*hi
        assert slope == (1-alpha)/((1-alpha*lo)*(1-alpha*hi))
        expr['one'] += up(charge*(1-sigma))
        expr['g'] += up(charge*sigma*intercept)
        expr['d'] += up(charge*sigma*slope)
        point, prev = points[k], sigma
    expr['r_A'] += a
    expr['r_B'] += (1-prev)*distance(point, (1, 0))
    expr['r_C'] += (1-prev)*distance(point, (0, 1))
    expr['g'] -= tau*xi*lo
    expr['d'] += tau*xi
    # Substitute g and d separately, checking signs before using inequalities.
    gain = expr.pop('g')
    assert gain <= 0
    expr['one'] += gain
    for key in ('r_B', 'r_C', 's_A'):
        expr[key] -= gain/2
    expr['one'] += mm(*(expr.pop(k) for k in ('s_A', 's_B', 's_C')))
    weight = expr.pop('d')/tau
    assert weight >= 0
    expr['one'] += weight
    trial = [xa, xb, Q('1.1')-xa-xb]
    assert min(trial) > 0
    # Dot one oriented trial edge at a time into the variable edge.
    radii = ('r_A', 'r_B', 'r_C')
    for i, j, k in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
        cos = (z[k]**2-z[i]**2-z[j]**2)/(2*z[i]*z[j])
        assert -1 < cos < 1
        length = root(trial[i]**2 + trial[j]**2 - 2*cos*trial[i]*trial[j])
        for p, q in ((i, j), (j, i)):
            term = weight*(trial[p]-cos*trial[q])/(2*length)
            expr[radii[p]] -= term*(t if p == 0 else 1)
    assert set(expr) == set(radii) | {'one'}
    result = expr['one'] + sum(max(0, expr[k]) for k in radii)
    print('inward transfers', len(transfers), 'price at most', show(result))
    return result



cuts=list(map(Q, par["cuts"])) + [None]
assert cuts[0]==1 and len(cuts)==len(par["records"])+1
costs=[]
for lo,hi,row in zip(cuts,cuts[1:],par["records"]):
    print("range",lo,hi if hi else "infinity",end=" ")
    costs.append(cost(list(map(Q,row)),lo,hi))
K=max(costs)
assert K>=max(X,Y)
print("spectral panel with suffix <=",show(K+u-ell))
print("correction",show(2-D))
rho=max(K+u-ell,2-D)
from verify_price import envelope
net=envelope(u,ell,H,Y,par)
print("second independent computation",show(net))
rho=max(rho,net)
assert max(K+u-ell,net)<=Q("1.814566046702177404")
assert rho==2-D==Q("1.8145660467023")
eta=Q("0.00000000000005")
total=(rho+eta)*(1+eta)+2*eta
assert total<ceiling
print("including implementation losses <=",show(total))
print("verified ceiling",show(ceiling))
