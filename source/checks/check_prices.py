"""Independent two-sided bounds for Table 5 and the final exponent.

Run python3 check_prices.py PATH_TO_CERTIFICATE_DIRECTORY.
Only laws.json and prices.json are read. No manuscript code is imported.
Uses exact rational arithmetic and integer square roots. Assertions are required.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Run without -O.")

# All operations enclose the result in a closed interval. Quantize after each
# operation to avoid large common denominators in sums over many transfers.
SCALE = 10**55


class Box:
    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        assert lo <= hi
        self.lo = Q((lo * SCALE) // 1, SCALE)
        self.hi = Q(-((-hi * SCALE) // 1), SCALE)

    def __add__(self, other):
        other = box(other)
        return Box(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        other = box(other)
        values = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Box(min(values), max(values))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = box(other)
        assert other.lo > 0
        return self * Box(1/other.hi, 1/other.lo)

    def positive(self):
        return Box(max(0, self.lo), max(0, self.hi))


def box(x):
    return x if isinstance(x, Box) else Box(x)


def sqrt(x):
    assert x >= 0
    n = isqrt((x * SCALE**2) // 1)
    assert n*n <= x * SCALE**2 < (n+1)**2
    return Box(Q(n, SCALE), Q(n+1, SCALE))


def mm(*edges):
    # (22). M is nondecreasing in every argument.
    def at(values):
        a, b, c = sorted(values)
        assert a >= 0
        if a*(b+c) <= b*c:
            return b+c
        return (a*b + b*c + c*a)**2 / (4*a*b*c)
    return Box(at(box(x).lo for x in edges), at(box(x).hi for x in edges))


def triangle(values):
    assert len(values) == 3 and min(values) > 0 and sum(values) > 2*max(values)


def decimal_up(x, digits=18):
    scale = 10**digits
    n = -((-x*scale)//1)
    return f"{n//scale}.{n%scale:0{digits}d}"


def check_rounded(interval, expected):
    # Both endpoints must round up to the number printed.
    assert decimal_up(interval.lo) == decimal_up(interval.hi) == expected


def run(directory):
    laws = json.loads((directory/'laws.json').read_text())
    cert = json.loads((directory/'prices.json').read_text())
    proportions = [Q("0.47978"), Q("0.52022")]
    assert len(laws) == 2 and sum(proportions) == 1

    def mix(f):
        return sum(r*f(part) for r, part in zip(proportions, laws))

    def avg(key):
        return mix(lambda part: Q(part[key]))

    D = Q(".1854339532977")
    u, ell = 1-avg("g"), avg("ell")
    X = 1+ell
    Y = avg("T") + 9*mix(lambda p: sum(map(Q, p["mass"]))) - avg("credit") - avg("v") + D
    E, R = (u+ell)/2, avg("H")/2
    assert 0 < ell < u < Q(1, 2) and 2*(E+R) <= X and 2*R <= Y
    # Check the dimension-only comparison at the start of Section 9.
    assert X < Y and Y*Y < 2*X*X
    diameter_sq = 4*X**4/(4*X**2-Y**2)
    budget = 2-D-u+ell
    assert Q("1.6864225204345")**2 <= diameter_sq < Q("1.6864225204355")**2
    assert Q("1.6849330472855") <= budget < Q("1.6849330472865")
    print("Dimension-only estimate 1.686422520435 exceeds budget 1.684933047286")
    a, b, c = X-E-R, Y-R, X-E
    triangle((a, b, c))

    def dist(P, Q0):
        # Use the directions of U,V as the (generally oblique) coordinate basis.
        x, y = P[0]-Q0[0], P[1]-Q0[1]
        return sqrt((b*x)**2 + (c*y)**2 + (b*b+c*c-a*a)*x*y)

    z = list(map(Q, cert["center"]))
    triangle(z)
    tau = Q(cert["tau"])
    assert tau == Q(".009081272232630996")
    t = 1-tau

    def support(p):
        # (24), with exact normalizing lengths represented by intervals.
        assert min(p) > 0
        f = [Box(0) for _ in p]
        for i, j in combinations(range(3), 2):
            k = 3-i-j
            cos = (z[k]**2-z[i]**2-z[j]**2)/(2*z[i]*z[j])
            assert -1 < cos < 1
            length = sqrt(p[i]**2+p[j]**2-2*p[i]*p[j]*cos)
            for h, d in [(i,j), (j,i)]:
                f[h] += Box(p[h]-p[d]*cos)/(2*length)
        f[0] *= t
        return f

    expected = [
        ("1", 40, "1.684933026991819834"),
        ("1.468", 240, "1.684933047278271501"),
        ("1.4696", 480, "1.684933047285593337"),
        ("1.4699", 480, "1.684933047284834536"),
        ("1.4702", 240, "1.684933047275628080"),
        ("1.4715", 120, "1.684933047123864471"),
        ("1.474", 40, "1.684933046397920202"),
        ("1.48", 40, "1.684933041791274425"),
        ("1.49", 0, "1.684931831262920134"),
    ]
    cuts = list(map(Q, cert["cuts"]))
    assert cuts == [Q(row[0]) for row in expected]
    assert len(expected) == len(cert["records"])
    results = []
    for n, (row, (left, m, printed)) in enumerate(zip(cert["records"], expected)):
        ell0 = cuts[n]
        assert len(row) == 6+5*m
        x, y, h, pA, pB, xi, *items = map(Q, row)
        assert 0 <= h <= E and xi >= 0
        f = support([pA, pB, Q("1.1")-pA-pB])
        pts = [(x,y)]
        sig = [Q(1)]
        ysum = wsum = Q(0)
        base = Box(0)
        J = Box(tau*xi*ell0/2)
        W = Box(xi)
        A = Box(a+E-h)
        B, C = Box(0), Box(E-h)
        for i in range(m):
            s, x, y, v, w = items[5*i:5*i+5]
            assert 0 < s < sig[-1] and min(v, w) >= 0
            pts.append((x, y))
            sig.append(s)
            ysum += v
            wsum += w
            B += s*w
            C += s*v
            G = mm(dist(pts[-2], pts[-1]), v, w)
            # Reconstruct the secant from its two endpoints, avoiding use of
            # the explicit (lambda,kappa) expression until the equality test.
            alpha = 1-t*(1-s)
            high = cuts[n+1]
            assert 1 <= ell0 < high and 0 < alpha*high < 1

            def curve(q):
                return (1-alpha)*q/(1-alpha*q)

            slope = (curve(high)-curve(ell0))/(high-ell0)
            minus_intercept = ell0*slope-curve(ell0)
            assert slope == (1-alpha)/((1-alpha*ell0)*(1-alpha*high))
            assert minus_intercept == slope*alpha*ell0*high
            J += (s*minus_intercept/2)*G
            W += (s*slope/tau)*G
            base += (1-s)*G

        assert ysum <= h and wsum <= R and J.lo >= 0 and W.lo >= 0
        sig.append(Q(0))
        for j, point in enumerate(pts):
            weight = sig[j]-sig[j+1]
            B += weight*dist(point, (1,0))
            C += weight*dist(point, (0,1))

        residual = [value-W*co for value, co in zip([A, B+J, C+J], f)]
        terminal = mm(dist(pts[-1], (0,0))+J, h-ysum, R-wsum)
        total = terminal + base + W - 2*J + sum(v.positive() for v in residual)
        check_rounded(total, printed)
        assert total.hi-total.lo < Q("1e-46")
        print(f"left endpoint {left:6}  steps {m:3}  ceiling {printed}")
        results.append(total)

    top = Box(max(v.lo for v in results), max(v.hi for v in results))
    assert top.lo >= max(X, Y) and results[2].lo > max(v.hi for j,v in enumerate(results) if j != 2)
    total = top + u - ell
    check_rounded(total, "1.814566046702177404")
    assert total.hi < 2-D
    eta = Q(5,10**14)
    expense = (1+eta)*(2-D+eta)+2*eta
    assert expense < Q("1.814566046703")
    assert decimal_up(expense) == "1.814566046702540729"
    print("With suffix, rounded upward to 24 places", decimal_up(total.hi, 24))
    print("Minimum margin to 2-D, rounded down to 24 places", f"{((2-D-total.hi)*10**24)//1}e-24")
    print("Total with implementation losses", decimal_up(expense, 24))
    print("PASS")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
