"""Check the worked reading example against the four equalities in (8).

This is a local calculation on raw words, not a construction of a large
cover, a claim about the final profile constraints or an implementation of
the asymptotic algorithm. The decoder uses one coordinate in F_11.
"""
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions")

p = 11
I = {0,1,3}
J = {1,2,4}
assert {3*(j//3)+(j+1)%3 for j in I} == J
example = {0,1,3,4,6,7}
t, xi, alpha = 1,5,1
f1, f2, h1, h2, z1, z2 = 7,5,3,4,0,0

def decode(word, mask):
    return len(word-mask), t, xi, -len(word&mask) % p

def F(x, d):
    return (x+d)%p

def S(P):
    return sum(P)%p

checked = hits = unequal = 0
for n in range(512):
    W = {i for i in range(9) if n>>i&1}
    P, P1 = decode(W,I), decode(W,J)
    q, _, _, y = P
    q1, _, _, y1 = P1
    assert (q-y)%p == (q1-y1)%p == len(W)
    # Visible contributions to donor row, hidden part and the point difference.
    W0 = W-(I-J)
    a = len(W0-J)
    r = len(W & (I-J))
    Q0 = (a-q,0,0,y1+len(W0&I))
    Q1 = (r,0,0,r)
    assert q1 == a+r
    assert all((u+v-x+y0)%p==0 for u,v,x,y0 in zip(Q0,Q1,P1,P))
    want = (z1+F(q,t)+alpha)%p
    for x1,d,b in product(range(p),repeat=3):
        red = (f1+F(x1,d))%p
        blue = (-h1-F(y1,-b)-alpha)%p
        left = tuple(u%p for u in (x1-r,d,red,f2+S(Q1)))
        right = tuple(u%p for u in (a-y1,t+b,xi+blue,z2-h2-S(Q0)))
        joined = left==right and want==xi
        direct = (want==xi and
                  ((x1+y1)%p,(d-b)%p,(red-blue)%p,y1)==P1 and
                  (f2+h2+S(P1)-z2-S(P))%p==0)
        assert direct==joined
        checked += 1
        hits += joined
        unequal += joined and P!=P1
        if W==example and (x1,d,b)==(6,5,4):
            assert joined and P!=P1
            assert P==(3,1,5,8) and P1==(4,1,5,9)
            assert left==right==(4,5,7,9)
            print('worked example', P, P1, left)
            print('suffix bin', (f2+h2+S(P1))%p, (z2+S(P))%p)
assert 0<unequal<=hits
print('row and suffix tests',checked,'hits',hits,'unequal',unequal,'disagreements',0)
print('for a coefficient of -1 and weights 2,-3, subtract', -1*2*(-3))
