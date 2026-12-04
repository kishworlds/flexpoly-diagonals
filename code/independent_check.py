#!/usr/bin/env python3
"""Independent re-check of the exact numbers in the paper (pure Python, no sympy).

Builds the realization of S from the Nelson parametrization of Gallet, Grasegger,
Legersky and Schicho (arXiv:2410.13811, Section 4) with exact rationals, and
differentiates with forward-mode dual numbers over Fraction (exact).
  1. Jacobian (15 x 6) of the squared lengths of the 15 edges of B5 at P0; its rank.
  2. A kernel vector v normalised to da = 1.
  3. Derivatives along v of the squared lengths of the 18 edges and 10 non-edges of S.
  4. The radicands of the GGLS parametrization at a = 1 (exact squares).
Usage: python3 independent_check.py
"""
from fractions import Fraction as F
from itertools import combinations


class D:
    """dual number x + e*dx (exact)"""
    __slots__ = ('x', 'd')

    def __init__(self, x, d=0):
        self.x = F(x); self.d = F(d)

    def __add__(s, o): o = o if isinstance(o, D) else D(o); return D(s.x + o.x, s.d + o.d)
    __radd__ = __add__

    def __sub__(s, o): o = o if isinstance(o, D) else D(o); return D(s.x - o.x, s.d - o.d)

    def __rsub__(s, o): return D(o) - s

    def __mul__(s, o): o = o if isinstance(o, D) else D(o); return D(s.x * o.x, s.x * o.d + s.d * o.x)
    __rmul__ = __mul__

    def __truediv__(s, o):
        o = o if isinstance(o, D) else D(o)
        return D(s.x / o.x, (s.d * o.x - s.x * o.d) / (o.x * o.x))

    def __neg__(s): return D(-s.x, -s.d)


def cross(u, w): return [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]]
def sub(u, w): return [u[i] - w[i] for i in range(3)]


def realize(t, a, x3, y3, z3, mu):
    c = (t * t - 1) / (t * t + 1)
    s = (2 * t) / (t * t + 1)
    p3 = [x3, y3, z3]
    p1 = [x3, -y3, -z3]                                  # reflection in the x-axis (line l1)
    p5 = [c * x3 + s * y3, s * x3 - c * y3, -z3]         # reflection in line l2
    p0 = [mu * p1[i] + (1 - mu) * p5[i] for i in range(3)]
    p2 = [p0[0], -p0[1], -p0[2]]
    p4 = [c * p0[0] + s * p0[1], s * p0[0] - c * p0[1], -p0[2]]
    pT = [D(0), D(0), a]; pB = [D(0), D(0), -a]
    u = sub(p2, p1); w = sub(pB, p1); uw = cross(u, w)
    pN = [p1[i] + F(-9, 10) * u[i] + 3 * w[i] + F(3, 5) * uw[i] for i in range(3)]
    return {'1': p1, '2': p2, '3': p3, '4': p4, '5': p5, 'T': pT, 'B': pB, 'N': pN}


FB5 = [('T', '1', '2'), ('T', '2', '3'), ('T', '3', '4'), ('T', '4', '5'), ('T', '5', '1'),
       ('B', '1', '2'), ('B', '2', '3'), ('B', '3', '4'), ('B', '4', '5'), ('B', '5', '1')]
FS = [f for f in FB5 if f != ('B', '1', '2')] + [('N', 'B', '1'), ('N', 'B', '2'), ('N', '1', '2')]


def edges(faces): return sorted({tuple(sorted(p)) for f in faces for p in combinations(f, 2)})


EB5, ES = edges(FB5), edges(FS)
V = sorted({v for f in FS for v in f})
NE = [p for p in combinations(V, 2) if tuple(sorted(p)) not in ES]
P0 = [F(-5, 8), F(1), F(15, 7), F(11, 4), F(5, 2), F(2, 7)]
NAMES = ['t', 'a', 'x3', 'y3', 'z3', 'mu']


def d2(X, e):
    u, w = e; q = sub(X[u], X[w]); return q[0] * q[0] + q[1] * q[1] + q[2] * q[2]


def along(direction):
    return realize(*[D(P0[i], direction[i]) for i in range(6)])


def rank_and_kernel(M):
    M = [row[:] for row in M]; n = len(M[0]); piv = []; r = 0
    for col in range(n):
        p = next((i for i in range(r, len(M)) if M[i][col] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        M[r] = [x / M[r][col] for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][col] != 0:
                f = M[i][col]; M[i] = [M[i][j] - f * M[r][j] for j in range(n)]
        piv.append(col); r += 1
    free = [c for c in range(n) if c not in piv]
    ker = []
    for fc in free:
        v = [F(0)] * n; v[fc] = F(1)
        for i, pc in enumerate(piv): v[pc] = -M[i][fc]
        ker.append(v)
    return r, ker


cols = []
for k in range(6):
    e = [0] * 6; e[k] = 1; X = along(e)
    cols.append([d2(X, ed).d for ed in EB5])
J = [[cols[k][i] for k in range(6)] for i in range(len(EB5))]
r, ker = rank_and_kernel(J)
print('edges of S:', len(ES), ' non-edges of S:', len(NE))
print('rank of the 15x6 Jacobian at P0 =', r, ' kernel dim =', len(ker))
v = [x / ker[0][1] for x in ker[0]]
print('v =', {NAMES[i]: str(v[i]) for i in range(6)})
X = along(v)
print('max |d/dv len^2| over the 18 edges of S =', max(abs(d2(X, e).d) for e in ES))
for e in NE:
    print('  {%s,%s}  len^2(P0) = %s   d/dv len^2 = %s' % (e[0], e[1], d2(X, e).x, d2(X, e).d))
print('nonzero derivatives:', sum(1 for e in NE if d2(X, e).d != 0), '/', len(NE))
print('N(P0) =', [str(c.x) for c in X['N']])
for k in ['1', '2', '3', '4', '5']:
    print(' p%s(P0) =' % k, [str(c.x) for c in X[k]])

# 4. The radicands of the parametrization of GGLS (proof of their Theorem 4.6) at a = 1.
from math import isqrt
A1 = -2029832431225781 + 3583108625879406 - 1376807431326600
A2 = -69776 + 744101 - 436100
Dp = -3419024 + 41949653 - 21368900          # called B in GGLS
C1 = 14910363664 - 192762292317 + 1211236673778 - 560045725400
C2 = 4472093788624 - 40400312279273 + 38266083804200 - 9318977290000
r = isqrt(A1 * A2); assert r * r == A1 * A2
print('a=1: A1*A2 =', r, '^2 ; D =', Dp)
for name, val in [('9529*A2', F(9529 * A2)), ('89*(C1-20*sqrt(A1A2))/D', F(89 * (C1 - 20 * r), Dp)),
                  ('89*(320*sqrt(A1A2)-C2)/D', F(89 * (320 * r - C2), Dp))]:
    q = isqrt(val.numerator); assert val.denominator == 1 and q * q == val.numerator
    print('  %s = %d^2' % (name, q))
print('  t(1) =', -F(isqrt(9529 * A2), 76232), ' x3(1) =', F(isqrt(89 * (C1 - 20 * r) // Dp), 623),
      ' y3(1) =', F(isqrt(89 * (320 * r - C2) // Dp), 2492), ' z3(1) =', F(5, 2))
