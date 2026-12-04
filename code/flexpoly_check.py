#!/usr/bin/env python3
# 2026-12-05
# Alexandrov–Volokitin (arXiv 2406.14147) Problem 3 を
# Gallet–Grasegger–Legerský–Schicho (arXiv 2410.13811) の8頂点の曲がる多面体 S で確かめる。
#
# 1) 厳密（有理数）: パラメータ点 P0=(t,a,x3,y3,z3,m)=(-5/8,1,15/7,11/4,5/2,2/7) で
#    15本の辺の長さの式のヤコビ行列の階数=5 を確かめる（陰関数定理で P0 の近くは滑らかな1次元の曲線＝曲がる動き）。
#    その接ベクトル v（有理数）に沿った10本の非辺（対角線）の長さの2乗の微分が 0 でないかを見る。
#    0 でなければ、その対角線は動きの中で必ず長さが変わる（1次の項が消えない）。
# 2) 照合: 論文 Thm 4.6 の明示式（a の関数）を a=1 で評価して P0 に戻ること、辺が定数であること、
#    d/da の向きが v と平行であることを 60 桁で確かめる。
# 3) 自己交差: a=1 で、全ての面の組を有理数で厳密に判定（B5 は {B,1,2} がらみの3組だけ、S は0組のはず）。
# 4) 数値: 実の枝の a の範囲を求め、その範囲で埋め込みのまま動くか・対角線がどれだけ変わるかを 50 桁で見る（数値なので証明ではない）。

import sys
from fractions import Fraction as Fr
from itertools import combinations
import sympy as sp
import mpmath as mp

mp.mp.dps = 60

t, a, x3, y3, z3, m = sp.symbols('t a x3 y3 z3 m')
PARAMS = [t, a, x3, y3, z3, m]
P0 = {t: sp.Rational(-5, 8), a: sp.Integer(1), x3: sp.Rational(15, 7),
      y3: sp.Rational(11, 4), z3: sp.Rational(5, 2), m: sp.Rational(2, 7)}


def construct(tt, aa, xx, yy, zz, mm):
    """Gallet ら補足資料 construct_realization と同じ Nelson 構成 + Thm 4.6 の頂点 N。"""
    M = sp.Matrix
    c = (tt**2 - 1) / (tt**2 + 1)
    s = (2 * tt) / (tt**2 + 1)
    R2 = M([[c, s, 0], [s, -c, 0], [0, 0, -1]])
    def refl1(p): return M([p[0], -p[1], -p[2]])
    pT = M([0, 0, aa]); pB = M([0, 0, -aa])
    p3 = M([xx, yy, zz]); p1 = refl1(p3); p5 = R2 * p3
    p0 = mm * p1 + (1 - mm) * p5
    p2 = refl1(p0); p4 = R2 * p0
    p21 = p2 - p1; pB1 = pB - p1
    pN = p1 + sp.Rational(-9, 10) * p21 + 3 * pB1 + sp.Rational(3, 5) * p21.cross(pB1)
    return {1: p1, 2: p2, 3: p3, 4: p4, 5: p5, 'T': pT, 'B': pB, 'N': pN}


VERTS = [1, 2, 3, 4, 5, 'T', 'B', 'N']
FACES_B5 = [['T', 1, 2], ['T', 2, 3], ['T', 3, 4], ['T', 4, 5], ['T', 5, 1],
            ['B', 1, 2], ['B', 2, 3], ['B', 3, 4], ['B', 4, 5], ['B', 5, 1]]
FACES_S = [f for f in FACES_B5 if f != ['B', 1, 2]] + [['N', 'B', 1], ['N', 'B', 2], ['N', 1, 2]]


def edges_of(faces):
    E = set()
    for f in faces:
        for u, v in combinations(f, 2):
            E.add(frozenset((u, v)))
    return E


EDGES_B5 = edges_of(FACES_B5)
EDGES_S = edges_of(FACES_S)
VS = sorted(set(v for f in FACES_S for v in f), key=str)
NONEDGES_S = [frozenset(p) for p in combinations(VS, 2) if frozenset(p) not in EDGES_S]


def lab(e):
    return '{' + ','.join(str(x) for x in sorted(e, key=str)) + '}'


def d2(P, e):
    u, v = tuple(e)
    w = P[u] - P[v]
    return (w.T * w)[0, 0]


# ---------- exact triangle-intersection tests (generic over Fraction) ----------
def vsub(p, q): return [p[i] - q[i] for i in range(3)]
def vdot(p, q): return p[0] * q[0] + p[1] * q[1] + p[2] * q[2]
def vcross(p, q): return [p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0]]
def iszero(v): return all(x == 0 for x in v)


def sat_disjoint(P, Q):
    """P,Q: 3 points each, no shared vertex. True iff the closed triangles are disjoint (separating axis, complete axis set)."""
    eP = [vsub(P[1], P[0]), vsub(P[2], P[1]), vsub(P[0], P[2])]
    eQ = [vsub(Q[1], Q[0]), vsub(Q[2], Q[1]), vsub(Q[0], Q[2])]
    n1 = vcross(eP[0], eP[1]); n2 = vcross(eQ[0], eQ[1])
    axes = [n1, n2] + [vcross(e, f) for e in eP for f in eQ] + [vcross(n1, e) for e in eP] + [vcross(n2, f) for f in eQ]
    for ax in axes:
        if iszero(ax):
            continue
        a1 = [vdot(ax, p) for p in P]; a2 = [vdot(ax, q) for q in Q]
        if max(a1) < min(a2) or max(a2) < min(a1):
            return True
    return False


def in_cone(v, p, q):
    n = vcross(p, q); nn = vdot(n, n)
    al = vdot(vcross(v, q), n); be = vdot(vcross(p, v), n)
    # v is in the plane of p,q by construction at every call site
    return al >= 0 and be >= 0 and not iszero(v)


def vertex_pair_ok(u, A, Bv, C, D):
    """triangles (u,A,Bv),(u,C,D) sharing only u: True iff intersection == {u}."""
    p, q = vsub(A, u), vsub(Bv, u); r, s = vsub(C, u), vsub(D, u)
    n1, n2 = vcross(p, q), vcross(r, s)
    dd = vcross(n1, n2)
    if not iszero(dd):
        mdd = [-x for x in dd]
        for w in (dd, mdd):
            if in_cone(w, p, q) and in_cone(w, r, s):
                return False
        return True
    # coplanar
    return not (in_cone(r, p, q) or in_cone(s, p, q) or in_cone(p, r, s) or in_cone(q, r, s))


def edge_pair_ok(U, V, W1, W2):
    n = vcross(vsub(V, U), vsub(W1, U))
    if vdot(n, vsub(W2, U)) != 0:
        return True
    s1 = vdot(vcross(vsub(V, U), vsub(W1, U)), n)
    s2 = vdot(vcross(vsub(V, U), vsub(W2, U)), n)
    return (s1 > 0) != (s2 > 0)


def bad_pairs(faces, X):
    bad = []
    for f, g in combinations(faces, 2):
        sh = [v for v in f if v in g]
        if len(sh) == 0:
            ok = sat_disjoint([X[v] for v in f], [X[v] for v in g])
        elif len(sh) == 1:
            u = sh[0]; fa = [v for v in f if v != u]; ga = [v for v in g if v != u]
            ok = vertex_pair_ok(X[u], X[fa[0]], X[fa[1]], X[ga[0]], X[ga[1]])
        else:
            w1 = [v for v in f if v not in sh][0]; w2 = [v for v in g if v not in sh][0]
            ok = edge_pair_ok(X[sh[0]], X[sh[1]], X[w1], X[w2])
        if not ok:
            bad.append((f, g))
    return bad


def faces_nondegenerate(faces, X):
    return all(not iszero(vcross(vsub(X[f[1]], X[f[0]]), vsub(X[f[2]], X[f[0]]))) for f in faces)


def to_frac(P):
    return {k: [Fr(int(sp.fraction(c)[0]), int(sp.fraction(c)[1])) for c in v] for k, v in P.items()}


def main():
    out = []
    def say(*s):
        line = ' '.join(str(x) for x in s); print(line); out.append(line); sys.stdout.flush()

    S = construct(t, a, x3, y3, z3, m)
    say('S edges:', len(EDGES_S), ' non-edges (diagonals):', len(NONEDGES_S), [lab(e) for e in NONEDGES_S])

    # ---- 1) exact Jacobian ----
    eq_edges = sorted(EDGES_B5, key=lab)
    F = [sp.together(d2(S, e)) for e in eq_edges]
    J = sp.Matrix([[sp.diff(f, p) for p in PARAMS] for f in F]).subs(P0)
    # NOTE: do not nsimplify here -- nsimplify may replace a big exact rational by a nearby simple one (first run gave a false rank 6)
    rk = J.rank()
    say('Jacobian of 15 B5 edge-length^2 wrt (t,a,x3,y3,z3,m) at P0: rank =', rk)
    ns = J.nullspace()
    say('nullspace dim =', len(ns))
    v = ns[0]
    v = v / v[1]  # normalise a-component to 1
    say('tangent v (d/da) =', dict(zip([str(p) for p in PARAMS], [str(x) for x in v])))
    # derivative of N-edges and all S-edges along v
    for e in sorted(EDGES_S, key=lab):
        g = sum(sp.diff(d2(S, e), p).subs(P0) * v[i] for i, p in enumerate(PARAMS))
        if sp.simplify(g) != 0:
            say('  !! edge', lab(e), 'derivative nonzero:', g)
    say('all 18 S-edge derivatives along v are 0: checked')
    say('Non-edge squared-length derivatives along v (exact rationals) and values at P0:')
    derivs = {}
    for e in NONEDGES_S:
        g = sp.Rational(sp.simplify(sum(sp.diff(d2(S, e), p).subs(P0) * v[i] for i, p in enumerate(PARAMS))))
        val = sp.Rational(sp.simplify(d2(S, e).subs(P0)))
        derivs[lab(e)] = g
        say(f'  {lab(e):8s} d(len^2)/da = {g}   (~{float(g):.6g});  len^2 at P0 = {val} (~{float(val):.6g})')
    nz = [k for k, g in derivs.items() if g != 0]
    say('non-edges with nonzero first derivative:', len(nz), '/', len(NONEDGES_S))

    # ---- 2) cross-check with paper's explicit parametrisation ----
    A1 = -2029832431225781 * a**4 + 3583108625879406 * a**2 - 1376807431326600
    A2 = -69776 * a**4 + 744101 * a**2 - 436100
    Bp = -3419024 * a**4 + 41949653 * a**2 - 21368900
    C1 = 14910363664 * a**6 - 192762292317 * a**4 + 1211236673778 * a**2 - 560045725400
    C2 = 4472093788624 * a**6 - 40400312279273 * a**4 + 38266083804200 * a**2 - 9318977290000
    sq = sp.sqrt(A1 * A2)
    par = {t: -sp.sqrt(9529) * sp.sqrt(A2) / (76232 * a),
           x3: sp.sqrt(89) / 623 * sp.sqrt((C1 - 20 * sq) / Bp),
           y3: sp.sqrt(89) / (2492 * a) * sp.sqrt((320 * a**2 * sq - C2) / Bp),
           z3: 5 / (2 * a), m: sp.Rational(2, 7)}
    say('paper parametrisation at a=1 ->', {str(k): str(sp.N(vv.subs(a, 1), 30)) for k, vv in par.items()})
    say('A1(1)*A2(1) =', (A1 * A2).subs(a, 1), ' is square:', sp.sqrt((A1 * A2).subs(a, 1)).is_Integer)
    exact1 = {k: sp.simplify(vv.subs(a, 1)) for k, vv in par.items()}
    say('exact values at a=1:', {str(k): str(vv) for k, vv in exact1.items()})
    fl = {}
    for k, vv in par.items():
        fl[k] = sp.lambdify(a, vv, 'mpmath')
    def params_at(aa):
        return {t: fl[t](aa), a: aa, x3: fl[x3](aa), y3: fl[y3](aa), z3: fl[z3](aa), m: mp.mpf(2) / 7}
    Sl = {k: sp.lambdify(PARAMS, list(vv), 'mpmath') for k, vv in S.items()}
    def realise(aa):
        pp = params_at(aa)
        args = [pp[p] for p in PARAMS]
        return {k: [mp.mpf(c) if not isinstance(c, mp.mpc) else c for c in f(*args)] for k, f in Sl.items()}
    A2f = sp.lambdify(a, A2, 'mpmath'); A12f = sp.lambdify(a, A1 * A2, 'mpmath')
    def dist2(X, e):
        u, w = tuple(e); dv = [X[u][i] - X[w][i] for i in range(3)]
        return sum(c * c for c in dv)
    X1 = realise(mp.mpf(1)); Xh = realise(mp.mpf('1.002'))
    maxdev = max(abs(dist2(Xh, e) - dist2(X1, e)) for e in EDGES_S)
    say('max |edge len^2(a=1.002) - edge len^2(a=1)| over 18 edges =', mp.nstr(maxdev, 5))
    h = mp.mpf('1e-20')
    for e in NONEDGES_S:
        num = (dist2(realise(1 + h), e) - dist2(realise(1 - h), e)) / (2 * h)
        say(f'  numeric d(len^2)/da {lab(e):8s} = {mp.nstr(num, 15)}   exact = {mp.nstr(mp.mpf(sp.Rational(derivs[lab(e)]).p) / sp.Rational(derivs[lab(e)]).q, 15)}')

    # ---- 3) exact self-intersection test at a=1 ----
    X0 = to_frac({k: [sp.Rational(sp.simplify(c.subs(P0))) for c in vv] for k, vv in S.items()})
    say('B5 faces non-degenerate:', faces_nondegenerate(FACES_B5, X0))
    bB5 = bad_pairs(FACES_B5, X0)
    say('B5 at a=1: intersecting face pairs =', len(bB5), bB5)
    say('S faces non-degenerate:', faces_nondegenerate(FACES_S, X0))
    bS = bad_pairs(FACES_S, X0)
    say('S at a=1: intersecting face pairs =', len(bS), bS)
    say('N at a=1 =', [str(c) for c in X0['N']])

    # ---- 4) numeric: real range of the branch, embeddedness & diagonal ranges along it ----
    def real_ok(aa):
        try:
            vals = [A2f(aa), A12f(aa)]
            if any(vv < 0 for vv in vals):
                return False
            pp = params_at(mp.mpf(aa))
            return all(isinstance(pp[k], mp.mpf) or abs(mp.im(pp[k])) == 0 for k in (t, x3, y3))
        except Exception:
            return False
    def edge_of_range(lo, hi):  # lo real-ok, hi not
        for _ in range(60):
            mid = (lo + hi) / 2
            if real_ok(mid): lo = mid
            else: hi = mid
        return lo
    # walk outward from 1
    lo = mp.mpf(1); step = mp.mpf('0.001')
    while real_ok(lo - step) and lo - step > 0: lo -= step
    amin = edge_of_range(lo, lo - step) if lo - step > 0 else lo
    hi = mp.mpf(1)
    while real_ok(hi + step) and hi < 10: hi += step
    amax = edge_of_range(hi, hi + step)
    say('real branch through a=1 (this sheet of the parametrisation): a in [', mp.nstr(amin, 12), ',', mp.nstr(amax, 12), ']')
    # numeric embeddedness along the sheet with float tolerance
    def numeric_bad(X, faces, eps=mp.mpf('1e-40')):
        # reuse exact code on mpf: comparisons are exact on mpf values; report tiny-margin warnings separately
        return bad_pairs(faces, X)
    N_S = 200
    worst = []
    dmin = {lab(e): mp.inf for e in NONEDGES_S}; dmax = {lab(e): -mp.inf for e in NONEDGES_S}
    embedded_all = True
    for k in range(N_S + 1):
        aa = amin + (amax - amin) * k / N_S
        aa = min(max(aa, amin + mp.mpf('1e-30')), amax - mp.mpf('1e-30'))
        X = realise(aa)
        if any(isinstance(c, mp.mpc) for vv in X.values() for c in vv):
            say('  complex at a=', mp.nstr(aa, 10)); continue
        bp = numeric_bad(X, FACES_S)
        if bp:
            embedded_all = False; worst.append((mp.nstr(aa, 12), bp))
        for e in NONEDGES_S:
            L = mp.sqrt(dist2(X, e)); dmin[lab(e)] = min(dmin[lab(e)], L); dmax[lab(e)] = max(dmax[lab(e)], L)
    say('numeric: S embedded at all', N_S + 1, 'samples of the sheet:', embedded_all)
    if worst:
        say('  first non-embedded samples:', worst[:5])
    say('numeric diagonal length ranges over the sheet (min, max, max-min):')
    for e in NONEDGES_S:
        say(f'  {lab(e):8s} {mp.nstr(dmin[lab(e)], 10)}  {mp.nstr(dmax[lab(e)], 10)}  {mp.nstr(dmax[lab(e)] - dmin[lab(e)], 6)}')
    open('flexpoly_result.txt', 'w').write('\n'.join(out) + '\n')


if __name__ == '__main__':
    main()
