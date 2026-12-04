# 2026-12-05: S が埋め込みのまま動ける a の範囲（a=1 を含む連結な区間）を数値で（60桁）二分探索する。数値なので証明ではない。
import sympy as sp, mpmath as mp, importlib.util
spec = importlib.util.spec_from_file_location("fc", "flexpoly_check.py"); fc = importlib.util.module_from_spec(spec); spec.loader.exec_module(fc)
mp.mp.dps = 60
a = fc.a
A1 = -2029832431225781 * a**4 + 3583108625879406 * a**2 - 1376807431326600
A2 = -69776 * a**4 + 744101 * a**2 - 436100
Bp = -3419024 * a**4 + 41949653 * a**2 - 21368900
C1 = 14910363664 * a**6 - 192762292317 * a**4 + 1211236673778 * a**2 - 560045725400
C2 = 4472093788624 * a**6 - 40400312279273 * a**4 + 38266083804200 * a**2 - 9318977290000
sq = sp.sqrt(A1 * A2)
par = {fc.t: -sp.sqrt(9529) * sp.sqrt(A2) / (76232 * a), fc.x3: sp.sqrt(89) / 623 * sp.sqrt((C1 - 20 * sq) / Bp),
       fc.y3: sp.sqrt(89) / (2492 * a) * sp.sqrt((320 * a**2 * sq - C2) / Bp), fc.z3: 5 / (2 * a), fc.m: sp.Rational(2, 7)}
fl = {k: sp.lambdify(a, v, 'mpmath') for k, v in par.items()}
S = fc.construct(*fc.PARAMS)
Sl = {k: sp.lambdify(fc.PARAMS, list(v), 'mpmath') for k, v in S.items()}
def X(aa):
    args = [fl[fc.t](aa), aa, fl[fc.x3](aa), fl[fc.y3](aa), fl[fc.z3](aa), mp.mpf(2) / 7]
    return {k: list(f(*args)) for k, f in Sl.items()}
def emb(aa): return fc.bad_pairs(fc.FACES_S, X(aa)) == []
def bis(good, bad):
    for _ in range(80):
        mid = (good + bad) / 2
        if emb(mid): good = mid
        else: bad = mid
    return good, fc.bad_pairs(fc.FACES_S, X(bad))
step = mp.mpf('0.0005')
lo = mp.mpf(1)
while emb(lo - step): lo -= step
alo, why_lo = bis(lo, lo - step)
hi = mp.mpf(1)
while hi + step < mp.mpf('1.0954') and emb(hi + step): hi += step
if hi + step >= mp.mpf('1.0954'):
    ahi, why_hi = hi, 'reached end of the real sheet (~1.09543)'
else:
    ahi, why_hi = bis(hi, hi + step)
print('embedded for a in (', mp.nstr(alo, 12), ',', mp.nstr(ahi, 12), ')  [a=1 is the paper realisation; |TB| = 2a]')
print('lower end: first intersecting pairs just past it:', why_lo)
print('upper end:', why_hi)
