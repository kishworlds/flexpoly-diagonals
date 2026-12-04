# 2026-12-05: 埋め込みのまま動ける範囲 a∈[0.9466,1.0319] の両端と a=1 で、10本の対角線の長さ（数値・60桁）
import mpmath as mp
# embedded_range.py runs its search at import; take only its helper part (before def emb)
src = open("embedded_range.py").read().split("def emb(aa)")[0]
g = {}; exec(src, g)
X, fc = g["X"], g["fc"]
mp.mp.dps = 60
pts = [mp.mpf('0.9466'), mp.mpf(1), mp.mpf('1.0319')]
print("embedded at sample points:", [fc.bad_pairs(fc.FACES_S, X(p)) == [] for p in pts])
print("diagonal    len(a=0.9466)   len(a=1)   len(a=1.0319)")
for e in fc.NONEDGES_S:
    L = [mp.sqrt(sum((X(p)[list(e)[0]][i] - X(p)[list(e)[1]][i])**2 for i in range(3))) for p in pts]
    print(f"{fc.lab(e):8s}", '  '.join(mp.nstr(l, 8) for l in L))
