#!/usr/bin/env python3
"""Small combinatorial checks of Remark 6 that no other program prints (standard library only).

For every edge of S, the two faces containing it and the two vertices opposite it; the edge has a small
diagonal (in the sense of Alexandrov and Volokitin) if these two vertices are not joined by an edge.
Usage (from code/):  python3 paper_checks.py > paper_checks.log
"""
from itertools import combinations

B5_FACES = [('T', i, i % 5 + 1) for i in range(1, 6)] + [('B', i, i % 5 + 1) for i in range(1, 6)]
S_FACES = [f for f in B5_FACES if f != ('B', 1, 2)] + [('N', 'B', 1), ('N', 1, 2), ('N', 'B', 2)]


def lab(e):
    return '{' + ','.join(sorted(str(x) for x in e)) + '}'


def main():
    edges = set()
    for f in S_FACES:
        for u, w in combinations(f, 2):
            edges.add(frozenset((u, w)))
    verts = sorted({v for f in S_FACES for v in f}, key=str)
    diagonals = {frozenset(p) for p in combinations(verts, 2)} - edges
    print('S: vertices', len(verts), ' edges', len(edges), ' faces', len(S_FACES), ' diagonals', len(diagonals))
    with_small = 0
    small = set()
    for e in sorted(edges, key=lab):
        faces = [f for f in S_FACES if e <= set(f)]
        assert len(faces) == 2
        opp = frozenset(v for f in faces for v in f if v not in e)
        is_edge = opp in edges
        if not is_edge:
            with_small += 1
            small.add(opp)
        print(f'  edge {lab(e):6s} opposite vertices {lab(opp):6s} adjacent: {is_edge}')
    print('edges with a small diagonal:', with_small, 'of', len(edges))
    print('edges without a small diagonal:', sorted(lab(e) for e in edges
          if frozenset(v for f in S_FACES if e <= set(f) for v in f if v not in e) in edges))
    print('diagonals that occur as small diagonals:', len(small), sorted(lab(d) for d in small))
    print('diagonals that do not occur:', sorted(lab(d) for d in diagonals - small))


if __name__ == '__main__':
    main()
