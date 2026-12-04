# Looks up every number of numbers.md in the saved output it names.
# Run from the repository root:  python3 numbers_check.py   (standard library only, under a second)
import os, sys

ROOT = os.path.dirname(os.path.abspath(__file__))

# The ten diagonals: (label in the logs, squared length at P0, derivative along v), as in Table 1 of the paper.
TABLE = [
    ('{1,3}', '221/4', '-7006291280/259350793'),
    ('{1,4}', '33865525/854756', '-9137969008/259350793'),
    ('{2,4}', '274587664/19018321', '983040/55447'),
    ('{2,5}', '2404370925/76073284', '-22551935334288/2054317631353'),
    ('{3,5}', '1184325/17444', '2802516512/259350793'),
    ('{B,T}', '4', '8'),
    ('{3,N}', '5122860000241/46594886450', '59266560692996/2328588722915'),
    ('{4,N}', '4546800175201/46594886450', '242019022491710588/17615773688851975'),
    ('{5,N}', '513670477307/93189772900', '5403207822694092/2516539098407425'),
    ('{N,T}', '19647187119893/372759091600', '198445122816/20771333975'),
]
V = "{'t': '-91581/95290', 'a': '1', 'x3': '1438349773/1296753965', 'y3': '270965835/259350793', 'z3': '-5/2'"

# (row, file relative to the repository root, strings that must occur in that file)
ROWS = [
    ('counts', 'review/review_check.log', ['S: V = 8  E = 18  F = 12  Euler = 2',
                                           'every edge of S in exactly 2 faces (no boundary): True',
                                           'all vertex links of S are single cycles (closed 2-manifold): True']),
    ('diagonals', 'code/run2.log', ["S edges: 18  non-edges (diagonals): 10 ['{1,3}', '{1,4}', '{2,4}', '{2,5}', '{3,5}', "
                                    "'{3,N}', '{4,N}', '{5,N}', '{B,T}', '{N,T}']"]),
    ('coords', 'code/independent_check.log', [" p1(P0) = ['15/7', '-11/4', '-5/2']",
                                              " p2(P0) = ['-7955/4361', '22691/17444', '5/2']",
                                              " p3(P0) = ['15/7', '11/4', '5/2']",
                                              " p4(P0) = ['8585/4361', '18659/17444', '5/2']",
                                              " p5(P0) = ['-2125/623', '-1797/2492', '-5/2']",
                                              "N(P0) = ['-231993/43610', '-87569/87220', '-117143/30527']"]),
    ('coords-review', 'review/review_check.log', ['paper coordinates (Sec.2) match: True']),
    ('radicands', 'code/independent_check.log', ['a=1: A1*A2 = 6483769825 ^2', '9529*A2 = 47645^2',
                                                 '89*(C1-20*sqrt(A1A2))/D = 1335^2', '89*(320*sqrt(A1A2)-C2)/D = 6853^2',
                                                 't(1) = -5/8  x3(1) = 15/7  y3(1) = 11/4  z3(1) = 5/2']),
    ('Lemma2', 'code/run2.log', ['Jacobian of 15 B5 edge-length^2 wrt (t,a,x3,y3,z3,m) at P0: rank = 5', 'nullspace dim = 1',
                                 'tangent v (d/da) = ' + V + ", 'm': '0'}"]),
    ('Lemma2-indep', 'code/independent_check.log', ['rank of the 15x6 Jacobian at P0 = 5  kernel dim = 1',
                                                    'v = ' + V + ", 'mu': '0'}"]),
    ('Lemma2-review', 'review/review_jac.log', ['rank = 5', 'matches paper Lemma: True']),
    ('Table1', 'code/run2.log', ['  %-8s d(len^2)/da = %s ' % (d, der) for d, _, der in TABLE]
                                + ['len^2 at P0 = %s (' % sq for _, sq, _ in TABLE]
                                + ['non-edges with nonzero first derivative: 10 / 10',
                                   'all 18 S-edge derivatives along v are 0: checked']),
    ('Table1-indep', 'code/independent_check.log', ['  %s  len^2(P0) = %s   d/dv len^2 = %s' % row for row in TABLE]
                                                   + ['max |d/dv len^2| over the 18 edges of S = 0', 'nonzero derivatives: 10 / 10']),
    ('rigidity', 'review/review_check.log', ['rigidity matrix of S at P0: 18 x 24, rank = 17  kernel dim = 7',
                                             'trivial motions rank = 6 ; rank(trivial + kernel) = 7  -> nontrivial '
                                             'infinitesimal flexes mod trivial: dim 1',
                                             'max |d len^2| over 18 edges along this flex: 0',
                                             'all 10 diagonal derivatives nonzero: True  all match table: True']),
    ('Rem6', 'code/paper_checks.log', ['edges with a small diagonal: 15 of 18',
                                       "edges without a small diagonal: ['{1,N}', '{2,N}', '{B,N}']",
                                       "diagonals that do not occur: ['{4,N}']"]),
    ('Rem7b', 'code/run2.log', ['max |edge len^2(a=1.002) - edge len^2(a=1)| over 18 edges = 9.9568e-60',
                                'numeric d(len^2)/da {1,3}    = -27.0147285803749   exact = -27.0147285803749',
                                'numeric d(len^2)/da {1,4}    = -35.234012212949   exact = -35.234012212949',
                                'numeric d(len^2)/da {2,4}    = 17.7293631756452   exact = 17.7293631756452',
                                'numeric d(len^2)/da {2,5}    = -10.9778229958699   exact = -10.9778229958699',
                                'numeric d(len^2)/da {3,5}    = 10.80589143215   exact = 10.80589143215',
                                'numeric d(len^2)/da {3,N}    = 25.4517081998079   exact = 25.4517081998079',
                                'numeric d(len^2)/da {4,N}    = 13.7387676957312   exact = 13.7387676957312',
                                'numeric d(len^2)/da {5,N}    = 2.14707882985545   exact = 2.14707882985545',
                                'numeric d(len^2)/da {B,T}    = 8.0   exact = 8.0',
                                'numeric d(len^2)/da {N,T}    = 9.55379770287479   exact = 9.55379770287479']),
    ('Rem7c', 'code/run2.log', ["B5 at a=1: intersecting face pairs = 3 [(['T', 4, 5], ['B', 1, 2]), (['T', 5, 1], ['B', 1, 2]), "
                                "(['B', 1, 2], ['B', 4, 5])]", 'S at a=1: intersecting face pairs = 0 []']),
    ('Rem7d', 'review/review_check.log', ["B5 faces non-degenerate: True  intersecting pairs: [(('T', 4, 5), ('B', 1, 2)), "
                                          "(('T', 5, 1), ('B', 1, 2)), (('B', 1, 2), ('B', 4, 5))]",
                                          'S  faces non-degenerate: True  intersecting pairs: []']),
    ('Rem8-range', 'code/range.log', ['embedded for a in ( 0.94657699096 , 1.03197202083 )']),
    ('Rem8-diag', 'code/diag.log', ['embedded at sample points: [True, True, True]',
                                    '{2,4}    3.6514182  3.7997448  3.8674953',
                                    '{1,4}    6.4269316  6.2944506  6.1964509',
                                    '{5,N}    2.3213656  2.3477842  2.3558821']),
]

bad = 0
for row, f, needles in ROWS:
    try:
        text = open(os.path.join(ROOT, f), encoding='utf-8').read()
    except OSError as e:
        print('MISSING FILE', row, f, e); bad += 1; continue
    for s in needles:
        if s not in text:
            print('NOT FOUND', row, f, repr(s)); bad += 1

# Remark 8: the smallest change between a = 0.9466 and a = 1.0319 is that of |p_N p_5|.
changes = {}
for line in open(os.path.join(ROOT, 'code/diag.log'), encoding='utf-8'):
    parts = line.split()
    if len(parts) == 4 and parts[0].startswith('{'):
        changes[parts[0]] = abs(float(parts[3]) - float(parts[1]))
smallest = min(changes, key=changes.get) if changes else None
print('Rem8-smallest: diagonals read', len(changes), ' smallest change', smallest)
if len(changes) != 10 or smallest != '{5,N}':
    print('NOT FOUND', 'Rem8-smallest'); bad += 1

print('checked', len(ROWS) + 1, 'rows')
if bad:
    print(bad, 'NUMBERS NOT FOUND'); sys.exit(1)
print('ALL NUMBERS FOUND')
