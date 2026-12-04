# Independent review check for paper5 (problem5_flexpoly). Pure Python, no sympy.
# Route: (1) coordinates from GGLS closed forms (their p2,p4 formulas, not sigma-compositions),
# (2) combinatorics of S, (3) vertex-coordinate rigidity matrix of S (18 x 24) -> infinitesimal flex,
# (4) diagonal derivatives normalised by d|TB|^2/da = 8, compared with the paper's table,
# (5) own exact face-pair intersection test (B5 and S), (6) high-precision evaluation of the
# GGLS explicit parametrisation (Decimal) for edge constancy and finite differences.
from fractions import Fraction as Fr
from itertools import combinations
from decimal import Decimal, getcontext
import sys

def sub(u,v): return tuple(a-b for a,b in zip(u,v))
def add(u,v): return tuple(a+b for a,b in zip(u,v))
def mul(k,u): return tuple(k*a for a in u)
def dot(u,v): return sum(a*b for a,b in zip(u,v))
def cross(u,v): return (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0])
def det3(u,v,w): return dot(u,cross(v,w))

def coords(t,a,x3,y3,z3,mu, sqrt=None):
    c=(t*t-1)/(t*t+1); s=2*t/(t*t+1)
    P={}
    P['T']=(0*a,0*a,a); P['B']=(0*a,0*a,-a)
    P[3]=(x3,y3,z3); P[1]=(x3,-y3,-z3)
    P[5]=(c*x3+s*y3, -c*y3+s*x3, -z3)
    # GGLS closed forms for p2, p4 (Section 4, p.24)
    P[2]=(-(mu*(c-1)-c)*x3-(mu*s-s)*y3, (mu*s-s)*x3-(mu*(c-1)-c)*y3, z3)
    P[4]=(-mu*s*y3+(mu*(c-1)+1)*x3, mu*s*x3+(mu*(c-1)+1)*y3, z3)
    p1,p2,pB=P[1],P[2],P['B']
    k910 = Fr(9,10) if isinstance(a,Fr) else Decimal(9)/10
    k35  = Fr(3,5)  if isinstance(a,Fr) else Decimal(3)/5
    P['N']=add(add(add(p1, mul(-k910, sub(p2,p1))), mul(3, sub(pB,p1))), mul(k35, cross(sub(p2,p1),sub(pB,p1))))
    return P

V=['T','B',1,2,3,4,5,'N']
B5F=[('T',i,i%5+1) for i in range(1,6)]+[('B',i,i%5+1) for i in range(1,6)]
SF=[f for f in B5F if f!=('B',1,2)]+[('N','B',1),('N',1,2),('N','B',2)]
def edges_of(F):
    E=set()
    for f in F:
        for u,w in combinations(f,2): E.add(frozenset((u,w)))
    return E
def name(e):
    return '{'+','.join(sorted(str(x) for x in e))+'}'

out=[]
def say(*a):
    s=' '.join(str(x) for x in a); out.append(s); print(s); sys.stdout.flush()

# ---------- (2) combinatorics
ES=edges_of(SF); EB=edges_of(B5F)
VS=set(x for f in SF for x in f)
say('S: V =',len(VS),' E =',len(ES),' F =',len(SF),' Euler =',len(VS)-len(ES)+len(SF))
# every edge in exactly two faces; vertex links are single cycles
ok=all(sum(1 for f in SF if set(e)<=set(f))==2 for e in ES)
say('every edge of S in exactly 2 faces (no boundary):',ok)
def link_is_cycle(v):
    lk=[tuple(x for x in f if x!=v) for f in SF if v in f]
    nbrs=set(x for p in lk for x in p)
    deg={x:sum(1 for p in lk if x in p) for x in nbrs}
    if any(d!=2 for d in deg.values()): return False
    # connected?
    seen={next(iter(nbrs))}; stack=list(seen)
    while stack:
        x=stack.pop()
        for p in lk:
            if x in p:
                y=p[0] if p[1]==x else p[1]
                if y not in seen: seen.add(y); stack.append(y)
    return seen==nbrs
say('all vertex links of S are single cycles (closed 2-manifold):',all(link_is_cycle(v) for v in VS))
say('degrees in S:',{str(v):sum(1 for e in ES if v in e) for v in V})
D=[frozenset(p) for p in combinations(V,2) if frozenset(p) not in ES]
say('diagonals (non-edges) of S:',len(D),sorted(name(d) for d in D))
say('B5: E =',len(EB),' non-edges =',sorted(name(frozenset(p)) for p in combinations(['T','B',1,2,3,4,5],2) if frozenset(p) not in EB))

# ---------- (1) coordinates at P0
P0=(Fr(-5,8),Fr(1),Fr(15,7),Fr(11,4),Fr(5,2),Fr(2,7))
P=coords(*P0)
for v in V: say(' p_%s ='%v, [str(x) for x in P[v]])
paper={1:('15/7','-11/4','-5/2'),2:('-7955/4361','22691/17444','5/2'),3:('15/7','11/4','5/2'),
       4:('8585/4361','18659/17444','5/2'),5:('-2125/623','-1797/2492','-5/2'),
       'N':('-231993/43610','-87569/87220','-117143/30527')}
say('paper coordinates (Sec.2) match:',all(tuple(Fr(x) for x in paper[k])==P[k] for k in paper))

# ---------- (3) rigidity matrix
idx={v:i for i,v in enumerate(V)}
Elist=sorted(ES,key=name)
def rigidity_rows(P,E):
    R=[]
    for e in E:
        u,w=tuple(e); row=[Fr(0)]*24
        d=sub(P[u],P[w])
        for k in range(3):
            row[3*idx[u]+k]=d[k]; row[3*idx[w]+k]=-d[k]
        R.append(row)
    return R
def rref_kernel(M,ncols):
    M=[r[:] for r in M]; piv=[]; r=0
    for c in range(ncols):
        p=next((i for i in range(r,len(M)) if M[i][c]!=0),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]
        inv=1/M[r][c]; M[r]=[x*inv for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]!=0:
                f=M[i][c]; M[i]=[a-f*b for a,b in zip(M[i],M[r])]
        piv.append(c); r+=1
        if r==len(M): break
    free=[c for c in range(ncols) if c not in piv]
    K=[]
    for f in free:
        v=[Fr(0)]*ncols; v[f]=Fr(1)
        for i,c in enumerate(piv): v[c]=-M[i][f]
        K.append(v)
    return len(piv),K
R=rigidity_rows(P,Elist)
rank,K=rref_kernel(R,24)
say('rigidity matrix of S at P0: 18 x 24, rank =',rank,' kernel dim =',len(K))
# trivial motions
triv=[]
for k in range(3):
    t=[Fr(0)]*24
    for v in V: t[3*idx[v]+k]=Fr(1)
    triv.append(t)
for om in [(1,0,0),(0,1,0),(0,0,1)]:
    t=[]
    for v in V: t+=list(cross(om,P[v]))
    triv.append(t)
r_triv,_=rref_kernel(triv,24)
r_all,_=rref_kernel(triv+K,24)
say('trivial motions rank =',r_triv,'; rank(trivial + kernel) =',r_all,' -> nontrivial infinitesimal flexes mod trivial: dim',r_all-r_triv)
# derivative of |pu-pw|^2 along kernel vector w: 2 (pu-pw).(wu-ww)
def dl2(e,w):
    u,x=tuple(e)
    wu=w[3*idx[u]:3*idx[u]+3]; wx=w[3*idx[x]:3*idx[x]+3]
    return 2*dot(sub(P[u],P[x]),sub(wu,wx))
# pick a kernel vector with nonzero TB derivative, normalise to 8
TB=frozenset(('T','B'))
w=next(k for k in K if dl2(TB,k)!=0)
lam=Fr(8)/dl2(TB,w); w=[lam*x for x in w]
say('max |d len^2| over 18 edges along this flex:',max(abs(dl2(e,w)) for e in ES))
table={'{1,3}':('221/4','-7006291280/259350793'),'{1,4}':('33865525/854756','-9137969008/259350793'),
 '{2,4}':('274587664/19018321','983040/55447'),'{2,5}':('2404370925/76073284','-22551935334288/2054317631353'),
 '{3,5}':('1184325/17444','2802516512/259350793'),'{B,T}':('4','8'),
 '{3,N}':('5122860000241/46594886450','59266560692996/2328588722915'),
 '{4,N}':('4546800175201/46594886450','242019022491710588/17615773688851975'),
 '{5,N}':('513670477307/93189772900','5403207822694092/2516539098407425'),
 '{N,T}':('19647187119893/372759091600','198445122816/20771333975')}
allmatch=True
for d in sorted(D,key=name):
    u,x=tuple(d); L2=dot(sub(P[u],P[x]),sub(P[u],P[x])); dd=dl2(d,w)
    m=(name(d) in table and Fr(table[name(d)][0])==L2 and Fr(table[name(d)][1])==dd)
    allmatch&=m
    say('  %-6s len^2 = %-28s d/da len^2 = %-40s (%.6f)  matches paper table: %s'%(name(d),L2,dd,float(dd),m))
say('all 10 diagonal derivatives nonzero:',all(dl2(d,w)!=0 for d in D),' all match table:',allmatch)

# ---------- (5) exact embeddedness test
def seg_tri(p,q,a,b,c):
    """closed segment [p,q] meets closed triangle abc (non-degenerate)?"""
    n=cross(sub(b,a),sub(c,a))
    sp=dot(n,sub(p,a)); sq=dot(n,sub(q,a))
    if sp*sq>0: return False
    if sp==0 and sq==0:
        # coplanar: 2D test after projecting along largest normal component
        ax=max(range(3),key=lambda i:abs(n[i])); keep=[i for i in range(3) if i!=ax]
        P2=lambda z:(z[keep[0]],z[keep[1]])
        p2,q2,a2,b2,c2=map(P2,(p,q,a,b,c))
        def o(u,v,x): return (v[0]-u[0])*(x[1]-u[1])-(v[1]-u[1])*(x[0]-u[0])
        def intri(x):
            s1,s2,s3=o(a2,b2,x),o(b2,c2,x),o(c2,a2,x)
            return (s1>=0 and s2>=0 and s3>=0) or (s1<=0 and s2<=0 and s3<=0)
        def onseg(u,v,x): return o(u,v,x)==0 and min(u[0],v[0])<=x[0]<=max(u[0],v[0]) and min(u[1],v[1])<=x[1]<=max(u[1],v[1])
        def segseg(u,v,x,y):
            d1,d2,d3,d4=o(x,y,u),o(x,y,v),o(u,v,x),o(u,v,y)
            if ((d1>0 and d2<0) or (d1<0 and d2>0)) and ((d3>0 and d4<0) or (d3<0 and d4>0)): return True
            return onseg(x,y,u) or onseg(x,y,v) or onseg(u,v,x) or onseg(u,v,y)
        if intri(p2) or intri(q2): return True
        return any(segseg(p2,q2,x,y) for x,y in ((a2,b2),(b2,c2),(c2,a2)))
    # proper crossing of plane: intersection point X = p + s(q-p), s = sp/(sp-sq)
    s=sp/(sp-sq); X=add(p,mul(s,sub(q,p)))
    # barycentric inside test (closed) using normal orientation
    return (dot(n,cross(sub(b,a),sub(X,a)))>=0 and dot(n,cross(sub(c,b),sub(X,b)))>=0 and dot(n,cross(sub(a,c),sub(X,c)))>=0)
def in_cone(d,e1,e2):
    """d (nonzero) in closed cone spanned by independent e1,e2?"""
    if det3(d,e1,e2)!=0: return False
    n=cross(e1,e2)
    # d = x e1 + y e2 ; x = (d x e2).n / |n|^2, y = (e1 x d).n/|n|^2
    x=dot(cross(d,e2),n); y=dot(cross(e1,d),n)
    return x>=0 and y>=0
def faces_bad(f,g,P):
    sh=set(f)&set(g)
    A=[P[v] for v in f]; Bv=[P[v] for v in g]
    if len(sh)==0:
        return any(seg_tri(A[i],A[(i+1)%3],*Bv) for i in range(3)) or any(seg_tri(Bv[i],Bv[(i+1)%3],*A) for i in range(3))
    if len(sh)==1:
        u=sh.pop(); a,b=[x for x in f if x!=u]; c,d=[x for x in g if x!=u]
        pu=P[u]
        if seg_tri(P[a],P[b],pu,P[c],P[d]) or seg_tri(P[c],P[d],pu,P[a],P[b]): return True
        e1,e2=sub(P[c],pu),sub(P[d],pu)
        if in_cone(sub(P[a],pu),e1,e2) or in_cone(sub(P[b],pu),e1,e2): return True
        e1,e2=sub(P[a],pu),sub(P[b],pu)
        if in_cone(sub(P[c],pu),e1,e2) or in_cone(sub(P[d],pu),e1,e2): return True
        return False
    if len(sh)==2:
        u,x=tuple(sh); A_=[v for v in f if v not in sh][0]; A2=[v for v in g if v not in sh][0]
        n1=cross(sub(P[x],P[u]),sub(P[A_],P[u])); n2=cross(sub(P[x],P[u]),sub(P[A2],P[u]))
        if det3(sub(P[x],P[u]),sub(P[A_],P[u]),sub(P[A2],P[u]))!=0: return False
        return dot(n1,n2)>0 if False else (dot(cross(sub(P[x],P[u]),sub(P[A_],P[u])),cross(sub(P[x],P[u]),sub(P[A2],P[u])))>0)
    return True
def nondeg(F,P): return all(cross(sub(P[f[1]],P[f[0]]),sub(P[f[2]],P[f[0]]))!=(0,0,0) for f in F)
def bad_pairs(F,P): return [(f,g) for f,g in combinations(F,2) if faces_bad(f,g,P)]
say('B5 faces non-degenerate:',nondeg(B5F,P),' intersecting pairs:',bad_pairs(B5F,P))
say('S  faces non-degenerate:',nondeg(SF,P),' intersecting pairs:',bad_pairs(SF,P))
say('all 8 vertex positions distinct:',len(set(P.values()))==8)

# ---------- (6) the GGLS explicit parametrisation, high precision
getcontext().prec=90
def param(a):
    a=Decimal(a)
    A1=-2029832431225781*a**4+3583108625879406*a**2-1376807431326600
    A2=-69776*a**4+744101*a**2-436100
    Bq=-3419024*a**4+41949653*a**2-21368900
    C1=14910363664*a**6-192762292317*a**4+1211236673778*a**2-560045725400
    C2=4472093788624*a**6-40400312279273*a**4+38266083804200*a**2-9318977290000
    r=(A1*A2).sqrt()
    t=-(Decimal(9529).sqrt()*A2.sqrt())/(76232*a)
    x3=Decimal(89).sqrt()/623*((C1-20*r)/Bq).sqrt()
    y3=Decimal(89).sqrt()/(2492*a)*((320*a*a*r-C2)/Bq).sqrt()
    z3=Decimal(5)/(2*a)
    return (t,a,x3,y3,z3,Decimal(2)/7)
q=param(1); say('GGLS parametrisation at a=1:',[float(x) for x in q],' (P0 =',[float(x) for x in P0],')')
def L2(Pd,e):
    u,x=tuple(e); d=sub(Pd[u],Pd[x]); return dot(d,d)
P1=coords(*param(1))
for aa in ['0.95','0.98','1.01','1.03']:
    Pa=coords(*param(aa))
    say('a=%s: max |edge len^2 - value at a=1| over 18 edges = %.3e'%(aa,max(abs(L2(Pa,e)-L2(P1,e)) for e in ES)))
h=Decimal('1e-20')
Pp=coords(*param(1+h)); Pm=coords(*param(1-h))
mx=0
for d in sorted(D,key=name):
    fd=(L2(Pp,d)-L2(Pm,d))/(2*h); ex=dl2(d,w)
    rel=abs(fd-Decimal(ex.numerator)/Decimal(ex.denominator))/abs(Decimal(ex.numerator)/Decimal(ex.denominator))
    mx=max(mx,rel)
say('central differences (h=1e-20, 90 digits) vs rigidity-matrix derivatives: max relative error = %.2e'%mx)
# embeddedness at nearby parameters (rationalised coordinates; numerical indication only)
def rat(Pd): return {k:tuple(Fr(str(x)).limit_denominator(10**30) for x in v) for k,v in Pd.items()}
for aa in ['0.95','0.99','1.01','1.03']:
    Pa=rat(coords(*param(aa)))
    say('a=%s (rationalised): S intersecting pairs ='%aa, bad_pairs(SF,Pa))
open(sys.argv[1] if len(sys.argv)>1 else 'review_check.log','w').write('\n'.join(out)+'\n')
