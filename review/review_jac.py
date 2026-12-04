# Lemma (rank) check: 15x6 parameter Jacobian of B5 squared edge lengths at P0, forward-mode duals over Q.
from fractions import Fraction as Fr
import sys
sys.path.insert(0,'.')
class Dl:
    def __init__(s,a,b=0): s.a=Fr(a); s.b=Fr(b)
    def _c(s,o): return o if isinstance(o,Dl) else Dl(o)
    def __add__(s,o): o=s._c(o); return Dl(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __sub__(s,o): o=s._c(o); return Dl(s.a-o.a,s.b-o.b)
    def __rsub__(s,o): return s._c(o)-s
    def __neg__(s): return Dl(-s.a,-s.b)
    def __mul__(s,o): o=s._c(o); return Dl(s.a*o.a,s.a*o.b+s.b*o.a)
    __rmul__=__mul__
    def __truediv__(s,o): o=s._c(o); return Dl(s.a/o.a,(s.b*o.a-s.a*o.b)/(o.a*o.a))
    def __rtruediv__(s,o): return s._c(o)/s
def pts(t,a,x3,y3,z3,mu):
    c=(t*t-1)/(t*t+1); s=2*t/(t*t+1); Z=a*0
    return {'T':(Z,Z,a),'B':(Z,Z,-a),3:(x3,y3,z3),1:(x3,-y3,-z3),5:(c*x3+s*y3,-c*y3+s*x3,-z3),
            2:(-(mu*(c-1)-c)*x3-(mu*s-s)*y3,(mu*s-s)*x3-(mu*(c-1)-c)*y3,z3),
            4:(-mu*s*y3+(mu*(c-1)+1)*x3,mu*s*x3+(mu*(c-1)+1)*y3,z3)}
E=[('T',i) for i in range(1,6)]+[('B',i) for i in range(1,6)]+[(i,i%5+1) for i in range(1,6)]
P0=[Fr(-5,8),Fr(1),Fr(15,7),Fr(11,4),Fr(5,2),Fr(2,7)]
J=[[None]*6 for _ in E]
for j in range(6):
    args=[Dl(P0[k],1 if k==j else 0) for k in range(6)]
    P=pts(*args)
    for i,(u,w) in enumerate(E):
        d=[P[u][k]-P[w][k] for k in range(3)]
        J[i][j]=(d[0]*d[0]+d[1]*d[1]+d[2]*d[2]).b
# rank / kernel
M=[r[:] for r in J]; piv=[]; r=0
for cc in range(6):
    p=next((i for i in range(r,len(M)) if M[i][cc]!=0),None)
    if p is None: continue
    M[r],M[p]=M[p],M[r]; inv=1/M[r][cc]; M[r]=[x*inv for x in M[r]]
    for i in range(len(M)):
        if i!=r and M[i][cc]!=0:
            f=M[i][cc]; M[i]=[x-f*y for x,y in zip(M[i],M[r])]
    piv.append(cc); r+=1
free=[cc for cc in range(6) if cc not in piv]
print('rank =',len(piv),' free columns =',free)
v=[Fr(0)]*6; v[free[0]]=Fr(1)
for i,cc in enumerate(piv): v[cc]=-M[i][free[0]]
v=[x/v[1] for x in v]
print('kernel vector normalised to a-component 1:',[str(x) for x in v])
paper=['-91581/95290','1','1438349773/1296753965','270965835/259350793','-5/2','0']
print('matches paper Lemma:',[Fr(x) for x in paper]==v)
