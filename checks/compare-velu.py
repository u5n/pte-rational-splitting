# Q-rational non-2 infinity difference, normalized cyclic kernels >=3, degree<=6.
from functools import reduce
import sympy as S
from itertools import combinations_with_replacement
u,v=S.symbols('u v');x=S.symbols('x')
def model(key,t):
 if key=='3T3':A,C,B=1,t,2*t;xs=[(0,False)]
 if key=='4T4':A,C,B=1+t,t,2*t;xs=[(0,False),(-t,True)]
 if key=='5T5':A,C,B=t*t+2*t-1,(2*t-1)/2,t*(2*t-1);xs=[(0,False),(1-2*t,False)]
 if key=='6T3':A,C,B=t*t,t-1,2*t*(t-1);xs=[(0,False),(-1,True),(2*(1-t),False)]
 if key=='6T6':A,C,B=t*t+2*t-2,t*t-1,2*t*(t*t-1);xs=[(0,False),(2*(1-t),False),(1-t*t,True)]
 A,C,B=map(S.sympify,(A,C,B));z=x**3+A*x**2+B*x+C*C;TK=0;WK=0
 for r,is2 in xs:
  y2=S.factor(z.subs(x,r));assert not is2 or y2==0
  tj=(1 if is2 else 2)*z.diff(x).subs(x,r);TK+=tj;WK+=4*y2+r*tj
 h=S.factor(B-5*TK);d=S.factor(C*C-4*A*TK-7*WK);disc=S.factor(S.discriminant(z,x));return (A,C,B,h,d,disc)
keys=['3T3','4T4','5T5','6T3','6T6'];mods={s:model(s,u)for s in keys}
def tup(k,t):
 A,C,B,H,D,disc=model(k,t);return list(map(S.factor,[C**2/A**3,H/A**2,D/A**3,B/A**2,disc,A,C]))
def num(z):return S.fraction(S.factor(z))[0]
def qpoly(f,*vars):return S.Poly(f,*vars,domain=S.QQ)
for k,z in mods.items():print('V',k,list(map(S.factor,z)),flush=True)
for k1,k2 in combinations_with_replacement(keys,2):
 a=tup(k1,u);b=tup(k2,v);P=[qpoly(num(a[i]-b[i]),v,u) for i in range(3)];B=qpoly(num(a[3]-b[3]),v,u)
 if B.is_zero:print('PAIR',k1,k2,'B identically identical');continue
 while True:
  c=S.gcd(S.gcd(P[0],P[1]),P[2]);z=S.gcd(c,B)
  if z.total_degree()<=0:break
  P=[f.exquo(z)for f in P]
 c=S.gcd(S.gcd(P[0],P[1]),P[2])
 if c.total_degree()>0:print('SURVIVING COMPONENT',k1,k2,S.factor(c.as_expr()),flush=True);continue
 res=[qpoly(S.resultant(P[i].as_expr(),P[j].as_expr(),v),u) for i,j in [(0,1),(0,2),(1,2)]];nz=[z for z in res if not z.is_zero];g=reduce(S.gcd,nz);print('PAIR',k1,k2,'res',S.factor(g.as_expr()),flush=True)
 hits=[]
 for U in g.ground_roots():
  if any(f.subs(u,U)==0 for f in a[4:]):continue
  f=reduce(S.gcd,[qpoly(z.as_expr().subs(u,U),v)for z in P])
  for V in f.ground_roots():
   if any(z.subs(v,V)==0 for z in b[4:])or B.as_expr().subs({u:U,v:V})==0:continue
   hits.append((U,V))
 print(' NONSINGULAR DISTINCT RATIONAL PAIR',hits,flush=True)
