"""Exact algebraic certificate for simultaneous 6-torsion on two distinct normalized 2-quotients in the coefficient-line case."""
import sympy as S
v,x=S.symbols('L X')
def check():
 s=1+v;W=(8*v*v-3*v+3)/(5*(2*v-1));f=[];tors=[]
 for e,a in((0,v),(1,1-v)):
  A,B,C=-s,v-5*a,(4*s-7*e)*a;H=x**3+A*x*x+B*x+C;f.append(H)
  y2=S.factor(H.subs(x,W));HH=S.factor(S.diff(H,x).subs(x,W));X2=S.cancel(HH**2/(4*y2)-A-2*W)
  psi3=3*x**4+4*A*x**3+6*B*x*x+12*C*x+4*A*C-B**2
  num=S.cancel(psi3.subs(x,X2)).as_numer_denom()[0]
  tors.append(S.factor(num*S.fraction(y2)[0]))
 assert S.factor((f[0]-f[1]).subs(x,W))==0 and S.factor((f[0]-f[1]).subs(v,S.Rational(1,2)))!=0
 g=S.factor(S.gcd(*tors));print('common X',W,'degree-2-specialization difference',S.factor((f[0]-f[1]).subs(v,S.Rational(1,2))))
 print('common candidate',g)
 for q,k in S.factor_list(g)[1]:
  assert S.degree(q,v)==2 and not S.discriminant(q,v).is_square if hasattr(S.discriminant(q,v),'is_square') else not S.sqrt(S.discriminant(q,v)).is_Integer
  print('quadratic discriminant',S.discriminant(q,v))
 assert not S.Poly(g,v).ground_roots();return g
if __name__=='__main__':check()
