"""Exact classification of *infinitude*, not emptiness, on rational monic size-six affine PTE coefficient lines."""
from sympy import symbols, Poly, QQ, cancel, fraction, expand, Rational
x,t=symbols('x t')
def poly(e):return Poly(e,x,domain=QQ)
def split(e):return all(p.degree()<=1 for p,n in poly(e).factor_list()[1])
def degree(f):
 n,d=map(poly,fraction(cancel(f)));return max(n.degree(),d.degree())
def decide(P,Q,A,B):
 P,Q,A,B=[poly(i).as_expr() for i in [P,Q,A,B]]
 if any(poly(j).degree()!=6 or poly(j).LC()!=1 for j in [P,Q]) or any(poly(j).degree()>=6 for j in [A,B]) or any(x in j.expand().free_symbols for j in [P-Q,A-B]):raise ValueError('not a monic size-six coefficient line')
 if A==0 and B==0:raise ValueError('direction zero')
 if poly(A-B).is_zero:return False,'parallel_or_improper'
 if A==0 or B==0:
  H=P if A==0 else Q
  if not split(H):return False,'fixed_row_not_split'
  c=-poly(H).nth(5)/6;h=poly(H.subs(x,x+c));a=-h.nth(4)/6
  if a>0 and poly(h.as_expr()-(x**6-6*a*x**4+9*a*a*x*x)).degree()<=0:return True,('single_Dickson',c,a)
  return False,'fixed_not_real_Dickson6'
 if poly(A).degree()!=4:return False,'only_direction_degree_4'
 s=cancel((Q-P)/(A-B));R=expand(P+s*A);AA=poly(A);BB=poly(B)
 r1=poly(R).gcd(AA);r2=poly(R).gcd(BB)
 if not split(r1.as_expr()) or not split(r2.as_expr()):return False,'fixed_factor_not_split'
 f,g=cancel(-R/A),cancel(-R/B)
 if degree(f)>degree(g):f,g=g,f
 if (degree(f),degree(g))!=(2,4):return False,'not_degrees_2_4'
 if x in fraction(f)[1].free_symbols:return False,'deg_two_not_polynomial'
 F=poly(f);scale=F.nth(2);c=-F.nth(1)/(2*scale);b=F.eval(c);G=cancel((g.subs(x,x+c)-b)/scale);K=cancel((G-x*x)*x*x)
 if K==0 or x in K.free_symbols:return False,'not_Pythagorean_map'
 return True,('Pythagorean',c,scale,b,s,-b/scale,K)
def ply(a,b,c,d=0):
 P=(x*x-c*c)*(x**4-d*x*x+(a*b)**2);Q=(x*x-a*a)*(x*x-b*b)*(x*x-d)
 return [P,Q,-(x*x-c*c)*x*x,-(x*x-a*a)*(x*x-b*b)]
if __name__=='__main__':
 for a,b,c in [(3,4,5),(5,12,13),(Rational(5,7),Rational(12,7),Rational(13,7))]:
  L=ply(a,b,c,3);m=[expand(i.subs(x,x-7)) for i in L]
  assert decide(*m)[0];assert decide(m[1],m[0],m[3],m[2])[0];print('PYTHAGOREAN',decide(*m))
 L=ply(3,4,5,3);P,Q,A,B=L;print('changing base and direction',decide(P+7*A,Q+7*B,-2*A,-2*B));assert decide(P+7*A,Q+7*B,-2*A,-2*B)[0]
 for a in [1,3,4]:
  H=x**6-6*a*x**4+9*a*a*x*x
  for c in [-4*a**3,0]:
   if split(H+c):assert decide(H+c,H+c+3,0,1)[0];print('DICKSON',decide(H+c,H+c+3,0,1))
 print('nonsplit single',decide(x**6+1,x**6+3,0,7));assert not decide(x**6+1,x**6+3,0,7)[0]
 Z=(x*x-25)*((x*x-25)*(x*x-1)+Rational(1,4));AA=-(x*x-25)*(x*x-1);BB=-((x*x-25)*(x*x-1)+Rational(1,4))
 print('exceptional',decide(Z,Z,AA,BB));assert not decide(Z,Z,AA,BB)[0]
 print('PASS')
