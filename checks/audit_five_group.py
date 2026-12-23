"""Independent reconstruction: straight chord law on the curve, without the quotient-map coefficient formula."""
import sympy as S
X,Y,z=S.symbols('X Y z');x,T=S.symbols('x T')
b=-S.Rational(1,3);a1=1-b;a2=-b;a3=-b
# Complete square V=2y+a1*u+a3 so that V²=F(u).
F=4*x**3+(a1*a1+4*a2)*x*x+2*a1*a3*x+a3*a3
# x(P±R)=((V∓v)/(2(x-r)))²−(a1²+4a2)/4−x−r.
def grouped(r,v):
 return S.factor((F+v*v)/(2*(x-r)**2)-(a1*a1+4*a2)/2-2*x-4*r)
r1=0;v1=a3;r2=b;v2=2*b*b+a1*b+a3
assert F.subs(x,r1)==v1*v1 and F.subs(x,r2)==v2*v2
H=S.factor(x+grouped(r1,v1)+grouped(r2,v2))
m=2/(3*b);F0=S.factor(H.subs(x,1/(X+m)));N,D=S.fraction(F0)
assert not S.factor(S.Poly(N-T*D,X).nth(2)+5)
print('addition-law quotient',F0,'X² coefficient for all target origins:',S.Poly(N-T*D,X).nth(2))
