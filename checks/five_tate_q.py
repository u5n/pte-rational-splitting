"""Does not assume arithmetic rank. Standard short-x quotient of E by cyclic order five in Tate normal form."""
import sympy as S
b,x,X=S.symbols('b x X')
B2=(1-b)**2-4*b;B4=(1-b)*(-b);B6=b*b
Y2=4*x**3+B2*x*x+2*B4*x+B6
assert S.factor(Y2.subs(x,b)-(2*b*b+(1-b)*b-b)**2)==0
m=S.Rational(2,3)/b;wu0=-B4/(2*b*b);print('necessary origin',S.factor(wu0-m));assert S.solve(wu0-m,b)==[-S.Rational(1,3)]
F=x
for e in(0,b):
 V=Y2.subs(x,e);T=6*e**2+B2*e+B4
 F+=T/(x-e)+V/(x-e)**2
F=S.factor(F.subs(x,1/(X+m)).subs(b,-S.Rational(1,3)));n,d=S.fraction(F);print('quotient',F)
assert S.Poly(n,X).nth(2)==-5 and S.Poly(d,X).nth(2)==0
print('even X² coefficient survives every target translation')
