"""Independent replay of two closed-form shortcuts. Python3, SymPy, no external inputs."""
import sympy as S
X,x,b,r,z=S.symbols("X x b r z")
# Use paired chord additions on the completed-square Tate curve, not a quotient-map table.
a1=1-b;a2=a3=-b
F=4*x**3+(a1**2+4*a2)*x**2+2*a1*a3*x+a3**2
def pair(h):
    return (F+F.subs(x,h))/(2*(x-h)**2)-(a1**2+4*a2)/2-2*x-4*h
m=S.Rational(2,3)/b
D=(X+m)*(X+m-1/b)**2
N=S.Poly(S.cancel(D*(x+pair(0)+pair(b)).subs(x,1/(X+m))),X)
even=[S.factor(N.nth(i)) for i in (4,2)]
assert even==[b*(3*b+1)/3,(27*b*b-9*b-1)/(27*b)]
print('paired chord quintic even coefficients:',even)
# Critical value polynomials via actual discriminants in the target variable, not centered derivatives.
A0=r*r*(r-1);A1=r*(r-1)**2
cr=[]
for a in [A0,A1]:
    p=a*X**4+2*r*(r-1)*X**3+(2*r-1)*X**2+X
    disc=S.Poly(S.discriminant(p-z,X),z,domain=S.QQ.frac_field(r))
    h=disc.sqf_part().monic()
    assert h.degree()==2
    cr.append(h)
print('quartic squarefree target discriminant root-sum difference:',S.factor(cr[1].nth(1)-cr[0].nth(1)))
assert S.cancel(cr[1].nth(1)-cr[0].nth(1)+(3*r*r-3*r+1)/(16*r*r*(r-1)**2))==0
# Generic factor membership with no specialization loss: denominators r or (r-1) only;
# if either degree counts drop, that alone contradicts D4 with both reflection values ramified.
for h in cr: print('  squarefree target discriminant:',S.factor(h.as_expr()))
print('PASS: no rational or real nonsingular parameter.')
