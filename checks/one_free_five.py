"""Exact Tate-five comparison with normalized degree one/two quotients.
All eliminations are over Q[b,e]. No finite-height enumeration."""
import sympy as S
x,b,e,z=S.symbols('x b e z')
F=x**3+(b*b-6*b+1)*x*x/4+b*(b-1)*x/2+b*b/4
# Velu for the two pairs whose abscissas are 0 and b:
h5=sum(2*F.diff(x).subs(x,q)/(x-q)+4*F.subs(x,q)/(x-q)**2 for q in [0,b])
N=S.factor(h5*x*x*(x-b)**2);G=S.factor(4*F.subs(x,e))
for d,V in [(1,N),(2,S.expand(4*(N*(x-e)-F.diff(x).subs(x,e)*x*x*(x-b)**2)))]:
 for name,equ in [('repeated',S.discriminant(V,x)),('two-torsion',S.resultant(V,4*F,x))]:
    if d==2: equ=S.resultant(S.rem(equ,G,e),G,e)
    c,factors=S.factor_list(equ)
    print('d=',d,name,'content',c)
    for p,exp in factors:
       p=S.Poly(p,b)
       print(p.as_expr(),'power',exp,'values at 1,-1:',p(1),p(-1))
       if p.as_expr()==b:continue
       assert abs(p.LC())==abs(p.TC())==1 and p(1)!=0 and p(-1)!=0
    assert equ!=0
# Double pole source: lift target abscissa, quotient into its polynomial part and remainder.
D=S.Poly(z*(z-1/b)**2,z)
F5=S.cancel((x+h5).subs(x,1/z))
A=S.Poly(S.cancel(F5*D.as_expr()),z); g,h=S.div(A,D)
det=S.factor(h.nth(1)*g.nth(2)-h.nth(2)*g.nth(1))
assert det==-b*(b*b-b+1)
print('r=2 polynomial:',g.as_expr(),'remainder:',h.as_expr(),'det:',det)
u=S.symbols('u',nonzero=True);T=u*u+1/(4*u*u)
P=x**4-T*x*x+S.Rational(1,4);Q=(x*x-1)*(x*x-T+1)
assert S.factor(P-(x*x-u*u)*(x*x-1/(4*u*u)))==0
assert S.factor(Q-(x*x-1)*(x*x-(u-1/(2*u))**2))==0
print('true quartic control roots checked symbolically; gap',S.factor(P-Q),'PASS')
