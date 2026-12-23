"""Independent exact identities for strict degrees 4 and 5. Python 3 + SymPy.
No external input, no parameter height bound, no generic isogeny callback."""
from sympy import *
x,p,r,X,d,e,b=symbols('x p r X d e b')
def eq(a,b): assert cancel(a-b)==0,(factor(a),factor(b))
q=2*(e-1)+(e-d-3)*p/2
P=x**4+p*x**3+q*x*x+d*p*x+d*d
Q=(x-1)**4+(p+4)*(x-1)**3+(q+3*p+6)*(x-1)**2+e*(p+4)*(x-1)+e*e
eq(P-Q,(d+e-1)*(p+2*(d-e+1))/2)
for W,s,F in [(P,d,d-e-1),(Q,e,d-e+1)]:
    eq(resultant(W.subs(p,0),diff(W,p),x),s**4*F**4/16)
print('quartic noncoincidence and all fixed factors checked')
J=lambda a,c,k:(a*a-4*(c-2*k),(c+2*k)**2-4*k*a*a)
A,B=J(p,q,d);C,D=J(p+4,q+3*p+6,e)
eq(A,(p+4)*(p+2*(d-e+1)));eq(C,p*(p+2*(d-e+1)))
E=(d-e)**2-2*d-2*e+1
for s,v,w in [(0,4*(d+e-1)**2,16*(e-1)**2),(-4,16*(d-1)**2,4*(d+e-1)**2),(-2*(d-e+1),E**2,E**2)]:
    eq(B.subs(p,s),v);eq(D.subs(p,s),w)
eq(discriminant(B,p),64*d*(d+e-1)**2);eq(discriminant(D,p),64*e*(d+e-1)**2)
common={d:1,e:1}
eq(B.subs(common),-(p+4)*(7*p-4)/4);eq(D.subs(common),-p*(7*p+32)/4)
print('quartic binary branch divisors incl. leading-zero locus checked')
special={d:r*r,e:(r-1)**2}
vals=[]
for W in [P,Q]:
    WW=W.subs(special)
    eq(WW.subs(p,-4*r),(x-r)**4)
    R=Poly(cancel(X**4*diff(WW,p).subs(x,r+1/X)),X)
    a,c,h,ell,eps=R.all_coeffs();h0=-c/(4*a)
    centered=Poly(R.as_expr().subs(X,X+h0),X)
    eq(centered.nth(1),0)
    u,v=centered.nth(2),centered.nth(0)
    v2=v-u*u/(4*a)
    vals.append((factor(v),factor(v2)))
eq(sum(vals[0])-sum(vals[1]),-(3*r*r-3*r+1)/(16*r*r*(r-1)**2))
print('quartic critical values:',vals[0],vals[1],'unequal sums for all r real other than 0,1')
# Tate kernel points (0,0), (b,b²) and their negatives. Pairwise chord addition
# is identical after completing the square in the left hand side of Tate form.
F=x**3+(1-6*b+b*b)*x*x/4-b*(1-b)*x/2+b*b/4
ff=x+sum(2*diff(F,x).subs(x,v)/(x-v)+4*F.subs(x,v)/(x-v)**2 for v in (0,b))
m=Rational(2,3)/b
den=(X+m)*(X+m-1/b)**2
rr=Poly(cancel(den*ff.subs(x,1/(X+m))),X);dd=Poly(den,X)
for i,v in [(5,b*b),(4,b*(3*b+1)/3),(2,(27*b*b-9*b-1)/(27*b))]:eq(rr.nth(i),v)
assert dd.nth(4)==dd.nth(2)==0
eq(rr.nth(2).subs(b,-Rational(1,3)),-Rational(5,9))
assert gcd(*[fraction(factor(rr.nth(i)))[0] for i in [4,2]])==1
print('quintic coefficients: X^4',factor(rr.nth(4)),'X^2',factor(rr.nth(2)),'coprime numerators')
for l in (5,7):
    num=1+sum((y*y-v*(v*v+v+1))%l==0 for y in range(l) for v in range(l))
    assert num==8;print('quartic obstructor y²=x³+x²+x has',num,'points mod',l)
print('PASS')
