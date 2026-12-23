"""Independent stress identities for a sibling's strictly unmarked quartic proof. This is not used by the wide-sextic theorem."""
import sympy as S
x,p,d,e,r,Z,X=S.symbols('x p d e r Z X')
q=2*(e-1)+(e-d-3)*p/2
f=x**4+p*x**3+q*x*x+d*p*x+d*d
g=(x-1)**4+(p+4)*(x-1)**3+(q+3*p+6)*(x-1)**2+e*(p+4)*(x-1)+e*e
delta=S.factor(f-g);assert not delta.has(x)
print('delta',delta)
A=S.factor(p*p-4*(q-2*d));C=S.factor((p+4)**2-4*(q+3*p+6-2*e))
B=S.factor((q+2*d)**2-4*d*p*p);D=S.factor((q+3*p+6+2*e)**2-4*e*(p+4)**2)
print('discriminants',*[S.factor(S.discriminant(u,p))for u in [B,D]])
F=(d-e)**2-2*d-2*e+1
for pp,tar in [(0,(4*(d+e-1)**2,16*(e-1)**2)),(-4,(16*(d-1)**2,4*(d+e-1)**2)),(-2*(d-e+1),(F*F,F*F))]:
 got=tuple(S.factor(j.subs(p,pp)) for j in [B,D]);assert all(S.factor(u-v)==0 for u,v in zip(got,tar));print('base',pp,got)
print('d=e=1',*[S.factor(j.subs({d:1,e:1}))for j in[A,B,C,D]])
v={d:r*r,e:(r-1)**2};node=[S.factor(j.subs(v).subs(p,-4*r)) for j in [f,g]];assert node[0]==node[1]==(x-r)**4 or all(S.factor(j-(x-r)**4)==0 for j in node)
newpol=[S.cancel(-S.diff(j,p).subs(v).subs(x,r+1/X)*X**4)for j in[f,g]]
assert all(S.degree(j,X)==4 for j in newpol);newdiff=S.factor((newpol[0]-newpol[1])/X**4);assert not newdiff.has(X);print('quarter-node pure fourth-power difference',newdiff)
# invert all four possible source-center coordinate permutations
for i in [0,1]:
 for h in [1,-1]:
  tr=[S.expand(j.subs(x,h*x+i))for j in [f,g]];assert S.factor(tr[0]-tr[1]-delta)==0
# A and C's third branch coincides with 0,-4 only at the forbidden shapes
assert S.factor(A-(p+4)*(p+2*(d-e+1)))==0 and S.factor(C-p*(p+2*(d-e+1)))==0
z,t,b=S.symbols('z t b')
T=lambda x:8*x**4-8*x*x+1
for eps in [-1,1]:
 pol=S.Poly(S.expand((T(x+b)-eps*T(t*x+z)).subs(b,eps*t**3*z)),x)
 assert pol.nth(3)==0
 lin=S.factor(pol.nth(1)/(16*eps*t*z));assert S.factor(lin-(2*(t**8-1)*z*z+1-t*t))==0
 quad=S.factor((pol.nth(2)/8).subs(z**2,1/(2*(t**6+t**4+t**2+1))))
 print('Chebyshev',eps,'quadratic residual',quad)
assert S.expand(T(S.sqrt(S.Rational(1,6))))==-S.Rational(1,9)
print('N4 independent normal-form and node PASS')
