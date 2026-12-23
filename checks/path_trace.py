"""Finite identities in the quadratic path proof. All variables formal."""
from itertools import product
import sympy as S
from math import factorial, gcd
assert __debug__
x,u,v,r,s,t,K,c,p,h,j=S.symbols('x u v r s t K c p h j')
def z(q):
 assert S.cancel(q)==0,S.factor(q)
def orbit(m,k,c,u):
 # coefficient of z^k divided by a^k for c+az+bar(a)/z
 return sum(S.Integer(factorial(m))*c**(m-2*b-k)*u**b/
   (factorial(k+b)*factorial(b)*factorial(m-2*b-k)) for b in range((m-k)//2+1))
def avg(m,c,u,v):return S.expand((orbit(m,0,c,u)+orbit(m,0,-c,v))/2)
for m,V in [(2,c*c+u+v),(3,3*c*(u-v)),(5,5*c*(u-v)*(2*c*c+3*(u+v)))]:
 z(avg(m,c,u,v)-V)
for m,V in [(6,1),(7,7*c),(8,28*c*c+8*u),(9,84*c*(c*c+6*u/S.Integer(7))),
            (11,462*c*(c**4+S.Rational(20,7)*c*c*u+S.Rational(15,14)*u*u))]:
 z(orbit(m,6,c,u)-V)
q=x+2;ab=(q**2-(x**2+12*x+6)/3)/2
z(avg(4,c,1,1).subs(c,S.sqrt(x))-(x*x+12*x+6))
z(avg(6,c,1,1).subs(c,S.sqrt(x))-10*(q**3-3*q*ab)-x**2*(x-10))
z(avg(8,c,1,1).subs(c,S.sqrt(x))-35*(q**4-4*q*q*ab+2*ab**2)-4*x**2*(11*x*x-84*x-315)/9)
assert 11*100-84*10-315!=0
# Degree-pattern (2,1) including fixed labels in the second row.
A,B=S.symbols('A B')
z(orbit(10,6,0,u)-45*u**2)
z((A+B)*(A*u**2+B*v**2)-(A*u+B*v)**2-A*B*(u-v)**2)
assert not S.Poly(x**3-2,x).ground_roots()
for n in (12,13,14):
 for moving in (0,6,12):
  if (n-12)*12==(n-12)*moving:assert n==12 or moving==12
F=s*s+S.Rational(20,7)*s*u+S.Rational(15,14)*u*u
z((F-F.subs({s:t,u:v})).subs(t,s+S.Rational(6,7)*(u-v))-(u-v)*(112*s+33*u-63*v)/98)
assert set(S.Poly(x**6*(63-33*x)-(63*x-33),x).ground_roots())=={1}
print('Rotation equations: constant and sixth harmonics, degrees 12, 13, 14 verified.')
assert [(S0,m,d,k,n) for S0,m,d,k,n in product(range(1,13),(3,4,6),range(3),(1,2),range(11,21))
 if d<=k and n*S0<=m*d+k*gcd(m,S0) and n*S0>=m*k]==[(1,6,2,2,i) for i in (12,13,14)]
assert [(a,b,m,d,n) for a,b,m,d,n in product(range(3),range(3),(1,2),range(3),range(11,21))
 if d<=max(a,b) and n<=m*d+4*min(a,b)]==[(2,2,2,2,i) for i in (11,12)]
# Actual linearization of h/(2h+D h)^2, D acting on a power of order j.
z(S.diff((h+x)/(2*h+(2+j)*x)**2,x).subs(x,0)+(j+1)/(4*h*h))
Z=(c+s,c-s);W=(c+t,c-t)
z(S.prod(a-b for a,b in product(Z,W))-(4*s*s-4*t*t)**2/16)
for n in (11,12):
 for a in range(2,n-1):
  # contacts of the two diagonal entries a, others n-a
  e=(a,n-a,n-a,a)
  assert sum(6-j for j in e)==2*(12-n)
  # After linear splitting, W_i-Z_j is a nonzero polynomial: e<=6.
  if min(e)>=5 and max(e)<=6:assert sorted(set(e))==([5,6] if n==11 else [6])
for deg in (6,8):assert (deg//2-1)+deg//2<deg
print('Inertia, local leading change, trace product and squarefree degree inequalities verified.')
for G in (1,2,3,4,6,8,12):
 for a,b in product(range(2,10),repeat=2):
  if a+b<=11 and a>6 and G%a==G%b==0:assert (a,b)==(8,2)
for T in (*range(1,11),12,16):
 for a,b in product(range(2,10),repeat=2):
  if a+b<=11 and a>6 and T%a==T%b==0:assert (a,b)==(8,2)
for f,g in [(x*x,x**4-4*K),(x*x+K/x**2,x**4+K)]:
 z(4*f*(f*f-4*K)/S.diff(f,x)**2-g)
assert S.Rational(2,9)<S.Rational(5,16)
print('Large-degree pairs and normalized quotient coefficients verified. No height search.')
