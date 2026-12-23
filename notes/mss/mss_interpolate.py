"""Second derivation from (2.14): rational evaluations, interpolation, independent factorization."""
from itertools import combinations,product
from fractions import Fraction as Q
from math import prod
import sympy as sp
assert __debug__
import mss
x=sp.Symbol('x')
def formula(u):
 y=u-Q(1,u)
 t=u+Q(1,u)
 d=y*y+2*y+4
 h=-t*(y+4)**2*(y*y+2)
 k=-2*t*(y+1)**2*(y*y+8)
 a=(y*(y-2)*(y+1)*d,-(y+4)*(2*y**2-y+6)*d,y*(y-2)*(2*y**3+3*y**2+12*y+20))
 b=((y+1)*(3*y**2-2*y+16)*d,(y-2)*(y+4)*d,(y-2)*(5*y**3+12*y**2+12*y+32))
 return [[int(u**5*v) for v in row] for row in split([h,k,0],a,b,u)]
def split(centers,a,b,u):
 for w in [a,b]:
  row=[z for m,l in zip(centers,w)for z in (m+l,m-l)]
  assert all((u**5*z).denominator==1 for z in row)
  yield row
def poly(v):
 f=0;g=1
 for i in range(len(v)):
  f+=g*v[0];g*= (x-i-1)/(i+1)
  v=[a-b for a,b in zip(v[1:],v)]
 return sp.Poly(f,x,domain=sp.ZZ)
data=list(zip(*(sum(formula(i),[]) for i in range(1,12))))
P=list(map(poly,data))
for c,f in zip(P,mss.A+mss.B):assert c.all_coeffs()==list(reversed(f))
R=P[:6];T=P[6:]
def exclude(f):
 assert not f.is_zero and not(set(f.ground_roots())-{0,1,-1})
center=[6*y-sum(R)for y in R]
exclude(4*sum(y**4 for y in center)-sum(y**2 for y in center)**2)
idx=list(combinations(range(6),2))
equals=[]
for (a,b),(c,d) in product(idx,repeat=2):
 v=R[a]+R[b]-T[c]-T[d]
 if v.is_zero:equals.append((a,b,c,d))
 else:exclude(v)
assert equals==[(0,1,0,1),(2,3,2,3),(4,5,4,5)]
for signs in product([-1,1],repeat=6):
 f=sp.Poly(0,x)
 for j,(a,b,c,d) in enumerate(equals):
  u=(R[a]-R[b])*signs[2*j]
  v=(T[c]-T[d])*signs[2*j+1]
  f+=(u+v)*(u-v)**3
 exclude(f)
print('Independent interpolation: 12 input polynomials agree, 222 off-pair differences, 64 orientations and centered invariant over Q verified.')
