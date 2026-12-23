"""Standalone Python-stdlib independent certificate. Polynomial-coefficient arrays over Z, primitive Euclid. Uses tangent/flex geometric criterion, not a division-polynomial implementation."""
from math import gcd,isqrt
from functools import reduce
def trim(a):
 a=list(a)
 while a and not a[-1]:a.pop()
 return a
class Z:
 def __init__(self,a=0):self.a=trim(a.a if isinstance(a,Z)else([a]if isinstance(a,int)else a))
 def __add__(p,q):
  a=p.a;b=Z(q).a;return Z([(a[i]if i<len(a)else 0)+(b[i]if i<len(b)else 0)for i in range(max(len(a),len(b)))])
 __radd__=__add__
 def __neg__(p):return Z([-v for v in p.a])
 def __sub__(p,q):return p+-Z(q)
 def __rsub__(p,q):return -p+q
 def __mul__(p,q):
  a=p.a;b=Z(q).a
  if not(a and b):return Z()
  c=[0]*(len(a)+len(b)-1)
  for i,x in enumerate(a):
   for j,y in enumerate(b):c[i+j]+=x*y
  return Z(c)
 __rmul__=__mul__
 def __pow__(p,n):
  q=Z(1)
  for _ in range(n):q*=p
  return q
 def prim(p):
  if not p.a:return p
  g=reduce(gcd,map(abs,p.a))*(1 if p.a[-1]>0 else -1);return Z([y//g for y in p.a])
 def div(p,q):
  q=Z(q);a=p.a[:];b=q.a;out=[0]*max(0,len(a)-len(b)+1)
  while len(a)>=len(b):
   k=len(a)-len(b);assert a[-1]%b[-1]==0;o=a[-1]//b[-1];out[k]=o
   for j,y in enumerate(b):a[k+j]-=o*y
   a=trim(a)
  return Z(out),Z(a)
 def __repr__(p):return repr(p.a)
def pgcd(a,b):
 a,b=a.prim(),b.prim()
 while b.a:
  while len(a.a)>=len(b.a):
   k=len(a.a)-len(b.a);a=(a*b.a[-1]-Z([0]*k+b.a)*a.a[-1]).prim()
  a,b=b,a
 return a.prim()
L=Z([0,1]);N=8*L**2-3*L+3;D=5*(2*L-1)
def H(N,D,A,B,C):return N**3+A*N*N*D+B*N*D*D+C*D**3
def J(N,D,A,B,C):return 3*N*N+2*A*N*D+B*D*D
def branch(e,a):
 A=-1-L;B=L-5*a;C=(4*(1+L)-7*e)*a
 h=H(N,D,A,B,C);j=J(N,D,A,B,C)
 # Denominator-free doubling, followed by flex criterion that triple=O.
 w=j*j-4*h*(A*D+2*N);v=4*h*D
 num=J(w,v,A,B,C)**2-4*H(w,v,A,B,C)*(A*v+3*w)
 return h.prim(),num.prim()
h,p=branch(0,L);k,q=branch(1,1-L)
assert h.a==k.a
g=pgcd(p,q)
print('common rational flex candidate primitive gcd',g)
for f in (2*L-1,L,L-1):
 while len(g.a)>1:
  a,b=g.div(f)
  if b.a:break
  g=a.prim()
assert g.a==[1],g
fac=[L*L-6*L+1,L*L+4*L-4,64*L*L-64*L+9];m=Z(1)
for f in fac:
 c,b,a=f.a;delta=b*b-4*a*c;assert isqrt(delta)**2!=delta;m*=f
assert m.prim().a==h.a
print('2-torsion exceptional factors',fac,'non-square discriminants 32,32,1792; no rational lambda')
