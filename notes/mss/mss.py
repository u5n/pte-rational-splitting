"""Rational roots of the two obstructions in MSS v1, Proposition 2.28 and Appendix B.2."""
from itertools import combinations,product
from fractions import Fraction
from math import gcd,isqrt
from functools import lru_cache
assert __debug__
# Integer polynomials in u in ascending order. Clear the common u^-5 first.
def add(*args):
 v=[0]*max(map(len,args))
 for a in args:
  for i,x in enumerate(a):v[i]+=x
 while v and not v[-1]:v.pop()
 return tuple(v)
def mul(*args):
 v=(1,)
 for a in args:
  if isinstance(a,int):a=(a,)
  w=[0]*(len(v)+len(a)-1)
  for j,x in enumerate(a):
   for i,y in enumerate(v):w[i+j]+=x*y
  v=add(w)
 return v
def sub(a,b):return add(a,mul(-1,b))
def pw(x,n):return mul(*([x]*n))
def value(f,u):
 z=0
 for x in reversed(f):z=z*u+x
 return z
@lru_cache(None)
def divisors(n):return sorted({z for i in range(1,isqrt(n)+1) if n%i==0 for z in (i,n//i)})
@lru_cache(None)
def roots(f):
 assert f
 while not f[0]:f=f[1:]
 g=gcd(*f);f=tuple(x//g for x in f)
 out=set()
 for x,y in product(divisors(abs(f[0])),divisors(abs(f[-1]))):
  if gcd(x,y)!=1:continue
  for s in (-x,x):
   if s in (y,-y):continue
   if sum(c*s**k*y**(len(f)-1-k)for k,c in enumerate(f))==0:out.add(Fraction(s,y))
 return out
T=(0,1);X=(-1,0,1);Y=(1,0,1)
def hom(*a):return add(*(mul(c,pw(X,i),pw(T,len(a)-1-i))for i,c in enumerate(a)))
U=hom(4,1);V=hom(1,1);D=hom(-2,1);Z=hom(4,2,1)
H=[mul(-1,Y,U,U,hom(2,0,1)),mul(-2,Y,V,V,hom(8,0,1)),()]
p=[mul(X,D,V,Z),mul(-1,U,hom(6,-1,2),Z),mul(X,D,hom(20,12,3,2))]
q=[mul(V,hom(16,-2,3),Z),mul(T,D,U,Z),mul(T,D,hom(32,12,12,5))]
def row(v):return [add(h,mul(s,a))for h,a in zip(H,v)for s in [1,-1]]
A,B=row(p),row(q)
def power(R,j):return add(*(pw(a,j)for a in R))
for j in range(1,6):assert power(A,j)==power(B,j)
gap=sub(power(A,6),power(B,6));assert gap and not roots(gap)
center=[sub(mul(6,a),power(A,1))for a in A]
F=sub(mul(4,power(center,4)),pw(power(center,2),2))
print('Degree',len(F)-1,'centered obstruction, admissible rational roots',sorted(roots(F)))
def orient(a,b):
 return add(*(mul(add(x,y),pw(sub(x,y),3))for x,y in zip(a,b)))
orientations=[orient(p,[mul(s,r)for s,r in zip(sign,q)])for sign in product([-1,1],repeat=3)]
print('Canonical pairing, eight relative signs:',[(len(f)-1,sorted(roots(f)))for f in orientations])
pairs=list(combinations(range(6),2))
def sums(R):return {i:add(R[i[0]],R[i[1]])for i in pairs}
C,E=sums(A),sums(B)
ident=[];exception=set()
for i,j in product(pairs,repeat=2):
 f=sub(C[i],E[j])
 if not f:ident.append((i,j))
 else:exception.update(roots(f))
print('Identical pairs',ident,'extra coincidence parameters',[str(v)for v in sorted(exception)])
assert ident==[((i,i+1),(i,i+1))for i in (0,2,4)]
def exceptional(u):
 a,b=([value(f,u)for f in z]for z in (A,B))
 edges=[(i,j)for i,j in product(pairs,repeat=2)if sum(a[r]for r in i)==sum(b[r]for r in j)]
 count=0;hits=0
 for matching in combinations(edges,3):
  if any(len({k for z in matching for k in z[l]})!=6 for l in [0,1]):continue
  count+=1
  for sign in product((-1,1),repeat=3):
   v=0
   for ((i,j),(r,t)),s in zip(matching,sign):
    x=a[i]-a[j];y=s*(b[r]-b[t]);v+=(x+y)*(x-y)**3
   hits+=v==0
 print('u =',str(u),'complete matchings',count,'zeros',hits)
 return hits
candidates=exception.union(*(roots(f) for f in orientations))
hits=sum(exceptional(u)for u in sorted(candidates))
assert not roots(F) and hits==0
print('PASS: no rational exception in the stated domain for either comparator of Proposition 2.28.')
