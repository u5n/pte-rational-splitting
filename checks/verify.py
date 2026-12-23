"""Stdlib exact check of the sharp contact 4 and genuine infinite-family controls. Infinite claims are proved in THEOREM.md."""
from fractions import Fraction as Q
from math import prod
from itertools import combinations
def add(P,R):
 if P is None:return R
 if R is None:return P
 x,y=P;u,v=R
 if x==u and y==-v:return None
 s=(3*x*x-36)/(2*y)if P==R else(v-y)/(u-x)
 t=s*s-x-u;return t,s*(x-t)-y
R=(Q(12),Q(36));P=None;ts=set()
for k in range(1,13):
 P=add(P,R);x,y=P;assert y*y==x**3-36*x
 u,v,w=(x*x-36)/y,12*x/y,(x*x+36)/y
 A=[5,-5,u,-u,v,-v];B=[3,-3,4,-4,w,-w];t=w*w
 assert all(sum(a**j for a in A)==sum(b**j for b in B)for j in range(1,6))
 if t==25:
  assert sorted(A)==sorted(B);continue
 assert sorted(A)!=sorted(B)and all(prod(h-a for a in A)-prod(h-b for b in B)==144*(t-25)for h in [0,1,2])
 ts.add(t)
 assert u*u+144/(u*u)==w*w==t
print('two maps x^2+144/x^2, x^2, tending to a common pole of index 2, have reciprocal difference -144/(x^2(x^4+144)), order 6. Simultaneous split t:',len(ts),'distinct of first 12 multiples;', '2R',add(R,R))
for n in range(7,26):
 choices=[(k,n-k)for k in range(1,n)if (n-k)in(1,2,3,4,6)and k<=(2 if n-k>=3 else 4)]
 assert choices==({7:[(1,6)],8:[(2,6)]}.get(n,[]))
print('n=7,8 only (k,r)=(1,6),(2,6); n>=9 none (checked to25, general proof in text)')
def pol(r):
 z=[1]
 for a in r:z=[(z[i-1]if i else 0)-(a*z[i]if i<len(z)else 0)for i in range(len(z)+1)]
 return z
C=pol([-5,-3,-1,1,3,5]);assert C==[-225,0,259,0,-35,0,1]
T=[-1,0,18,0,-48,0,32]
assert Q(C[2]*C[6],C[4]**2)==Q(259,1225)!=Q(T[2]*T[6],T[4]**2)==Q(1,4)
print('six-term AP vs Chebyshev-six normalized coefficient ratios:',Q(259,1225),Q(1,4))
for n in range(5,21):
 assert not any(2*k<=n and n-k<=2 for k in range(1,n))
print('elementary integral test terminal-degree alternative checked at n5..20')
for m in range(2,102):
 t=-m*(m+1);A=(1,m,-m-1);B=(-1,-m,m+1)
 a,b=pol(A),pol(B);assert a[1:]==b[1:] and a[0]!=b[0] and a==[-t,t-1,0,1]
print('lower integer threshold: 100 distinct full proper n=3 samples on the same line; identity in m proves infinitely many')
