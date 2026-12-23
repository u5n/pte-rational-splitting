from fractions import Fraction as F
from math import prod
def T6(u):return 32*u**6-48*u**4+18*u*u-1
def support(u,s):return [v for a in(u,(u+3*s)/2,(u-3*s)/2)for v in (a,-a)]
seq=set()
for j in range(1,38):
 r=F(j,10);u,s=(1-3*r*r)/(1+3*r*r),2*r/(1+3*r*r)
 A=support(F(1,7),F(4,7));B=support(u,s);t=(T6(u)-T6(F(1,7)))/32
 assert all(T6(x)==T6(u)for x in B)
 assert all(sum(x**h for x in A)==sum(x**h for x in B)for h in range(1,6))
 if len(set(B))==6 and t:seq.add(t)
print('static versus one strictly free sextic: proper parameter count',len(seq),'in 37 exact checks; conic map nonconstant')
seq=set()
for m0 in range(1,40):
 m=F(m0,7);s=-3*(m+1)/(m*m+m+1);a=1+s;b=1+m*s;c=-a-b
 assert a*a+a*b+b*b==3
 t=a*b*c;A=(a,b,c);assert all(x**3-3*x==t for x in A)
 if t and len(set(A))==3:seq.add(t)
print('both strictly free cubic constant-direction families',len(seq),'in 39 exact checks; true infinity by nonconstant projection')
