from strict_integer_pressure import *
def check(A0,B0,a,b,t):
 f=S.expand(S.prod(x-r for r in A0)-a*t);g=S.expand(S.prod(x-r for r in B0)-b*t)
 assert P(f-g).degree()<=0 and P(a-b).degree()<=0 and P(f).gcd(P(a)).degree()==0 and t in strict_candidates(f,a)
 assert isplit(f+a*t)and isplit(g+b*t)and P(f+a*t-g-b*t).degree()==0
 return f,g
A=(-2,-1,3);B=(2,1,-3)
for t,a,b in [(S.Rational(1,2),2*(x*x+2*x+2),2*(x*x+2*x+2)+4),(S.Rational(-2,3),3*(2*x-9),3*(2*x-9)-6),(0,2*x+7,2*x+7),(S.Rational(1,6),6,0)]:
 print('n=3 test',t,check(A,B,a,b,t))
A=(-8,-1,1,8);B=(-7,-4,4,7)
print('n=4 free/nonfree test',check(A,B,2*x-8,2*x-8,S.Rational(1,2)))
print('n=4 free/static test',check(A,B,2,0,S.Rational(1,2)))
