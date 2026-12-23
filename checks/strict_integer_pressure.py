from itertools import product
from math import prod,gcd,lcm
from fractions import Fraction as F
from collections import Counter
import sys,sympy as S
x=S.symbols('x')
def P(expr):return S.Poly(expr,x,domain=S.QQ)
def strict_candidates(p,a):
 # A single fixed-free integral root row suffices; t may have denominator. Input normalized to Z.
 p,a=P(p),P(a);assert p.is_monic and not a.is_zero and p.gcd(a).degree()==0
 assert all(v.q==1 for v in p.all_coeffs()+a.all_coeffs());L=gcd(*map(int,a.all_coeffs()))
 if a.degree():
  rr=abs(int(p.resultant(a))*L);assert rr
  res=set()
  for d in S.divisors(rr):
   for e in(-d,d):
    for r in (a-P(e)).ground_roots():
     if r.q==1:res.add(-p.eval(r)/a.eval(r))
  return res
 assert p.degree()>=3
 pp=p.diff();r=1+max([abs(c/pp.LC())for c in pp.all_coeffs()[1:]]or[0]);B=sum(abs(p.nth(i))*r**i for i in range(p.degree()+1))/abs(a.LC());return set(S.Rational(k,L)for k in range(-int(S.ceiling(B*L)),int(S.ceiling(B*L))+1))
def isplit(p):
 z=P(p).ground_roots();return all(v.q==1 for v in z)and sum(z.values())==P(p).degree()
def run():
 count=Counter()
 pset=[(n,S.prod(x-j for j in range(-1,n-1))+c)for n in (2,3,4,5)for c in(-2,0,2)]
 for n,p in pset:
  for a in(2*x+2,4*x-6,2*x*x+6*x+2,2,6):
   if S.degree(a,x)>=n or P(p).gcd(P(a)).degree()or (n==2 and S.degree(a,x)==0):continue
   q=p+3; b=a-2
   tr=strict_candidates(p,a)
   for den in(1,2,3,4,6):
    for num in range(-30,31):
     t=S.Rational(num,den)
     if isplit(p+t*a) and isplit(q+t*b) and S.expand(p+t*a-q-t*b)!=0:
      count['proper planted covered']+=1;assert t in tr
   count['lines']+=1
 print(count)
 # Explicit proper rational parameter t=1/2 and resultant gcd branch. P0 and direction coprime, only one row free required.
 a=2*x+2;p=(x-2)*(x+1)*(x-4)-a/2
 # Replace root -1 to avoid common factor.
 p=(x-2)*(x+3)*(x-4)-a/2
 assert P(p).gcd(P(a)).degree()==0 and S.Rational(1,2)in strict_candidates(p,a)
 print('separate half-parameter row test passed')
 # n=2 strictly free Pell counter even up to common affine+row swap.
 u,v=0,1
 for i in range(1,13):
  u,v=3*u+2*v,4*u+3*v
  assert v*v-2*u*u==1 and isplit(x*x-u*u)and isplit(x*x-2*u*u-1)
 print('Pell lower counter, first 12 powers verified; squared ratio 2+1/u² distinguishes scales')
if __name__=='__main__':run()
