"""SymPy 1.13+: integral roots on any ONE rational monic constant-difference coefficient line, sharp n>=4. Input JSON of four arrays in ascending powers, integers or fraction strings; '--test' exercises all branches."""
import sys,json,math
from fractions import Fraction as F
from itertools import chain
import sympy as s
x=s.symbols('x')
def poly(z):return s.Poly(z,x,domain=s.QQ)
def zero(z):return z.is_zero
def const(z):return z.is_zero or z.degree()<=0
def vals(z):
 if z.degree()==0:return []
 fac=z.factor_list()[1]
 if any(f.degree()!=1 for f,m in fac):return None
 a=[-f.nth(0)/f.nth(1)for f,m in fac for i in range(m)]
 return a if all(v.q==1 for v in a)else None
def signeddiv(k):return [j*e for j in s.divisors(abs(int(k)))for e in(1,-1)]
def solve(P,Q,A,B,verbose=False):
 P,Q,A,B=[poly(z)for z in(P,Q,A,B)];n=P.degree()
 assert n>=4 and Q.degree()==n and P.LC()==Q.LC()==1 and A.degree()<n and B.degree()<n and const(P-Q) and const(A-B) and (not zero(A)or not zero(B))
 if P==Q and A==B:return []
 D=math.lcm(*(int(v.q) for z in(P,Q,A,B) for v in z.all_coeffs()))
 P,Q,A,B=[poly(sum(z.nth(i)*x**i*D**(n-i)for i in range(n+1)))for z in(P,Q,A,B)]
 L=math.gcd(*(int(v)for z in(A,B)for v in z.all_coeffs()))
 Fm=[];fixed=[]
 for v,w in[(P,A),(Q,B)]:
  if zero(w):fixed.append(v);continue
  d=v.gcd(w);fixed.append(d);Fm.append((v.exquo(d),w.exquo(d)))
 for d in fixed:
  a=vals(d)
  if a is None or any(v%D for v in a):return []
 ts=set();kind=''
 for v,w in Fm:
  if not const(w):
   res=v.resultant(w);assert res and res.q==1
   for d in signeddiv(L*res):
    J=w-poly(d)
    for h in J.ground_roots():
     if h.q==1 and h%D==0:ts.add(-v(h)/w(h))
   kind='resultant';break
 if not kind:
  fun=[-v/w.nth(0)for v,w in Fm];fun=[f if isinstance(f,s.Poly)else poly(f)for f in fun]
  Fh=next((f for f in fun if f.degree()>=3),None)
  if Fh is not None:
   der=Fh.diff();bound=1+s.ceiling(max(abs(a/der.LC())for a in der.all_coeffs()[1:]));T=s.ceiling(sum(abs(Fh.nth(i))*bound**i for i in range(Fh.degree()+1))*L)
   ts={s.Rational(i,L)for i in range(-int(T),int(T)+1)};kind='real critical range'
  else:
   assert len(fun)==2 and all(f.degree()==2 for f in fun) and const(fun[1]-fun[0]);f,g=fun;a,b=f.nth(2),f.nth(1);delta=(g-f).nth(0);assert delta
   d=math.lcm(int((2*a).q),int(b.q),int((4*a*delta).q));K=s.Integer(d*d*4*a*delta)
   for j in signeddiv(K):
    v=(s.Rational(j+K//j,2*d)-b)/(2*a)
    if v.q==1 and v%D==0:ts.add(f(v))
   kind='quadratic difference of squares'
 out=[]
 for t in ts:
  if (t*L).q!=1:continue
  G,H=P+A*t,Q+B*t
  if G==H:continue
  a,b=vals(G),vals(H)
  if a is None or b is None or any(v%D for v in a+b):continue
  a,b=sorted(int(v)//D for v in a),sorted(int(v)//D for v in b)
  assert a!=b and all(sum(v**j for v in a)==sum(v**j for v in b)for j in range(1,n))
  out.append((F(t),a,b))
 if verbose:print(kind,'input scale',D,'finite parameters tested',len(ts),'all proper',out,flush=True)
 return sorted(out)
if __name__=='__main__':
 if '--test'in sys.argv:
  # 1: final quadratic branch, exactly 25. 2: one fixed row, all parameters exhaustively verified.
  P=(x*x-25)*x*x;Q=(x*x-1)*(x*x-24);A=-(x*x-25);B=-(x*x-1)
  assert [z[0]for z in solve(P,Q,A,B,True)]==[25]
  assert any(z[0]==0 for z in solve((x*x-1)**2,(x*x-1)**2-1,0,1,True))==False
  # Fixed roots generally need not be present: first resultant catches the genuine n=5 fiber t=0.
  R=[1,63,80,-66,-78];assert any(z[0]==0 for z in solve(s.prod(x-i for i in R),s.prod(x+i for i in R),x+3,x+3,True))
 else:
  v=json.load(open(sys.argv[1]));p=[sum(s.Rational(t)*x**i for i,t in enumerate(row))for row in v];print(json.dumps([[str(t),a,b]for t,a,b in solve(*p)]))
