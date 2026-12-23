import sympy as s,itertools,functools
a,b,u,v,x=s.symbols('a b u v x')
def model(k,t):
 A=s.Integer(1);B=t
 if k=='2':H,D=-4*B,-4*A*B
 if k=='4V':H,D=16*B-5*A**2,3*A**3-16*A*B
 if k=='4C' or k=='6':
  if k=='4C':S=t;B=S**2; xs=[(0,1),(S,2)]
  else:S=4/(t*t-6*t-3);B=t*S**2;xs=[(0,1),(S,2),(B/S,2)]
  h=x**3+A*x*x+B*x;tk=wk=0
  for r,m in xs:
   t1=m*h.diff(x).subs(x,r);tk+=t1;wk+=4*h.subs(x,r)+r*t1
  H=B-5*tk;D=-4*A*tk-7*wk
 return [s.factor(i) for i in [B,H,D,B*(A*A-4*B)]]
def num(f):return s.fraction(s.factor(f))[0]
def pg(f,*vs):return s.Poly(f,*vs,domain=s.QQ)
ks=['2','4V','4C','6']
for k in ks:print('MODEL',k,model(k,u),flush=True)
for k,l in itertools.combinations_with_replacement(ks,2):
 f,g=model(k,u),model(l,v);p,q=[pg(num(f[i]-g[i]),v,u) for i in (1,2)];beta=pg(num(f[0]-g[0]),v,u);z=s.gcd(p,q)
 while z.total_degree():
  e=s.gcd(z,beta)
  if not e.total_degree():break
  p=p.exquo(e);q=q.exquo(e);z=s.gcd(p,q)
 if z.total_degree():
  print('SURVIVING CURVE',k,l,s.factor(z.as_expr()),flush=True);p=p.exquo(z);q=q.exquo(z)
 r=pg(s.resultant(p.as_expr(),q.as_expr(),v),u);hits=[]
 for U in r.ground_roots():
  if f[3].subs(u,U) in (0,s.zoo,s.nan):continue
  f1=pg(p.as_expr().subs(u,U),v);g1=pg(q.as_expr().subs(u,U),v);h=s.gcd(f1,g1)
  if h.is_zero:print('VERTICAL',U);continue
  for V in h.ground_roots():
   hh=[j.subs(v,V) for j in g]
   ff=[j.subs(u,U) for j in f]
   if hh[3] in (0,s.zoo,s.nan) or hh[0]==ff[0] or ff[1:3]!=hh[1:3]:continue
   hits.append((U,V,ff[0],hh[0],ff[1],ff[2]))
 print('PAIR',k,l,'res',s.factor(r.as_expr()),'HITS',hits,flush=True)
