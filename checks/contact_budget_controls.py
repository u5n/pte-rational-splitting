"""Exact counterexample probes for the norm accounting; each family has infinitely many split rational fibres."""
import sympy as S
t,x=S.symbols('t x')
def run(name,P,Q,f,wprod,local_orders,k,r):
    delta=S.factor(P-Q); n=S.degree(P,x);dl=S.degree(delta,t)
    assert S.degree(Q,t)==k and x not in delta.free_symbols and S.factor(P.subs(t,f))==0
    norm=S.factor((1/f)**k*Q.subs(t,f)/Q.subs(t,0))
    assert S.factor(norm-wprod)==0
    num,den=S.fraction(norm)
    assert sum(local_orders)==S.degree(den,x)-S.degree(num,x)==r*k+n-r*dl
    print(name,'N=',norm,'local orders',local_orders,'budget',n,'<=',r*dl+4*k)
# Equality with fixed factors: true triangle family.
P=(x*x-9)*(x*x-16)*(x*x-t);Q=(x*x-25)*(x**4-t*x*x+144)
run('sharp triangle',P,Q,x*x,144/(x*x*(x**4+144)),[6],1,2)
# Q=(x+t)(x²-xt+t²-3); its one conic factor has two different points over x=infty.
P=x**3-3*x-(t**3-3*t);Q=x**3-3*x+(t**3-3*t)
run('two places on one geometric factor',P,Q,x,2/x**3,[1,1,1],3,1)
# True at every rational t: map to x=t² and x=−t² has a *single* place of ramification index 2 on each component.
run('ramification index two',x*x-t*t,x*x-t**4,x,(1-x*x)/x**4,[1,1],4,1)
# True for t=s². One moving factor repeated twice; no new normal-cover branch.
P=(x*x-t/25)*(x*x-49*t/25);Q=(x*x-t)**2
run('repeated moving factor',P,Q,25*x*x,S.Rational(24,25)**2/x**4,[2,2],2,2)
print('PASS')
