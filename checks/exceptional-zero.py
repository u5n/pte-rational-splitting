"""Exact identities and finite reduction counts supporting the extra t≠0 exclusion.
This is not the proof of rank zero: see the two-descent in REFEREE.en.md."""
from sympy import symbols,expand,factor
a,b,c=symbols('a b c',nonzero=True)
L=a*a+b*b-c*c
D=4*a*a*b*b-4*c*c*L-L*L
V=(a-b)/c;U=(a+b)/c
assert expand(D-(4*(a*a-c*c)*(b*b-c*c)-L*L))==0
assert expand(c**4*((1+U**2)*(1+V**2)-4)+D)==0
X=-U*U;Y=U*(1+U**2)*V
assert factor(Y*Y-X*(X-1)*(X+3)-U**2*(1+U**2)*((1+U**2)*(1+V**2)-4))==0
pts=[(0,0),(1,0),(-3,0),(-1,2),(-1,-2),(3,6),(3,-6)]
assert all(y*y==x*(x-1)*(x+3) for x,y in pts)
for p in (5,7):
    counts=[sum((y*y-x*(x-1)*(x+3))%p==0 for y in range(p)) for x in range(p)]
    assert sum(counts)+1==8
    print('p=',p,'affine points per abscissa',counts,'plus infinity = 8')
print('identities, seven affine points, and both reduction checks: pass')
