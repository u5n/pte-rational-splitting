"""Standalone Q(z) proof certificate for a fixed finite list of small covers.
Use individual kernel-point power sums, then eliminate the FIRST parameter.
A single modular no-root prime (or a linear monic factor) certifies rational
roots of the final one-variable polynomial. No rational height search.
Usage: python finite-model-audit.py. SymPy 1.14; no files read."""
from itertools import combinations, combinations_with_replacement
from functools import reduce
from sympy import symbols,Poly,QQ,factor_list,gcd,Integer,cancel,fraction,discriminant,resultant,primerange
z,w,h=symbols('z w h')
I=Integer
def N(e):return fraction(cancel(e))[0]
def cf(e):return cancel(e)
def powermodel(A,B,C,sw,kind='',special=False):
    # Points summed individually, including both members of each non-2 pair.
    if not special:
        s0,s1,s2,s3=[sum(m*e**j for e,m in sw) for j in range(4)]
    else: # rational full 2-torsion scheme, three geometric (not necessarily rational) points
        s0,s1,s2,s3=3,-A,A*A-2*B,-A**3+3*A*B
    T=3*s2+2*A*s1+B*s0
    W=5*s3+4*A*s2+3*B*s1+2*C*C*s0
    H,D=B-5*T,C*C-4*A*T-7*W
    J=discriminant(h**3+A*h*h+B*h+C*C,h)
    return list(map(cf, [A,B,C,H,D,J]))
zero=I(0);one=I(1)
def odd():
    u=z
    return [
      ('o3',powermodel(one,2*u,u,[(zero,2)])),
      ('o4',powermodel(1+u,2*u,u,[(zero,2),(-u,1)])),
      ('o5',powermodel(u*u+2*u-1,u*(2*u-1),(2*u-1)/2,[(zero,2),(1-2*u,2)])),
      ('o63',powermodel(u*u,2*u*(u-1),u-1,[(zero,2),(-one,1),(2*(1-u),2)])),
      ('o66',powermodel(u*u+2*u-2,2*u*(u*u-1),u*u-1,[(zero,2),(2*(1-u),2),(1-u*u,1)]))
    ]
def even():
    p=4/(z*z-6*z-3);B=z*p*p
    return [
      ('e2',powermodel(one,z,zero,[(zero,1)])),
      ('e4v',powermodel(one,z,zero,[],special=True)),
      ('e4c',powermodel(one,z*z,zero,[(zero,1),(z,2)])),
      ('e6',powermodel(one,B,zero,[(zero,1),(p,2),(z*p,2)]))
    ]
def inv(m,odd):
    a,b,c,h,d,_=m
    return list(map(cf,([c*c/a**3] if odd else [])+[h/a**2,d/a**3]))
def ratroots(e,var):
    if e==0:raise ValueError('whole line')
    coeff,facs=factor_list(e,var)
    rats=[];mods=[]
    for f,n in facs:
        _,ff=Poly(f,var,domain=QQ).clear_denoms(convert=True)
        if ff.degree()==1:
            rats.append(-I(ff.nth(0))/I(ff.nth(1)));continue
        # prove no rational zero independently of factor_list's irreducibility assertion
        for p in primerange(2,4096):
            if ff.LC()%p and all(ff.eval(k)%p for k in range(p)):
                mods.append((ff.degree(),p));break
        else:
            rr=ff.ground_roots()
            assert not rr,('unexpected rational root',ff,rr)
            mods.append((ff.degree(),'QQ-ground-root'))
    return rats,mods
def valid(m,v,odd):
    A,B,C,H,D,J=[u.subs(z,v) for u in m]
    return all(value.is_finite for value in [A,B,C,H,D,J]) and A!=0 and J!=0 and (not odd or C!=0)
def compare(ms,odd):
    hits=[]
    for (la,f),(lb,g) in combinations_with_replacement(ms,2):
        fi=inv(f,odd);gi=inv(g,odd)
        poly=[N(i-j.subs(z,w)) for i,j in zip(fi,gi)]
        diff=N(f[1]/f[0]**2-(g[1]/g[0]**2).subs(z,w))
        gd=reduce(gcd,poly)
        # All removed components geometrically force the excluded diagonal B/A².
        while gd.free_symbols:
            dd=gcd(gd,diff)
            assert dd.free_symbols,(la,lb,'unresolved common component',gd)
            for i,u in enumerate(poly):poly[i]=cf(u/dd)
            gd=reduce(gcd,poly)
        rs=[resultant(a,b,z) for a,b in combinations(poly,2)]
        rs=[i for i in rs if i!=0];assert rs
        obstruct=reduce(gcd,rs)
        ww,mods=ratroots(obstruct,w)
        validws=[v for v in ww if valid(g,v,odd)]
        local=[]
        for v in validws:
            zs=reduce(gcd,[i.subs(w,v) for i in poly])
            assert zs!=0,(la,lb,'vertical component',v)
            zz,_=ratroots(zs,z)
            for y in zz:
                if valid(f,y,odd) and diff.subs({z:y,w:v})!=0:
                    assert all(i.subs(z,y)==j.subs(z,v) for i,j in zip(fi,gi))
                    local.append((y,v));hits.append((la,lb,y,v))
        print(la,lb,'Q-candidates for second parameter',ww,'unramified models',validws,'higher-degree no-root certificates (degree,p)',mods,'hits',local,flush=True)
    return hits
if __name__=='__main__':
    assert compare(odd(),True)==[]
    assert compare(even(),False)==[('e2','e4c',I(81)/196,I(1)/14)]
    print('ALL 25 EXACT COMPARISONS PASSED')
