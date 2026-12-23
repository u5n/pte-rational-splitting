"""Finite regression checks on the Laurent argument. No group classification inferred."""
from math import comb
from itertools import combinations_with_replacement as multisets
from collections import defaultdict
if not __debug__:raise SystemExit('Do not use -O')
# Record a formal monomial z^e * alpha^a * alphabar^b * c^d.
# The phase sum over the six rotations is evaluated in Z[T]/(T^2-T+1).
roots=[(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]
def phase(e):
    p=[roots[(j*e)%6] for j in range(6)]
    return tuple(map(sum,zip(*p)))
poly={(0,0,0,0):1}
cases=0
for degree in range(1,61):
    new=defaultdict(int)
    for (e,a,b,d),coef in poly.items():
        new[e+1,a+1,b,d]+=coef
        new[e-1,a,b+1,d]+=coef
        new[e,a,b,d+1]+=coef
    poly=new
    actual=defaultdict(dict)
    for (e,a,b,d),count in new.items():
        assert a-b==e and a+b+d==degree
        phase0,phase1=phase(e)
        assert phase1==0
        if e>0 and phase0:
            assert e%6==0
            actual[e][a,b,d]=count*phase0
    for p in range(1,degree//6+1):
        r=degree-6*p
        expect={(6*p+j,j,r-2*j):6*comb(degree,j)*comb(degree-j,6*p+j) for j in range(r//2+1)}
        assert actual[6*p]==expect
        cases+=1
print('Formal positive harmonics verified through degree 60:',cases)
# Check Newton recovery with coincidences and zeros by an independent expansion.
tested=0
for h in range(1,7):
    seen=set()
    for centers in multisets(range(-3,4),h):
        sums=[sum(c**r for c in centers) for r in range(1,h+1)]
        assert tuple(sums) not in seen
        seen.add(tuple(sums))
        co=[1]
        for c in centers:
            co=[a-b*c for a,b in zip(co+[0],[0]+co)]
        assert all(r*co[r]+sum(co[r-j]*sums[j-1] for j in range(1,r+1))==0 for r in range(1,h+1))
        tested+=1
print('Center multisets with repetition checked:',tested)
for k in range(1,37):
    for d in range(k+1):
        for h in range(1,k+1):
            if k%h or 6*d+h<=6*k:continue
            g=k//h
            if h>=2:assert 6*g+h<=6*k
            else:
                assert g==k==d
                if k>=2:assert 6*(k-1)+2<=6*d+h-1
print('General and non-reflected ceilings at k = 1,2,3 before line/quadratic improvements:')
print([(k,6*k+1,6*k if k>=2 else None)for k in (1,2,3)])
