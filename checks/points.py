"""Exact arithmetic over Q[t]/(t^4-4t^2+2) for Section 10."""
if not __debug__:
    raise SystemExit("Assertions required. Remove optimization flags.")
from fractions import Fraction as F
from math import gcd

def add(*a):
    return tuple(map(sum,zip(*a)))

def times(k,a):
    return tuple(k*r for r in a)

def mul(a,b):
    r=[0]*7
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            r[i+j]+=x*y
    for h in range(6,3,-1):
        r[h-2]+=4*r[h]
        r[h-4]-=2*r[h]
    return tuple(r[:4])

one=(1,0,0,0)
D=(2,1,0,0)
x=times(F(1,2),(72,-79,-19,23))
r=times(F(1,2),(888,-1202,-270,359))
x3=mul(mul(x,x),x)
lhs=mul(D,mul(r,r))
rhs=add(times(4,x3),times(-27,one))
print("D*r^2 and 4*x^3-27",lhs,rhs)
assert lhs==rhs and any(lhs)
psi3=times(3,mul(x,add(x3,times(-27,one))))
assert any(psi3)
print("psi3 nonzero",psi3)
ns=[]
for p in [31,97,191]:
    assert p%32 in (1,31)
    assert all(p%d for d in range(2,int(p**.5)+1))
    ns.append(1+sum((b*b+b-a**3+7)%p==0 for a in range(p) for b in range(p)))
assert gcd(*ns)==3
print("cardinalities",ns,"gcd",gcd(*ns))
assert pow(5,4,32)==17
print("PASS")
# Four quadratic points and good reduction counts on Y^2=X^3-432d^3.
for d,X,Y in [(2,28,136),(-2,12,72),(26,F(13799253628,2283121),F(1620973547848520,3449795831)),(-26,-116,2456)]:
    b=-432*d**3
    assert Y*Y==X**3+b
    ns=[]
    for p in (23,29,31,37):
        assert 27*b*b%p
        ns.append(1+sum((y*y-x**3-b)%p==0 for y in range(p) for x in range(p)))
    assert gcd(*ns)==1 or (gcd(*ns)==3 and 3*X**4+12*b*X)
    print("D, orders, gcd",d,ns,gcd(*ns))
assert sum((y*y+y-x*x*x+7)%13==0 for x in range(13) for y in range(13))+1==9
print("PASS all point tests")
