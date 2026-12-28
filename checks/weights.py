"""Exact rational checks of §6.4, §7.1 and of the integral equalizer."""
from fractions import Fraction as F
def v(t):
    if isinstance(t,F): return v(t.numerator)-v(t.denominator)
    assert t
    return (abs(t) & -abs(t)).bit_length()-1

for n in range(2,101):
    u=5**n-1
    assert v(u)>=2 and v(F(u-2,u+6))==v(F(u+2,2))==0
for a in range(1,15):
    z=5**(1+2**(a+1))
    assert v(z-5)==a+3
    t=-z-1
    assert v(F(t-2,t+6))==-a
    for alpha in (1,-1):
        x=alpha*z-1
        assert alpha*(x+1)-1==z-1 and v(x-(5*alpha-1))==a+3
print("ordinary samples n=2..100; twist tests a=1..14; translated mock pole has v=-a")
for a in range(1,9):
    m=2**a
    pair={(x,y) for x in range(m) for y in range(m) if x%2==y%2}
    image={((x+y)%m,(x-y)%m) for x in range(m) for y in range(m)}
    ker={(x,y) for x in range(m) for y in range(m) if (x+y)%m==(x-y)%m==0}
    assert image==pair and ker=={(0,0),(m//2,m//2)}
print("coefficient equalizer mod 2^a for a=1..8; kernel over each finite quotient has size two")
# Sharp obstruction to moving the Fricke argument into characteristic two.
# Elements of F_2[eps]/eps^2 are represented by low bit + high bit * eps.
def mul(x,y):return ((x&1)*y)^((x&2)*(y&1))
def B(x,y):return (mul(x[0],y[0])^mul(x[1],y[1]))>>1
def A(x):return x[1],0
def adj(x):return 0,x[0]
def scale(t,x):return tuple(mul(t,i) for i in x)
V=[(x,y) for x in range(4) for y in range(4)]
for x in V:
    assert B(x,x)==0 and (x==(0,0) or any(B(x,y) for y in V))
    for y in V:
        assert B(A(x),y)==B(x,adj(y))
        for t in range(4):assert B(scale(t,x),y)==B(x,scale(t,y))
assert A((1,0))!=adj((1,0)) # trace zero but A+adj != 0
print("characteristic-two balanced alternating perfect pairing: trace-adjoint identity can fail")
print("PASS")
