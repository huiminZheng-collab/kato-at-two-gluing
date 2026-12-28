"""Exact sparse group-ring and actual integral real-lattice stress tests. Python 3.10+."""
from fractions import Fraction as F
from itertools import product

# Polynomials in U with coefficients in Z[C_2 x (C_m)^4].
# Entries are indexed by (U-degree, parity, gx, gy, gz, gw).
def G(x):
    if isinstance(x, dict):
        return x
    return {(0,)*6:x} if x else {}
def plus(*xs):
    z={}
    for a in xs:
        for key, val in G(a).items():
            z[key]=z.get(key,0)+val
    return {a:b for a,b in z.items() if b}
def times(*xs):
    z=G(1)
    for x in xs:
        y={}
        for (i,c,*u),a in z.items():
            for (j,d,*v),b in G(x).items():
                key=(i+j,c^d,*[(r+s)%m for r,s in zip(u,v)])
                y[key]=y.get(key,0)+a*b
        z={a:b for a,b in y.items() if b}
    return z
def diff(x,y):
    return plus(x,times(-1,y))
def red(x):
    return {a:b%2 for a,b in G(x).items() if b%2}
def parity(x,sign):
    z={}
    for (i,c,*u),a in G(x).items():
        z=plus(z,{(i,0,*u):a*sign**c})
    return z
def aug(x,sign=1):
    z={}
    for (i,c,*u),a in G(x).items():
        z=plus(z,{(i,0,0,0,0,0):a*sign**c})
    return z
def symbol(j,b=1):
    return {tuple(b*int(i==j) for i in range(6)):1}
def matvec(A,x):
    return [plus(*(times(a,b) for a,b in zip(row,x))) for row in A]
def cof(A):
    if len(A)==1:
        a,b=A[0]
        return [b,times(-1,a)]
    (a,b,c),(d,e,f)=A
    return [diff(times(b,f),times(c,e)),diff(times(c,d),times(a,f)),diff(times(a,e),times(b,d))]
def check_aug(A,w,sign,num,den):
    assert not any(matvec(A,w))
    C=cof(A)
    assert not any(matvec(A,C))
    assert any(aug(a,sign) for a in C)
    for a,b in zip(w,C):
        assert times(aug(a,sign),den)==times(aug(b,sign),num)

m=2
U,c=symbol(0),symbol(1)
X,Y,Z,W=(diff(symbol(j),1) for j in range(2,6))
for h in range(1,9):
    for n in sorted({max(1,h-1),h,h+1}):
        m=2**n
        L={tuple(j if i==3 else 0 for i in range(6)):1 for j in range(m)}
        assert not times(Y,L) and aug(L)==G(m)
        M=2**h
        # Connected. The same cycle on the whole group ring.
        B=plus(M,times(M//2,diff(c,1),U),X)
        for d,a in [(1,G(1)),(-1,diff(1,U))]:
            check_aug([[B,Y]],[0,L],d,-m,times(M,a))
        # Split. Branch columns are independent also of each other.
        bp=plus(M,X)
        bm=plus(times(M,diff(1,U)),Z)
        D=[times(diff(c,1),bm),times(plus(1,c),bp),Y]
        assert not any(matvec([D],[0,0,times(2,L)]))
        for d,a,b in [(1,G(1),bp),(-1,diff(1,U),bm)]:
            assert parity(D[1] if d==1 else times(-1,D[0]),d)==times(2,b)
            check_aug([[b,Y]],[0,L],d,-m,times(M,a))
        if h==n:
            assert red(G(1))!=red(diff(1,U))
            assert all((1-(5**j-1))%2 for j in range(2,30))
        elif h>n:
            assert F(m,M).denominator==2
        else:
            assert F(m,M)==2
print("PASS: common connected and split signed unital examples at n=h, vertical poles at n=h-1, no pole at n=h+1")

# Split two unit pivots and identical mod-two real trace, with f+ = 2, f- = 1.
m=2
Xp,Wp=plus(2,X),plus(2,W)
A=[[1,Z,Wp],[0,Xp,Y]]
B=[[0,Z,Wp],[1,Xp,Y]]
vA=[times(-1,Wp,plus(2,Y)),0,plus(2,Y)]
vB=[times(-1,Y,W),0,W]
wA=[plus(a,b) for a,b in zip(cof(A),vA)]
wB=[plus(a,b) for a,b in zip(cof(B),vB)]
for d,K,w,n in [(1,A,wA,2),(-1,B,wB,1)]:
    check_aug(K,w,d,n,1)
    assert not any(matvec([[times(2,row[0]),*row[1:]] for row in K],
                          [w[0],times(2,w[1]),times(2,w[2])]))
assert red(wA[0])==red(wB[0])!=G(0)
assert not times(W,Wp) and not times(Y,plus(2,Y))
print("PASS: r=2, n=1, H=2, two independent real pivots, same residual real value and unequal f residues")

# 2 t_x cannot be dropped before a characteristic-zero cancellation.
m=4
s=times(-1,X)
assert not any(matvec([[1,Xp]],[diff(2,s),-1]))
assert matvec([[1,Xp]],[times(-1,s),-1])==[G(-2)]
print("PASS: dropping 2 t_x incurs the nonzero error -2")

# Check all four entries of the residual matrix by the trace frequencies of S3.
def det(M):
    return M[0][0]*M[1][1]-M[0][1]*M[1][0]
def mul(A,B):
    return tuple(tuple(sum(x*y for x,y in zip(r,c)) for c in zip(*B)) for r in A)
def mv(A,v):
    return tuple(sum(x*y for x,y in zip(r,v)) for r in A)
def tr(A):
    return A[0][0]+A[1][1]
def binary(A):
    return tuple(tuple(x%2 for x in r) for r in A)
def wedge(x,y):
    return det((x,y))
M2=[(t[:2],t[2:]) for t in product((0,1),repeat=4)]
S3=[g for g in M2 if det(g)%2]
assert len(S3)==6
assert len({tuple(tr(mul(A,g))%2 for g in S3) for A in M2})==16
# The common Q-rational degree-two map 14a1 -> 14a2 in adapted sign bases.
C=((1,1),(0,-1))
D=((1,0),(0,-1))
phi=((2,1),(0,1))
assert mul(phi,C)==mul(D,phi) and det(phi)==2
v=(-1,1)
ys=((1,0),(-1,2))
for d,y in zip((1,-1),ys):
    x=tuple(F(a-d*b,2) for a,b in zip(v,mv(C,v)))
    assert wedge(y,x)==wedge(y,v)==1
    assert x[0].denominator==2 and wedge(mv(phi,y),mv(phi,x))==2
    assert mv(phi,x)==((0,1) if d==1 else (-1,0))
# At 15a1 the native X_1 image is neither the full target nor of the same real type.
T=((4,2),(0,1))
assert det(T)==4 and mul(D,T)==mul(T,C) and binary(C)!=binary(D)
print("PASS: all 16 S3 trace profiles, 14a1 half-lattice and 2-isogeny, 15a1 nonsaturated real image")
