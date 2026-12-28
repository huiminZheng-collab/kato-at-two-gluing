"""Sections 5 and 8-10. Manin relations, modular elements and local Smith data."""
if not __debug__:
    raise SystemExit("Assertions required. Remove optimization flags.")
from math import gcd
from fractions import Fraction as F
N=27
def rep(x,y):
    return min((x*u%N,y*u%N) for u in range(1,N) if gcd(u,N)==1)
P=sorted({rep(x,y) for x in range(N) for y in range(N) if gcd(x,y,N)==1})
def idx(x,y):
    return P.index(rep(x,y))
piv={}
def reduce_row(v):
    v=list(map(F,v))
    for i in sorted(piv):
        if v[i]:
            v=[a-v[i]*b for a,b in zip(v,piv[i])]
    return v
for x,y in P:
    for rel in [[(x,y),(y,-x)],[(x,y),(y,-x-y),(-x-y,x)]]:
        w=[0]*36
        for r in rel:
            w[idx(*r)]+=1
        w=reduce_row(w)
        if any(w):
            i=next(i for i,z in enumerate(w) if z)
            piv[i]=[z/w[i] for z in w]
assert len(P)==36 and len(piv)==29
def path(a,b):
    x,y,z,w=0,1,1,0
    while b:
        q,a,b=a//b,b,a%b
        x,z=z,q*z+x
        y,w=w,q*w+y
        yield idx((z*y-x*w)*w,y)

# Position 29 in the ordered projective bottom rows defines an integral
# functional after elimination. Its value on the edge (2,1) is -1.
assert [i for i in range(36) if i not in piv]==[1,29,31,32,33,34,35]
f=[]
for i in range(36):
    r=reduce_row([int(j==i) for j in range(36)])
    assert all(t.denominator==1 for t in r)
    f.append(int(r[29]))
assert f[idx(2,1)]==-1
assert [i for i,x in enumerate(f) if x==1]==[3,23,24,25,26,29]
assert [i for i,x in enumerate(f) if x==-1]==[8,12,13,14,15,28]
assert all(abs(x)<=1 for x in f)
for a,b in P:
    assert f[idx(a,b)]+f[idx(b,-a)]==0
    assert f[idx(a,b)]+f[idx(b,-a-b)]+f[idx(-a-b,a)]==0
print("functional",f)
def edge(a,b):
    return sum(f[i] for i in path(a,b))
def lam(a,b):
    # lambda(x) with first coordinate 3f on (3-T2)p(x)/3
    return 3*edge(a,b)-edge(2*a,b)-edge(a,2*b)-edge(a+b,2*b)
assert lam(0,1)==1
def theta(n,q):
    d=1<<n
    m=4*d*q
    out=[[0]*d for i in range(4 if q>1 else 2)]
    log={pow(5,i,4*d):i for i in range(d)}
    for a in range(1,m,2):
        if gcd(a,q)>1:continue
        b=int(a%4==3)
        j=log[((-1)**b*a)%(4*d)]
        h=int(q>1 and pow(a,(q-1)//2,q)!=1)
        out[2*h+b][j]+=lam(a,m)
    return out
def up(x):
    return [r+r for r in x]
def down(x):
    d=len(x[0])//2
    return [[r[i]+r[i+d] for i in range(d)] for r in x]
def neg(x):
    return [[-i for i in r] for r in x]
def cyc(x,b,k):
    n=len(x[0])
    return [[x[i^b][(j-k)%n] for j in range(n)] for i in range(len(x))]
def minus(x,y):
    return [[u-v for u,v in zip(a,b)] for a,b in zip(x,y)]
def matrix(gens,rad=False):
    cols=[]
    for g in gens:
        for b in range(len(g)):
            for k in range(len(g[0])):
                c=cyc(g,b,k)
                xs=[c]
                if rad:xs=[minus(c,neg(c)), minus(c,cyc(c,1,0)), minus(c,cyc(c,0,1))]+([minus(c,cyc(c,2,0))] if len(c)>2 else [])
                cols.extend([sum(x,[]) for x in xs])
    return cols
def val(a): return (abs(a)&-abs(a)).bit_length()-1 if a else 10**6
def local_smith(M):
    # Z_2-local row elimination, clearing other entries with odd multipliers
    # and normalizing odd contents to control integer growth
    M=[r[:] for r in M if any(r)]
    n=len(M[0])
    out=[]
    while M and M[0]:
        v,i,j=min((val(a),i,j) for i,row in enumerate(M) for j,a in enumerate(row))
        pivot=M.pop(i)
        assert v<10**6
        u=pivot.pop(j)>>v
        assert u%2
        out.append(v)
        new=[]
        for r in M:
            a=r.pop(j)>>v
            if a:r=[u*s-a*t for s,t in zip(r,pivot)]
            if any(r):
                g=gcd(*r)
                g>>=val(g)
                if g>1:r=[x//g for x in r]
                new.append(r)
        M=new
    return (n-len(out),[v for v in out if v])
def summary(gs):
    a=local_smith(matrix(gs))
    b=local_smith(matrix(gs,True))
    assert b[0]==a[0]
    return a,sum(b[1])-sum(a[1])
def test(q):
    x=[theta(n,q) for n in range(5)]
    for i in range(2,5):assert down(x[i])==neg(up(x[i-2]))
    for i in range(4):
        print("q,n,theta",q,i,x[i])
        print("theta alone",(local_smith(matrix([x[i]]))))
        if i:
            g=[x[i],up(x[i-1])]
            print("both (corank, 2-exponents), min generators",summary(g))
            if i==3:
                t=[([1,1,0,0]*2)]+[[0]*8 for _ in x[i][1:]]
                print("alt",summary([x[i],t]),local_smith(matrix(g+[t])))
    return x
base=test(1)
label=test(13)

def projection3(x):
    for i in range(3):x=down(x)
    return x
t=[([1,1,0,0]*2)]+[[0]*8 for _ in range(3)]
th=label[3]
expected=[[-3,0,3,6,6,3,0,-3],[-3,12,-9,6,6,-9,12,-3],
          [-3,-9,3,-3,-3,3,-9,-3],[6,-6,0,-12,-12,0,-6,6]]
assert th==expected
assert summary([th,t])==((8,[1,1,1,1,2,2,3,3]),2)
assert summary([th,up(label[2])])==((8,[1,1,1,1,2,2,3,3]),2)
assert summary([th,up(label[2]),t])[0]==(8,[1,1,1,1,2,2,3,3])
assert local_smith(matrix([projection3(th),projection3(t)]))==(0,[2,2,2,2])
# Transfer alone and the current element have distinct rational deficiencies.
assert local_smith(matrix([t]))[0]==20
assert local_smith(matrix([th]))[0]==18
assert label[2]==[[12,-6,-6,12],[9,-9,-9,9],[6,-6,-6,6],[-3,0,0,-3]]
assert base[3]==[[-2,-2,1,1,1,1,-2,-2],[1,1,-2,-2,-2,-2,1,1]]
print("T alone",local_smith(matrix([t])))
print("theta3 images at v=1 and v=-1",projection3(th),
      [sum((-1)**j*x for j,x in enumerate(r)) for r in th])
for q,y in [(1,base),(13,label)]:
    for n in (1,2):
        assert local_smith(matrix([y[n],up(y[n-1])]))==(len(y[n]),[])
    y.append(theta(5,q))
    assert down(y[5])==neg(up(y[3]))
    expect={1:[[2],[2,2],[20,2,2]],13:[[4,2,2],[4,4,2,2],[40,4,4,2,2]]}
    for n in range(3,6):
        rank,ds=local_smith(matrix([y[n],up(y[n-1])]))
        mult=[ds.count(i) for i in range(1,max(ds)+1)]
        print("odd",q,"n",n,"free",rank,"multiplicities",mult,"length",sum(ds))
        assert mult==expect[q][n-3] and rank==(6 if q==1 else 8)
print("PASS")

# Short mixed column and a strictly larger ideal obtained by splitting it.
x=[[a]*4+[0]*4 for a in (1,-1,0,0)]
y=[[a]*4+[0]*4 for a in (2,0,-2,0)]
mixed=minus(x,neg(y))
v0=local_smith(matrix([t,mixed]))
assert v0==local_smith(matrix([t,mixed,th]))==local_smith(matrix([t,th]))
vs=local_smith(matrix([t,x,y]))
assert vs[0]==8 and sum(v0[1])-sum(vs[1])==4
print("mixed and split",v0,vs)
print("PASS normalized columns")


# Theorem 2 applied to the computed initial rows.
for d,rank,old,expected in [
    (2,6,[2],[[2,2],[20,2,2],[12,20,2,2]]),
    (4,8,[4,2,2],[[4,4,2,2],[40,4,4,2,2],[24,40,4,4,2,2]])]:
    for n,want in enumerate(expected,4):
        e=(2**n+(-1 if n%2==0 else 13))//3
        old=[d*e-rank-sum(old)]+old
        assert old==want
        print("recursion",d,n,old,"length",sum(i*k for i,k in enumerate(old,1)))
print("PASS recursion")
