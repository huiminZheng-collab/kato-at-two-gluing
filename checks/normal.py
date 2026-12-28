"""Check Section 8 without period arithmetic or external modules."""
if not __debug__:
    raise SystemExit("Assertions required. Remove optimization flags.")
from itertools import product


B=[[-3,0,3,6,6,3,0,-3],[-3,12,-9,6,6,-9,12,-3],
   [-3,-9,3,-3,-3,3,-9,-3],[6,-6,0,-12,-12,0,-6,6]]
assert all(sum((-1)**i*x for i,x in enumerate(row))==0 for row in B)
def sub(v,w):return [x-y for x,y in zip(v,w)]
def signed(m,c,h):
    return [sum(row[j]*u for row,u in zip(m,[1,c,h,c*h])) for j in range(len(m[0]))]
def red(m):return [sub(row[:4],row[4:]) for row in m]
def qrdivide(row):
    k=sub(row,[-row[-1]]+row[:-1]);assert all(x%2==0 for x in k)
    return [x//2 for x in k]
chars=list(product([1,-1],repeat=2))
data=[qrdivide(signed(red(B),c,h)) for c,h in chars]
assert data==[[0,0,0,0],[0,36,-36,36],[0,-6,30,-6],[0,-18,18,-18]]
assert all(v%(3-c-2*h)==0 for row,(c,h) in zip(data[1:],chars[1:]) for v in row)
ratios=[[v//(3-c-2*h) for v in row] for row,(c,h) in zip(data[1:],chars[1:])]
ratios.insert(0,[-sum(col) for col in zip(*ratios)])
assert all(sum(row)%2 for row in ratios)
assert len({tuple(x%2 for x in row) for row in ratios})==1
unit=[]
for h,c in chars:
    v=signed(ratios,h,c)
    assert all(y%4==0 for y in v)
    unit.append([y//4 for y in v])
assert sum(map(sum,unit))%2
print("unit rows, basis 1,c,h,ch and 1,z,z^2,z^3",unit)
def vector(x):
    return [x.get((u,i),0) for u in range(4) for i in range(8)]
def times(a,b):
    w=[0]*32
    for i,v in enumerate(a):
        for j,z in enumerate(b):
            w[((i^j)&24)+((i+j)&7)]+=v*z
    return w
def mon(u,i):return vector({(u,i):1})
p=vector({(0,0):1,(0,4):1})
q=vector({(0,0):1,(0,1):1})
r=vector({(0,0):1,(0,2):1})
x=vector({(0,0):1,(1,0):-1})
y=vector({(0,0):2,(2,0):-2})
qr=times(q,r);pq=times(p,q)
C=times(qr,[a+b for a,b in zip(x,y)])
got=times(C,sum([row+[0]*4 for row in unit],[]))
assert red([got[i:i+8] for i in range(0,32,8)])==red(B)
def matrix(cols):
    return [times(col,mon(u,j)) for col in cols for u in range(4) for j in range(8)]
def orderpow(rows,k):
    # log2 of image size in (Z/2^k)^32 by odd pivot elimination.
    if k==0 or not rows:return 0
    p=1<<k
    for i,row in enumerate(rows):
        for j,t in enumerate(row):
            if t%2:
                L=pow(t,-1,p)
                r=[val*L%p for val in row]
                return k+orderpow([[ (v-b[j]*w)%p for v,w in zip(b,r)] for i0,b in enumerate(rows) if i0!=i],k)
    return orderpow([[v//2 for v in row] for row in rows],k-1)
def indices(cols):
    rows=matrix(cols)
    return [32*k-orderpow(rows,k) for k in range(1,7)]
vs=indices([pq,C])
print("log2 quotient cardinalities modulo 2^k",vs)
assert vs==[8*k+4+2*min(2,k)+2*min(3,k) for k in range(1,7)]
assert vs==indices([pq,sum(B,[])])==indices([pq,C,sum(B,[])])
spl=indices([pq,times(qr,x),times(qr,y)])
print("split version",spl)
assert vs[-1]-spl[-1]==4
assert spl[0]==vs[0] and spl[1]==vs[1]-2 and spl[2:]==[v-4 for v in vs[2:]]
print("PASS")
