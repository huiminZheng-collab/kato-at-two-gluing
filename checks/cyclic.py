"""Independent adversarial checks for the local vertical argument. Python 3.10+, no dependencies."""
from itertools import product


def primes(bound):
    return [p for p in range(5,bound+1) if all(p % d for d in range(2,int(p**.5)+1))]

def pointcheck():
    # F=t^3-3t-1, beta=t+bt^2. G from ordinary symmetric functions, no PARI.
    count = pos = neg = 0
    for p in primes(883):
        sq = {x*x % p for x in range(1,p)}
        char = lambda y: (0 if y%p==0 else 1 if y%p in sq else -1)
        trace = lambda a,c,d: -sum(char(((x+a)*x+c)*x+d) for x in range(p))
        e = trace(0,-3,-1)
        for b in (8,16,-8,-16,24,-24,32,-32):
            D=1-3*b*b-b**3
            if D%p == 0:
                continue
            a,c,d = -6*b, 9*b*b-3*b-3, -1+3*b*b-b**3
            u = trace(a,c,d)
            t = trace(D*a,D*D*c,D**3*d)
            assert t==char(D)*u and (e-t)%4==0
            count += 1
            pos += (e-t)%8!=0
            neg += (e-u)%4!=0
    assert pos and neg
    print('cyclic companion, good pairs:',count,'untwisted mod 4 mismatches:',neg,'corrected mod 4 mismatches: 0, corrected mod 8 mismatches:',pos)

def matcheck():
    # F2 natural module with nonzero vectors e1,e2,e3; all integer matrix pairs.

    actions = [(1,0,0,1),(0,1,1,1),(1,1,1,0)]
    def mul(x,y,m=2):
        a,b,c,d=x; e,f,g,h=y
        return ((a*e+b*g)%m,(a*f+b*h)%m,(c*e+d*g)%m,(c*f+d*h)%m)
    def add(x,y,m=2):
        return tuple((i+j)%m for i,j in zip(x,y))
    def det(x):
        a,b,c,d=x
        return a*d-b*c
    def tr(x):
        return x[0]+x[3]
    def inv(x):
        a,b,c,d=x
        assert det(x)%2
        return (d,b,c,a)
    def avg(x):
        return tuple(sum(mul(mul(g,x),inv(g))[j] for g in actions)%2 for j in range(4))
    I=actions[0]
    edges = [(1,1,1,1),(0,0,1,0),(0,1,0,0)]
    for bits in product(range(2),repeat=3):
        x=tuple(sum(i*v[j] for i,v in zip(bits,edges))%2 for j in range(4))
        assert avg(x)==tuple(sum(bits)%2*a for a in I)
    pairs=0
    for action in actions:
        lifts = [add(action,tuple(2*x for x in e),4) for e in product(range(2),repeat=4)]
        for x,y in product(lifts,repeat=2):
            if (det(x)-det(y))%4: continue
            pairs+=1
            z=mul(tuple((b-a)//2%2 for a,b in zip(x,y)),inv(action))
            assert tr(z)%2==0
            d=avg(z)
            assert d[1]==d[2]==0 and d[0]==d[3]
            assert (tr(x)-(-1)**d[0]*tr(y))%4==0
    print('cyclic, matching determinant lifts:',pairs,'character-corrected trace mod 4 mismatches: 0')


matcheck()
pointcheck()
print('PASS')
