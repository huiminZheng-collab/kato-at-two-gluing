"""Finite diagnostics for Appendix K. No dependency outside Python 3.10+."""
from math import gcd, isqrt

def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n)+1))

def label(N, a, b):
    g = gcd(a,b)
    a,b = a//g,b//g
    d = gcd(b,N)
    return d, a*(b//d) % gcd(d,N//d)

def verify(N):
    # Enumerate the bottom rows modulo N, independently counting double cosets.
    units = [u for u in range(N) if gcd(u,N)==1]
    seen = set()
    labels = set()
    for b in range(N):
        for u in range(N):
            if (b,u) in seen or gcd(N,b,u)!=1:
                continue
            orbit = {(b*k % N, (u+j*b)*k % N) for k in units for j in range(N)}
            seen.update(orbit)
            x = set()
            for c,v in orbit:
                d=gcd(c,N)
                h=gcd(d,N//d)
                x.add((d, (c//d)*pow(v,-1,h)%h))
            assert len(x)==1 and not labels.intersection(x)
            labels.update(x)
    assert len(seen) == sum(gcd(N,b,u)==1 for b in range(N) for u in range(N))
    tested = 0
    for sign in (-1,1):
        q = next(n for n in range(N+sign,100*N,N) if prime(n))
        t = set()
        for d in range(1,N+1):
            if N%d:
                continue
            for a in range(1,d+1):
                if gcd(a,d)!=1:
                    continue
                t.add(label(N,a,d))
                want=label(N,sign*a,d)
                assert label(N,q*a,d)==want
                assert all(label(N,a+j*d,q*d)==want for j in range(q))
                tested+=q+1
        assert labels==t
        assert any(label(N,1,d)!=label(N,-1,d) for d in range(1,N+1) if N%d==0)
    print(f"level {N}: {len(labels)} cusps, {tested} good correspondence branches")
def tower_test():
    # Finite avatars of log(kappa)/2^n normalized using discrete logarithms.
    # U_n = 1+2^n Z_2 has topological generator 5^(2^(n-2)).
    count=0
    for n in range(2,10):
        for b in range(1,8):
            m=2**b
            # Keep b+1 digits at level n so that restriction to the index-two
            # subgroup can still read all b digits of the exponent there.
            modulus=2**(n+b+1)
            g=pow(5,2**(n-2),modulus)
            h=pow(5,2**(n-1),modulus)
            x={pow(g,j,modulus): j for j in range(2*m)}
            y={pow(h,j,modulus): j for j in range(m)}
            assert len(x)==2*m and len(y)==m and x[g]==1
            assert all(x[k]==2*v for k,v in y.items())
            # Transfer in the abelian index-two quotient sends k to k^2.
            assert all(y[k*k%modulus]==v%m for k,v in x.items())
            count+=len(x)
    print("nonzero cyclotomic transfer examples:",count)
if __name__=='__main__':
    for N in [9,16,25,27,36,45,49,64,75]:
        verify(N)
    tower_test()
    print('PASS')
