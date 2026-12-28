"""Exact local tests for Appendix P. No external data or libraries."""
from math import isqrt

def check(a, b, c, ell, conductor_prime, q, expected):
    def f(x):
        return (a*x*x+b)*x+c
    disc = -4*a*b**3-27*a*a*c*c
    assert ell in (2,3) and a % ell and all(f(x) % ell for x in range(ell))
    assert disc > 0
    image = "C3" if isqrt(disc)**2 == disc else "S3"
    assert image == expected
    assert all(q % n for n in range(2, isqrt(q)+1))
    assert (q-1) % 128 == 64 and (q-1) % conductor_prime == 0
    roots = [x for x in range(q) if f(x) % q == 0]
    assert len(roots) == 3
    # The order-32 quotient of (Z/q)^* kills -1.
    assert ((q-1)//2) % 32 == 0
    assert pow(conductor_prime, (q-1)//2, q) == 1
    # One needs the dyadic discrete exponent only modulo 32.
    exponents = [j for j in range(32) if pow(5,j,128) == q%128]
    assert exponents == [16]
    # Residual binomial expansion of (1+U)^j - 1 mod U^32.
    bpoly = 1
    for _ in range(exponents[0]):
        bpoly ^= bpoly << 1
    assert (bpoly ^ 1) == 1<<16
    print(image, "discriminant", disc, "prime", q, "roots", roots, "ord_U", 16)

if __name__ == "__main__":
    check(4,-4,1,3,37,35521,"S3")
    check(1,-3,-1,2,3,577,"C3")
