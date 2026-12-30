"""Finite examples from sections 2, 3, 5 and 6. Python 3.10+, standard library."""
from itertools import combinations, product
from math import comb


def require(ok, what):
    if not ok:
        raise RuntimeError(what)


def rank(columns):
    pivots = {}
    for x in columns:
        while x:
            j = x.bit_length() - 1
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    return len(pivots)


def gram():
    seen = 0
    for r in range(2, 6):
        for cols in combinations(range(1, 1 << r), r // 2):
            if rank(cols) != len(cols):
                continue
            gram_cols = []
            for i in range(r):
                y = 0
                for x in cols:
                    if x & (1 << i):
                        y ^= x
                gram_cols.append(y)
            require(rank(gram_cols) == rank(list(cols) + gram_cols) == len(cols),
                    "Gram image on an independent prefix")
            seen += 1
    require(rank([1 ^ 1]) < rank([1, 1]), "dependent prefix counterexample")
    print("Gram images of independent prefixes:", seen)


def group(j, n, F):
    modulus = 1 << (j + 1)
    elements = {(0,) * len(F)}
    for mask in range(1 << n):
        deg = mask.bit_count()
        if deg > j:
            continue
        v = tuple((1 << deg) * int((x & mask) == mask) for x in F)
        old = list(elements)
        for _ in range((1 << (j + 1 - deg)) - 1):
            old = [tuple((a + b) % modulus for a, b in zip(row, v)) for row in old]
            elements.update(old)
    return elements


def filtered():
    count = 0
    for n in (2, 3):
        for j in (1, 2, 3):
            for F in combinations(range(1 << n), 3):
                A = group(j, n, F)
                B = group(j - 1, n, F)
                mod = 1 << j
                require({tuple(x % mod for x in v) for v in A} == B, "reduction")
                require(len({tuple((2*x) % (2*mod) for x in v) for v in A}) == len(B),
                        "doubling")
                top = {v for v in A if not any(x % mod for x in v)}
                require(len(top) * len(B) == len(A), "fibre size")
                for v in B:
                    if any(x % (mod // 2) for x in v):
                        continue
                    for i in range(n):
                        w = tuple(2*t*((x >> i) & 1) for x, t in zip(F, v))
                        require(w in top, "coordinate multiplication")
                for m in range(1, len(F)):
                    sub = group(j, n, F[:m])
                    kernel_size = sum(not any(v[:m]) for v in A)
                    require(kernel_size * len(sub) == len(A), "restriction")
                    require(sum(not any(v[:m]) for v in top) <= kernel_size, "deletion")
                count += 1
    print("Filtered evaluation groups:", count)


def forbidden():
    n = 8
    masks = sorted(range(1 << n), key=int.bit_count)
    for k in range(2, 7):
        N = 1 << k
        c = {s: (57*s + 1) % N for s in masks}
        old = {s: c[s] & 1 for s in masks}
        short = [x for x in masks if x.bit_count() <= k-2]

        def entry(x):
            return sum((1 << s.bit_count())*c[s] for s in masks if (s & x) == s) % N

        for x in short:
            if entry(x) == 1:
                c[x] += 2
        require(all(entry(x) != 1 for x in short), "forbidden output")
        require(all(old[s] == (c[s] & 1) for s in masks), "changed parity")
        require(len(short) == sum(comb(n, j) for j in range(k-1)), "count")
        print("Modulus", N, "short rows missing 1:", len(short))


def planes():
    for l in (2, 3, 5, 7):
        points = [v for v in product(range(l), repeat=3) if next((x for x in v if x),0)==1]
        lines = [{i for i, x in enumerate(points) if sum(a*b for a,b in zip(x,v)) % l == 0}
                 for v in points]
        require(len(points) == l*l+l+1, "projective order")
        require(all(len(L) == l+1 for L in lines), "line size")
        require(all(len(a & b) == 1 for a,b in combinations(lines, 2)), "four-cycle")
        print("Plane order", l, "vertices", 2*len(points), "edges", sum(map(len,lines)))
    for x, y, z in product(range(2), repeat=3):
        val = x + 2*y + 2*z
        require((val + 4*(val//4)) % 8 < 4, "top-bit correction")
    print("All eight lower-bit assignments checked")


if __name__ == "__main__":
    gram()
    filtered()
    forbidden()
    planes()

