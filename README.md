# Exceptional sets and simultaneous limits for dyadic twist arrays

[Research note (PDF)](paper/twist-arrays.pdf) · [LaTeX source](paper/twist-arrays.tex) · [Finite checks](checks/replay.py) · Version 1 · 30 December 2026

A row is a squarefree product of allowed primes. A column adds one prime. The input is a dyadic expansion in the support of the row, with jointly uniform coefficient parities on every fixed finite set. There is no quantitative error assumption on these tests. The higher bits can depend arbitrarily on the parities.

## What is proved

* **Short divisors.** At fixed modulus $2^k$, persistent exceptional rows can be assigned to their own divisors with at most $k-2$ prime factors, with bounded multiplicity. In a family of affine dimension $n$ the count is $O((1+n)^{k-2})$. The constants depend on the modulus, coefficient rank and discrepancy threshold. The exponent is sharp under the array hypotheses.
* **Hereditary dimension bound.** A binary function space containing constants and separating points has dimension at least a constant times the number of points if the dimension of its pointwise square is at most a fixed multiple of its dimension on every restriction. This is Theorem 4, independent of the arithmetic model.
* **Simultaneous heights.** For the full family supported on a set of primes with the stated prime-counting asymptotic, the mean row discrepancy tends to zero as both heights grow at arbitrary relative rates. Each column has a common reduction modulo two. Theorem 3 describes the distribution of finite tables with this constraint.
* **Limits of the implications.** Examples 6–9 show why the conclusions allow an exceptional untwisted row, why simultaneous heights cannot automatically be imposed on a fixed number of prime factors, and why the weaker box tests need not imply the short-divisor bound.

## Arithmetic status

Theorems 1–3 are implications from the explicit array assumptions in Section 1. Section 7 explains how a dyadic Selmer presentation would supply the array. Its application to the curves with Cremona labels 19a3 and 243b1 is conditional on integral scalar comparison, sign specialization and residual variation. This release does not establish those inputs for the two curves. The [earlier finite-layer note](https://github.com/huiminZheng-collab/kato-at-two-gluing/blob/21de6ad34f4a2b3410ef6b4658995bc075345169/paper/finite.pdf) concerns conductor 27.

In particular the paper does **not** establish that all four increments occur infinitely often on the original curve 19a3. The fixed-row statement concerns positive upper density. Section 8 compares neighboring results without asserting priority.

## Reproduction

Use Python 3.10 or later and OpenSSL 3.5. Run these commands from the root of this branch.

```sh
python -I -B checks/replay.py
python -I -B verify.py
```

The first command checks independent prefixes, finite evaluation groups, the short-row construction and projective planes of orders 2, 3, 5 and 7. [Expected output](checks/replay.out) is included. The tests exercise finite identities only. The second command checks the exact tree, SHA-256 manifest, detached signature and RFC 3161 evidence. Supply `--openssl PATH` if necessary. For independent anchoring pass `--manifest-hash HEX` with an externally recorded digest. Keep build output outside the verified directory. Compile a copy of the source twice with pdfLaTeX using `-no-shell-escape` for cross-references.

## Disclosure and provenance

The paper, proofs, software and internal reviews were AI-generated. There is no claim of independent human verification, formal certification, peer review or venue submission. The content is unsigned by a named author. The repository account is visible. A one-use Ed25519 key signs the manifest for integrity only. The RFC 3161 response timestamps the manifest digest. Neither establishes authorship, correctness or novelty. This is a separate version branch and leaves earlier versions unchanged.
