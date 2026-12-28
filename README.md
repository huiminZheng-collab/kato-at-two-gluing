# A common generator for Kato determinants at two

[Read the anonymous manuscript](paper/kato-at-two.pdf) · Version 1 · Conditional mathematical result

For an elliptic curve over the rationals, take the two actual rational cyclotomic sections of [Definition 17.4, pp. 102–103](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Artin-twists-and-the-equivariant-Birch-and-Swinnerton-Dyer-conjecture-December-25-2026/paper.pdf#page=102). The question following Theorem 17.3 asks for their congruence in a common integral frame. The signs are the two values of the character at −1.

Under the inputs in §§1 and 6 and Appendices K and L, the two sections are the evaluations of a unique generator over $\mathbf Z_2[[U]][c]/(c^2-1)$. The vertical argument starts with fraction-field sections. It proves integrality at (2) and equality in $\mathbf F_2((U))$ without assuming the separate branch generator theorem. The horizontal and arithmetic steps then give equality of all coefficients modulo two and a unit. The case of a possible local pole uses a sequence of weights on a quadratic twist.

## Scope of the checks

* The proof takes the rank, norm and period inputs in [Kato (2004)](https://www.numdam.org/item/AST_2004__295__117_0/) with the precise reading in Appendix K. The good-prime recurrence is derived from §4.5 and checked on Fourier coefficients. The discussion of print discrepancies is an interpretation of the formulas. No author-issued correction is claimed.
* Further inputs include the one-sided horizontal bound with its CM comparison, local integral indices, and the simultaneous marks and value results in the [fixed release](https://github.com/openai/math/commit/0364b3e06d1c3b91010358658966a9ae79491f15). The [public length target](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/lean/ComparatorChallenges/KatoMainConjecture.lean#L739-L774) excludes primes containing 2.
* OpenAI Codex and additional AI agents produced the text and checks. Separate adversarial passes examined the original operator formulas, the integral models and trace argument, and the arithmetic dependencies. This work has no independent human review, peer review or formal certification. No unconditional theorem, comprehensive verification of upstream proofs or priority claim is made.

## Offline checks

From an unmodified checkout run the following with Python 3.10 or later, OpenSSL 3.5 and PARI/GP with elldata. The reference run used GP 2.15.5. Set the GP environment variable or put gp on PATH. Pass --openssl with the executable path if necessary.

```sh
python -I -B verify.py
python -I -B checks/replay.py
```

The finite tests cover the joint filtration, real lattices, Euler and cusp conventions, exceptional weights, companion traces and the two level-288 calculations. The latter share modular-symbol data. The tests do not compute the global zeta sections. Each job runs in a new process and compares its output to the adjacent .out file after whitespace normalization.

## Evidence

MANIFEST.sha256 covers the manuscript, this note, the verifier, all replay inputs and expected outputs, a release-specific Ed25519 public key and the [DigiCert Trusted Root G4](https://knowledge.digicert.com/general-information/digicert-trusted-root-authority-certificates) certificate. The detached signature and RFC 3161 request and response in evidence/ refer to the exact manifest bytes. The verifier checks the signature, timestamp status, nonce, imprint, CMS signature and chain at issuance. It prints UTC, policy, serial and SHA-256 digests. An independently recorded manifest digest can be supplied with --manifest-hash.

The one-use signing key makes no claim about personal identity. The timestamp records existence of an imprint, without certifying authorship or correctness. The hosting account remains linkable. This is an anonymous manuscript on a public account.
