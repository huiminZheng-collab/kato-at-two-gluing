# Two integral relations for a supersingular tower at two

[Paper](paper/finite.pdf) · [TeX source](paper/finite.tex) · [Finite checks](checks/) · Version 1 · 28 December 2026

**Suggested citation.** Anonymous, *Two integral relations for a supersingular tower at two*, version 1 (2026), Theorems 1–2 and Corollary 3. Cite the fixed commit of the `finite-layer-v1` branch and the manifest digest for this version.

## Result and scope

For $E:y^2+y=x^3-7$ take the full field of $2^{n+2}$-th roots of unity and adjoin $\sqrt q$ for a finite set $J$ of good primes congruent to 1 modulo 4 with odd reduction order. Theorem 1 presents the classical 2-primary Selmer dual as a cyclic module over the integral group ring, retaining complex conjugation and every quadratic factor. The two generators of the Fitting ideal come from one modular element and a transfer. Theorem 2 gives the growth of elementary divisors.

* In the field $\mathbf Q(\mu_{32},\sqrt{13})$, equation (16) gives the ideal $(pq,qr((1-c)+2(1-h)))$ with $p=1+v^4$, $q=1+v$ and $r=1+v^2$. Splitting the mixed relation preserves every character ideal and increases the ideal by index 16. The two quotient orders modulo four are $2^{28}$ and $2^{26}$.
* The Mordell–Weil ranks and the 2-primary Tate–Shafarevich groups in Corollary 3 concern only the towers with $J$ empty or $J=\{13\}$. At and above level three the ranks are 6 and 8 respectively. The extra input is an explicit supply of independent points.

Sections 2–7 use local and global duality, the Bloch–Kato pairing and [Kato's rational interpolation](https://www.numdam.org/item/AST_2004__295__117_0/), especially §§12.2, 12.5(1) and 15.16. The bounded denominator comes from taking the inverse limit before rationalization. No integral determinant gluing statement or integral main conjecture is assumed. This manuscript is self-contained with respect to the separate paper on the default branch.

## Reproduction

Use a clean checkout of this version, Python 3.10 or later and OpenSSL 3.5. The arithmetic checks require only the Python standard library. Run from the root of the checkout.

```sh
python -I -B verify.py
python -I -B checks/replay.py
```

The verifier accepts `--openssl PATH` and `--manifest-hash HEX`. It checks the exact file set. Run builds in a separate directory. The replay runs each check in a fresh interpreter with assertions enabled and compares its output to the accompanying transcript.

| File | Scope |
| --- | --- |
| [full.py](checks/full.py) | Manin relations and paths, both columns, local Smith elimination through level five, and the recursion through level six |
| [normal.py](checks/normal.py) | Independent ring computation from the displayed matrix, unit reconstruction and mixed versus split ideals modulo powers of two |
| [points.py](checks/points.py) | Exact point identities, reduction counts and tests for infinite order |

For the paper, copy `paper/finite.tex` into an empty directory and run `pdflatex -no-shell-escape -halt-on-error finite.tex` twice there. The reference builds used pdfTeX 1.40.26 in TeX Live 2024. The source contains both formal multiplication expressions in §4, $[-2](T)$ and $[-2](g)$. An earlier local draft lost these arguments during Markdown link cleanup. The reviewed release builds directly from TeX.

## Evidence and limitations

[MANIFEST.sha256](MANIFEST.sha256) covers the paper, source, checks, transcripts, this note, Git attributes, verifier, one-use Ed25519 public key and [DigiCert Trusted Root G4](https://knowledge.digicert.com/general-information/digicert-trusted-root-authority-certificates). The [evidence directory](evidence/) contains a detached signature over the manifest and the RFC 3161 query and reply for its SHA-256 digest. Verification checks the signature, nonce, status, message imprint and timestamp certificate chain at issuance. It reports UTC, policy, serial and hashes. The timestamp attests to the existence of the digest. The signing key carries no personal identity claim.

OpenAI Codex generated the manuscript and code, with separate adversarial AI checks of the local and global lattices, interpolation and finite computations. The scripts test the stated finite identities only. There has been no independent human peer review or proof-assistant certification. No claim of priority is made. The manuscript omits author identity. The public hosting account remains linkable.
