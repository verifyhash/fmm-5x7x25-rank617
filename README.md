# Matrix multiplication scheme for 5x7x25 with 617 multiplications

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25150838.svg)](https://doi.org/10.5281/zenodo.25150838)

One explicit bilinear (non-commutative) scheme with rational coefficients, valid over any field of
characteristic zero:

| format `<n,m,p>` | multiplications here | best listed value found | difference |
|---|---|---|---|
| `<5,7,25>` | **617** | 619 | -2 |

`<n,m,p>` denotes the product of an n x m matrix by an m x p matrix. By the usual symmetries the same
count holds for every permutation of the three dimensions.

## Important: this is a restriction of a published scheme

The scheme is a published scheme for `<5,7,26>` with 637 multiplications, with one column of the
second matrix (column 10, and the same column of the result) set to zero and removed. After this
substitution 20 of the 637 products are identically zero or contribute to no remaining output, and
are dropped, leaving 617.

The parent scheme is taken from https://github.com/avivorly/matmul-explicit-schemes (file
`r18/5x7x26-r637.json`, licence CC BY 4.0 as stated in that
repository's index). It is not new and all credit for it belongs to its author as given in that
repository. The only observation here is that no consulted table lists a value this low for
`<5,7,25>`. The contribution is the explicit restricted scheme and its exact check. The value is an
upper bound on the tensor rank; nothing is claimed about optimality.

## Prior art compared against

All sources were retrieved on 2026-12-13 at 09:58:35Z (within the same minute), and every ordering of
the format was looked up.

| format | https://fmm.univ-lille.fr | solven-eu/matmulcatalog `docs/catalog.json` | solven-eu/matmulcatalog `docs/cited-bounds.json` | avivorly/matmul-explicit-schemes `matmulcatalog-index.json` |
|---|---|---|---|---|
| `<5,7,25>` | 619 | 619 | no entry | no entry |

* Catalogue of fast matrix multiplication algorithms, https://fmm.univ-lille.fr, retrieved 2026-12-13T09:58:35Z.
* https://github.com/solven-eu/matmulcatalog, files `docs/catalog.json` and `docs/cited-bounds.json`
  (entries marked commutative are not bilinear schemes and are not comparable).
* https://github.com/avivorly/matmul-explicit-schemes, file `matmulcatalog-index.json`. The same
  index lists the parent format `<5,7,26>` with 637.

Limits of this comparison: only the sources above were consulted. A lower value published elsewhere
would supersede the comparison; the scheme itself and its check would remain valid.

## Data

`tensors/mm_5x7x25_rank617.txt`. First line: `n m p r`. Then r lines `U | V | W`, each part a list
of `row,col,coefficient` (0-based indices, exact rationals). For A (n x m), B (m x p) and
C = A.B (n x p):

    M_t = (sum_ij U_t[i][j] A[i][j]) * (sum_jk V_t[j][k] B[j][k]),     C[i][k] = sum_t W_t[i][k] M_t.

The data file is derived from the CC BY 4.0 scheme named above.

## Verification

    python3 verify_fmm_5x7x25.py

Zero dependencies (Python 3 standard library). It compares all (n m)(m p)(n p) = 765,625 coefficients
of sum_t U_t (x) V_t (x) W_t with the matrix multiplication tensor in exact integer arithmetic, then
runs a fail-closed mutation test (a changed coefficient, a removed coefficient or a removed product
must be rejected), and prints `[VERIFY PASS]`.

## License

MIT for the verifier and text, see `LICENSE`; the scheme data derives from CC BY 4.0 material as
noted above.

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-13T10:15:30Z`
- **Strongest Prior Published Record Checked:** The best value I found in any published table for <5,7,25> is rank 619, from the Sedoglavic FMM catalogue (https://fmm.univ-lille.fr/5x7x25.html), built from a sum of smaller blocks. The parent scheme <5,7,26> at rank 637 is by Aviv Orly (https://github.com/avivorly/matmul-explicit-schemes, r18/5x7x26-r637.json, CC BY 4.0). Restricting it gives this artifact, and the README states that openly.
- **Live External Sources Checked:**
  - https://fmm.univ-lille.fr/5x7x25.html (lists <5x7x25:619>, no lower value)
  - https://fmm.univ-lille.fr/5x7x26.html (lists <5x7x26:643>; the Orly scheme at 637 beats it)
  - https://github.com/avivorly/matmul-explicit-schemes (parent r18/5x7x26-r637.json exists, CC BY 4.0, author Aviv Orly)
  - https://arxiv.org/pdf/2606.02480 (Perminov, Meta Flip Graph meets Serendipitous Product: formats with all dimensions <= 16, so 25 is out of scope)
  - https://arxiv.org/abs/2603.02398 (Perminov 2026 flip-graph framework)
  - https://arxiv.org/pdf/2510.19787.pdf (Kauers & Wood 2025, flip graphs with extension edges)
  - https://arxiv.org/pdf/2212.01175 (Kauers & Moosbauer, Flip Graphs for Matrix Multiplication)
  - https://www.alphaxiv.org/abs/2606.13408 (Chatain Lacelle catalog; abstract gives no 5x7x25 value)
<!-- VERIFYHASH_PRIOR_ART_END -->
