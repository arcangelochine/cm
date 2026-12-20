# Lecture ledger

Source of truth for **which lectures have already been merged into the book**.
A file in `lectures/` that is not listed here is *pending*. Agents append one
row per processed lecture, in processing order, immediately after finishing it
(so an interrupted run can resume cleanly).

| Lecture file | Date | Topics (short) | Chapters touched | Processed |
|--------------|------|----------------|------------------|-----------|
| algebra-1_transcript_raw.txt | — | NLA motivation; vectors, norms, inner product, bases; matvec; linear maps; complexity of inner product | 1-linear-algebra-essentials (new) | 2026-12-20 |
| algebra-2_transcript_raw.txt | — | norms recap; orthogonal vectors/matrices; orthonormal columns; eigenvalues, diagonalization, powers/polynomials; symmetric matrices, spectral theorem, quadratic-form bounds; SPD/SPSD; complex remark | 1-linear-algebra-essentials (extended), 2-orthogonality-and-eigenvalues (new) | 2026-12-20 |
| algebra-3_transcript_raw.txt | — | recap orthogonal / orthonormal columns; eigenpairs, multiplicities, eigenspaces; eigenvalues of A+B, AB; A^k; spectral theorem; quadratic-form bounds and equality; SPD/SPSD examples; structure hierarchy; B^T B SPSD | 2-orthogonality-and-eigenvalues (extended) | 2026-12-20 |

## Notes

Record here anything a future agent must know that does not fit the table:
transcript passages that were unintelligible, places where the lecturer's
statement was corrected, topics announced for a future lecture, structural
changes to the book (chapters split, merged or moved).

- algebra-1: created part "Numerical Linear Algebra" and chapter
  1-linear-algebra-essentials. Corrections: triangle inequality heard as "more
  or equal" (is <=); 1-norm of (2,2,2,2) heard as "two" (is 8); matvec example
  vector heard as "1,0,1,0", reconstructed as b=(1,2,3); reflection line heard
  as "y equals 1" (is y = x). Garbled "the constant is 3 to the 32" in the
  big-O explanation (ignored). Lecturer wrote A in R^(n×m) (n rows); book
  keeps R^(m×n) as in the textbook (Trefethen–Bau) — revisit if the lecturer
  keeps n×m. Lecture ended with an open question (cost of n×n matvec,
  1000→2000 timing); answer already in prop:cost-matvec and ex:running-times.
- algebra-2: created chapter 2-orthogonality-and-eigenvalues (after
  1-linear-algebra-essentials). Added to 1-linear-algebra-essentials a section
  sec:la-matrix-product (matrix product, outer-product view, transpose and
  inverse of a product, rank) and prop:cost-matmat in sec:la-complexity:
  needed by this lecture but not lectured yet; merge if a later lecture covers
  the matrix product. Norms recap merged (only: default norm = 2-norm,
  normalization). Corrections: v=(0,4,0,0) heard as having all norms "equal to
  1" (they are 4); diag(2,-1) heard "A e1 = e1" (is 2 e1); "in MATLAB it's QR"
  read as `eig`, based on QR-type algorithms; "0 singular values" for SPSD
  read as zero eigenvalues; alpha != 0 and v+w != 0 added to the
  non-uniqueness of eigenvectors. Lecturer wrote a tall matrix as n×k (rows
  first), consistent with the book's m×n convention. Lecturer's rotation [cos,
  sin; -sin, cos] (clockwise) kept. MATLAB demo code not dictated: the book's
  snippet (qr(randn(n,k),0)) is a reconstruction.
- algebra-3: mostly a recap of algebra-2 material; merged into
  2-orthogonality-and-eigenvalues only (no new sections; one new ===
  subsection "Structure is valuable"). Added def:multiplicity,
  ex:eig-sum-product, eigenspace paragraph, equality case converse, ordering
  of eigenvalues, indefinite matrices. Corrections: "maximum singular value"
  in the quadratic-form bound read as maximum eigenvalue; eigenvector
  combination alpha v + beta w needs to be nonzero; product counterexample B
  reconstructed as diag(10, 2) (only choice consistent with stated product
  diag(20, 6)); sum counterexample B = diag(5, 1) inferred. Uncertain: "D can
  have two columns very close" read as nearly parallel eigenvectors of
  non-symmetric matrices.
