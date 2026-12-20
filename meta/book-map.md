# Book map

Compact index of what the book **currently contains**. Agents read this file
instead of the chapters themselves to decide where new material goes, and
update it after every change. Keep it terse: it must stay cheap to read even
when the book is long.

Entry format, one per chapter, in book order:

```
## <Chapter title> — `book/chapters/<slug>.typ`
Part: <part> · Lectures: <lecture files> · Status: draft | stable
Sections: <== headings in order, `;`-separated, === children in parentheses>
Labels: <every label defined in the chapter, comma-separated>
Concepts: <key terms/results covered, comma-separated>
Open: <things announced but not yet covered, FIGURE SUGGESTIONs pending, doubts>
```

---

## Linear Algebra Essentials — `book/chapters/1-linear-algebra-essentials.typ`
Part: Numerical Linear Algebra · Lectures: algebra-1, algebra-2 · Status: draft
Sections: Why Numerical Linear Algebra; Vectors; Linear Combinations, Bases and Dimension; Vector Norms; The Inner Product; Matrices and the Matrix–Vector Product; Matrices as Linear Transformations; Matrix Products, Transpose, Inverse and Rank; Counting Operations: Computational Complexity
Labels: sec:la-why-nla, sec:la-vectors, sec:la-bases, sec:la-vector-norms, sec:la-inner-product, sec:la-matrix-vector, sec:la-linear-maps, sec:la-matrix-product, sec:la-complexity, def:linear-combination, def:basis, def:linear-independence, def:dimension, def:vector-norm, def:p-norms, def:inner-product, def:matvec, def:matrix-product, def:rank, def:big-o, thm:cauchy-schwarz, prop:transpose-inverse-product, prop:rank-product, prop:cost-inner-product, prop:cost-matvec, prop:cost-matmat, eq:norm2-inner-product, eq:matvec-entries, eq:matvec-columns, eq:matprod-outer, ex:canonical-basis, ex:basis-or-not, ex:norms-compare, ex:unit-spheres, ex:matvec, ex:rotation, ex:shear, ex:scaling-reflection, ex:matprod-noncommutative, ex:running-times
Concepts: motivation of NLA (accuracy to machine precision, cost), column-vector convention, R^n, parallelogram rule, subspace, linear combination, span, linear independence, basis, canonical basis e_i, dimension (equal cardinality stated, proof omitted), norm axioms, 1/2/inf norms with triangle-inequality proofs, unit balls/spheres in R^2, why several norms, default norm = 2-norm, normalization v/||v||, inner product v^T w, ||v||_2 = sqrt(v^T v), Cauchy–Schwarz (proved), matrix shapes, matvec (entry/row/column views), dimension check, linear maps, columns = images of e_j, rotation/shear/scaling/reflection, matrix product (AB)x = A(Bx), outer product x y^T, AB = sum of column×row outer products, non-commutativity, transpose, inverse, (AB)^T = B^T A^T and (AB)^-1 = B^-1 A^-1 (proved), (Ax)^T = x^T A^T, rank = dim of column span, rank(AB) <= rank(A), flop, inner product 2n-1 flops, big-O, matvec m(2n-1) flops, matmat mp(2n-1) flops, running-time prediction
Open: sec:la-matrix-product and prop:cost-matmat were written ahead of the lectures (merge if the matrix product is lectured); FIGURE SUGGESTIONs: parallelogram rule, unit spheres, linear-map panels

## Orthogonality and Eigenvalues — `book/chapters/2-orthogonality-and-eigenvalues.typ`
Part: Numerical Linear Algebra · Lectures: algebra-2, algebra-3 · Status: draft
Sections: Orthogonal Vectors and Orthogonal Matrices; Matrices with Orthonormal Columns; Eigenvalues and Eigenvectors; Diagonalization; Symmetric Matrices and the Spectral Theorem; Positive Definite Matrices (Structure is valuable)
Labels: sec:oe-orthogonal-matrices, sec:oe-orthonormal-columns, sec:oe-eigenvalues, sec:oe-diagonalization, sec:oe-spectral, sec:oe-spd, def:orthonormal, def:orthogonal-matrix, def:eigenvalue, def:diagonalizable, def:symmetric, def:spd, def:multiplicity, thm:orthogonal-norm, thm:spectral, thm:quadratic-form-bounds, prop:orthogonal-product, prop:orthonormal-columns, prop:eig-polynomial, prop:spd-quadratic-form, prop:gram-spsd, eq:gram-entries, eq:characteristic-polynomial, eq:eigendecomposition, eq:rank-one-expansion, eq:quadratic-form-bounds, ex:orthogonal-rotation, ex:orthonormal-columns, ex:eig-easy, ex:eig-complex, ex:eig-defective, ex:diagonalization, ex:spectral, ex:spd, ex:eig-sum-product
Concepts: orthogonal/orthonormal vectors, Pythagoras, orthonormal => independent, orthogonal matrix U^T U = U U^T = I, U^-1 = U^T, (U^T U)_ij = u_i^T u_j, naming trap orthogonal vs orthonormal, rotation matrix, product of orthogonal is orthogonal, ||Ux|| = ||x|| (and inner products preserved), tall U with orthonormal columns: U^T U = I_k, ||Ux|| = ||x||, U U^T != I (rank argument, sum of u_i u_i^T), U^T not norm-preserving (counterexample), MATLAB demo, eigenpair (v != 0), eigenvectors non-unique, characteristic polynomial, practical computation (eig, QR-based, ~n^3; not via char. poly), complex eigenvalues of rotation, defective shear, diagonalizable <=> eigenvector basis, A = V D V^-1, geometric meaning, A = sum lambda_i v_i w_i^T, A^k and p(A) eigenvalues, symmetric matrix, spectral theorem A = U D U^T (proof omitted; orthogonality of eigenvectors for distinct eigenvalues proved), quadratic form, lambda_min||x||^2 <= x^T A x <= lambda_max||x||^2 (proved, equality at extreme eigenvectors), conjugate transpose / unitary / Hermitian (remark), SPD/SPSD by eigenvalues and by quadratic form (proved), A A^T and A^T A SPSD, eigenspace (alpha v + beta w), diagonal matrix with repeated entries, algebraic vs geometric multiplicity, eigenvalues of A+B / AB not determined (counterexamples), ordering eigenvalues via permutation, non-symmetric eigenvectors may be nearly parallel, equality in quadratic-form bounds iff extreme eigenvector (converse proved), SPD subset of SPSD, indefinite, definiteness examples (diag, [1 2;2 0] indefinite), hierarchy of structured matrices / exploit structure
Open: no proof of the spectral theorem; matrix norms (syllabus) not yet covered; eigenvalue algorithms announced only as "QR-based"; ill-conditioned eigenvector matrix V announced as "a problem later"

## The Singular Value Decomposition — `book/chapters/3-the-singular-value-decomposition.typ`
Part: Numerical Linear Algebra · Lectures: algebra-4 · Status: draft
Sections: Definition and Shapes; Existence of the SVD; The Thin SVD; Rank and the Four Fundamental Subspaces; The SVD of Related Matrices (Rank-one matrices; The inverse and the pseudo-inverse; Powers of a matrix)
Labels: sec:svd-definition, sec:svd-existence, sec:svd-thin, sec:svd-subspaces, sec:svd-related, def:svd, def:thin-svd, def:pseudo-inverse, thm:svd-existence, thm:svd-subspaces, prop:svd-gram, prop:svd-inverse, eq:svd-expansion, eq:svd-compact, ex:svd-shapes, ex:svd-2x2, ex:svd-rank-one, ex:svd-square-counterexample
Concepts: matrix decomposition motivation, rectangular diagonal matrix, SVD A = U Sigma V^T (U m×m, V n×n orthogonal, sorted sigma_i >= 0, p = min(m,n)), singular values, left/right singular vectors, shapes square/tall/wide, A = sum sigma_i u_i v_i^T, A^T A = V Sigma^T Sigma V^T, singular values = sqrt of eigenvalues of A^T A (unique; singular vectors not), singular values != eigenvalues (warning), existence proof square invertible (V = Q, Sigma = D^1/2, U = A Q D^-1/2, U^T U = I) and general case (u_j = A v_j/sigma_j, completion), worked 2×2 SVD [3 0; 4 5], thin/economy SVD U_0 Sigma_0 V^T, rank-r thin SVD U_r Sigma_r V_r^T, costs full O(m^2 n) vs thin O(m n^2), storage m^2 vs mn (10^6×100 illustration), image/kernel definitions, rank = number of nonzero singular values, Im(A), ker(A), Im(A^T), ker(A^T) from singular vectors (proved), A^T = V Sigma^T U^T, rank(A^T) = rank(A), orthogonality of subspace pairs, thin SVD of x y^T, SVD of A^-1 (reversed order), singular values of inverse, pseudo-inverse A^dagger = V Sigma^dagger U^T, singular values of A^2 not squares (counterexample)
Open: SVD of a symmetric matrix from its spectral decomposition (singular values = |eigenvalues|) to be added in sec:svd-related; no SVD algorithms (only costs, no constants); pseudo-inverse to be used for least squares; Gram–Schmidt / completion to orthonormal basis only cited; FIGURE SUGGESTION: block shapes of the SVD

