# Course syllabus (TENTATIVE)

This outline was reconstructed from the public description of the course
(numerical linear algebra and
optimization halves). It is **only a placement hint** for agents deciding
where new material goes: the lectures are the ground truth. Replace it with
the official syllabus as soon as it is available, and correct it as lectures
reveal the actual order.

## Part I — Numerical linear algebra

- Linear algebra refresher: vector and matrix norms, orthogonality, eigenvalues,
  symmetric and positive definite matrices.
- Singular value decomposition; low-rank approximation (Eckart–Young); PCA.
- Linear least squares: normal equations, QR factorization (Householder,
  Gram–Schmidt), SVD-based solution; regularization (ridge / Tikhonov).
- Floating-point arithmetic, conditioning, backward stability of algorithms.
- Iterative methods for large sparse problems: Krylov subspaces, Arnoldi,
  GMRES, Lanczos, conjugate gradient, preconditioning.
- Eigenvalue algorithms: power method and variants; applications (PageRank).

## Part II — Optimization

- Multivariate calculus refresher; convexity; optimality conditions.
- Unconstrained optimization: line search (Armijo, Wolfe), gradient method,
  convergence rates; Newton and quasi-Newton methods (BFGS, L-BFGS);
  nonlinear conjugate gradient; momentum and accelerated methods.
- Nonsmooth optimization: subgradients, subgradient methods.
- Stochastic and incremental gradient methods for learning.
- Constrained optimization: KKT conditions, Lagrangian duality, projected
  gradient, Frank–Wolfe, active-set and dual methods; SVMs as a case study.
