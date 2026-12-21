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
| algebra-4_transcript_raw.txt | — | plan of NLA part; SVD definition and shapes; rank-one expansion; existence (square invertible, general sketch); thin SVD, costs; rank and four fundamental subspaces; SVD of inverse, pseudo-inverse, A^2, rank-one | 3-the-singular-value-decomposition (new) | 2026-12-20 |
| algebra-5_transcript_raw.txt | — | thin vs full SVD timing; matrix norms, induced norms; spectral norm = sigma_1; Frobenius norm, cyclic trace; complex SVD; SVD of symmetric matrix; low-rank approximation, Eckart–Young; image compression; test-score example; SVD geometry; PCA | 3-the-singular-value-decomposition (extended), 4-matrix-norms-and-low-rank-approximation (new) | 2026-12-20 |
| algebra-6_transcript_raw.txt | — | QR factorization (shapes, thin, uses); Householder reflectors (orthogonality of I - alpha v v^T, inverse, O(n) application, geometry); mapping x to y of equal norm; sign choice and cancellation (Octave demo); Householder QR algorithm, cost, forming Q; non-uniqueness; 3x3 example | 5-the-qr-factorization (new) | 2026-12-20 |
| algebra-7_transcript_raw.txt | — | linear systems: solvability, kernel, invertibility, never form inverse (backslash); diagonal/triangular/orthogonal systems, forward/backward substitution (n^2); direct vs iterative; LU via Gaussian elimination, Gauss matrices, cost 2/3 n^3; zero/small pivots, permutations, PA = LU, backward error, partial pivoting, growth, complete pivoting; solving with QR and SVD; cost comparison | 6-direct-methods-for-linear-systems (new) | 2026-12-20 |
| algebra-8_transcript_raw.txt | — | LDL^T for symmetric, Cholesky for SPD, costs; sparse matrices (storage, sum, matvec), adjacency matrix; LU of tridiagonal/banded, O(n) solve; sparse triangular solve; envelope theorem; arrow matrices and reordering; elimination game; minimum degree; reverse Cuthill–McKee | 6-direct-methods-for-linear-systems (extended), 7-sparse-linear-systems (new) | 2026-12-20 |
| algebra-9_transcript_raw.txt | — | linear least squares: definition, residual, examples (unreachable target, diet, NBA salaries, polynomial fitting/Vandermonde); full column rank <=> A^T A SPD; normal equations via gradient, Cholesky algorithm and cost; QR method (thin QR, R_0 x = Q_0^T b), cost; geometric picture (orthogonal projection) | 8-linear-least-squares-problems (new) | 2026-12-20 |
| algebra-10_transcript_raw.txt | — | LS recap; normal eq. <-> QR equivalence; LS via SVD (full rank, cost); rank-deficient LS, minimum-norm solution A^dagger b; numerical rank; sensitivity to small singular values; normal eq. square singular values; Tikhonov regularization (augmented LS, singular values); recap direct methods; iterative methods intro (GMRES, MINRES, CG); Krylov subspaces, dimension, polynomial characterization | 8-linear-least-squares-problems (extended), 9-krylov-subspace-methods (new) | 2026-12-20 |
| algebra-11_transcript_raw.txt | — | Krylov plan; monomial vs normalized basis (Octave demo); Arnoldi algorithm, cost, decomposition, upper Hessenberg, breakdown; Q_k^T A Q_k = H_k; Lanczos (tridiagonal, cost, loss of orthogonality); GMRES via small Hessenberg LS, Givens, cost; MINRES; condition number; GMRES convergence bound | 9-krylov-subspace-methods (extended) | 2026-12-20 |
| algebra-12_transcript_raw.txt | — | GMRES bound unpacked (polynomial reformulation, diagonal spectral norm); few distinct eigenvalues, clusters far from / near 0; preconditioning announced; CG for SPD: energy norm, equivalence with 2-norm; quadratic f, gradient, Hessian; gradient descent, exact step, kappa bound; CG algorithm, cost; CG iterates in Krylov subspaces, A-norm optimality; CG polynomial and sqrt(kappa) bounds; termination in n steps | 9-krylov-subspace-methods (extended), 10-the-conjugate-gradient-method (new) | 2026-12-20 |
| algebra-13_transcript_raw.txt | — | CG polynomial bound (proof); sqrt(kappa) bound as worst case, spectra with same kappa; numerical examples GMRES/CG/GD; preconditioning (left, right, symmetric; Jacobi, triangular, ILU, incomplete Cholesky; Poisson); choosing a solver; eigenvalues not exactly computable; Schur decomposition; QR algorithm | 9-krylov-subspace-methods (notation), 10-the-conjugate-gradient-method (extended), 11-eigenvalue-algorithms (new) | 2026-12-20 |
| algebra-14_transcript_raw.txt | — | QR algorithm recap; Hessenberg reduction, O(n^2) steps; shifts; Arnoldi for a few eigenvalues (Ritz values/vectors, residual check, cost); trusting results (QR of 1e16*randn); IEEE double, unit roundoff, machine epsilon; absolute/relative condition number, Jacobian; intrinsic error; forward and backward stability; conditioning of linear systems (perturb b, perturb A) | 11-eigenvalue-algorithms (extended), 12-conditioning-and-stability (new) | 2026-12-20 |
| algebra-15_transcript_raw.txt | — | numerical examples of kappa for 2x2 systems; LS conditioning (angle theta); QR vs SVD vs normal equations on nearly dependent columns; kappa(A^T A) = kappa(A)^2; cost/stability table of LS methods; inner product forward/backward error analysis; matrix product error, multiplication by invertible / orthogonal matrix | 12-conditioning-and-stability (extended), 8-linear-least-squares-problems (small edits), 1-linear-algebra-essentials (remark) | 2026-12-20 |
| opt-1_transcript_raw.txt | — | course introduction: mathematical models (analytic vs data-driven); examples: linear estimation, low-rank approximation, SVM (margin, lifting, duality), clustering (k-means objective, reformulation, alternating algorithm); convex vs non-convex, easy vs hard problems, heuristics; optimality conditions before algorithms; theory vs practice | 13-mathematical-models-and-optimization-problems (new) | 2026-12-20 |
| opt-2_transcript_raw.txt | — | optimization terminology: graph, image, level sets, optimal value/solution, argmin; reformulations (max/min, constants, scaling); constraints, feasible region, g_i(x) <= 0, bounds/boxes; nonexistence (unbounded, infimum); finite precision, epsilon-optimality, absolute/relative gap; adversarial functions; 1-D linear and quadratic functions on boxes; change of variables | 13-mathematical-models-and-optimization-problems (extended), 14-linear-and-quadratic-functions (new) | 2026-12-20 |
| opt-3_transcript_raw.txt | — | cost of many variables (2^n corners); multi-objective problems (portfolio, dominance, Pareto frontier, scalarization, budgeting, ML regularization); inner product as cosine; graph/level sets/contour plots; tomography phi(alpha) = f(x + alpha d); linear functions of n variables (level sets orthogonal to b, steepest decrease along -b); separable quadratics; quadratic forms x^T Q x, symmetrization; eigenvalues, Rayleigh characterization, definiteness; tomographies/level sets for PD, PSD, indefinite, ND; ellipse half-axes 1/sqrt(lambda); min/max of homogeneous quadratics; box-constrained quadratics NP-hard | 13-mathematical-models-and-optimization-problems (extended), 14-linear-and-quadratic-functions (extended) | 2026-12-20 |
| opt-4_transcript_raw.txt | — | homogeneous quadratics recap (PSD by modelling choice; NP-hard meaning); non-homogeneous 1/2 x^T Q x + q^T x: non-singular (translation, x* = -Q^-1 q, saddle), singular (kernel/image of symmetric Q, q = q_0 + q_+); optimality condition Qx = -q; two halves of the course; iterative algorithms, minimizing sequences, monotone methods; gradient as stopping test and descent direction; exact step; gradient method, cost; 2-D demos (identity, eigenvalues 8/4, elongated, singular bounded/unbounded) | 14-linear-and-quadratic-functions (extended), 15-the-gradient-method (new) | 2026-12-20 |
| opt-5_transcript_raw.txt | — | gradient method convergence (Q PD): homogeneous error, exact one-step factor, 1 - 1/kappa bound, Kantorovich rate; experiments (2x2, random 100x100); dimension independence; output/input space; complexity of linear convergence; linear/sublinear/superlinear/quadratic rates; singular PSD: unboundedness test g^T Q g <= 0, sublinear O(1/k) bound, n = 1000 demo; lessons, lower bounds | 15-the-gradient-method (extended) | 2026-12-20 |
| opt-6_transcript_raw.txt | — | general functions of one variable: computability assumption; Lipschitz continuity (global/local), continuity; grid search on an interval (L D/(2 eps)), lower bound, no free lunch; local vs global minima, unimodality, attraction basin; derivatives, differentiability, C^1/C^2, rules, chain rule; first-order condition, stationary points, second-order test, saddle; intermediate value theorem; bisection, L-smooth, log complexity; demos | 13-mathematical-models-and-optimization-problems (unmarked def:local-minimum), 16-minimizing-functions-of-one-variable (new) | 2026-12-20 |
| opt-7_transcript_raw.txt | — | faster local 1-D methods: model idea, quadratic interpolation (secant formula), starting interval (doubling, coercive), safeguards sigma, local superlinear order 1.618, cubic interpolation; Newton's method (demos, failures, root-finding view, globalization, local quadratic convergence proof); convexity in 1-D, local = global; global optimization with convex lower models (branch and bound idea) | 16-minimizing-functions-of-one-variable (extended), 13-mathematical-models-and-optimization-problems (markers) | 2026-12-21 |
| opt-8_transcript_raw.txt | — | functions of n variables: global opt. cost (L D/eps)^n, hyperparameter grid search; dimension-independent local methods, O(n)/O(n^2)/O(n^3) per iteration; limits and continuity in R^n (path-dependent limit); directional/partial derivatives, gradient; differentiability, first-order model, C^1; non-differentiable examples; gradient geometry (tangent plane, steepest descent, orthogonal to level sets, smoothness); Jacobian, Hessian, symmetry, C^2, second-order model; automatic differentiation; first-order condition (proof), second-order necessary/sufficient; convexity in n-D (chord def, first-order and Hessian tests, convex calculus) | 17-derivatives-and-optimality-conditions-in-several-variables (new), 13 (def:convex unmarked), 15 (gradient pointer), 16 (markers, pointer) | 2026-12-21 |
| opt-9_transcript_raw.txt | — | gradient method for general f: step neither too long nor too short (1/k^2 vs 1/k); closed-form line search for low-degree polynomials; exact line search local rate (Hessian at x*); approximate line search with inner tolerance eps*||g_k|| (proof); Armijo condition, convergence with non-vanishing steps (proof); Wolfe / strong Wolfe; m1 < 1/2; existence of Armijo-Wolfe steps (idea); Armijo-Wolfe line search and its catch; backtracking; six-hump camel demo | 18-line-search-methods (new) | 2026-12-21 |
| opt-10_transcript_raw.txt | — | backtracking needs steps bounded away from 0; Lipschitz f <-> bounded gradient; L-smooth (Lipschitz gradient) <-> Hessian eigenvalues in [-L, L]; chain rule for tomography; Armijo-Wolfe steps >= (1-m2)/L; strong convexity (tau-convex: f - tau/2 ||x||^2 convex, Hessian >= tau I); linear rate with kappa = L/tau (local), m1/m2 trade-off; demos (six-hump camel, multimodal function, Rosenbrock): conditioning matters; ML avoids line searches (cost, wasted gradients, non-monotone); fixed step 1/L, decrease ||g||^2/(2L), O(1/k) rate, O(1/k^2) optimal / lower bound | 18-line-search-methods (extended), 17 (marker) | 2026-12-21 |
| opt-11_transcript_raw.txt | — | fixed step recap (why, 1/L, sublinear, lower bound 1/sqrt eps); tau-convex: fixed step 2/(L+tau), linear rate (kappa-1)/(kappa+1) in distance (MVT on gradient); demos fixed vs exact step (eigenvalues 4/8, 2/200, divergence above 2/L); better directions: angle with anti-gradient, 45-degree parody, Zoutendijk theorem; Newton direction from second-order model, unit step, root-finding view; descent if Hessian PD, cos >= tau/L, globalized Newton; local quadratic convergence n-D; unit step eventually accepted (m1 < 1/2), two phases, first-phase bound; demos camel, Rosenbrock, multimodal | 18-line-search-methods (extended), 19-newtons-method (new) | 2026-12-21 |
| opt-12_transcript_raw.txt | — | Newton caveats (n^2 memory, n^3 per iteration, non-PD Hessian); Newton = gradient method in space y = Q^(1/2) x; Hessian modification H + eps I (2-norm closest), eigenvalue clipping (Frobenius), modified Cholesky, demos; trust region (slides only); Dennis–Moré condition; quasi-Newton axioms, secant equation, Wolfe => s^T y > 0; DFP/BFGS, Sherman–Morrison–Woodbury, inverse update O(n^2); BFGS demos (Rosenbrock, camel, multimodal); L-BFGS O(kn), keep newest pairs | 19-newtons-method (extended), 20-quasi-newton-methods (new) | 2026-12-21 |
| opt-13_transcript_raw.txt | — | finite differences and why BFGS works (y_k as gradient finite difference); deflected gradient; nonlinear CG (FR, PR, HS, DY), equivalence on quadratics, restarts, n-step quadratic convergence, demos; heavy ball (fixed alpha/beta, optimal parameters, sqrt(kappa) rate, 2x2 blocks + Gelfand), parameter demos; accelerated gradient (O(1/sqrt eps), optimal); non-descent methods | 18-line-search-methods (xref), 20-quasi-newton-methods (extended), 21-nonlinear-conjugate-gradient-and-momentum-methods (new) | 2026-12-21 |
| opt-14_transcript_raw.txt | — | why no reliable gradient: ML sums, mini-batch/stochastic gradient, epochs, online, convergence in expectation (Cesàro average); ReLU, L1 regularization, zero norm, sparsity; Lasso demo (gradient/NCG/BFGS fail, BFGS ping-pong, sign at 1e-17); subgradient, subdifferential, 0 in ∂f, directional derivative = max, min-norm steepest descent, sum rule; -g decreases distance to x*; lower bounds (log, 1/sqrt eps, 1/eps, 1/eps^2); fixed step fails on |x|; summary of what breaks | 22-non-differentiable-convex-optimization (new), 18-line-search-methods (xref) | 2026-12-21 |
| opt-15_transcript_raw.txt | — | Q&A zero-norm pruning (MIP, structured pruning, L1-prune-retrain); BFGS ping-pong recap (rho huge, y^T s ~1e-23); subgradient method (first part not recorded: diminishing square-summable, Polyak); deflected subgradient; smoothing of max-bilinear functions (Danskin, Huber, mu ~ eps -> 1/eps); cutting-plane model, LP, lower/upper bounds, slow; proximal bundle method, null/serious steps, aggregated subgradient stop | 22-non-differentiable-convex-optimization (extended) | 2026-12-21 |
| opt-16_transcript_raw.txt | — | constrained optimization: indicator function (why not), epigraph form, empty feasible sets, local minimum with constraints, interior/boundary; tangent cone and necessary condition; convex sets (hull, epigraph, sublevel sets, algebra, PSD cone, operations); feasible directions; sufficiency for convex problems; counterexamples; constraints g(x) <= 0, h(x) = 0 (affine equalities), no max trick; half-spaces, hyperplanes, polyhedra, polytopes, emptiness as hard as LP; linear equality constraints: cone = ker A, grad f = A^T mu (multipliers), elimination of variables | 23-optimality-conditions-for-constrained-optimization (new), 13 (two #extra removed, xref) | 2026-12-21 |
| opt-17_transcript_raw.txt | — | active constraints; first-order feasible direction cone, T ⊆ D, ball∩hyperplane counterexample, constraint qualification (linear, Slater); Farkas' lemma; KKT conditions (gradient condition, complementary slackness), KKT theorem; not sufficient (outside of ball), sufficient for convex; Lagrangian, second order (flash); Lagrangian relaxation, lower bounds, dual function concave, supergradient = constraint values, strong duality, primal recovery, primal vs dual methods, shadow prices; LP dual; QP duals (closest point, general convex QP); conic programs (SOCP, SDP) | 23-optimality-conditions-for-constrained-optimization (extended), 24-lagrangian-duality (new), 13 (xref) | 2026-12-21 |
| opt-18_transcript_raw.txt | — | restriction to linear constraints / quadratic objective; tangent cone of a polyhedron = active rows; equality-constrained QP = KKT linear system (symmetric indefinite, unboundedness), range-space (few constraints) and null-space (many constraints) solution; primal active-set method (guess/check/repair, ratio test, negative multiplier drop, finite termination, exponential worst case); box-constrained QP (L/U/F sets, unconstrained subproblem on free variables, multipliers from gradient signs, start u/2); instance generator, experiments (conditioning irrelevant, iterations ~ optimal active set size), Cholesky updating O(n^2) | 25-active-set-methods-for-quadratic-programs (new) | 2026-12-21 |
| opt-19_transcript_raw.txt | — | first-order constrained methods; phase 0 / bootstrapping (slack QP, feasibility vs optimization); projected gradient on the first-order feasible direction cone (projection QP, d = 0 iff KKT, Zoutendijk sketch); box constraints (componentwise projection, exact step, max step, PG-BCQP experiments: conditioning and interior optimum hurt); easy projections (ball, simplex); Goldstein projection (ball, PSD cone, fixed 1/L, slower in practice); Rosen projection (equalities, closed formula, active-set, simplex method); Frank–Wolfe (LMO, min-cost flow, descent, FW gap / lower bound, slow, pairwise/away-step, trust-region stabilization) | 26-projected-gradient-and-frank-wolfe-methods (new) | 2026-12-21 |
| opt-20_transcript_raw.txt | — | dual methods for strictly convex QP (Lagrangian relaxation, gradient = constraint values, primal iterates converge infeasibly); projected gradient on the dual (orthant projection, Armijo–Wolfe reversed); Lagrangian heuristic (projection → upper bounds, gap stopping); dual BCQP (Cholesky once, experiments); primal vs dual (solvers run both); partial relaxation of linking constraints (quadratic knapsack, decomposition, parallelism); log barrier, central path, path following (self-concordance, few tens of its); perturbed KKT, gap = m gamma, primal-dual Newton step, infeasible start, 0.995 step; cost (changing dense system); IP experiments; final shootout n = 10000 | 27-dual-methods (new), 28-interior-point-methods (new) | 2026-12-21 |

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
- algebra-4: created chapter 3-the-singular-value-decomposition; added
  operator `Im` to lib.typ (kernel = built-in `ker`). Lecturer again wrote A
  as n×m (n rows); book keeps m×n. Lecturer proved existence only for square
  invertible A and sketched the general case; book gives a full general proof
  too (u_j = A v_j / sigma_j, completion to orthonormal basis). Corrections:
  A^T A is PSD (not PD) in general; outer-product sum heard "B1 B1^T + ...";
  formula for u_j garbled. Costs given only as orders (full O(m^2 n), thin O(m
  n^2), m >= n); no constants; book adds a numerical storage illustration.
  Uncertain: "it does not give you the image though" read as: thin SVD still
  gives the image. Exercise 4 (SVD of a symmetric matrix from its spectral
  decomposition) left open, to be solved next lecture: merge into
  sec:svd-related. Announced: plan of the NLA part = SVD, QR, linear systems
  (direct and iterative), least squares, eigenvalue algorithms, conditioning
  and stability (2–3 lectures); numerical examples full vs thin SVD and matrix
  norms next. Pseudo-inverse only defined; announced for least squares.
- algebra-5: created chapter 4-matrix-norms-and-low-rank-approximation (after
  ch. 3; matrix norms placed here, not in ch. 1, because the
  spectral/Frobenius formulas need the SVD). Extended ch. 3: timing demo full
  vs thin SVD in sec:svd-thin (Octave snippet is a reconstruction: the script
  was shown but not dictated), complex-SVD remark, new === "Symmetric
  matrices" in sec:svd-related (closes the open exercise of algebra-4), new
  section sec:svd-geometry. Corrections: triangle inequality for matrix norms
  heard "more or equal" (is <=); PCA covariance said "A-hat^T A-hat" but with
  data points as columns it is A-hat A-hat^T/(n-1) (book uses this).
  Eckart–Young stated without proof in the lecture; book proves the spectral
  case, omits the Frobenius one; extension to all unitarily invariant norms
  mentioned (Mirsky). Lecture's test-score numbers were garbled/changed on the
  fly: book uses its own 4x3 matrix. Uncertain: the student guess for the
  rank-1 approximation of [1 2; 3 4] read as [1.5 2; 3 4] (error 0.5,
  consistent with transcript); the data-matrix definition in PCA is missing
  from the transcript (gap), standard one used. Exercises left to the reader
  in the lecture: norm(A)_F^2 = tr(A^T A), cyclic trace (both proved in the
  book); best rank-1 approx of the score matrix. Announced: SVD will return
  for linear systems / least squares; next lecture: QR decomposition.
- algebra-6: created chapter 5-the-qr-factorization (after ch. 4; QR gets its
  own chapter, least squares will likely follow in a separate one). Added
  operator `sign` to lib.typ (sign(0) = 1 convention in text). Corrections:
  thin QR R_0 said "m by n" (is n by n); "columns much larger than rows" read
  as m >> n; board numbers garbled ("930", "34 plus 50 which is 84")
  reconstructed as v_1 = (9,3,0), v_2 = (8,4) and verified numerically.
  Lecturer showed the algorithm on a square matrix only ("other cases
  similar"); book gives the m×n version with p = min(m-1, n) steps and the
  full cost 2mn^2 - 2/3 n^3. Lemma H_(x-y) x = y proved in class by long
  expansion; book uses a shorter equivalent proof. Uniqueness only discussed
  (signs not unique); book adds the standard theorem (invertible A, positive
  diag(R)) with proof, and prop:qr-image (orthonormal basis of Im(A)). Octave
  cancellation demo is a reconstruction (shown, not dictated); numbers checked
  with numpy (naive: ~2.1e-5 residual entries; stable: ~1e-20). "four thirds
  of an FPU" read as 4/3 n^3 flops. Announced: QR for least squares, QR
  algorithm for eigenvalues, backward stability at the end of the course.
- algebra-7: created chapter 6-direct-methods-for-linear-systems (after ch. 5;
  prefix `ls` for labels). Corrections: zero-pivot example [0 1 2; 3 4 5; 6 7
  8] is singular, book uses a_33 = 9 (det -3); "PA = A U" read as PA = LU;
  "NP-complete" read as O(n^3); "nonlinear systems" read as linear systems.
  Uncertain: second right-hand side of the 4x3 example not stated (book uses
  (4,4,1,0)); small-pivot matrix read as [1e-10 1 2; 1 4 5; 6 7 8] (lecturer
  changed numbers on the fly; book's numerical claims checked with numpy:
  errors ~1e-6..1e-5 without pivoting); student question on singular matrices
  garbled ("Jacobian", "sparse problem"), book gives a short remark only.
  Backward error bound stated without constant in class; book adds c_n, no
  proof. Lecturer's growth "up to 2^n" given as 2^(n-1). Book adds: proofs of
  Gauss-matrix inverse/product, PA = LU existence sketch, invertibility
  equivalences, cost 2/3 n^3 derivation, partial-pivoting algorithm, cost
  table (SVD constant not given in class: "larger"). Octave snippet: only `A \
  b` vs `inv(A) * b` (shown in class as syntax). Announced: sparsity next
  lecture; LU for symmetric / SPD matrices (Cholesky) as exercise for next
  week; stability of algorithms later.
- algebra-8: extended 6-direct-methods-for-linear-systems with
  sec:ls-symmetric (LDL^T, Cholesky; closes the open exercise of
  algebra-7); created chapter 7-sparse-linear-systems (prefix `sp`),
  with drawing helpers in book/figures/7-sparse-linear-systems/
  patterns.typ. Lecturer derived LDL^T via E_k A E_k^T for a 4×4 matrix
  only; book gives the general proof, plus: SPD pivots positive
  (proved), converse G G^T SPD, Cholesky stability (|l_ij| <=
  sqrt(a_ii), ||L||_2^2 = ||A||_2), [0 1; 1 0] counterexample for
  indefinite matrices, banded-LU theorem with cost, sparse triangular
  solve cost 2 nnz(L) - n, proof of the envelope theorem, a_41 example
  (envelope only an upper bound), NP-hardness of minimum fill. Cholesky
  factor written L (tilde(L) = L D^1/2 when next to LDL^T). Corrections:
  bidiagonal equation heard "S_(k-1) x_(k-1) + S_k x_k" (diagonal is
  l_k); "reverse Catalina key / Kruskal-Makki / Galois key" = reverse
  Cuthill–McKee. Uncertain: first 6×6 envelope example (count 15) not
  recoverable from the transcript, book uses the later elimination-game
  graph (envelope = pattern of L = 18 entries, checked); RCM starting
  vertex said "medium degree" then minimum degree used (book: minimum
  degree). Minimum-degree example reconstructed from the reordered
  matrix dictated in class (old 5,2,6,4,3,1 -> 1..6); all fill counts
  (20, 14, 14, 18) checked with numpy. No code shown in class (only the
  names `sparse` in MATLAB and scipy.sparse); book mentions Octave
  `sparse`, `chol`, `symamd`, `symrcm` in prose only (Octave not
  installed, not run). Announced: none explicit; transcript ends cut
  off ("there also will be a couple of ... which will be").
- algebra-9: created chapter 8-linear-least-squares-problems (prefix `lsq`;
  least squares gets its own chapter after ch. 7). Lecturer wrote A as n×m (n
  rows); book keeps m×n. Corrections: diet food 2 protein said "40 g" then
  used 10 (lecturer noted the 130 g sum is impossible), book uses 10;
  back-substitution cost said "O(n m^2)" (is O(n^2)); example 1 residual said
  (0,0,1,2), book uses r = Ax - b = (0,0,-1,-2). Diet solution (0.743, 0.498),
  residual norm 33.96, min-norm solution of example 1 (8/9, 16/9, 20/9), QR
  example and fit coefficients checked with numpy. Polynomial demo
  reconstructed (shown, not dictated): true cubic 0.02 t^3 - t + 1, book uses
  25 points in [-8, 8] (interval not stated; lecture used 100 points), Octave
  `V \ y`. NBA data/coefficients not dictated: model only. Book adds: proof of
  the normal-equations theorem for every A (expansion argument), constants for
  both costs, Läuchli-type instability example (eps = 1e-8), proposition on
  orthogonal projection with Pythagoras, small 4×2 QR example. Lecture used a
  library lstsq returning solution, residual, rank and singular values
  (minimum-norm solution); book mentions Octave `pinv(A) * b`. Announced: SVD
  method for rank-deficient problems next lecture (merge into ch. 8), better
  projection picture, stability of normal equations later.
- algebra-10: extended 8-linear-least-squares-problems (normal eq. <-> QR
  paragraph in sec:lsq-qr; new sec:lsq-svd and sec:lsq-regularization;
  abstract updated; closes the rank-deficient / min-norm thread of algebra-9).
  Created chapter 9-krylov-subspace-methods (prefix `kr`, iterative methods
  for linear systems get their own chapter). Lecturer wrote A as n×m; book
  keeps m×n. Projection picture already in sec:lsq-geometry (merged, nothing
  new). Corrections: "projection = A^T b" for orthonormal columns (is A A^T b;
  coordinates A^T b); augmented matrix size heard garbled (is (m+n)×n);
  "MINRES for general, CG for asymmetric" (GMRES general, MINRES symmetric, CG
  SPD); "you cannot obtain any vector" in the polynomial characterization
  (can); "Euclidean/triloque/3D subspace" = Krylov. Lecturer's 3×3 numerical
  rank example kept (U, V 3×3 assumed); his "10,000×10,000 too large" replaced
  by n = 10^5 numbers. Book adds: theorem for every shape/rank with proof via
  y = V^T x, solution set A^dagger b + ker(A), 2x2 rank-deficient example +
  figure, numerical rank definition with Eckart–Young justification and Octave
  `rank` default tolerance, Tikhonov SVD filter formula and limit alpha -> 0,
  comparison table, prop:kr-invariant (x* in K_j when growth stops), residual
  polynomial, why the monomial basis is poor (lecturer only said "horrible
  basis, explained later"; merge his explanation when it comes). In-class
  exercise (normal eq. and singular values of [A; alpha I]) solved in the
  book. No code shown in class; Octave mentioned in prose only. Announced:
  theory of Krylov subspaces and good (orthonormal) bases, GMRES/MINRES/CG and
  their analysis via polynomials over the next lectures.
- algebra-11: extended 9-krylov-subspace-methods (plan paragraph in
  sec:kr-iterative; Octave experiment in "The monomial basis"; new
  sec:kr-arnoldi, sec:kr-lanczos, sec:kr-gmres, sec:kr-gmres-convergence;
  abstract rewritten). Octave demo code is a minimal reconstruction (typed
  live); checked with numpy: monomial k = 10 rank 9, k = 30 sigma from ~1e45
  to ~10; normalized k = 30 fine, k = 300 rank deficient; gap matrix diag(1,
  0.8*rand) gives rank 21 at k = 30 (so "all other eigenvalues in 0.8" = in
  [0, 0.8]; with all equal to 0.8 the Krylov space would have dimension 2).
  Corrections: e_1 -> e_k in the Arnoldi decomposition (fixed in class); GMRES
  bound stated with ||b|| then as relative residual (book: relative form).
  Book adds: proof of the nested Arnoldi basis, worked Arnoldi/GMRES example
  diag(1,2,3), Givens rotation definition (lecturer did not define it),
  stopping test via small-problem residual (x_k formed only at the end), full
  column rank of underline(H)_k, proof of the GMRES bound (lecturer stated it
  and announced the explanation for the next lecture: merge his unpacking into
  sec:kr-gmres-convergence, do not duplicate the proof), corollary "m distinct
  eigenvalues => exact in m steps", kappa >= 1 and distance-to-singularity
  remark. Condition number defined in ch. 9 (def:condition-number); the future
  conditioning/stability chapter must reference it, not redefine it.
  Announced: meaning of the GMRES bound (which matrices converge fast) next
  lecture; conditioning and stability as the last algebra chapter.
- algebra-12: extended 9-krylov-subspace-methods (merged the lecturer's
  unpacking of the GMRES bound into sec:kr-gmres-convergence: exact polynomial
  reformulation eq:gmres-polynomial, proof steps made explicit, no second
  proof; m-distinct-eigenvalues promoted to cor:gmres-distinct-eigenvalues;
  new === "Eigenvalue distribution and convergence" with
  fig:kr-gmres-clusters; preconditioning only named; plan paragraph points to
  ch. 10; abstract amended). Created chapter 10-the-conjugate-gradient-method
  (prefix `cg`; CG gets its own chapter, condition number referenced via
  def:condition-number, not redefined). Corrections: gradient descent written
  with x_j = x_(j-1) + alpha_j r_(j-1) and r = Ax - b (wrong sign, book: -);
  lecturer's CG used d_0 = r_0 and negative alpha_j (correct but awkward):
  book flips the directions (d_0 = -r_0, alpha_j > 0, d_j = -r_j + beta_j
  d_(j-1)), same iterates. GD bound: lecturer unsure about the A-norm;
  standard A-norm result used. Book adds: proofs of norm equivalence, energy
  identity f(x) - f(x*) = 1/2||x - x*||_A^2, exact line search, Krylov
  membership (lecturer left as exercise), Galerkin lemma, optimality modulo
  the residual-orthogonality induction (omitted), finite termination,
  polynomial CG bound; worked example diag(1,4), b = (4,4) (GD factor 0.6
  attained, CG exact in 2 steps; checked with numpy); cluster numbers 1/49,
  9/41 and iteration table checked with numpy. Uncertain: "this means no
  shortcuts" (read as no revisiting of used directions); transcript ends
  mid-sentence. No code shown. Announced for algebra-13: ideas of proofs of
  the CG results (merge, do not duplicate), numerical examples GD/CG/GMRES,
  preconditioning.
- algebra-13: extended 10-the-conjugate-gradient-method (=== "The condition
  number bound is only a worst case" in sec:cg-convergence with
  fig:cg-spectra, fig:cg-convergence; diag(1,100) paragraph after
  fig:cg-zigzag; new sec:cg-preconditioning (covers GMRES and CG, placed in
  ch. 10 since it follows both methods) and sec:cg-choosing-method (solver
  decision table, end of the linear-systems material); abstract rewritten;
  chapter title kept although it now also covers preconditioning and solver
  choice). Ch. 9: M^-1 A x = M^-1 b changed to P A x = P b with pointer
  (lecturer's P). Created chapter 11-eigenvalue-algorithms (prefix `eig`). The
  lecture's proof of the CG polynomial bound coincides with the book's (no
  duplication); the GD bound, Chebyshev bound and orthogonality induction were
  NOT given (still omitted). Corrections: P A x = P b first called "right
  preconditioning" (lecturer fixed it: left); Poisson outer diagonals "1s"
  (are -1); "Cholesky decomposition" for the Schur decomposition; "cannot
  solve degree larger than 3" (no formula from degree 5, Abel–Ruffini); LU
  exact "in order n^2 operations" (O(n^3)); "Hilbert transform methods" =
  Krylov methods. Lecturer's numerical examples (n = 200, kappa = 1000, linear
  vs log spacing) re-created in numpy with b = ones (spacing/rhs not stated):
  CG lin 77 steps to 1e-6, bound 230, two-cluster variant 19, GMRES at 80
  steps 2e-7 vs 1e-3; lecturer mixed up curves in class, final: linear better
  in both. Poisson IC example announced but not shown: book uses numpy numbers
  (m = 30, kappa 389 -> 35, CG 55 -> 28 steps with IC(0)). Book adds:
  similarity of PA and AP, SPD-ness of PAP^T, P^T P ≈ A^-1, IC breakdown
  remark, Jacobi useless for constant diagonal, Schur existence proof
  (complex), corollary = proof of the spectral theorem (ch. 2 still says
  "omitted": add a pointer when ch. 2 is next edited), QR-algorithm
  convergence statement (no proof), 2x2 example [2 1; 1 2], cost 4/3 n^3 per
  basic step, Octave `roots` via companion matrix. Uncertain: "relative
  accuracy 10^-6" read as machine precision; diag / "upper triangular part"
  read as P^-1. Announced: more on the QR algorithm (practical version),
  methods for a few eigenvalues based on Krylov methods.
- algebra-14: extended 11-eigenvalue-algorithms (new sections
  sec:eig-practical-qr: Hessenberg reduction, QR step on Hessenberg via
  Givens, shifts, deflation, Wilkinson-shift warning, double shift;
  sec:eig-ritz: Arnoldi for a few eigenvalues, Ritz pairs; abstract rewritten;
  closes the "Hessenberg/shifts/Krylov for eigenvalues" open thread). Created
  chapter 12-conditioning-and-stability (prefix `cs`; the announced
  conditioning/stability chapter; kappa(A) referenced via
  def:condition-number, not redefined). Ritz values written theta_i (lecturer:
  mu_i, clashes with shifts mu_k). Corrections: exponent base "10^(e-1023)" is
  2^(e-1023); delta ~ A^-1 E x* missing minus (fixed in class); "RQ not
  Hessenberg but reducible in O(n^2)" (RQ is Hessenberg, proved). Terminology:
  lecturer calls 2u = 2^-52 "machine precision"; book keeps u = unit roundoff
  = "machine precision" (as in earlier chapters) and names 2u machine epsilon
  (Octave `eps`). Book adds: Hessenberg algorithm and 10/3 n^3 cost, proof
  that Hessenberg form is preserved, shifted-step similarity proof, 3x3 shift
  example (numpy: unshifted ratio 0.42, shifted cubic), Ritz residual formula
  |h_(k+1,k)| |e_k^T w| (lecturer formed z_i explicitly), symmetric residual
  bound, Ritz example diag(1,2,3), figure from numpy (44x44, k = 4/8/12),
  proof of the rounding theorem, IEEE operation model fl(x op y), format
  table, 0.1+0.2 example, kappa_rel of x^2 and of subtraction, Jacobian
  proposition with proof (lecturer stated it), backward => forward stability,
  sharpness of the kappa bound via SVD, exact version of the
  matrix-perturbation bound, 2x2 ill-conditioned example with figure. Octave
  snippet of the QR experiment is a reconstruction (shown in MATLAB, not
  dictated; output 5.9 random; numpy gives 2.6..8 and ~1e-16 relative). No
  other code shown. Uncertain: none beyond the above. Announced: more on
  conditioning of linear systems, least squares conditioning, backward
  stability of the algorithms (next lecture; merge into ch. 12, do not
  redefine). Ch. 8 open thread (normal equations vs QR stability) still to be
  closed there.
- algebra-15: extended 12-conditioning-and-stability (ex:cs-bound-at-work at
  the end of sec:cs-linear-systems; new sec:cs-least-squares with
  fig:cs-lsq-angle, LS conditioning theorem, three-methods experiment,
  kappa(A^T A) = kappa(A)^2, tables tab:cs-lsq-experiment and
  tab:cs-lsq-comparison; new sec:cs-products: inner product forward and
  backward error, matrix product, multiplication by invertible and orthogonal
  matrices; abstract rewritten). Ch. 8: pointer to sec:cs-least-squares in the
  normal-equations warning box; SVD cost in tab:lsq-methods set to 2mn^2 +
  11n^3. Ch. 1: remark on fast matrix multiplication (Strassen). The lecture
  opened with news that the matrix-multiplication exponent had been settled at
  9/4: unverified, left out of the book. LS conditioning was stated without
  proof; book gives a first-order proof (b-part via the Jacobian). Book adds:
  rectangular kappa(A) = sigma_1/sigma_n, Pythagoras for theta, general-n
  inner product bounds, exact backward vector (1+eta_k), Frobenius/2-norm
  bounds of the matrix product via Cauchy-Schwarz, 2mn^2 + 11n^3 SVD cost
  (standard count, not derived; lecturer said "13 n^3" for m = n and "fine"
  for m >> n). Corrections: inner-product backward bound said "3 sqrt(3) u" (u
  vs u^2 slip; correct 3u); LS condition "10^7" once (kappa(A) ~ 1.8e9).
  Uncertain: variant perturbation heard "10 to the 4" (read 1e-4, consistent
  with 11 digits); inner-product demo output heard "2e-7" (book uses numpy:
  2.3e-10, bound 6.7e-9). All numbers re-computed with numpy (Octave not
  installed); Octave snippets are minimal reconstructions of code typed in
  class (A\b, cond, qr(A,0), svd(A,0), normal equations). Not the last NLA
  lecture: announced next: backward stability of Householder QR and of LS via
  QR (needs backward stability of triangular solves): merge into ch. 12, do
  not redefine.
- opt-1: created part "Optimization" (uncommented in main.typ) and chapter
  13-mathematical-models-and-optimization-problems (prefix `mo`). The lecture
  is the course's opening lecture (both lecturers): motivation and four
  examples, almost no formal content. Book adds (marked extra): definitions of
  optimization problem / feasible set / optimal value, local minimum, convex
  set and function; prop. local = global for convex problems (proved); SVM
  primal formulation, band width 2/||w|| (proved), worked 2-D SVM (checked
  with scipy), lifting map phi(x) = (x1, x2, x1^2 + x2^2); lemma "mean
  minimizes sum of squared distances", k-means termination (proved), 1-D and
  rectangle k-means examples, cost per iteration; NP-hardness of k-means;
  matrix completion remark; line-fit example (numbers checked with numpy).
  Uncertain: k-means slide formula not read aloud (book uses squared Euclidean
  objective); "fix the C variables" read the second time as fixing the
  assignment z. Ignored as garbled: "you've got a 1D hash", "the real numbers
  estimate the eigenvalues". Announced: dual of SVM / constrained optimization
  later; order of Part II: calculus background, unconstrained theory, methods,
  constrained theory, methods.
- opt-2: extended 13-mathematical-models-and-optimization-problems
  (sec:mo-optimization-problems rewritten around the lectured definitions:
  def:level-set, def:optimization-problem now unmarked, optimal set X*,
  argmin, === Simple reformulations, === Constraints, === When the minimum
  does not exist, === Local minima (still extra); new sec:mo-approximate
  before sec:mo-easy-hard: finite precision, def:epsilon-optimal,
  absolute/relative gap, adversarial functions; abstract rewritten). Created
  chapter 14-linear-and-quadratic-functions (prefix `lq`): 1-D linear and
  quadratic functions, boxes, change of variables; expected to grow with
  multivariate quadratics (opt-3). Corrections: shift x-bar = b/a and x* =
  -b/a said in class (correct: b/(2a), -b/(2a)); "optimal value with
  constraints >= ... with the constraints" (meant without). Shift written s,
  not x-bar (x-bar = local minimum). Book adds (marked extra): proof of the
  linear-box proposition, R^n boxes componentwise, f* = +inf for infeasible
  problems, a < 0 case of the completed square, box solution of the
  non-homogeneous quadratic (closest point to the vertex). Uncertain: "x minus
  plus 10 to the minus 16" (open interval; book says "smallest double larger
  than x_-"); student question on shrinking intervals garbled. Figures
  (fig:mo-optimal-set, fig:mo-adversarial, fig:lq-linear,
  fig:lq-quadratic-box) not yet rendered/checked. No code shown.
- opt-3: extended 13-mathematical-models-and-optimization-problems (new
  sec:mo-multi-objective between sec:mo-optimization-problems and
  sec:mo-linear-estimation: total order of R, ex:mo-portfolio, def:pareto,
  fig:mo-pareto, scalarization eq:mo-scalarization, budgeting eq:mo-budgeting,
  ML regularization parameter; abstract extended). Extended
  14-linear-and-quadratic-functions with four new sections after
  sec:lq-change-variables: sec:lq-many-variables (2^n corners, ===
  angles/inner product, === graphs/level sets/contour plots, === tomography
  def:tomography), sec:lq-linear-n, sec:lq-quadratic-forms,
  sec:lq-quadratic-shape (=== level sets: ellipses; === boxes make things
  hard); intro sentence of sec:lq-simple and closing paragraph of
  sec:lq-change-variables adapted; abstract rewritten. Notation:
  eigen-decomposition kept as the book's Q = U D U^T with u_i (lecturer: Q = H
  Lambda H^T, h_i); eigenvalues ordered lambda_1 >= ... >= lambda_n
  (lecturer's convention); definiteness symbols Q succ 0 etc. (lecturer used
  symbols, including an invented one for "indefinite" that was not readable:
  book uses only the word). "Tomography" is the lecturer's own term (book says
  so, gives "restriction to a line" as synonym). Corrections: example matrix
  heard "1, 3, 2, 2" but computed as [1 2; 2 3] (book: [1 2; 2 3], x1^2 + 4 x1
  x2 + 3 x2^2); separable contour family "a less than 0" read as a < 1; axis
  length first said 1/lambda then corrected to 1/sqrt(lambda); "eigenvector"
  said for "eigenvalue" repeatedly. Example matrices Q1 = [6 2; 2 6] (8, 4),
  Q2 = [4 4; 4 4] (8, 0), Q3 = [2 6; 6 2] (8, -4) reconstructed from the
  stated eigenpairs (u1 along (1,1), u2 along (-1,1)); only 8, 4 and the
  eigenvectors were given. Book adds (marked extra): numbers 2^10, 2^30,
  2^100; proof of the linear-function characterization (lecturer: "in the
  notes"); equal spacing of linear level sets; synonym "restriction to a
  line"; nonsymmetric [1 3; 1 3] example; name Rayleigh quotient; kernel = set
  of minima in the PSD case (student remark, "we will get to the kernel");
  ellipsoid equation in rotated coordinates; scalarization minimizer is Pareto
  optimal (proof) and non-convex frontier caveat; Tikhonov as scalarization.
  Not extra but completed: rotated coordinates z = U^T x (lecturer: "stretch
  and rotate the space so level sets become circles"). NP-hardness of
  box-constrained indefinite QP stated without proof (lecturer cites the
  notes). Uncertain: see report (symbol for indefinite; exact separable
  family). No code shown. Announced: non-homogeneous quadratics of n variables
  next (via change of variables); saddle points later; anti-gradient later;
  constraints (even boxes) postponed for a long time.
- opt-4: extended 14-linear-and-quadratic-functions (paragraph on the meaning
  of NP-hard at the end of === Boxes make things hard; new
  sec:lq-nonhomogeneous with === Non-singular matrices and === Singular
  matrices: kernel and image; prop:lq-nonsingular-quadratic,
  prop:lq-kernel-image (proof extra), thm:lq-quadratic-optimality,
  ex:lq-nonhomogeneous, ex:lq-singular-quadratic, fig:lq-singular). Created
  chapter 15-the-gradient-method (prefix `gm`): iterative algorithms,
  minimizing sequences, gradient as optimality test and descent direction,
  exact step, alg:gradient-method, cost, 2-D experiments. Notation: quadratic
  now f(x) = 1/2 x^T Q x + q^T x (lecturer's; ch. 14 homogeneous sections keep
  x^T Q x); translation shift s (lecturer: x-bar), z = x + s as in 1-D;
  gradient g(x) = Qx + q, g_k, step alpha_k, tolerance epsilon; iteration
  index k. Corrections: linear term first written "+ Q x" (dimension mismatch,
  fixed in class to q^T x). Demo data: example 2 ("eigenvalues 8 and 4, we
  have seen it") fits Q = [6 -2; -2 6], q = (10, 5) exactly (printed alpha
  0.227, f -14.2/-14.8, f* = -14.84375): NOT the [6 2; 2 6] reconstructed in
  ch. 14 from opt-3 (eigenvectors exchanged; book says so). Example 3 matrix
  not given (book: [5 -3; -3 5], 22 iterations to 1e-7; lecture ~20). Singular
  demos: data not recoverable (book: Q_2 = [4 4; 4 4] with q = (4,4) one step,
  q = (4,0) unbounded, ||g|| = 4, f = -2k). All numbers checked with numpy
  (Octave not installed). No code reproduced (demo code not dictated). Book
  adds (marked extra): f* = -1/2 q^T Q^-1 q and f* = 1/2 q^T x*, proof of
  prop:lq-kernel-image, formal limit to -inf, infimum as the limit,
  "decreasing values need not reach f*", interval of descent steps, gradient =
  partial derivatives, decrease formula, PSD/kernel remark (g^T Q g = 0
  certifies unboundedness), flop counts 2n^2 + 8n and k < n/6 vs Cholesky,
  eigenvector-gradient one-step remark, right-angle steps, constant factor
  0.043, kernel component bound ||g_k|| >= ||q_0||. Announced: convergence and
  efficiency of the gradient method (next lecture: merge into ch. 15, reuse
  thm:gd-convergence of ch. 10); saddle points; choice of epsilon; detecting
  unboundedness; box / constrained quadratics much later.
- opt-5: extended 15-the-gradient-method with three sections:
  sec:gm-convergence (prop:gm-homogeneous, thm:gm-one-step with extra proof,
  thm:gm-linear 1 - 1/kappa proved as in class, eq:gm-kantorovich-rate
  pointing to thm:gd-convergence/lem:kantorovich of ch. 10 for the proof;
  tab:gm-rates, fig:gm-linear-rates; dimension-independence box), sec:gm-rates
  (output vs input space, eq:gm-linear-complexity, def:convergence-rate,
  fig:gm-rates), sec:gm-not-pd (prop:gm-unbounded-test, thm:gm-sublinear,
  remark on exact zero eigenvalues, n = 1000 PSD demo, lessons box). Existing
  text changed: alg:gradient-method now accepts any symmetric Q and stops with
  "unbounded" when g^T w <= 0 (lectured: demo code does this); #extra removed
  from the PSD/kernel unboundedness remarks and from the constant factor 0.043
  (both now lectured). Corrections: the Rayleigh bounds were said as "less
  than 1/lambda_max" and "less than lambda_min" (they are lower bounds, >=);
  C/sqrt(k) example "1,100 iterations to 1e-3" read as 100; "1e-12 in 35
  iterations" for 0.5^k is ~40. Demo numbers recomputed with numpy (q =
  (10,5), eps = 1e-6): heard rates "0.97" (8,4 from (1,0)) = 0.098 and "0.43"
  (8,2 from (1,0)) = 0.344 (must be <= bound 0.36); eigenvalues 100,1 matrix
  reconstructed as [50.5 49.5; 49.5 50.5] (gives exactly 0.898 and 283
  iterations as in class); start at 1.0001 x*: 5 vs 11 iterations (lecture
  said 6 vs 12). 100x100 random demo (lambda_max ~50, lambda_min ~0.04, ~4000
  iterations, error 1e-13) reported qualitatively, rates heard there
  ("0.0995") inconsistent with the bound and omitted. Singular-case bound:
  lecture showed a C/(k-1)-type bound without proof; book states f(x_k) - f*
  <= lambda_max R^2/(2k) with an extra proof, plus an extra remark that
  exactly zero eigenvalues are harmless in exact arithmetic (iterates stay in
  x_0 + Im(Q), linear with lambda_max/lambda_+): the observed sublinear
  behavior comes from tiny positive / numerically zero eigenvalues. Lecturer's
  claim that with the g^T Q g check the method "works all the time" (also for
  indefinite Q) qualified with extra examples (q = (4,0) never triggers;
  saddle example diag(1,-1)). Superlinear defined as p = 1, r = 0 (standard);
  lecturer's 1 < p < 2 and r^(k^2) pictures kept in prose. Announced: faster
  gradient-like method (next lecture, other lecturer), lower-bound theorems
  (C/sqrt(k) optimal for some classes), non-quadratic functions.
- opt-6: created chapter 16-minimizing-functions-of-one-variable (prefix
  `ov`), registered in main.typ after ch. 15. Sections: general functions
  (computability assumption), Lipschitz continuity (=== continuity), global
  minimization on an interval (grid search thm, lower bound, no free lunch),
  local minima (unimodal, attraction basin), derivatives (=== computing, ===
  when they do not exist), stationary points (first-order condition,
  second-order test), bisection (IVT, alg, L-smooth, complexity). Ch. 13:
  #extra removed from def:local-minimum and its surrounding sentences (now
  lectured), pointer to sec:ov-local added. Corrections: grid spacing first
  said eps/(2L), self-corrected to 2 eps/L; Lipschitz lower lines written "+
  L(x - x_i)" (minus); "derivative = minimum of incremental ratio" (limit);
  "non-differentiable = derivative not continuous" (book: left/right
  derivatives differ or are infinite; x^2 sin(1/x) remark extra); grid
  "nonlinear convergence" (sublinear); demo interval "6e+7" (6e-7). Book adds
  (marked extra): Lipschitz examples (|x|, x^2, sqrt x), proof Lipschitz =>
  continuous, Weierstrass existence, lower-bound plausibility (V-shaped dip),
  product rule, x^3 / x^4 / -x^4 examples, mean value theorem step,
  Abel-Ruffini name, interval with f'(x_-) < 0 < f'(x_+) contains a local
  minimum (proof), proof of the bisection bound (lecturer: "proof in the
  notes"), ex:ov-poly (f' = x^2 (x+1)(x-1)(x-2): min -1, saddle 0, max 1, min
  2) and ex:ov-bisection on [1.5, 3] (numbers with python: stops at k = 22,
  bound 27; grid 5.4e7). Octave snippet `syms w; diff(f, w)` is a minimal
  reconstruction (function dictated garbled; book uses exp(w^3) - w log(1/w);
  Octave not installed, derivative checked with sympy). Lectured 10th-degree
  polynomial demo and bisection demo (minimum at 0, 26 iterations to |f'| <=
  1e-6) data not given: demo reported qualitatively. Lower bound theorem
  stated without proof, constant vague ("of the order of L D/eps"). Golden
  ratio search only named (lecture notes). Announced: ~10 min on global
  optimization next time; faster 1-D methods (12-18 iterations instead of 26);
  many variables much worse bounds; relation between |f'| <= eps and gap;
  non-differentiable functions later (ML); CG view with the other lecturer.
- opt-7: extended 16-minimizing-functions-of-one-variable with three sections:
  Faster Local Methods: Models of the Function (quadratic interpolation,
  starting interval, trusting the model too much, safeguards, fast local
  convergence), Newton's Method (root-finding view, behavior, local quadratic
  convergence with proof), Convexity and Global Optimization (=== global
  optimization with convex models). Abstract rewritten. sec:ov-local sentence
  on global optimization now points to sec:ov-convexity. Ch. 13:
  prop:mo-convex-local-global statement unmarked (lectured), its proof now
  marked extra; "#extra" removed after "found a global one" (+ pointer to
  sec:ov-convexity). Corrections: minimizer of a x^2 + b x is -b/(2a)
  (lecturer hesitated); safeguard worst-case rate is 1 - sigma (lecturer: "1
  over delta"); second phase is superlinear (once said "sublinearly"); f'' of
  a x^2 + bx + c is 2a (lecturer: "a"). Lecturer named the safeguard parameter
  both delta and sigma: book uses sigma (delta is the interval tolerance).
  Garbled name "method of full positional second formula" -> secant formula /
  method of false position. The golden-ratio theorem was stated for "this
  algorithm": book states it for the secant iteration on the two most recent
  points and adds (extra) that with a fixed endpoint false position may stay
  linear. "CBX" -> CVX (lecturer could not recall the name). Branch-and-bound
  name not said in class (marked extra). Newton demo start "-0.05" read as
  -0.5 (left end of the demo interval [-0.5, 3]). Book adds (extra):
  coercive-implies-positive-derivative remark, p^2 = p + 1 heuristic,
  ex:ov-interpolation, tab:ov-sigma, ex:ov-newton (all on the ex:ov-poly
  polynomial, numbers checked with python), |x| example, agreement with
  def:convex, construction of the convex model in fig:ov-lower-model. Newton
  local-convergence proof reconstructed in full from the slide sketch
  (constants K_1, K_2). Unused demo data: right-endpoint sequence "9.8, 9.4,
  ..." inconsistent with [-0.5, 3]. Announced: line search in many variables
  (1-D methods reused); multidimensional Newton with automatic globalization;
  convex functions/calculus and non-differentiable convex functions later.
- opt-8: created chapter 17-derivatives-and-optimality-conditions-in-
  several-variables (prefix `mv`), registered in main.typ after ch. 16.
  Sections: From One to Many Variables (=== global optimization out of reach;
  === local optimization dimension-independent), Limits and Continuity,
  Directional and Partial Derivatives, Differentiability (=== when derivatives
  do not exist), The Geometry of the Gradient, Second Derivatives (===
  Jacobian; === Hessian; === second-order model; === automatic
  differentiation), Optimality Conditions (=== first-order; === second-order),
  Convex Functions. Other chapters: ch. 13 def:convex unmarked (chord
  definition now lectured; convex-set sentence still extra); ch. 15 #extra
  removed from "gradient = vector of partial derivatives" (+ pointer to
  sec:mv-partial); ch. 16 #extra removed from "agrees with def:convex" and
  "|x| convex" (lectured), "We will study this later" -> pointer to
  sec:mv-convexity. Corrections: "Hessian eigenvalues are positive" -> real
  (symmetric); lecturer briefly stated the converse of the second-order
  necessary condition and self-corrected; "both convex and concave = linear"
  written as linear plus a constant. Reconstructions: discontinuous example
  x1^4 x2^2/(x1^4+x2^2)^2 (from "0 fourth ... to the square", limit 1/4 along
  (1/k,1/k^2); all directional derivatives 0); the continuous
  non-differentiable example's formula was never said: book uses x1^2
  x2/(x1^2+x2^2) (level set 0 = the axes, matching the lectured "non-smooth
  level set at 0"); Octave symbolic snippet f = exp(x - y^2)*sqrt(x*y) is a
  minimal reconstruction (Octave not installed, not run). Book adds (extra):
  Lipschitz in R^n sentence, 10^14 illustration, proof of prop:mv-directional,
  differentiable => continuous argument, normal vector (grad f, -1),
  chain-rule reason for orthogonality to level sets, Schwarz name,
  second-order error numbers, proof of the sufficient condition,
  ex:mv-gradient / ex:mv-first-order-model / ex:mv-stationary (f = x1^4 + x1
  x2 + x2^2, checked with sympy: saddle at 0, minima +-(-sqrt2/4, sqrt2/8), f
  = -1/64), proof of first-order convexity test, Hessian test sketch,
  monotone-gradient formula (lecturer only named "monotone"), proof that
  pointwise max preserves convexity, |x| and 1-norm as max/sum. Lecture gave
  the first-order condition proof in full (stressed), the second-order
  necessary proof as idea (written in full). Demo of an AD tool on the Ackley
  and Langermann test functions reported qualitatively, no tool named.
  Announced: Lipschitz definition in n-D (said "later"); step choice for the
  gradient method on general functions; non-differentiable functions (L1,
  ReLU) later; Jacobians for constrained optimization; affine "both convex and
  concave" later; multidimensional methods next.
- opt-9: created chapter 18-line-search-methods (prefix `ls`), registered in
  main.typ after ch. 17. Sections: The Gradient Method for General Functions
  (=== line search in closed form), The Step Size: Neither Too Long Nor Too
  Short, Exact and Approximate Line Search (=== approximate minimization along
  the line), The Armijo Condition, The Wolfe Conditions, Line Search
  Algorithms (=== a numerical experiment). Corrections: in the Armijo
  convergence proof the lecturer said "-phi'(0) > eps" (it is > eps^2); "slope
  -1, so it's increasing on the right" (decreasing); Wolfe example "-99 rather
  than -900" (-100); "stop if norm of gradient less than 0" (eps); "Armijo and
  Frank-Wolfe" -> Armijo and Wolfe. Lecturer said Armijo => "norm of the
  gradient goes to zero"; book states finite termination for every eps.
  Lecturer noted prop:ls-inexact does not give finite termination; book adds
  (extra) the eps/2 fix. Book adds (extra): O(n) cost remark, partial sums in
  ex:ls-short-steps, ex:ls-armijo-wolfe and the trap numbers (phi = -a + a^2/2
  - 0.7 exp(-16(a-2.6)^2), checked with numpy), proof of prop:ls-m1-half
  (statement lectured, "proof later"), MVT proof of thm:ls-existence (lecture
  gave the picture idea), midpoint fallback in phase 2 of alg:ls-armijo-wolfe,
  why backtracking avoids short steps, six-hump camel formula and minima
  (checked with scipy). thm:ls-exact-rate stated without proof (limsup form
  with ((kappa-1)/(kappa+1))^2 is the standard statement of "same rate as the
  quadratic with Q = Hessian"). Phase-1 rule "Armijo fails => right endpoint"
  is the lectured left-endpoint rule applied to phase 1. Demo (six-hump camel
  from (1,1), (1,0), (1,0.1), (1.3,0.4); ~2 evaluations per line search; rates
  <= ~0.7) reported qualitatively, no code reproduced. Figures
  fig:ls-step-series, fig:ls-armijo-wolfe not yet compiled nor visually
  checked (sub-agent run without compile). Announced: theory of why/how well
  Armijo-Wolfe works (step sizes bounded away from 0) next time; reason why
  backtracking is interesting later; better directions than the anti-gradient;
  choice of eps discussed later; diminishing step sizes important later.
- opt-10: extended ch. 18 with four sections after "Line Search Algorithms":
  Lipschitz Gradients: Steps Bounded Away from Zero (sec:ls-smooth), Rate of
  Convergence and Strong Convexity (sec:ls-strong-convexity), Conditioning in
  Practice (sec:ls-conditioning-practice), Fixed Step Sizes
  (sec:ls-fixed-step); chain-rule (Jacobian product) paragraph after
  eq:ls-tomography-derivative; backtracking paragraph now points to
  sec:ls-smooth; abstract rewritten. Notation change: line-search
  expansion/reduction factor renamed tau -> beta in alg:ls-armijo-wolfe and
  alg:ls-backtracking, because tau is now the strong-convexity modulus
  (lecturer uses tau for both). Ch. 17: #extra removed from the
  Lipschitz-in-R^n sentence (now lectured: Lipschitz <-> bounded gradient),
  pointer to sec:ls-smooth added. Corrections: lecturer said "if my function
  is Lipschitz" meaning the gradient (L-smooth => Hessian bounded); first said
  Armijo gives linear convergence, then retracted (only convergence); "as soon
  as the norm of the gradient is negative" (nonzero); "grows with the square
  root of epsilon" (1/sqrt(eps)); "fixed step ... faster than linear"
  (linear); "S2" (m2); the O(1/k) fixed-step bound was stated without
  convexity: book adds the convexity hypothesis (needed). Reconstructions:
  Wolfe step bound (1 - m2)/L for d = -g ("if you do the computation");
  descent bound f(x_k+1) <= f(x_k) - ||g||^2/(2L) (garbled); rate bound L||x0
  - x*||^2/(2k); chord form of strong convexity (only described in words).
  Book adds (extra): proofs of prop:ls-lipschitz-derivatives, part 2 of
  thm:ls-step-bounds (Armijo for alpha <= 2(1-m1)/L, backtracking bound),
  chord-form proof, ex:ls-strong-convexity (x^4, ln cosh, x^2 + ln cosh),
  explicit rate r = 1 - 2 m1 (1-m2)/kappa with PL inequality eq:ls-pl (proof
  of thm:ls-linear), min-gradient bound and alpha in (0, 2/L) remark, proof of
  thm:ls-fixed-sublinear, 10^3 vs 10^6 illustration, precise class of the
  lower bound, Rosenbrock formula and Hessian at x* (kappa ~ 2508), camel
  Hessian eigenvalues 7.68/16.50 (numpy; lecture: "smallest 7, largest about
  twice") and exact-LS prediction 0.13 vs observed ~0.1. Figure
  fig:ls-quadratic-upper (ln cosh at 2, L = 1; numbers checked) not compiled
  nor visually checked. Demos reported qualitatively: second test function
  heard as "Buckley" (probably Ackley, not named in the book); eigenvalues
  48/52; Rosenbrock eigenvalue ratio 1e4 after 49 iterations, 1000 iterations
  not enough, one run stopped inside a line search when the evaluation budget
  ran out (not in book). Announced: linear convergence of fixed step for
  tau-convex functions next time; methods with O(1/k^2); step sizes varying
  per iteration (one trial each); better directions (most of the following
  material); reasons ML avoids line searches (more later).
- opt-11: corrections: lecturer said step "1 minus L" for 1/L; MVT applied to
  the gradient with a single intermediate point (false for vector functions)
  -> book uses averaged Hessian integral form; "Dantzig's theorem" ->
  Zoutendijk's theorem; Zoutendijk with sum cos^2 = inf gives only liminf
  ||g_k|| = 0 (lecturer: "goes to 0"); 45-degree "rotation matrix" for every
  vector impossible for odd n -> book: any vector at 45 degrees; lecturer's
  "1/8 is 0.25 ... 0.5" misreadings and "1.667" for 1/6; Rosenbrock Hessian at
  x* quoted ~1e-1/1e3 (kappa 1e4), book keeps 0.40/1001.6 (kappa ~2508).
  Fixed-step experiment (tab:ls-fixed-steps) recomputed with q = (10,5), x0 =
  0, eps 1e-7 and Q = [101 -99; -99 101] for eigenvalues 2/200: numbers differ
  from the demo (lecture: 25 vs 12 its for 1/8; 284 its exact for 2/200; book:
  27/12, 346). Camel demo: "Newton 16" (iterations or evaluations?) not
  printed. New chapter 19 "Newton's Method" (Zoutendijk placed there as
  motivation for better directions). Second demo function heard as "Huxley"
  (earlier "Buckley"); still unnamed in book. Announced: Newton caveats next
  (non-PD Hessian, cost).
- opt-12: ch. 19 extended with four sections after Numerical Experiments
  (Hidden Costs; Newton as Gradient Method in Disguise, with fig:nm-metric,
  visually checked; Modifying the Hessian; Trust Region Methods); #extra
  removed from "quadratic in one step" and from the Cholesky cost sentence
  (now lectured); final important-box and abstract updated. New ch. 20
  "Quasi-Newton Methods" (placed after Newton; distinct syllabus item).
  Corrections: Cholesky cost heard "n cubed 6" -> book n^3/3 flops;
  Dennis–Moré "divide by the norm of the matrix" -> norm of d_k; "second
  equation" -> secant equation; "scalar product may not be 0" -> may not be
  positive; BFGS correction called "rank 1" then "rank 2" (it is rank two);
  MVT "somewhere in the middle the Hessian" -> averaged Hessian (integral
  form, as opt-11). Reconstructions: DFP/BFGS formulas (slides, not dictated;
  standard formulas, weighted Frobenius norm stated as extra); trust-region
  optimality conditions (slide flashed: (H + lambda I) d = -g, PSD; lambda >=
  0 and complementarity added); demo of Hessian modification on the
  ill-conditioned function (Rosenbrock presumably): delta always 0; BFGS code
  core reconstructed in Octave (lecture showed BFGS.m: d = -B g, AW line
  search, s, y, update) and not run (Octave not installed); BFGS multimodal
  outcome not stated ("no point for guessing"): book says only it need not
  follow Newton. Lecturer's simplified L-BFGS view B = I + sum (v w^T + w v^T)
  is exact with v = s_i, w = u_i (book shows it), two-loop recursion added as
  extra. Book adds (extra): cost numbers for n = 1e5 (40 GB, 3e14 flops),
  ex:nm-indefinite, proof of prop:nm-shift-optimal, clipping example numbers,
  angle bound delta/(2L + delta), trust-region existence / radius update /
  limiting cases, 1-D secant link, proof of prop:qn-wolfe-curvature, SMW
  proof, proof of prop:qn-bfgs-properties, ex:qn-bfgs-quadratic (Q =
  diag(1,4), numbers checked with sympy; n-step termination statement), DFP
  name, skip update with backtracking, alg:qn-lbfgs. Announced: ideas for
  LLM-scale problems beyond L-BFGS (k = 10 too much, k = 1 too extreme).
- opt-13: ch. 20 extended with subsection "Finite differences and the meaning
  of y_k" at end of sec:qn-bfgs-method (+ forward link to ch. 21 in L-BFGS
  closing paragraph). New ch. 21 "Nonlinear Conjugate Gradient and Momentum
  Methods" (after ch. 20; syllabus item "nonlinear CG; momentum and
  accelerated methods"). ch. 18: "We will meet such methods later" now points
  to sec:dg-accelerated. Corrections: gradient by finite differences "2n
  function computations" -> n + 1 (forward; 2n for central, extra); rates
  "0.996 vs 0.938" mixed gap and distance factors (kappa ~ 1000 inferred):
  book compares distance factors 0.998 vs 0.939 (100 its: 0.82 vs 1.8e-3);
  beta_opt heard 0.6649 -> 0.669; lecturer claimed heavy ball linear rate for
  all tau-convex L-smooth f via averaged Hessian: book proves it for
  quadratics, states local validity and that global convergence can fail
  (extra, Lessard et al.); accelerated gradient "does not require tau" in
  tau-convex case: book says the linear-rate variant uses constant beta that
  needs tau (extra). Reconstructions: NCG formula names from garbled audio
  ("set polyacrylamide" = Polak-Ribiere, "Heist-Steiffel"/"Typhel" =
  Hestenes-Stiefel, "fragile reefs" = Fletcher-Reeves); 4th formula unnamed in
  lecture, identified as Dai-Yuan from the structure; accelerated gradient
  beta_k = (k-1)/(k+2) and bound 2L||x0-x*||^2/(k+1)^2 are a standard choice
  (slide formula not dictated; bound checked numerically). Uncertain: which
  NCG formula gave gap 1e-4, 1e-8, 1e-11, 1e-16 on Rosenbrock (not
  attributed); heavy-ball Rosenbrock alphas heard 0.02/0.03/0.04 after 0.01
  failed (probably 0.002-0.004; book qualitative). No code reproduced.
  Figure fig:dg-heavy-ball not yet visually checked.
  Announced: a couple of lectures on methods without gradient
  (nondifferentiable f).

- opt-14: new ch. 22 "Non-Differentiable Convex Optimization" (after ch. 21;
  label prefix `nd-`), covering also the stochastic/mini-batch gradient
  material (only mentioned, no theory). ch. 18 sec:ls-fixed-step
  "we will return to this point later" now points to sec:nd-harder.
  Corrections: directional derivative stated by lecturer as the *minimum* of
  g^T d over subgradients -> maximum; accelerated gradient called "linear
  convergence with 1/sqrt(eps)" -> sublinear; nonsmooth lower bound "L/eps^2"
  -> (L R/eps)^2 (precise form extra); "100^4 ... probably billions" -> 10^8.
  "Best convex approximation of the zero norm" made precise as convex envelope
  on the box ||w||_oo <= 1 (extra). Batch size renamed b (lecturer: k, clashes
  with iteration index). Lasso demo data unknown (book gives only the form 1/2
  w^T Q w + q^T w + mu ||w||_1 and the lectured numbers: NCG gap 1e-10 with
  "gradient" norm 16; BFGS gap 6e-15 after ~200 evaluations, norm ~3).
  Uncertain: printed minimizer "1.11 ... and 0" (not used).

- opt-15: ch. 22 extended (sec:nd-subgradient-method, sec:nd-smoothing,
  sec:nd-cutting-plane, sec:nd-bundle; pruning paragraph in sec:nd-ml;
  rho/termination sentence in sec:nd-failure). The recording was stopped and
  restarted: the first part (subgradient method, step-size rules) is missing;
  only a summary was heard ("diminishing square summable, very few parameters;
  Polyak, more parameters; slow; fine for ML"), so the algorithm and rules are
  written from standard material, convergence theorem/proof and example extra.
  Corrections: rho "1 over s^T gradient" -> 1/(y^T s); abs(x) = max xz: "x
  negative -> z = 1" -> z = -1; "Dantzig-Kin's theorem" -> Danskin; smoothing
  gap constant for abs "just 1" -> 1/2 with -(mu/2)||z||^2 (transition at +-mu
  as lectured); lecturer's "smoothed not much larger than f" -> f not much
  larger than f_mu; complexity arithmetic made precise (sqrt(L_mu R^2/eps),
  L_mu ~ 1/eps -> 1/eps). Uncertain: cutting-plane worst case heard "1/eps to
  the n^2" (book: power of 1/eps with exponent growing with n); demo function
  "tf of 10" unknown (book: "a non-differentiable test problem"). mu reused
  locally (smoothing parameter; proximal weight). Bundle denoted cal(B) (B is
  the mini-batch). Figures fig:nd-smoothing, fig:nd-cutting-plane not yet
  visually checked.

- opt-16: new ch. 23 "Optimality Conditions for Constrained Optimization"
  (after ch. 22; label prefix `co-`; meant to grow with inequality
  constraints/KKT next). ch. 13: #extra removed from the convex-set definition
  and from the half-space/intersection sentence (now lectured; xref to
  sec:co-convex-sets). Corrections: lecturer swapped "equality"/"inequality"
  when describing half-space vs hyperplane, and called the line example "all
  linear inequalities" (it is linear equalities); convex hull of points
  "infinite number of points", weights "greater or equal than 1" -> finitely
  many points, weights >= 0 summing to 1; "level sets" of convex functions
  convex -> sublevel sets; "pseudoconvex or something" -> quasiconvex; PSD
  cone name uncertain in lecture ("spectrahedron", which is a slice of it):
  book says "positive semidefinite cone"; tangent cone defined with "strictly
  feasible" points -> feasible points z_i in X; "interior of the polyhedron"
  -> interior of the set. Lecturer's picture of a point satisfying the tangent
  cone condition without being a local min not reconstructible: book uses own
  example x_2 >= -x_1^2, f = x_2 (extra). Book adds (extra): proof of the
  tangent cone theorem, exact statement T = closure(F) for convex X,
  quasiconvex example sqrt|x|, PSD-cone convexity check, proofs of
  product/linear-image rules, rank test for A x = b, tangent cone = ker A
  detail, ex:co-linear-equality (x1^2 + x2^2 on x1 + x2 = 2), derivation of
  the multiplier condition by elimination (lecturer: "just algebra, believe
  me"). Figures fig:co-interior-boundary, fig:co-tangent-cone, fig:co-curved,
  fig:co-linear-equality not yet compiled nor visually checked.

- opt-17: ch. 23 extended (sec:co-active, sec:co-farkas, sec:co-kkt,
  sec:co-kkt-convex, sec:co-lagrangian; abstract rewritten); new ch. 24
  "Lagrangian Duality" (label prefix `du-`; duality judged a distinct syllabus
  item); ch. 13 SVM paragraph now xrefs sec:du-dual. KKT sign convention grad
  f + sum lambda grad g + sum mu grad h = 0 (lecturer's) adopted; book notes
  that it flips the sign of mu in eq:co-multipliers. Corrections: "feasible
  stationary point is surely a local minimum" -> it satisfies KKT (candidate
  only); outside-of-ball example "this guy's a maximum" -> maximum of f along
  the circle (neither min nor max on X); lecturer said KKT are "a proof of
  global optimality under constraint qualification" in the convex case ->
  sufficiency needs no CQ (only T ⊆ D), CQ needed for necessity; "subgradient"
  of the dual -> supergradient. Uncertain/reconstructed: second-order
  sufficient condition only "flashed" (critical cone statement extra); QP dual
  formulas were on slides, not dictated (book: standard derivation, inequality
  form A x <= b for the general QP); Slater stated for convex g, affine h.
  Book adds (extra): proofs of T ⊆ D, of prop:co-linear-cq, of the existence
  half of Farkas (projection), of strong duality (via KKT + convex Lagrangian)
  and primal recovery; ex:co-kkt, ex:du-four-points (duality gap 0.5),
  ex:du-lp, closest point mu*/x* formulas, shadow-price formula, Lorentz cone
  formula. Figures fig:co-active, fig:co-cq-failure, fig:co-farkas,
  fig:du-dual-function not compiled nor visually checked.

- opt-18: new ch. 25 "Active-Set Methods for Quadratic Programs" (label prefix
  `as-`; judged a distinct syllabus item "active-set methods"; the remaining
  algorithms announced for the last lecture, e.g. projected gradient /
  interior point, may go in a new chapter). Terminology: book uses "working
  set" W_k for the lecturer's guessed "active set" (needed since a dropped
  constraint can stay active at x_k); lecturer's code calls free variables
  "active variables" (not used). Corrections: "inequality constraints have to
  be linear" for a convex feasible set -> equality constraints (lecturer then
  said so); in the BCQP code walkthrough "add it to the active set" / "put it
  to the upper bound" for a variable with wrong gradient sign -> it is
  released (moved to F). Reconstructed: range-space formula sign, null-space
  construction with Z = [-B^-1 N; I] (lecturer's "matrix D" not recoverable).
  Book adds (extra): proof of the multiplier-drop lemma and of finite
  termination (lecture: sketch only; hypotheses Q PD, independent working-set
  rows, nondegenerate steps), alpha < 1 argument, degeneracy/cycling remark,
  most-negative-multiplier rule, ex:as-eqp (x1^2 + x2^2 on x1 + x2 = 2 by both
  approaches), ex:as-bcqp (Q = [2 1; 1 1], q = (3, 0), u = (2, 1): x = (1,0.5)
  -> (0.2,1) -> (0,1) -> release x2 -> (0,0); checked numerically), Cholesky
  append formula and rotation remark, dual-Hessian remark. Demo numbers kept
  qualitative (n = 10 and n = 100 runs; 40% asked -> 53%, 90% -> 82%). Code
  (activeSetBCQP, generator, solveBCQP checker) shown but not dictated: not
  reproduced. Uncertain: "maybe MIRAS is faster" (probably an iterative
  solver; omitted); "taboo" code parameter not discussed (omitted).
- opt-19: new ch. 26 "Projected Gradient and Frank–Wolfe Methods" (label
  prefix `pg-`; projected gradient and Frank–Wolfe are separate syllabus items
  but share the projection theme, so one chapter; the remaining "last two
  algorithms" may need another chapter). Phase 0 (bootstrapping) placed here,
  not in ch. 25 (general principle). Lecturer's "unnamed" method (projection
  of -grad on the first-order feasible direction cone) kept as the main
  projected gradient; Goldstein and Rosen as variants. Corrections: lecturer
  said Goldstein "is not monotone" -> book: not built as descent, can increase
  f with large steps, but with alpha <= 1/L it is monotone (extra); Rosen stop
  "multipliers positive" -> nonnegative; lecturer's FW model first written
  without the gradient (self-fixed). Lecturer's convergence claim for the cone
  method via Zoutendijk kept as a sketch; extra remark on zigzagging /
  epsilon-active sets. Lecturer left "d = 0 => optimal" as exercise: proof
  (both directions + descent identity g^T d = -||d||^2) written as extra.
  Extra: ex:pg-phase-zero (x <= -1, x >= 1), ex:pg-box (Q = [2 1;1 1], q =
  (-2,-0.5), u = (2,1): PG solves in 2 its; Goldstein 1/L 10 its to 1e-6; FW
  zigzag table, gap 4e-4 after 5000 its; trust region t = 0.25/0.1/0.01 ->
  2/6/50 its, t = 0.5 no help; all checked with numpy), Rosen formula and
  proof, PSD-cone projection by eigenvalue clipping, Goldstein rate constants,
  FW O(LD^2/k) rate. Demo numbers kept: PG-BCQP n = 100 cond ~1000 40% active
  ~400 its; interior + well conditioned 5 its; interior + same conditioning
  ~2x; 90% faster; PG 150 vs Goldstein > 1000 on another instance; FW
  stabilized t in 0.2..0.01 better, 0.001 worse. Uncertain: generator
  parameters "0, 1" and "0.4 and 0.99" (only results used); "largest
  eigenvalue 0.09"; FW "6e-6 optimal gap" before stabilization (not used).
  Codes (PG-BCQP with Goldstein option, FW-BCQP with trust radius) shown, not
  dictated: not reproduced.
- opt-20 (last lecture): two new chapters, ch. 27 "Dual Methods" (prefix
  `dm-`) and ch. 28 "Interior-Point Methods" (prefix `ip-`): distinct syllabus
  items, each with 5+ sections. The final "shootout" of all BCQP methods (n =
  10000) placed as the last section of ch. 28 (sec:ip-comparison,
  tab:ip-comparison). Primal/dual bounds summary opens ch. 28. Corrections:
  lecturer said the dual function of the QP is "piecewise quadratic" -> with
  all constraints relaxed it is a concave quadratic (Hessian -A Q^-1 A^T,
  singular when m > n); piecewise quadratic only for partial relaxations;
  knapsack dual called "convex univariate" -> concave; barrier f_gamma "still
  continuously differentiable" -> twice; "strictly convex barrier" -> needs A
  full column rank (bounded polyhedron) or Q PD (extra); "product of the legs"
  -> product of slacks (analytic center); lecturer's mu in the Newton picture
  -> gamma. Extra: proofs of prop:dm-primal-convergence,
  prop:ip-perturbed-kkt, prop:ip-gap; exact dual step, dual Lipschitz constant
  2/lambda_min(Q); gamma = sigma lambda^T s / m; examples ex:dm-bcqp (one dual
  step solves the ch. 26 box problem), ex:dm-knapsack (a = 1, b = (0,-1,-2),
  mu* = 0.5, x* = (0, 0.25, 0.75), f* = -1.125), ex:ip-barrier-1d,
  ex:ip-gap-1d, ex:ip-small-box (sigma = 0.1, 12 its to gap 1e-11),
  central-path figure (LP c = (-1,-1.5) on a pentagon, path computed with
  numpy); all numbers checked with numpy. Knapsack multiplier named mu (free,
  equality) instead of lecturer's lambda; BCQP multipliers lambda^u / lambda^l
  (lecturer: lambda+ / lambda-). Commercial solver named by lecturer (runs
  primal and dual simplex in parallel) kept anonymous ("best commercial
  solvers"). Uncertain: garbled bound values in the dual demo; generator
  parameters (0.4, 0.999, "0, 1"): only qualitative results used. Codes (dual
  BCQP with Lagrangian heuristic, primal-dual IP for BCQP) shown, not
  dictated: not reproduced. Figures fig:dm-orthant, fig:dm-knapsack,
  fig:ip-central-path not yet visually checked.
- Backward stability of QR (announced for a lecture algebra-16 that never
  became available): added to ch. 12 as the extra section
  sec:cs-backward-qr (triangular solves, Householder QR, linear systems and
  least squares by QR; comparison with prop:lu-backward-error). The
  numerical experiment (QR of A = QR with random triangular R, n = 50,
  five seeds) was computed with numpy. If a transcript covering this topic
  appears, merge it into that section and remove the markers.
- Octave 11.3 installed (with the forge package `symbolic`): all 14 Octave
  snippets of the book were run. Fixes: ch. 2 inner products of order
  1e-16 (not 1e-17); ch. 5 naive Householder example gives entries about
  -1e-4 (reflector removes nothing), library-dependent; ch. 12 three-methods
  example: QR/SVD errors 1e-8 to 2e-7, normal equations e.g.
  (0.63, 1.63, 7.37), any x* + t(1,1,-1). The BFGS loop (ch. 20) was tested
  with a bisection Armijo–Wolfe search; the Krylov claims of ch. 9 hold.
