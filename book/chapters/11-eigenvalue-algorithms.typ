#import "../lib.typ": *

#let chapter-abstract = [
  Eigenvalues cannot be computed like solutions of linear systems. Since
  polynomial equations of degree five or more have no general solution
  formula, no finite algorithm gives the exact eigenvalues of a general
  matrix: every eigenvalue method is iterative and returns
  approximations, which in practice are accurate to machine precision.
  This chapter starts the study of such methods. We show that similar
  matrices have the same eigenvalues and that a triangular matrix shows
  its eigenvalues on the diagonal. This leads to the Schur
  decomposition, which brings every matrix to triangular form by a
  unitary similarity and, for symmetric matrices, gives a proof of the
  spectral theorem. We then present the QR algorithm, which computes a
  Schur decomposition iteratively by repeated QR factorizations, prove
  that all its iterates have the eigenvalues of the original matrix,
  and follow it on a small example.
]

#chapter(
  title: "Eigenvalue Algorithms",
  abstract: chapter-abstract,
  toc: true,
)[
  == Why Eigenvalues Must Be Approximated <sec:eig-approximation>

  The eigenvalues of $A in RR^(n times n)$ are the roots of its
  characteristic polynomial $det(A - lambda I)$
  (@eq:characteristic-polynomial). This is how small examples are solved by
  hand, but it is not how eigenvalues are computed in practice, and the
  reason goes deeper than efficiency.

  For linear systems the situation is simple. In exact arithmetic,
  Gaussian elimination gives the exact solution of $A x = b$ after a
  finite number of operations, about $2/3 n^3$ flops
  (@prop:lu-cost). Only rounding errors in floating point arithmetic
  keep the computed solution from being exact. For eigenvalues, even
  this is impossible. There are solution formulas for polynomial
  equations of degree $1$, $2$, $3$ and $4$, but the Abel--Ruffini
  theorem of algebra states that for degree $5$ and higher there is no
  general formula that expresses the roots through the coefficients
  with the operations $+$, $-$, $times$, $\/$ and $k$-th roots.
  Moreover, every polynomial $t^n + c_(n-1) t^(n-1) + dots.c + c_0$ is
  the characteristic polynomial (up to the sign $(-1)^n$) of some
  matrix, for instance of its _companion matrix_. If a finite
  algorithm could compute the eigenvalues of every matrix exactly, it
  would also solve every polynomial equation exactly, which is
  impossible.

  So every eigenvalue algorithm is iterative: it produces a sequence of
  approximations that converges to the eigenvalues, and it stops when
  they are accurate enough. This is true even in exact arithmetic, and
  it is a real difference from the direct methods for linear systems.
  In practice it does no harm: once the eigenvalues are computed with a
  relative accuracy close to the machine precision $u$, they are as
  accurate as the data in floating point allow. The relation between
  matrices and polynomials is in fact used in the other direction:
  the Octave function `roots` computes the roots of a polynomial as the
  eigenvalues of its companion matrix.

  == The Schur Decomposition <sec:eig-schur>

  The idea of the standard methods is to transform $A$, step by step,
  into a matrix with the same eigenvalues whose eigenvalues can be read
  off. Two simple facts make this possible.

  #proposition(title: "Similar matrices have the same eigenvalues")[
    Let $A in RR^(n times n)$ and let $S in RR^(n times n)$ be
    invertible. Then $B = S^(-1) A S$ has the same eigenvalues as $A$.
    If $B v = lambda v$ with $v != 0$, then $S v$ is an eigenvector of
    $A$ for $lambda$.
  ] <prop:eig-similarity>

  #proof[
    If $B v = lambda v$, then $S^(-1) A S v = lambda v$, and multiplying
    by $S$ on the left gives $A (S v) = lambda (S v)$. Since $S$ is
    invertible and $v != 0$, also $S v != 0$, so $lambda$ is an
    eigenvalue of $A$ with eigenvector $S v$. The same argument with
    $A = S B S^(-1)$ shows that every eigenvalue of $A$ is an
    eigenvalue of $B$.
  ]

  Two matrices related as $A$ and $B$ are called _similar_, and the
  map $A |-> S^(-1) A S$ is a _similarity transformation_. When $S = Q$
  is orthogonal, $Q^(-1) = Q^T$ and the transformation
  $A |-> Q^T A Q$ is an _orthogonal similarity_. Orthogonal
  similarities are preferred in computations because they do not
  amplify errors: $norm(Q^T E Q)_2 = norm(E)_2$ for every matrix $E$
  (@cor:spectral-unitary-invariance).

  #proposition(title: "Eigenvalues of a triangular matrix")[
    The eigenvalues of an upper (or lower) triangular matrix
    $T in RR^(n times n)$ are its diagonal entries
    $t_(1 1), dots, t_(n n)$.
  ] <prop:eig-triangular>

  #proof[
    The matrix $T - lambda I$ is triangular with diagonal entries
    $t_(i i) - lambda$, and the determinant of a triangular matrix is
    the product of its diagonal entries. So
    $det(T - lambda I) = (t_(1 1) - lambda) dots.c (t_(n n) - lambda)$,
    whose roots are $t_(1 1), dots, t_(n n)$.
  ]

  So the goal is to bring $A$ to triangular form by an orthogonal
  similarity. This leads to the following decomposition.

  #definition(title: "Schur decomposition")[
    A _Schur decomposition_ of $A in RR^(n times n)$ is a factorization
    $ A = Q T Q^T $ <eq:schur>
    with $Q in RR^(n times n)$ orthogonal and $T in RR^(n times n)$
    upper triangular. For a complex matrix, $A = Q T Q^*$ with $Q$
    unitary ($Q^* Q = I$) and $T$ upper triangular, possibly complex.
  ] <def:schur>

  By @prop:eig-similarity and @prop:eig-triangular, the diagonal of $T$
  contains the eigenvalues of $A$. A real Schur decomposition cannot
  exist for every real matrix: the rotation matrix of @ex:eig-complex
  has complex eigenvalues, which cannot appear on the diagonal of a
  real $T$. If we allow complex numbers, a Schur decomposition always
  exists.

  #theorem(title: "Existence of the Schur decomposition")[
    Every $A in CC^(n times n)$ has a Schur decomposition $A = Q T Q^*$
    with $Q$ unitary and $T$ upper triangular.
  ] <thm:schur>

  #proof[
    The idea is to split off one eigenvalue at a time, by induction on
    $n$. For $n = 1$ take $Q = 1$, $T = A$. Let $n > 1$. The
    characteristic polynomial has at least one complex root $lambda$,
    so $A$ has an eigenvector, which we normalize: $A q_1 = lambda q_1$
    with $norm(q_1)_2 = 1$. Complete $q_1$ to a unitary matrix
    $Q_1 = [q_1, tilde(Q)]$ (the columns of $tilde(Q)$ are an
    orthonormal basis of the vectors orthogonal to $q_1$). The first
    column of $Q_1^* A Q_1$ is $Q_1^* A q_1 = lambda Q_1^* q_1 =
    lambda e_1$, so
    $ Q_1^* A Q_1 = mat(lambda, w^*; 0, A') $ <nonum-eq>
    for some vector $w$ and some $A' in CC^((n-1) times (n-1))$. By
    induction, $A' = Q' T' Q'^*$ with $Q'$ unitary and $T'$ upper
    triangular. Then
    $Q = Q_1 diag(1, Q')$ is unitary (a product of unitary matrices),
    and
    $ Q^* A Q = mat(1, 0; 0, Q'^*) mat(lambda, w^*; 0, A')
      mat(1, 0; 0, Q') = mat(lambda, w^* Q'; 0, T') $ <nonum-eq>
    is upper triangular.
  ]

  The proof is not an algorithm: at every step it needs an eigenvalue
  and an eigenvector, which is what we want to compute. Over the real
  numbers there is a variant that avoids complex arithmetic. We state
  it without proof; it follows from the same induction, where a pair of
  complex conjugate eigenvalues is split off together, using a real
  two-dimensional subspace that $A$ maps into itself.

  #theorem(title: "Real Schur form")[
    Every $A in RR^(n times n)$ can be written $A = Q T Q^T$ with
    $Q in RR^(n times n)$ orthogonal and $T$ real and block upper
    triangular, with diagonal blocks of size $1 times 1$ or $2 times 2$.
    The $1 times 1$ blocks are the real eigenvalues of $A$; each
    $2 times 2$ block has a pair of complex conjugate eigenvalues of
    $A$.
  ] <thm:real-schur>

  For a symmetric matrix the triangular factor is diagonal, and the
  Schur decomposition becomes the spectral decomposition. This gives a
  proof of the spectral theorem (@thm:spectral).

  #corollary(title: "Schur decomposition of a symmetric matrix")[
    Let $A in RR^(n times n)$ be symmetric. Then all eigenvalues of $A$
    are real, and $A = Q D Q^T$ with $Q$ real orthogonal and $D$ real
    diagonal.
  ] <cor:schur-symmetric>

  #proof[
    First, the eigenvalues are real. Let $A v = lambda v$ with
    $v in CC^n$, $v != 0$. Then $v^* A v = lambda v^* v$. The number
    $v^* A v$ is real, because it equals its own complex conjugate:
    $overline(v^* A v) = (v^* A v)^* = v^* A^* v = v^* A v$, since
    $A^* = A^T = A$ for a real symmetric matrix. Also $v^* v =
    norm(v)_2^2 > 0$. So $lambda = v^* A v \/ v^* v$ is real.

    Now repeat the proof of @thm:schur. Since $lambda$ is real,
    $A - lambda I$ is a real singular matrix, so it has a real nonzero
    vector in its kernel: the eigenvector $q_1$ and the completion
    $Q_1$ can be chosen real. The matrix $Q_1^T A Q_1$ is symmetric,
    so in the block form of the proof $w = 0$, and $A'$ is again real
    symmetric. By induction, the whole construction stays real, and we
    get $A = Q T Q^T$ with $Q$ real orthogonal and $T$ real upper
    triangular. Finally $T = Q^T A Q$ is symmetric, and a symmetric
    upper triangular matrix is diagonal.
  ]

  == The QR Algorithm <sec:eig-qr-algorithm>

  The standard method to compute a Schur decomposition, and so all the
  eigenvalues of a matrix, is the _QR algorithm_. The name can mislead:
  the QR algorithm is not the QR factorization of @sec:qr-definition.
  It is an iterative method that computes one QR factorization at every
  step.

  #algorithm(title: "QR algorithm (basic version)")[
    Input: $A in RR^(n times n)$.
    + Set $A_0 = A$.
    + For $k = 0, 1, 2, dots$:
      + Compute a QR factorization $A_k = Q_k R_k$ (@thm:qr-existence).
      + Set $A_(k+1) = R_k Q_k$ (multiply the factors in the reverse
        order).
      + Stop when the entries below the diagonal of $A_(k+1)$ are
        negligible; return the diagonal of $A_(k+1)$.
  ] <alg:qr-algorithm>

  At first sight it is a mystery why reversing the factors should
  reveal anything. Three questions explain it. Do $A_k$ and $A_(k+1)$
  have the same eigenvalues? How is $A_k$ related to $A$? What are the
  eigenvalues of a triangular matrix? The third question is answered by
  @prop:eig-triangular. The next proposition answers the other two.

  #proposition(title: "The QR iterates are orthogonally similar to A")[
    The matrices of @alg:qr-algorithm satisfy
    $ A_(k+1) = Q_k^T A_k Q_k quad "and" quad
      A_k = hat(Q)_k^T A hat(Q)_k, quad
      hat(Q)_k = Q_0 Q_1 dots.c Q_(k-1), $ <eq:qr-algorithm-similarity>
    where $hat(Q)_k$ is orthogonal ($hat(Q)_0 = I$). So every $A_k$ has
    the same eigenvalues as $A$, and if $A_k v = lambda v$ with
    $v != 0$, then $hat(Q)_k v$ is an eigenvector of $A$ for $lambda$.
  ] <prop:qr-algorithm-similarity>

  #proof[
    Since $Q_k$ is orthogonal, multiplying $A_k = Q_k R_k$ on the left by
    $Q_k^T$ gives $R_k = Q_k^T A_k$. Substituting in the definition of
    $A_(k+1)$ gives $A_(k+1) = R_k Q_k = Q_k^T A_k Q_k$. Applying this
    relation repeatedly,
    $ A_k = Q_(k-1)^T A_(k-1) Q_(k-1)
      = Q_(k-1)^T Q_(k-2)^T A_(k-2) Q_(k-2) Q_(k-1)
      = dots.c = (Q_0 dots.c Q_(k-1))^T A (Q_0 dots.c Q_(k-1)). $
    <nonum-eq>
    The product of orthogonal matrices is orthogonal
    (@prop:orthogonal-product), so $hat(Q)_k^(-1) = hat(Q)_k^T$ and
    the last claims follow from @prop:eig-similarity with
    $S = hat(Q)_k$.
  ]

  Equivalently, $A = hat(Q)_k A_k hat(Q)_k^T$. Under suitable
  assumptions, the matrices $A_k$ converge to an upper triangular
  matrix $T$. Then for large $k$ the factorization
  $A = hat(Q)_k A_k hat(Q)_k^T$ is almost a Schur decomposition, and by
  @prop:eig-triangular the diagonal entries of $A_k$ approximate the
  eigenvalues of $A$. Since $A_k$ is never exactly triangular after a
  finite number of steps, the algorithm stops when the entries below the
  diagonal are small enough, in agreement with
  @sec:eig-approximation.

  We state the main convergence result without proof. If $A$ has real
  eigenvalues with distinct absolute values,
  $abs(lambda_1) > abs(lambda_2) > dots.c > abs(lambda_n)$ (and a
  technical condition on the eigenvectors holds, which is true for
  almost every matrix), then $A_k$ converges to an upper triangular
  matrix with $lambda_1, dots, lambda_n$ on the diagonal, in this order.
  The entry in position $(i + 1, i)$ goes to $0$ roughly like
  $abs(lambda_(i+1) \/ lambda_i)^k$: convergence is fast when the
  absolute values of consecutive eigenvalues are well separated, and
  slow when two of them are close. If $A$ is symmetric, every $A_k$ is
  symmetric (it is orthogonally similar to $A$), so the limit is
  diagonal, as in @cor:schur-symmetric, and the columns of $hat(Q)_k$
  approximate orthonormal eigenvectors of $A$.

  #example(title: "The QR algorithm on a 2-by-2 matrix")[
    Let $A = mat(2, 1; 1, 2)$, with eigenvalues $3$ and $1$ and
    eigenvectors $(1, 1)$ and $(-1, 1)$. The QR factorization of
    $A_0 = A$ with positive diagonal in $R_0$ is
    $ Q_0 = 1 / sqrt(5) mat(2, -1; 1, 2), quad
      R_0 = 1 / sqrt(5) mat(5, 4; 0, 3), quad
      A_1 = R_0 Q_0 = 1 / 5 mat(14, 3; 3, 6)
      = mat(2.8, 0.6; 0.6, 1.2). $ <nonum-eq>
    The matrix $A_1$ is again symmetric, with trace $4$ and determinant
    $3$ like $A$, so it has the same eigenvalues. Continuing, the
    off-diagonal entry takes the values $1$, $0.6$, $0.2195$,
    $0.0740$, $0.0247$, $0.0082$ for $k = 0, dots, 5$: it is divided by
    about $3 = lambda_1 \/ lambda_2$ at every step, as the convergence
    result predicts. At the same time the diagonal entries approach
    $3$ and $1$; for instance $A_5$ has diagonal $(2.99997, 1.00003)$.
    The columns of $hat(Q)_8$ differ from the normalized eigenvectors
    $(1, 1) \/ sqrt(2)$ and $(-1, 1) \/ sqrt(2)$ by about $10^(-4)$.
  ] <ex:eig-qr-algorithm>

  #figure(diagram(plot.plot(..fig-plot-style,
    legend: "inner-east", x-tick-step: 1, y-tick-step: 0.5,
    x-label: $k$, y-label: [entries of $A_k$],
    x-min: 0, x-max: 8, y-min: 0, y-max: 3.3, {
    plot.add(((0, 2), (1, 2.8), (2, 2.97561), (3, 2.99726),
      (4, 2.999695), (5, 2.999966), (6, 2.999996), (7, 3), (8, 3)),
      mark: "o", mark-size: 0.1,
      style: (stroke: fig-colors.primary + 1pt),
      mark-style: (fill: fig-colors.primary, stroke: fig-colors.primary),
      label: $(A_k)_(1 1)$)
    plot.add(((0, 2), (1, 1.2), (2, 1.02439), (3, 1.00274),
      (4, 1.000305), (5, 1.000034), (6, 1.000004), (7, 1), (8, 1)),
      mark: "o", mark-size: 0.1,
      style: (stroke: fig-colors.secondary + 1pt),
      mark-style: (fill: fig-colors.secondary,
        stroke: fig-colors.secondary),
      label: $(A_k)_(2 2)$)
    plot.add(((0, 1), (1, 0.6), (2, 0.219512), (3, 0.073973),
      (4, 0.024688), (5, 0.00823), (6, 0.002743), (7, 0.000914),
      (8, 0.000305)),
      mark: "o", mark-size: 0.1,
      style: (stroke: fig-colors.tertiary + 1pt),
      mark-style: (fill: fig-colors.tertiary, stroke: fig-colors.tertiary),
      label: $(A_k)_(2 1)$)
  })), caption: [The QR algorithm on the matrix of
  @ex:eig-qr-algorithm. The diagonal entries of $A_k$ converge to the
  eigenvalues $3$ and $1$, and the off-diagonal entry goes to $0$,
  shrinking by a factor of about $3$ at each step. After a few steps
  $A_k$ is diagonal to plotting accuracy.]) <fig:eig-qr-algorithm>

  Each step of @alg:qr-algorithm costs a QR factorization of an
  $n times n$ matrix, about $4/3 n^3$ flops with Householder reflectors
  (@prop:householder-cost), plus the product $R_k Q_k$. With many steps
  this basic version is expensive. Practical implementations, used for
  instance by the Octave function `eig` for general matrices, add two
  refinements: a
  preliminary orthogonal reduction of $A$ to a simpler (Hessenberg)
  form, which makes each step much cheaper, and _shifts_, which make
  the convergence much faster. The basic version already contains the
  essential idea.

  #important-box[
    No finite algorithm computes the eigenvalues of a general matrix
    exactly, so eigenvalue methods are iterative. The QR algorithm
    factors $A_k = Q_k R_k$ and sets $A_(k+1) = R_k Q_k = Q_k^T A_k
    Q_k$. All iterates are orthogonally similar to $A$, so they have
    its eigenvalues; under suitable assumptions they converge to an
    upper triangular matrix (diagonal if $A$ is symmetric), a Schur
    form, whose diagonal entries are the eigenvalues of $A$.
  ]
]
