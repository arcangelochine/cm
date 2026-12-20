#import "../lib.typ": *

#let chapter-abstract = [
  Eigenvalues cannot be computed like solutions of linear systems: since
  polynomial equations of degree five or more have no general solution
  formula, every eigenvalue method is iterative. We show that similar
  matrices share their eigenvalues and that every matrix has a Schur
  decomposition, a unitary similarity to triangular form, which for
  symmetric matrices proves the spectral theorem. The QR algorithm
  computes this decomposition by repeated QR factorizations. In its
  practical form, a preliminary reduction to Hessenberg form makes each
  step cost $O(n^2)$ flops, and shifts with deflation make the
  convergence fast, so that all eigenvalues cost $O(n^3)$ flops. When
  only a few eigenvalues of a large matrix are needed, the Arnoldi
  algorithm gives Ritz values, the eigenvalues of a small Hessenberg
  matrix, which approximate the extreme eigenvalues first; their
  residuals, available at almost no cost, tell which approximations can
  be trusted.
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
  impossible.#extra

  So every eigenvalue algorithm is iterative: it produces a sequence of
  approximations that converges to the eigenvalues, and it stops when
  they are accurate enough. This is true even in exact arithmetic, and
  it is a real difference from the direct methods for linear systems.
  In practice it does no harm: once the eigenvalues are computed with a
  relative accuracy close to the machine precision $u$, they are as
  accurate as the data in floating point allow. The relation between
  matrices and polynomials is in fact used in the other direction:
  the Octave function `roots` computes the roots of a polynomial as the
  eigenvalues of its companion matrix.#extra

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
  (@cor:spectral-unitary-invariance).#extra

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

  #proof(extra: true)[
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
  two-dimensional subspace that $A$ maps into itself.#extra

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
  proof of the spectral theorem (@thm:spectral).#extra

  #corollary(title: "Schur decomposition of a symmetric matrix", extra: true)[
    Let $A in RR^(n times n)$ be symmetric. Then all eigenvalues of $A$
    are real, and $A = Q D Q^T$ with $Q$ real orthogonal and $D$ real
    diagonal.
  ] <cor:schur-symmetric>

  #proof(extra: true)[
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
  approximate orthonormal eigenvectors of $A$.#extra

  #example(title: "The QR algorithm on a 2-by-2 matrix", extra: true)[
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
  (@prop:householder-cost), plus the product $R_k Q_k$.#extra With many steps
  this basic version is expensive. Practical implementations, used for
  instance by the Octave function `eig` for general matrices, add two
  refinements: a
  preliminary orthogonal reduction of $A$ to a simpler (Hessenberg)
  form, which makes each step much cheaper, and _shifts_, which make
  the convergence much faster. The basic version already contains the
  essential idea; the two refinements are the subject of
  @sec:eig-practical-qr.

  #important-box[
    No finite algorithm computes the eigenvalues of a general matrix
    exactly, so eigenvalue methods are iterative. The QR algorithm
    factors $A_k = Q_k R_k$ and sets $A_(k+1) = R_k Q_k = Q_k^T A_k
    Q_k$. All iterates are orthogonally similar to $A$, so they have
    its eigenvalues; under suitable assumptions they converge to an
    upper triangular matrix (diagonal if $A$ is symmetric), a Schur
    form, whose diagonal entries are the eigenvalues of $A$.
  ]

  == The Practical QR Algorithm <sec:eig-practical-qr>

  The basic QR algorithm has two weaknesses. Each step costs $O(n^3)$
  flops, and many steps may be needed, because the entries below the
  diagonal decrease only like $abs(lambda_(i+1) \/ lambda_i)^k$.
  Practical implementations remove the first weakness with a
  _reduction to Hessenberg form_, done once before the iteration, and
  the second with _shifts_. Together, the two ideas bring the cost of
  computing all the eigenvalues of an $n times n$ matrix down to
  $O(n^3)$ flops in total, the same order as one LU factorization.

  === Reduction to Hessenberg form

  Recall that a matrix is upper Hessenberg if all its entries below the
  first subdiagonal are zero (@def:hessenberg): it is upper triangular
  plus one extra diagonal. The plan is to bring $A$, by an orthogonal
  similarity, as close to triangular form as a finite computation
  allows, and only then to start the iteration.

  One could hope to reach triangular form directly with Householder
  reflectors, as in the QR factorization. This fails, and it is
  instructive to see why. A reflector $H_1$ that creates zeros below
  $a_(11)$ acts on the left, $H_1 A$. A similarity, however, needs the
  product on the right as well, $H_1 A H_1^T = H_1 A H_1$. The right
  multiplication combines all the columns of $H_1 A$, including the
  first one, and the new zeros are lost. It has to fail: a finite
  procedure that reached triangular form would give the eigenvalues
  exactly, and @sec:eig-approximation shows that this is impossible.#extra

  The fix is to ask for one zero less. Take a reflector that acts only
  on rows $2, dots, n$ and creates zeros in rows $3, dots, n$ of the
  first column. Its multiplication on the right then acts only on
  columns $2, dots, n$, so it leaves the first column, and its zeros,
  untouched. Repeating this step on the columns $2, dots, n - 2$ gives
  the following algorithm, in the notation of @alg:householder-qr.#extra

  #algorithm(title: "Reduction to Hessenberg form", extra: true)[
    Input: $A in RR^(n times n)$. Output: $A$ overwritten by an upper
    Hessenberg matrix $H = Q^T A Q$, with $Q$ orthogonal.
    + For $k = 1, dots, n - 2$:
      + Let $x = A(k+1:n, k)$ and
        $v_k = x + sign(x_1) norm(x)_2 e_1$ (@eq:householder-sign).
      + Apply the reflector on the left: replace $A(k+1:n, k:n)$ by
        $H_(v_k) A(k+1:n, k:n)$.
      + Apply it on the right: replace $A(1:n, k+1:n)$ by
        $A(1:n, k+1:n) H_(v_k)$.
  ] <alg:hessenberg-reduction>

  After step $k$, column $k$ is zero below position $(k + 1, k)$, and
  the later steps change only rows and columns $k + 1, dots, n$, so
  these zeros survive. With $P_k = diag(I_k, H_(v_k))$ the result is
  $H = P_(n-2) dots.c P_1 A P_1 dots.c P_(n-2) = Q^T A Q$, where
  $Q = P_1 dots.c P_(n-2)$ is orthogonal, so $H$ has the eigenvalues of
  $A$ (@prop:eig-similarity). Applying a reflector to a block with $p$
  rows and $q$ columns costs about $4 p q$ flops
  (@prop:householder-cost, once per column). At step $k$ the left
  product costs about $4 (n - k)^2$ flops and the right product about
  $4 n (n - k)$, so the whole reduction costs about
  $4/3 n^3 + 2 n^3 = 10/3 n^3$ flops. If $A$ is symmetric, then $H$ is
  symmetric and upper Hessenberg, hence tridiagonal (as in
  @prop:lanczos-tridiagonal), and exploiting the symmetry the
  reduction costs about $4/3 n^3$ flops.#extra

  The QR algorithm is then applied to $H$ instead of $A$. This pays off
  because the Hessenberg form is preserved by the iteration, and a
  Hessenberg matrix is cheap to factor.

  #proposition(title: "A QR step on a Hessenberg matrix")[
    Let $A_k in RR^(n times n)$ be upper Hessenberg. A QR factorization
    $A_k = Q_k R_k$ can be computed with $n - 1$ Givens rotations, and
    $A_(k+1) = R_k Q_k$ is again upper Hessenberg. The whole step costs
    about $6 n^2$ flops instead of $O(n^3)$.#extra
  ] <prop:hessenberg-qr-step>

  #proof(extra: true)[
    The idea is to remove the subdiagonal one entry at a time. A Givens
    rotation $G_i$ acting on rows $i$ and $i + 1$ (@sec:kr-gmres) can be
    chosen to make the entry in position $(i + 1, i)$ zero. Apply
    $G_1, G_2, dots, G_(n-1)$ in this order. When $G_i$ is applied,
    both row $i$ and row $i + 1$ are zero in columns $1, dots, i - 1$:
    row $i + 1$ of a Hessenberg matrix starts at column $i$, and row $i$
    was cleaned by $G_(i-1)$. So $G_i$ creates no new nonzero entries
    and removes the entry $(i + 1, i)$. At the end
    $G_(n-1) dots.c G_1 A_k = R_k$ is upper triangular, hence
    $A_k = Q_k R_k$ with $Q_k = G_1^T G_2^T dots.c G_(n-1)^T$, which is
    orthogonal as a product of orthogonal matrices. A rotation changes
    two rows of length at most $n$, with $6$ flops per column, so the
    factorization costs about $sum_i 6 (n - i) approx 3 n^2$ flops.

    Next, $A_(k+1) = R_k G_1^T G_2^T dots.c G_(n-1)^T$, and a
    multiplication on the right by $G_i^T$ replaces columns $i$ and
    $i + 1$ by combinations of the two. We start from the upper
    triangular $R_k$ and show by induction that just before the
    multiplication by $G_i^T$, column $i$ has nonzero entries only in
    rows $1, dots, i$ and column $i + 1$ only in rows $1, dots, i + 1$.
    This holds for $i = 1$. Combining the two columns gives two columns
    with nonzero entries only in rows $1, dots, i + 1$: the only new
    entry is in position $(i + 1, i)$, on the first subdiagonal, and
    the new column $i + 1$ satisfies the hypothesis for the next step.
    So the final matrix is upper triangular plus the first subdiagonal,
    that is, upper Hessenberg. This part costs about $3 n^2$ flops
    more.
  ]

  For a symmetric tridiagonal matrix the same argument shows that the
  iterates stay tridiagonal, and one step costs only $O(n)$ flops.#extra

  === Shifts and deflation

  To speed up the convergence, consider the shifted matrix
  $A - mu I$, with a scalar $mu$ called the _shift_. Its eigenvalues
  are $lambda_i - mu$, so the QR algorithm applied to it converges with
  the ratios $abs(lambda_(i+1) - mu) \/ abs(lambda_i - mu)$ in place of
  $abs(lambda_(i+1) \/ lambda_i)$, when the eigenvalues are ordered so
  that $abs(lambda_1 - mu) >= dots.c >= abs(lambda_n - mu)$. If $mu$
  is very close to an eigenvalue, then $lambda_n - mu$ is tiny, the
  last ratio is tiny too, and the entry $(n, n - 1)$ goes to zero in a
  few steps. After each factorization we add the shift back, so that
  the eigenvalues do not change. The shift may be different at every
  step.

  #algorithm(title: "QR algorithm with shifts")[
    Input: $A in RR^(n times n)$.
    + Reduce $A$ to upper Hessenberg form $A_0 = Q^T A Q$
      (@alg:hessenberg-reduction).
    + For $k = 0, 1, 2, dots$:
      + Choose a shift $mu_k$, for instance $mu_k = (A_k)_(n n)$.
      + Compute a QR factorization $A_k - mu_k I = Q_k R_k$
        (@prop:hessenberg-qr-step).
      + Set $A_(k+1) = R_k Q_k + mu_k I$.
      + If $abs((A_(k+1))_(n, n-1))$ is negligible, accept
        $(A_(k+1))_(n n)$ as an eigenvalue and continue with the
        leading $(n - 1) times (n - 1)$ block of $A_(k+1)$.#extra
  ] <alg:qr-algorithm-shifts>

  #proposition(title: "Shifted QR steps are similarities")[
    For every choice of the shifts $mu_k$, the matrices of
    @alg:qr-algorithm-shifts satisfy $A_(k+1) = Q_k^T A_k Q_k$. So all
    of them are upper Hessenberg and have the eigenvalues of $A$.
  ] <prop:qr-shift-similarity>

  #proof(extra: true)[
    Multiplying $A_k - mu_k I = Q_k R_k$ on the left by $Q_k^T$ gives
    $R_k = Q_k^T (A_k - mu_k I)$. Hence
    $ A_(k+1) = Q_k^T (A_k - mu_k I) Q_k + mu_k I
      = Q_k^T A_k Q_k - mu_k Q_k^T Q_k + mu_k I
      = Q_k^T A_k Q_k, $ <nonum-eq>
    because $Q_k^T Q_k = I$. The eigenvalues are preserved by
    @prop:eig-similarity. The matrix $A_k - mu_k I$ is upper Hessenberg
    when $A_k$ is, so by @prop:hessenberg-qr-step the product $R_k Q_k$
    is upper Hessenberg, and adding $mu_k I$ changes only the diagonal.
  ]

  Where do good shifts come from? We do not know the eigenvalues, but
  while $A_k$ slowly becomes triangular its diagonal entries are
  approximations of them, available at no cost. The choice
  $mu_k = (A_k)_(n n)$ uses the corner entry, which is the first one
  to converge.

  The last step of the algorithm is called _deflation_. When the entry
  $(n, n - 1)$ is zero, the matrix has the block form
  $mat(B, c; 0, lambda)$ with $B$ of size $(n - 1) times (n - 1)$, and
  its eigenvalues are $lambda$ together with the eigenvalues of $B$
  (the determinant of a block triangular matrix is the product of the
  determinants of the diagonal blocks). In floating point the entry is
  never exactly zero, and it is treated as zero when it is of the order
  of $u$ times the neighboring diagonal entries. The iteration then
  continues on $B$, a smaller matrix. In the same way, if any
  subdiagonal entry becomes negligible, the problem splits into two
  smaller ones.#extra

  #example(title: "The effect of a shift", extra: true)[
    Let $A = mat(2, 1, 0; 1, 3, 1; 0, 1, 4)$, which is symmetric and
    already tridiagonal, with eigenvalues $3 - sqrt(3) approx 1.268$,
    $3$ and $3 + sqrt(3) approx 4.732$. Without shifts, the entry
    $abs((A_k)_(3 2))$ takes the values $1.3$, $0.97$, $0.42$, $0.16$,
    $0.066$, $0.027$ for $k = 1, dots, 6$. It is multiplied by about
    $0.42 approx 1.268 \/ 3$ at each step, as predicted by the ratio of
    the two smallest eigenvalues, and $(A_6)_(3 3) approx 1.2684$ still
    has only three correct digits. With the shifts
    $mu_k = (A_k)_(3 3)$ the same entry takes the values $0.75$,
    $0.27$, $7.2 dot 10^(-3)$, $1.2 dot 10^(-7)$ and
    $6.3 dot 10^(-22)$. After five steps it is far below $u$, the corner
    entry equals $3 + sqrt(3)$ to machine precision, and we can deflate.
    Note that the number of correct digits roughly triples at each of
    the last steps.
  ] <ex:eig-shifts>

  The example shows the typical behavior: with good shifts the
  convergence is eventually quadratic for general matrices and cubic
  for symmetric ones (we do not prove this), against the linear
  convergence of the basic algorithm. In practice a few steps per
  eigenvalue suffice.#extra

  #warning-box[
    The simple shift $mu_k = (A_k)_(n n)$ can fail.#extra For
    $A = mat(2, 1; 1, 2)$ it gives $mu_0 = 2$, and
    $A - 2 I = mat(0, 1; 1, 0)$ is already orthogonal, with $Q_0 = A - 2 I$
    and $R_0 = I$. Then $A_1 = R_0 Q_0 + 2 I = A$: the iteration does
    not move. Robust codes use the _Wilkinson shift_, the eigenvalue of
    the trailing $2 times 2$ block of $A_k$ closest to $(A_k)_(n n)$
    (here an exact eigenvalue, $3$ or $1$).
  ]

  A real matrix may have complex eigenvalues, and real shifts cannot
  converge to them. Practical codes for real matrices therefore use
  two complex conjugate shifts $mu$ and $overline(mu)$ at a time,
  arranged so that all computations stay in real arithmetic (the
  _double-shift_ or Francis step). The iterates then converge to the
  real Schur form of @thm:real-schur, with $2 times 2$ diagonal blocks
  for the pairs of complex eigenvalues.#extra

  Let us collect the costs. The reduction to Hessenberg form costs
  $10/3 n^3$ flops once.#extra Each shifted step costs $O(n^2)$ flops on a
  matrix that shrinks with every deflation, and only a few steps are
  needed per eigenvalue, so the iteration costs $O(n^3)$ flops as well.
  Overall, all the eigenvalues of a general matrix cost about $10 n^3$
  flops, and those of a symmetric matrix about $4/3 n^3$, dominated by
  the reduction to tridiagonal form; computing the eigenvectors too
  costs a few times more, still $O(n^3)$.#extra

  #important-box[
    The practical QR algorithm first reduces $A$ to upper Hessenberg
    form (tridiagonal if $A$ is symmetric) by an orthogonal similarity,
    in about $10/3 n^3$ flops. Each QR step on a Hessenberg matrix costs
    $O(n^2)$ flops and keeps the Hessenberg form. Shifts
    $A_k - mu_k I = Q_k R_k$, $A_(k+1) = R_k Q_k + mu_k I$ keep the
    eigenvalues and make the convergence fast when $mu_k$ is close to an
    eigenvalue; deflation removes each converged eigenvalue. The total
    cost is $O(n^3)$.
  ]

  == Krylov Methods for a Few Eigenvalues <sec:eig-ritz>

  The QR algorithm computes all the eigenvalues of a matrix, at a cost
  of order $n^3$ even when the matrix is sparse, because the reduction
  to Hessenberg form fills it in. Often only a few eigenvalues are
  needed. For example, in the study of the differential equation
  $y'(t) = A y(t)$, the matrix $A$ is called _stable_ when it has no
  eigenvalues in the right half of the complex plane, that is, no
  eigenvalue with positive real part; then no solution grows
  exponentially. (This use of the word is unrelated to the stability
  of algorithms.) To decide whether $A$ is stable we only need its
  rightmost eigenvalues, which lie on the boundary of the spectrum.
  For such tasks there is a much cheaper tool, which we already know:
  the Arnoldi algorithm.

  Recall from @sec:kr-arnoldi that $k$ steps of the Arnoldi algorithm
  (@alg:arnoldi) applied to $A in RR^(n times n)$ and a starting vector
  $b$ produce an orthonormal basis $Q_k = [q_1, dots, q_k]$ of the
  Krylov subspace $cal(K)_k (A, b)$, a unit vector $q_(k+1)$ and a
  $k times k$ upper Hessenberg matrix $H_k$ such that
  $ A Q_k = Q_k H_k + h_(k+1, k) q_(k+1) e_k^T $ <nonum-eq>
  (@eq:arnoldi-decomposition-alt). In this section $Q_k$ and $H_k$
  denote these Arnoldi matrices, not the factors of the QR algorithm.
  For GMRES we used the basis $Q_k$; now the matrix
  $H_k = Q_k^T A Q_k$ becomes the main character. It is the compression
  of $A$ onto the Krylov subspace (@prop:arnoldi-projection), so it is
  natural to hope that its eigenvalues approximate some eigenvalues of
  $A$. Since $H_k$ is small, its eigenvalues and eigenvectors are cheap
  to compute, for instance with the QR algorithm. An eigenvalue
  problem has no right-hand side $b$, so the starting vector is chosen
  at random.

  #definition(title: "Ritz values and Ritz vectors")[
    Let $Q_k$ and $H_k$ come from $k$ steps of the Arnoldi algorithm
    applied to $A in RR^(n times n)$, and let $H_k w = theta w$ with
    $norm(w)_2 = 1$. Then $theta$ is called a _Ritz value_ of $A$ and
    $z = Q_k w$ the corresponding _Ritz vector_; $(theta, z)$ is a
    _Ritz pair_, used as an approximate eigenpair of $A$.
  ] <def:ritz>

  Since $Q_k$ has orthonormal columns, $norm(z)_2 = norm(w)_2 = 1$
  (@prop:orthonormal-columns). The vectors $w$ and $z$ determine each
  other, and some texts call $w$ the Ritz vector. A Ritz pair is not
  always a good approximation, so we need a way to check it. The
  natural test is the residual $A z - theta z$, which is zero exactly
  when $(theta, z)$ is an eigenpair. Remarkably, its norm can be read
  off the Arnoldi decomposition without forming $z$.#extra

  #proposition(title: "Residual of a Ritz pair", extra: true)[
    Let $(theta, z)$ be a Ritz pair with $z = Q_k w$ and
    $norm(w)_2 = 1$. Then
    $ A z - theta z = h_(k+1, k) (e_k^T w) q_(k+1), quad "so" quad
      norm(A z - theta z)_2 = abs(h_(k+1, k)) abs(e_k^T w), $
    <eq:ritz-residual>
    where $e_k^T w$ is the last entry of $w$. In particular, if the
    Arnoldi algorithm breaks down ($h_(k+1, k) = 0$), every Ritz pair is
    an exact eigenpair of $A$.
  ] <prop:ritz-residual>

  #proof(extra: true)[
    Multiply the Arnoldi decomposition on the right by $w$:
    $A Q_k w = Q_k H_k w + h_(k+1, k) q_(k+1) (e_k^T w)$. Here
    $Q_k w = z$ and $H_k w = theta w$, so $Q_k H_k w = theta z$, and
    the identity becomes $A z = theta z + h_(k+1, k) (e_k^T w) q_(k+1)$.
    Taking norms and using $norm(q_(k+1))_2 = 1$ gives the second
    formula.
  ]

  The residual $A z - theta z$ is a multiple of $q_(k+1)$, so it is
  orthogonal to the Krylov subspace. In this sense the Ritz pairs are
  the best that the subspace can offer: no vector of $cal(K)_k$ can
  detect the error. For a symmetric matrix the residual also bounds the
  error in the eigenvalue.#extra

  #proposition(title: "Residual bound for symmetric matrices", extra: true)[
    Let $A in RR^(n times n)$ be symmetric, $theta in RR$ and
    $z in RR^n$ with $norm(z)_2 = 1$. Then $A$ has an eigenvalue
    $lambda$ with $abs(lambda - theta) <= norm(A z - theta z)_2$.
  ] <prop:residual-bound-symmetric>

  #proof(extra: true)[
    The idea is to expand $z$ in an orthonormal basis of eigenvectors.
    By the spectral theorem (@thm:spectral) $A = U D U^T$ with $U$
    orthogonal, and $z = sum_i c_i u_i$ with $c = U^T z$, so
    $sum_i c_i^2 = norm(z)_2^2 = 1$. Then
    $A z - theta z = sum_i c_i (lambda_i - theta) u_i$, and by
    orthonormality
    $ norm(A z - theta z)_2^2 = sum_i c_i^2 (lambda_i - theta)^2
      >= min_i (lambda_i - theta)^2 sum_i c_i^2
      = min_i (lambda_i - theta)^2. $ <nonum-eq>
    Taking square roots, the eigenvalue $lambda_i$ closest to $theta$
    satisfies the claim.
  ]

  This gives the following method.

  #algorithm(title: "Arnoldi method for a few eigenvalues")[
    Input: $A in RR^(n times n)$, a number of steps $k << n$, a tolerance
    $tau$.
    + Choose a random vector $b in RR^n$.
    + Run $k$ steps of @alg:arnoldi with $A$ and $b$; keep $Q_k$, $H_k$
      and $h_(k+1, k)$.
    + Compute the eigenpairs $(theta_i, w_i)$ of $H_k$, with
      $norm(w_i)_2 = 1$, for $i = 1, dots, k$.
    + Compute the residual norms
      $rho_i = abs(h_(k+1, k)) abs(e_k^T w_i)$ (@eq:ritz-residual).
    + For the pairs with $rho_i <= tau$, form $z_i = Q_k w_i$ and return
      $(theta_i, z_i)$ as approximate eigenpairs of $A$.
  ] <alg:arnoldi-eigenvalues>

  The tolerance is chosen by the user, depending on the accuracy
  required, for instance $10^(-5)$ or $10^(-12)$ relative to
  $norm(A)$. In practice the Ritz values first approximate well the
  eigenvalues on the boundary of the spectrum, the extreme ones, and
  above all those that are well separated from the others; the Ritz
  values in the middle of the spectrum usually mean nothing yet. The
  residuals tell the two cases apart, as @fig:eig-ritz shows. The
  theory behind this behavior is weak: in general one cannot prove much
  about the quality of the Ritz values. What makes the method reliable
  is that each pair can be checked a posteriori, cheaply, by its
  residual.

  #figure(diagram(length: 0.95cm, {
    import cetz.draw: *
    let eigs = (0, 0.6) + range(40).map(i => 2 + 6 * i / 39) + (9.4, 10)
    let rows = (
      (4, 2, ((0.311, false), (3.177, false), (6.813, false),
        (9.53, false))),
      (8, 1, ((0.006, true), (0.621, false), (2.839, false),
        (4.028, false), (5.778, false), (7.358, false), (8.727, false),
        (9.99, true))),
      (12, 0, ((0.0, true), (0.6, true), (2.191, false), (2.818, false),
        (3.302, false), (4.571, false), (5.579, false), (6.486, false),
        (7.304, false), (7.829, false), (9.399, true), (10.0, true))),
    )
    for (k, y, ritz) in rows {
      line((-0.2, y), (10.2, y), stroke: fig-colors.muted + 0.4pt)
      for e in eigs {
        line((e, y - 0.15), (e, y + 0.15),
          stroke: fig-colors.muted + 0.5pt)
      }
      for (t, good) in ritz {
        if good {
          circle((t, y), radius: 0.09, fill: fig-colors.primary,
            stroke: none)
        } else {
          circle((t, y), radius: 0.09, fill: white,
            stroke: fig-colors.primary + 0.8pt)
        }
      }
      content((-0.3, y), $k = #k$, anchor: "east")
    }
    for x in (0, 2, 4, 6, 8, 10) {
      content((x, -0.3), $#x$, anchor: "north")
    }
  }), caption: [Ritz values of a symmetric $44 times 44$ matrix after
  $k = 4$, $8$ and $12$ Arnoldi steps from a random starting vector.
  The gray ticks are the eigenvalues: $0$, $0.6$, forty equally spaced
  values in $[2, 8]$, $9.4$ and $10$. Filled dots are Ritz pairs with
  residual norm below $0.2$, hollow dots have larger residuals. The
  extreme, well-separated eigenvalues are found first; at $k = 12$ the
  four outer ones are approximated with residuals between $0.003$ and
  $0.05$, while the Ritz values inside $[2, 8]$ are still
  meaningless.]) <fig:eig-ritz>

  #example(title: "Ritz values by hand", extra: true)[
    Continue @ex:kr-arnoldi, with $A = diag(1, 2, 3)$ and
    $b = (1, 1, 1)^T$ (not random, to keep the numbers simple). After
    $k = 2$ steps,
    $ H_2 = mat(2, sqrt(2 \/ 3); sqrt(2 \/ 3), 2), quad
      h_(3 2) = 1 / sqrt(3). $ <nonum-eq>
    The eigenvalues of $H_2$ are the Ritz values
    $theta = 2 plus.minus sqrt(2 \/ 3)$, that is $2.816$ and $1.184$,
    with eigenvectors $w = (1, plus.minus 1)^T \/ sqrt(2)$. By
    @eq:ritz-residual both residuals have norm
    $(1 \/ sqrt(3)) (1 \/ sqrt(2)) = 1 \/ sqrt(6) approx 0.408$, and by
    @prop:residual-bound-symmetric each Ritz value is within $0.408$ of
    an eigenvalue: indeed $abs(3 - 2.816) = 0.184$ and
    $abs(1 - 1.184) = 0.184$. The Ritz values move toward the extreme
    eigenvalues $1$ and $3$, not toward the middle one. The Ritz vector
    for $theta = 2.816$ is
    $z = (q_1 + q_2) \/ sqrt(2) approx (-0.092, 0.408, 0.908)^T$, already
    close to the eigenvector $e_3$. At $k = 3$ the algorithm breaks
    down, and by @prop:ritz-residual the three Ritz values are exactly
    $1$, $2$ and $3$.
  ] <ex:eig-ritz>

  #proposition(title: "Cost of the Arnoldi method for eigenvalues")[
    @alg:arnoldi-eigenvalues costs $O(k op("nnz")(A) + n k^2)$ flops,
    the same order as $k$ steps of the Arnoldi algorithm, even if all
    $k$ Ritz vectors are formed.
  ] <prop:ritz-cost>

  #proof[
    The Arnoldi steps cost $O(k op("nnz")(A) + n k^2)$ flops: $k$
    products with $A$ and the orthogonalization (@prop:arnoldi-cost).
    All eigenpairs of the $k times k$ matrix $H_k$ cost $O(k^3)$ flops
    with the QR algorithm, which is at most $O(n k^2)$ because
    $k <= n$. Each Ritz vector $z_i = Q_k w_i$ is the product of an
    $n times k$ matrix and a vector, about $2 n k$ flops, so all $k$ of
    them cost about $2 n k^2$ flops. The residual norms cost $O(k)$.
    Adding up, the Arnoldi steps dominate.
  ]

  Always keep the sizes in mind: with $k << n$, this is far less than
  the $O(n^3)$ flops of the QR algorithm, even for a dense matrix, for
  which $op("nnz")(A) = n^2$ and the cost is $O(k n^2)$. For a
  symmetric matrix the Lanczos algorithm (@sec:kr-lanczos) replaces
  Arnoldi, $H_k$ is tridiagonal, and the method is cheaper still, with
  the loss of orthogonality discussed there as the main practical
  difficulty.#extra The Octave function `eigs`, which computes a few
  eigenvalues of a large sparse matrix, is based on refined versions
  of these methods with restarting.#extra

  #important-box[
    To approximate a few eigenvalues of a large matrix, run $k << n$
    Arnoldi (or Lanczos) steps from a random vector and compute the
    eigenpairs $(theta_i, w_i)$ of the small matrix $H_k$. The Ritz
    pairs $(theta_i, Q_k w_i)$ approximate eigenpairs of $A$, the
    extreme eigenvalues first. They are not always accurate, but the
    residual norm $abs(h_(k+1, k)) abs(e_k^T w_i)$ checks each pair
    cheaply. The cost, $O(k op("nnz")(A) + n k^2)$, is that of Arnoldi,
    far below the $O(n^3)$ of the QR algorithm.
  ]
]
