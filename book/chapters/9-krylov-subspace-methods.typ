#import "../lib.typ": *

#let chapter-abstract = [
  Direct methods cost $O(n^3)$ flops for a dense matrix, and sparse
  factorizations may fill in. Iterative methods instead build a
  sequence of approximate solutions using only products of the matrix
  with vectors. This chapter studies the most important family: methods
  that search for an approximation in a Krylov subspace, spanned by the
  right-hand side and its repeated products with the matrix. We
  characterize these subspaces through polynomials, show why their
  natural basis is numerically useless, and build an orthonormal basis
  with the Arnoldi algorithm, which simplifies to the Lanczos algorithm
  for symmetric matrices. The Arnoldi decomposition turns GMRES, the
  method of minimal residual, into a small least squares problem solved
  with Givens rotations. We derive the costs of these algorithms,
  define the condition number of a matrix, and prove a bound that links
  the convergence of GMRES to polynomials that are small on the
  eigenvalues, which explains why clustered eigenvalues help.
]

#chapter(
  title: "Krylov Subspace Methods",
  abstract: chapter-abstract,
  toc: true,
)[
  == Iterative Methods for Large Linear Systems <sec:kr-iterative>

  In this chapter we return to a linear system
  $ A x = b, quad A in RR^(n times n) "invertible", quad b in RR^n, $
  <nonum-eq>
  with unique solution $x^* = A^(-1) b$. Direct methods factor $A$
  into easy matrices: the LU factorization with pivoting for any
  invertible matrix (@sec:ls-pivoting), the
  $L D L^T$ factorization for symmetric matrices, and the Cholesky
  factorization for SPD matrices (@sec:ls-symmetric). For a dense
  matrix they cost $2/3 n^3$, $1/3 n^3$ and $1/3 n^3$ flops. For a
  sparse matrix the cost is hopefully much lower, and reordering the
  rows and columns can keep the factors sparse (@sec:sp-orderings), but
  this does not always succeed: the factors may fill in.

  For very large matrices, direct methods become impossible. A dense
  matrix with $n = 10^5$ has $10^(10)$ entries, about $80$ gigabytes in
  double precision, and its LU factorization costs about
  $2/3 dot 10^(15)$ flops. Large sparse matrices, such as those that
  come from discretizing physical problems, can be stored, but their
  factors may be far denser than the matrix itself.

  _Iterative methods_, introduced in @sec:ls-direct-iterative, avoid
  factorizations. They compute a sequence of approximations
  $x_1, x_2, x_3, dots$ to $x^*$, and stop when the current one is
  accurate enough. This is the same strategy as most optimization
  algorithms: there is no formula that gives the answer at once, so
  one improves an approximation step by step. Each step uses the
  matrix only through products $A v$ with vectors $v$, which cost
  $O(n^2)$ flops for a dense matrix and only about $2 op("nnz")(A)$
  flops for a sparse one (@prop:sp-operations). The matrix does not
  even need to be stored: it suffices to have a procedure that computes
  $A v$.#extra

  The methods we study share one idea. Instead of searching for the
  solution in the whole space $RR^n$, at step $j$ they search for an
  approximation $x_j$ in a suitable subspace of small dimension $j$,
  with $j$ much smaller than $n$. Choosing the best vector of a
  $j$-dimensional subspace is a problem with only $j$ unknowns, so it
  is much cheaper than solving the original system; the price is that
  we get an approximation, because we do not explore the whole space.
  As $j$ grows the subspaces grow, and the approximations improve. The
  subspaces must be built using only $b$ and products with $A$. The
  natural choice is the Krylov subspace of @sec:kr-krylov.

  Three methods of this kind are the most important. They differ in the
  class of matrices they apply to, as @tab:kr-methods shows, and in how
  they choose $x_j$ inside the subspace.

  #figure(
    table(
      columns: 2,
      align: (left, left),
      table.header([Method], [Matrix $A$]),
      [GMRES (generalized minimal residual)], [any invertible matrix],
      [MINRES (minimal residual)], [symmetric, possibly indefinite],
      [CG (conjugate gradient)], [symmetric positive definite],
    ),
    caption: [The three Krylov subspace methods for $A x = b$ and the
      matrices they are designed for.],
  ) <tab:kr-methods>

  Every method of this kind has to answer three questions. First, how
  do we compute a good basis of the subspace, one that we can use in
  floating point arithmetic without losing accuracy? Second, how do we
  choose the approximation $x_j$ inside the subspace? Third, when is
  this approximation good, that is, how fast do the approximations
  approach $x^*$? We define the subspace in @sec:kr-krylov, answer the
  first question with the Arnoldi and Lanczos algorithms
  (@sec:kr-arnoldi and @sec:kr-lanczos), the second one with GMRES
  (@sec:kr-gmres), and start to answer the third one in
  @sec:kr-gmres-convergence. The conjugate gradient method for SPD
  matrices is best understood from the point of view of optimization,
  and has its own chapter, starting in @sec:cg-energy-norm.

  == Krylov Subspaces <sec:kr-krylov>

  Starting from $b$, the only vectors we can compute cheaply are $b$,
  $A b$, $A (A b) = A^2 b$, and so on: each new vector costs one
  product with $A$. The subspace they span is the search space of all
  the methods of this chapter.

  #definition(title: "Krylov subspace")[
    Let $A in RR^(n times n)$, $b in RR^n$ and $j >= 1$. The $j$-th
    _Krylov subspace_ generated by $A$ and $b$ is
    $ cal(K)_j (A, b) = span(b, A b, A^2 b, dots, A^(j-1) b). $
    <eq:krylov>
  ] <def:krylov>

  The subspaces are nested:
  $cal(K)_1 (A, b) subset.eq cal(K)_2 (A, b) subset.eq dots.c$,
  because the generators of $cal(K)_j$ are the first $j$ generators of
  $cal(K)_(j+1)$. Since $cal(K)_j (A, b)$ is spanned by $j$ vectors,
  its dimension is at most $j$ (and of course at most $n$). In general
  it is exactly $j$, as long as $j <= n$, but it can be smaller.

  #example(title: "Dimension of Krylov subspaces", extra: true)[
    Let $A = diag(1, 2, 3)$. For $b = (1, 1, 1)^T$,
    $ b = vec(1, 1, 1), quad A b = vec(1, 2, 3), quad
      A^2 b = vec(1, 4, 9). $ <nonum-eq>
    The matrix with these three columns has determinant
    $(2 - 1)(3 - 1)(3 - 2) = 2 != 0$, so the vectors are linearly
    independent: $cal(K)_j (A, b)$ has dimension $j$ for $j = 1, 2, 3$,
    and $cal(K)_3 (A, b) = RR^3$. For $b = e_1$ instead, $A e_1 = e_1$,
    so all the generators are multiples of $e_1$ and
    $cal(K)_j (A, e_1) = span(e_1)$ for every $j$. For
    $b = (1, 1, 0)^T$, every $A^k b = (1, 2^k, 0)^T$ has a zero third
    entry, so the dimension is $1$ for $j = 1$ and $2$ for every
    $j >= 2$.
  ] <ex:kr-dimension>

  The case $b = e_1$ is an instance of a general fact. If $b$ is an
  eigenvector of $A$, with $A b = lambda b$, then
  $A^k b = lambda^k b$ for every $k$, so
  $cal(K)_j (A, b) = span(b)$ for all $j$. This is a special
  situation: for a generic $b$ the dimension grows by one at each step
  until it reaches $n$. When the growth stops, however, this is good
  news, as the next result shows.

  #proposition(title: "When a Krylov subspace stops growing", extra: true)[
    Let $A in RR^(n times n)$ be invertible, $b != 0$, and suppose that
    $cal(K)_(j+1) (A, b) = cal(K)_j (A, b)$ for some $j$. Then
    $cal(K)_i (A, b) = cal(K)_j (A, b)$ for every $i >= j$, and the
    solution $x^* = A^(-1) b$ lies in $cal(K)_j (A, b)$. In particular,
    $x^* in cal(K)_n (A, b)$ always.
  ] <prop:kr-invariant>

  #proof(extra: true)[
    Write $cal(K)_j$ for $cal(K)_j (A, b)$. The idea is that $A$ maps
    $cal(K)_j$ into itself. The hypothesis says that $A^j b in
    cal(K)_j$. Each generator $A^k b$ of $cal(K)_j$, $k = 0, dots,
    j - 1$, is mapped by $A$ to $A^(k+1) b$, which is a generator of
    $cal(K)_j$ for $k < j - 1$ and equals $A^j b in cal(K)_j$ for
    $k = j - 1$. By linearity, $A v in cal(K)_j$ for every
    $v in cal(K)_j$. Then $A^(j+1) b = A (A^j b) in cal(K)_j$, and
    repeating the argument, every $A^i b$ lies in $cal(K)_j$, which
    proves the first claim.

    Now consider the linear map $v |-> A v$ from $cal(K)_j$ to itself.
    It is injective, because $A v = 0$ implies $v = 0$ for an
    invertible $A$. An injective linear map from a finite-dimensional
    space to itself is also surjective (it maps a basis to linearly
    independent vectors, hence to a basis). Since $b in cal(K)_j$, there
    is $y in cal(K)_j$ with $A y = b$, and $y = A^(-1) b = x^*$.

    For the last claim: the dimensions of $cal(K)_1, cal(K)_2, dots$
    start at $1$ (because $b != 0$), never decrease, and cannot exceed
    $n$. They cannot increase at all of the $n$ steps from $cal(K)_1$
    to $cal(K)_(n+1)$, so $cal(K)_(j+1) = cal(K)_j$ for some
    $j <= n$, and then $x^* in cal(K)_j subset.eq cal(K)_n$.
  ]

  So the Krylov subspaces are a sensible place to look for the
  solution: they contain it after at most $n$ steps, and they reach it
  earlier when they stop growing early. Of course, the methods are
  useful only because they find good approximations after far fewer
  than $n$ steps.#extra

  === Krylov subspaces and polynomials

  Krylov subspaces have a second description, in terms of polynomials
  of a matrix. Recall from @sec:oe-diagonalization that for a
  polynomial $p(t) = c_0 + c_1 t + dots.c + c_k t^k$ we define
  $ p(A) = c_0 I + c_1 A + c_2 A^2 + dots.c + c_k A^k, $ <nonum-eq>
  where the constant term is multiplied by the identity matrix.

  #proposition(title: "Krylov subspaces and polynomials")[
    Let $A in RR^(n times n)$, $b in RR^n$ and $j >= 1$. A vector $x$
    lies in $cal(K)_j (A, b)$ if and only if there is a polynomial $p$
    of degree at most $j - 1$ such that $x = p(A) b$.
  ] <prop:kr-polynomial>

  #proof[
    If $x in cal(K)_j (A, b)$, then $x$ is a linear combination of the
    generators: $x = c_0 b + c_1 A b + dots.c + c_(j-1) A^(j-1) b$ for
    some numbers $c_0, dots, c_(j-1)$. With
    $p(t) = c_0 + c_1 t + dots.c + c_(j-1) t^(j-1)$, a polynomial of
    degree at most $j - 1$, this reads
    $x = (c_0 I + c_1 A + dots.c + c_(j-1) A^(j-1)) b = p(A) b$.
    Conversely, if $x = p(A) b$ with $p$ of degree at most $j - 1$, the
    same computation read backwards writes $x$ as a linear combination
    of $b, A b, dots, A^(j-1) b$. In short: the coefficients of the
    combination are the coefficients of the polynomial.
  ]

  This simple correspondence is the main tool for analyzing Krylov
  methods. If the approximation at step $j$ is $x_j in cal(K)_j (A, b)$,
  then $x_j = p(A) b$ for a polynomial $p$ of degree at most $j - 1$,
  and
  $ b - A x_j = b - A p(A) b = q(A) b, quad
    q(t) = 1 - t p(t). $ <eq:kr-residual-polynomial>
  The polynomial $q$ has degree at most $j$ and satisfies $q(0) = 1$.
  So the residual of $x_j$ (with the sign convention $b - A x_j$) is
  small exactly when there is such a polynomial for which $q(A) b$ is
  small. If $A = V D V^(-1)$ is diagonalizable, then
  $q(A) = V q(D) V^(-1)$ (@prop:eig-polynomial), and $q(A) b$ is small
  when $q$ takes small values at the eigenvalues of $A$. Questions
  about the convergence of a linear algebra method thus become
  questions about polynomials.

  === The monomial basis

  When $cal(K)_j (A, b)$ has dimension $j$, the generators
  $b, A b, dots, A^(j-1) b$ are a basis. It is the natural basis, but a
  very poor one for computation. To see why, write $b$ in a basis of
  eigenvectors of a diagonalizable $A$, $b = beta_1 v_1 + dots.c +
  beta_n v_n$. Then
  $A^k b = beta_1 lambda_1^k v_1 + dots.c + beta_n lambda_n^k v_n$, and
  if one eigenvalue, say $lambda_1$, is larger in absolute value than
  all the others, the first term dominates more and more as $k$ grows
  (if $beta_1 != 0$). So the vectors $A^k b$ turn towards the direction
  of $v_1$ and become almost parallel: the basis is nearly linearly
  dependent, and computations with it lose accuracy in floating point.
  @fig:kr-monomial shows this for $A = diag(1, 2)$ and
  $b = (1, 1)^T$, where $A^k b = (1, 2^k)^T$. For this reason, Krylov
  methods do not work with the monomial basis: they build an
  orthonormal basis of $cal(K)_j (A, b)$ instead.

  #figure(diagram(length: 1.2cm, {
    import cetz.draw: *
    fig-axes((-0.4, -0.4), (3.2, 3.6))
    let s = 3
    let mono(k) = {
      let y = calc.pow(2, k)
      let nn = calc.sqrt(1 + y * y)
      (s / nn, s * y / nn)
    }
    fig-vector((0, 0), mono(0), label: $b$, label-anchor: "west")
    fig-vector((0, 0), mono(1), label: $A b$,
      color: fig-colors.secondary, label-anchor: "west")
    fig-vector((0, 0), mono(2), label: $A^2 b$,
      color: fig-colors.tertiary, label-anchor: "west")
    fig-vector((0, 0), mono(3), label: $A^3 b$,
      color: fig-colors.quaternary, label-anchor: "south-west")
  }), caption: [The directions of $b, A b, A^2 b, A^3 b$ for
    $A = diag(1, 2)$ and $b = (1, 1)^T$, all scaled to the same length.
    Each multiplication by $A$ doubles the second component, so the
    vectors turn quickly towards the eigenvector $e_2$ of the largest
    eigenvalue and become almost parallel. In higher dimensions the
    same effect makes the monomial basis of a Krylov subspace nearly
    linearly dependent.]) <fig:kr-monomial>

  A numerical experiment shows how serious the problem is. The
  following Octave code takes a random $1000 times 1000$ matrix $A$
  and a random vector $b$, and builds the matrix
  $V = [b, A b, dots, A^(k-1) b]$ column by column, each new column
  being $A$ times the previous one:

  ```octave
  n = 1000; k = 10;
  A = randn(n);              % random n x n matrix
  b = randn(n, 1);           % random starting vector
  V = b;
  for j = 1:k-1
    w = A * V(:, end);       % multiply the last column by A
    V = [V, w];              % append it as a new column
  end
  rank(V)
  svd(V)
  ```

  In exact arithmetic the $10$ columns are linearly independent, so
  $V$ has rank $10$. Octave, however, reports rank $9$: the ratio
  between the largest and the smallest singular value of $V$ is about
  $10^(14)$, so the smallest one falls below the tolerance of the
  numerical rank (@def:numerical-rank). With $k = 30$ the singular
  values range from about $10^(45)$ down to about $10$.

  Part of the trouble is scale. A random matrix of this size has norm
  much larger than one, so the norms of the vectors $A^j b$ grow
  geometrically. Dividing each new vector by its norm does not change
  the subspace, so we may normalize:

  ```octave
  V = b / norm(b);
  for j = 1:k-1
    w = A * V(:, end);
    V = [V, w / norm(w)];    % normalized new column
  end
  ```

  With this change and $k = 30$, the matrix $V$ has numerical rank
  $30$ and well-behaved singular values. For $k = 300$ the problem
  comes back: the computed $V$ is again numerically rank deficient.
  Normalization fixes the lengths, but not the directions, which keep
  turning towards the dominant eigenvector. The effect is much
  stronger when one eigenvalue is well separated from the others. The
  code
  ```octave
  [Q, ~] = qr(randn(n));                     % random orthogonal Q
  A = Q * diag([1; 0.8 * rand(n-1, 1)]) * Q';
  ```
  builds a symmetric matrix with one eigenvalue equal to $1$ and all
  the others between $0$ and $0.8$. With this $A$, the normalized basis
  with $k = 30$ columns has numerical rank only about $21$. A basis that
  is numerically rank deficient does not represent the whole subspace:
  part of the information that $cal(K)_k (A, b)$ contains is lost in
  rounding errors. We need a better basis, and @sec:kr-arnoldi
  builds one.

  #important-box[
    The Krylov subspace
    $cal(K)_j (A, b) = span(b, A b, dots, A^(j-1) b)$ is built with
    $j - 1$ products by $A$. Its vectors are exactly the vectors
    $p(A) b$ with $deg p <= j - 1$, and it contains $A^(-1) b$ as soon
    as it stops growing, at the latest for $j = n$. Krylov methods look
    for an approximate solution in $cal(K)_j (A, b)$ with $j << n$.
  ]

  == The Arnoldi Algorithm <sec:kr-arnoldi>

  The best basis of a subspace, for computation, is an orthonormal
  one: if $Q$ has orthonormal columns, then $norm(Q y)_2 = norm(y)_2$
  for every $y$ (@prop:orthonormal-columns), so working with the
  coordinates $y$ neither amplifies nor hides errors. We therefore
  look for a matrix $Q_k = [q_1, dots, q_k] in RR^(n times k)$ with
  orthonormal columns that span $cal(K)_k (A, b)$. We also want the
  basis to be _nested_: for every $j <= k$, the first $j$ columns
  $q_1, dots, q_j$ should span $cal(K)_j (A, b)$. Then going from
  $cal(K)_k$ to $cal(K)_(k+1)$ only adds one column, and nothing
  computed before has to change. In this section we assume $b != 0$.

  The first vector has no freedom: $cal(K)_1 (A, b) = span(b)$, so
  $q_1 = b \/ norm(b)$ (or its opposite, which changes nothing).
  Suppose now that $q_1, dots, q_j$ are an orthonormal basis of
  $cal(K)_j (A, b)$. To extend it we need a vector of
  $cal(K)_(j+1) (A, b)$ that is not in $cal(K)_j (A, b)$. The natural
  candidate is $w = A q_j$: the last vector multiplied by $A$. We then
  make $w$ orthogonal to $q_1, dots, q_j$ by subtracting its
  orthogonal projections onto them, as in the Gram--Schmidt procedure:
  for $i = 1, dots, j$,
  $ h_(i j) = q_i^T w, quad w <- w - h_(i j) q_i. $ <nonum-eq>
  Subtracting multiples of $q_1, dots, q_j$ does not change the span of
  $q_1, dots, q_j, w$, and after the loop $w$ is orthogonal to every
  $q_i$. Finally we normalize it:
  $ h_(j+1, j) = norm(w)_2, quad q_(j+1) = w / h_(j+1, j). $
  <nonum-eq>
  The coefficients get names because they will be useful later.
  @fig:kr-arnoldi-step shows one step in the plane.

  #figure(diagram(length: 2cm, {
    import cetz.draw: *
    let r = calc.sqrt(2) / 2
    fig-axes((-1, -0.3), (1.5, 1.7))
    line((1.5 * r, 1.5 * r), (r, 2 * r),
      stroke: (paint: fig-colors.muted, dash: "dashed"))
    fig-point((1.5 * r, 1.5 * r), label: $h_(11) q_1$,
      color: fig-colors.muted, label-anchor: "west")
    fig-vector((0, 0), (r, r), label: $q_1$, label-anchor: "north-west")
    fig-vector((0, 0), (r, 2 * r), label: $w = A q_1$,
      color: fig-colors.secondary, label-anchor: "south")
    fig-vector((0, 0), (-r / 2, r / 2), label: $w - h_(11) q_1$,
      color: fig-colors.tertiary, label-anchor: "north-east")
    fig-vector((0, 0), (-r, r), label: $q_2$,
      color: fig-colors.quaternary, label-anchor: "south-east")
  }), caption: [One Arnoldi step for $A = diag(1, 2)$ and
    $b = (1, 1)^T$. The vector $w = A q_1$ is split into its projection
    $h_(11) q_1$ onto $q_1$ (dashed construction) and the remaining part
    $w - h_(11) q_1$, which is orthogonal to $q_1$. Normalizing this part
    gives $q_2$. Here $h_(11) = 3 \/ 2$ and $h_(21) = 1 \/ 2$.])
  <fig:kr-arnoldi-step>

  In the inner loop, $h_(i j)$ is computed with the current, partly
  orthogonalized $w$. In exact arithmetic this gives the same number
  as $q_i^T A q_j$, because the vectors already subtracted are
  orthogonal to $q_i$; in floating point this variant, called
  _modified Gram--Schmidt_, is the more accurate one.#extra

  #algorithm(title: "Arnoldi")[
    Input: $A in RR^(n times n)$, $b in RR^n$ with $b != 0$, a number
    of steps $k$. Output: $q_1, dots, q_(k+1)$ and the coefficients
    $h_(i j)$.
    + Set $q_1 = b \/ norm(b)$.
    + For $j = 1, dots, k$:
      + Compute $w = A q_j$.
      + For $i = 1, dots, j$: set $h_(i j) = q_i^T w$, then
        $w = w - h_(i j) q_i$.
      + Set $h_(j+1, j) = norm(w)$. If $h_(j+1, j) = 0$, stop
        (breakdown, @prop:arnoldi-breakdown).
      + Set $q_(j+1) = w \/ h_(j+1, j)$.
  ] <alg:arnoldi>

  #proposition(title: "The Arnoldi basis")[
    Let $A in RR^(n times n)$ and $b != 0$, and suppose that
    @alg:arnoldi runs $k$ steps without breakdown. Then for every
    $j = 1, dots, k + 1$ the vectors $q_1, dots, q_j$ are an
    orthonormal basis of $cal(K)_j (A, b)$.
  ] <prop:arnoldi-basis>

  #proof(extra: true)[
    The idea is induction on $j$. For $j = 1$, $q_1 = b \/ norm(b)$ is a
    unit vector spanning $cal(K)_1 (A, b)$. Assume the claim for some
    $j <= k$. By construction $q_(j+1)$ has norm one and is orthogonal
    to $q_1, dots, q_j$, so it remains to show that
    $span(q_1, dots, q_(j+1)) = cal(K)_(j+1) (A, b)$. Since
    $q_j in cal(K)_j$, @prop:kr-polynomial gives $q_j = p(A) b$ with
    $deg p <= j - 1$. The leading coefficient $c$ of $t^(j-1)$ in $p$
    is not zero: otherwise $q_j$ would lie in $cal(K)_(j-1)$, which is
    spanned by $q_1, dots, q_(j-1)$, and a nonzero vector orthogonal to
    all of them cannot lie in their span. (For $j = 1$, $p = c$ is a
    nonzero constant.) Then $A q_j = c A^j b + v$ with
    $v in cal(K)_j$. So $w = A q_j$ lies in $cal(K)_(j+1)$, and
    $span(q_1, dots, q_j, w)$ contains $cal(K)_j$ and $A^j b$, hence it
    equals $cal(K)_(j+1)$. Orthogonalizing and normalizing $w$ does not
    change this span.
  ]

  #proposition(title: "Cost of the Arnoldi algorithm")[
    $k$ steps of @alg:arnoldi cost $k$ products by $A$, that is about
    $2 k op("nnz")(A)$ flops ($2 k n^2$ for a dense matrix), plus about
    $2 n k^2$ flops for the orthogonalization. In short,
    $O(k op("nnz")(A) + n k^2)$ flops. The algorithm stores the $k + 1$
    basis vectors, $n (k + 1)$ numbers.#extra
  ] <prop:arnoldi-cost>

  #proof[
    Step $j$ performs one product $A q_j$, then $j$ inner products and
    $j$ updates $w - h_(i j) q_i$, each costing about $2 n$ flops, so
    about $4 n j$ flops, plus $O(n)$ for the normalization. Summing
    $4 n j$ over $j = 1, dots, k$ gives about $2 n k^2$.
  ]

  The first term is why Krylov methods suit sparse matrices: the cost
  of the products is proportional to the number of nonzero entries of
  $A$, which can be far below $n^2$. The second term grows with $k^2$,
  so the Arnoldi algorithm is efficient only while $k$ stays small.

  === The Arnoldi decomposition

  The coefficients $h_(i j)$ record how the basis was built. After the
  orthogonalization and the normalization of step $j$ we have
  $h_(j+1, j) q_(j+1) = A q_j - sum_(i=1)^j h_(i j) q_i$, that is,
  $ A q_j = sum_(i=1)^(j+1) h_(i j) q_i, quad j = 1, dots, k. $
  <nonum-eq>
  Each of these $k$ equations is one column of a matrix identity. The
  coefficients fill a matrix with a special shape.

  #definition(title: "Upper Hessenberg matrix")[
    A matrix $H in RR^(m times k)$ is _upper Hessenberg_ if
    $h_(i j) = 0$ whenever $i > j + 1$: all its entries below the
    first subdiagonal are zero. In other words, it is upper triangular
    plus one more diagonal just below the main one.
  ] <def:hessenberg>

  #proposition(title: "Arnoldi decomposition")[
    If @alg:arnoldi runs $k$ steps without breakdown, then
    $ A Q_k = Q_(k+1) underline(H)_k, $ <eq:arnoldi-decomposition>
    where $Q_k = [q_1, dots, q_k]$, $Q_(k+1) = [Q_k, q_(k+1)]$ and
    $underline(H)_k in RR^((k+1) times k)$ is the upper Hessenberg
    matrix of the coefficients:
    $ underline(H)_k = mat(
        h_(11), h_(12), dots.c, h_(1 k);
        h_(21), h_(22), dots.c, h_(2 k);
        0, h_(32), dots.c, h_(3 k);
        dots.v, dots.down, dots.down, dots.v;
        0, dots.c, h_(k, k-1), h_(k k);
        0, dots.c, 0, h_(k+1, k)
      ) = mat(H_k; h_(k+1, k) e_k^T). $ <nonum-eq>
    Here $H_k in RR^(k times k)$ is the square upper Hessenberg matrix
    formed by the first $k$ rows, and $e_k in RR^k$. Equivalently,
    $ A Q_k = Q_k H_k + h_(k+1, k) q_(k+1) e_k^T. $
    <eq:arnoldi-decomposition-alt>
  ] <prop:arnoldi-decomposition>

  #proof[
    Column $j$ of $A Q_k$ is $A q_j$. Column $j$ of
    $Q_(k+1) underline(H)_k$ is the combination of $q_1, dots, q_(k+1)$
    with the coefficients of column $j$ of $underline(H)_k$, namely
    $sum_(i=1)^(j+1) h_(i j) q_i$, since the entries below row $j + 1$
    are zero. The two agree by the equation above. For the second form,
    split $Q_(k+1) underline(H)_k$ into the first $k$ columns of
    $Q_(k+1)$ times the first $k$ rows of $underline(H)_k$, which is
    $Q_k H_k$, plus the last column $q_(k+1)$ times the last row
    $h_(k+1, k) e_k^T$.
  ]

  In words: multiplying the basis of $cal(K)_k$ by $A$ gives vectors
  of $cal(K)_(k+1)$, and $underline(H)_k$ holds their coordinates in
  the basis $q_1, dots, q_(k+1)$. The second form says that $A Q_k$
  equals $Q_k H_k$ up to a correction that affects only the last
  column. @fig:kr-hessenberg shows the shape of $underline(H)_k$.

  #figure(diagram(length: 1cm, {
    import cetz.draw: *
    let cell = 0.35
    let pattern(rows, cols, keep, x0, lab) = {
      for i in array.range(1, rows + 1) {
        for j in array.range(1, cols + 1) {
          if keep(i, j) {
            circle((x0 + (j - 0.5) * cell, -(i - 0.5) * cell),
              radius: 0.3 * cell, fill: fig-colors.primary, stroke: none)
          }
        }
      }
      rect((x0, 0), (x0 + cols * cell, -rows * cell),
        stroke: fig-colors.muted + 0.5pt)
      content((x0 + cols * cell / 2, -rows * cell), lab, anchor: "north")
    }
    pattern(6, 5, (i, j) => i <= j + 1, 0, $underline(H)_k$)
    pattern(5, 5, (i, j) => calc.abs(i - j) <= 1, 3, $H_k$)
  }), caption: [Nonzero patterns for $k = 5$. Left: the
    $(k+1) times k$ upper Hessenberg matrix $underline(H)_k$ of the
    Arnoldi decomposition, with zeros below the first subdiagonal.
    Right: the $k times k$ matrix $H_k$ when $A$ is symmetric
    (@sec:kr-lanczos); it is tridiagonal, and since it is also
    symmetric only the diagonal and one off-diagonal need to be
    stored.]) <fig:kr-hessenberg>

  === Breakdown

  The only step of @alg:arnoldi that can fail is the division by
  $h_(j+1, j)$. If $h_(j+1, j) = 0$, the algorithm cannot continue.
  This is called a _breakdown_, and it carries good news.

  #proposition(title: "Breakdown of the Arnoldi algorithm")[
    Suppose that @alg:arnoldi computes $h_(i+1, i) != 0$ for
    $i < j$ and $h_(j+1, j) = 0$. Then
    $cal(K)_(j+1) (A, b) = cal(K)_j (A, b)$, hence
    $cal(K)_l (A, b) = cal(K)_j (A, b)$ for every $l >= j$. If $A$ is
    invertible, the solution $x^* = A^(-1) b$ lies in
    $cal(K)_j (A, b)$.
  ] <prop:arnoldi-breakdown>

  #proof[
    If $h_(j+1, j) = 0$, the orthogonalized $w$ is zero, so
    $A q_j = sum_(i=1)^j h_(i j) q_i in cal(K)_j$. As in the proof of
    @prop:arnoldi-basis, $A q_j = c A^j b + v$ with $c != 0$ and
    $v in cal(K)_j$, so $A^j b = (A q_j - v) \/ c in cal(K)_j$. This
    means $cal(K)_(j+1) = cal(K)_j$, and @prop:kr-invariant gives the
    remaining claims: once two consecutive Krylov subspaces coincide,
    multiplying by $A$ never adds anything new, and the solution is
    already in the subspace.
  ]

  For the methods of this chapter, which look for $x^*$ in
  $cal(K)_j (A, b)$, a breakdown means that the exact solution can be
  found in the current subspace, so the method can stop. It is
  therefore called a _lucky breakdown_. In floating point,
  $h_(j+1, j)$ is almost never exactly zero: when $A q_j$ lies in
  $cal(K)_j$ up to rounding errors, $h_(j+1, j)$ is a tiny number,
  such as $10^(-16)$ or $10^(-14)$. Implementations therefore declare a
  breakdown when $h_(j+1, j)$ falls below a small threshold.

  === The compression of $A$ onto the Krylov subspace

  The matrix $H_k$ has a meaning of its own.

  #proposition(title: "Projection of A onto the Krylov subspace")[
    If @alg:arnoldi runs $k$ steps without breakdown, then
    $ Q_k^T A Q_k = H_k. $ <nonum-eq>
  ] <prop:arnoldi-projection>

  #proof[
    Multiply @eq:arnoldi-decomposition-alt on the left by $Q_k^T$:
    $ Q_k^T A Q_k = Q_k^T Q_k H_k
      + h_(k+1, k) (Q_k^T q_(k+1)) e_k^T. $ <nonum-eq>
    The columns of $Q_k$ are orthonormal, so $Q_k^T Q_k = I_k$. The
    vector $Q_k^T q_(k+1)$ has entries $q_i^T q_(k+1)$,
    $i = 1, dots, k$, which are all zero because $q_(k+1)$ is
    orthogonal to the previous basis vectors. So the second term
    vanishes and $Q_k^T A Q_k = H_k$.
  ]

  In other words, $H_k$ describes how $A$ acts on the Krylov subspace:
  take a vector of $cal(K)_k$ with coordinates $y$, so the vector is
  $Q_k y$; apply $A$; project the result back onto $cal(K)_k$ and take
  its coordinates. The result is $H_k y$. The large matrix $A$ is thus
  replaced by a small $k times k$ matrix that keeps the information
  relevant to the subspace.

  #example(title: "Arnoldi steps by hand", extra: true)[
    Take $A = diag(1, 2, 3)$ and $b = (1, 1, 1)^T$, as in
    @ex:kr-dimension. Then $q_1 = (1, 1, 1)^T \/ sqrt(3)$.

    Step $j = 1$: $w = A q_1 = (1, 2, 3)^T \/ sqrt(3)$ and
    $h_(11) = q_1^T w = 6 \/ 3 = 2$. Subtracting $2 q_1$ leaves
    $w = (-1, 0, 1)^T \/ sqrt(3)$, so $h_(21) = sqrt(2 \/ 3)$ and
    $q_2 = (-1, 0, 1)^T \/ sqrt(2)$.

    Step $j = 2$: $w = A q_2 = (-1, 0, 3)^T \/ sqrt(2)$. Then
    $h_(12) = q_1^T w = 2 \/ sqrt(6) = sqrt(2 \/ 3)$, and after
    subtracting $h_(12) q_1$, $h_(22) = q_2^T w = 2$. What remains is
    $w = (sqrt(2) \/ 6) (1, -2, 1)^T$, so $h_(32) = 1 \/ sqrt(3)$ and
    $q_3 = (1, -2, 1)^T \/ sqrt(6)$.

    Step $j = 3$: $w = A q_3 = (1, -4, 3)^T \/ sqrt(6)$, and
    $h_(13) = 0$, $h_(23) = 1 \/ sqrt(3)$, $h_(33) = 2$. After the
    subtractions $w = 0$, so $h_(43) = 0$: a breakdown, as expected,
    because $cal(K)_3 (A, b) = RR^3$ cannot grow. In floating point the
    computed $h_(43)$ is about $2 dot 10^(-15)$. The result is
    $ H_3 = mat(2, sqrt(2 \/ 3), 0;
      sqrt(2 \/ 3), 2, 1 \/ sqrt(3);
      0, 1 \/ sqrt(3), 2). $ <nonum-eq>
    It is upper Hessenberg, as it must be, but also symmetric and
    tridiagonal. This is no accident: $A$ is symmetric, as the next
    section explains.
  ] <ex:kr-arnoldi>

  == The Symmetric Case: the Lanczos Algorithm <sec:kr-lanczos>

  When $A$ is symmetric, the Arnoldi algorithm simplifies a lot.

  #proposition(title: "Symmetric matrices give tridiagonal H")[
    Let $A in RR^(n times n)$ be symmetric, and suppose that
    @alg:arnoldi runs $k$ steps without breakdown. Then $H_k$ is
    symmetric and tridiagonal: $h_(i j) = 0$ for $abs(i - j) > 1$, and
    $h_(j, j+1) = h_(j+1, j)$.
  ] <prop:lanczos-tridiagonal>

  #proof[
    By @prop:arnoldi-projection, $H_k = Q_k^T A Q_k$. Its transpose is
    $(Q_k^T A Q_k)^T = Q_k^T A^T Q_k = Q_k^T A Q_k = H_k$, using
    $(B C)^T = C^T B^T$ and $A^T = A$. So $H_k$ is symmetric. It is
    also upper Hessenberg: its entries below the first subdiagonal are
    zero. By symmetry, the entries above the first superdiagonal are
    zero too, and only three diagonals remain.
  ]

  This has a direct consequence for the algorithm. In exact
  arithmetic $h_(i j) = q_i^T A q_j$, the $(i, j)$ entry of $H_k$, so
  $h_(i j) = 0$ for $i < j - 1$: the new vector $A q_j$ is already
  orthogonal to $q_1, dots, q_(j-2)$. It suffices to orthogonalize it
  against the two previous vectors $q_(j-1)$ and $q_j$. The resulting
  method is the _Lanczos algorithm_.

  #algorithm(title: "Lanczos")[
    Input: $A in RR^(n times n)$ symmetric, $b in RR^n$ with $b != 0$,
    a number of steps $k$. Output: $q_1, dots, q_(k+1)$ and the
    entries of the tridiagonal $H_k$.
    + Set $q_1 = b \/ norm(b)$.
    + For $j = 1, dots, k$:
      + Compute $w = A q_j$.
      + If $j > 1$: set $h_(j-1, j) = q_(j-1)^T w$, then
        $w = w - h_(j-1, j) q_(j-1)$.
      + Set $h_(j j) = q_j^T w$, then $w = w - h_(j j) q_j$.
      + Set $h_(j+1, j) = norm(w)$. If $h_(j+1, j) = 0$, stop (lucky
        breakdown).
      + Set $q_(j+1) = w \/ h_(j+1, j)$.
  ] <alg:lanczos>

  Each step still needs one product by $A$, but the orthogonalization
  now costs $O(n)$ flops instead of $O(n j)$. So $k$ steps cost
  $O(k op("nnz")(A) + n k)$ flops, against
  $O(k op("nnz")(A) + n k^2)$ for Arnoldi. How much is gained depends
  on $op("nnz")(A)$: if the products dominate, the two costs are
  similar. The matrix $H_k$ is also cheaper to store: an upper
  Hessenberg $k times k$ matrix has about $k^2 \/ 2$ entries, a
  tridiagonal one $3 k - 2$, and a symmetric tridiagonal one only
  $2 k - 1$ (the diagonal and one off-diagonal). Moreover, to compute
  the next basis vector, only the last two are needed.

  #warning-box[
    The Lanczos algorithm relies on the exact orthogonality of the
    basis vectors. In floating point, rounding errors accumulate from
    step to step, and the computed $q_j$ slowly lose their
    orthogonality to the older vectors, against which the algorithm
    never orthogonalizes explicitly. For a Krylov subspace of modest
    dimension this is usually harmless. For large $k$ one must
    _re-orthogonalize_ (orthogonalize each new vector again against
    the previous ones), or simply run the full Arnoldi algorithm even
    though $A$ is symmetric.
  ]

  == GMRES <sec:kr-gmres>

  We now have a good basis of the Krylov subspace. The second question
  is how to choose the approximation inside it. The solution $x^*$ of
  $A x = b$ is the vector that minimizes $norm(A x - b)_2$ over the
  whole space $RR^n$, where the minimum value is zero. GMRES makes the
  same choice, but only among the vectors of the Krylov subspace.

  #definition(title: "GMRES")[
    Let $A in RR^(n times n)$ be invertible and $b in RR^n$. The $k$-th
    approximation of the _generalized minimal residual method_ (GMRES)
    is
    $ x_k = argmin_(x in cal(K)_k (A, b)) norm(A x - b)_2. $
    <eq:gmres>
  ] <def:gmres>

  As $k$ grows the subspaces grow, so the minimum is taken over larger
  sets: the residual norms $norm(A x_k - b)_2$ never increase. After a
  lucky breakdown, or at the latest for $k = n$, the subspace contains
  $x^*$ (@prop:kr-invariant) and GMRES returns the exact solution.#extra

  @eq:gmres is a least squares problem with the constraint
  $x in cal(K)_k (A, b)$. It is useful only if it is much easier to
  solve than the original system. The Arnoldi decomposition makes it
  so.

  #proposition(title: "GMRES as a small least squares problem")[
    Suppose that @alg:arnoldi runs $k$ steps without breakdown, and let
    $e_1 in RR^(k+1)$. Then $x_k = Q_k y_k$, where
    $ y_k = argmin_(y in RR^k)
      norm(underline(H)_k y - norm(b)_2 e_1)_2, $
    <eq:gmres-small-ls>
    and the residual norm is
    $norm(A x_k - b)_2 = norm(underline(H)_k y_k - norm(b)_2 e_1)_2$.
  ] <prop:gmres-small-ls>

  #proof[
    The idea is to rewrite the problem in the coordinates of the
    Arnoldi basis. By @prop:arnoldi-basis, every
    $x in cal(K)_k (A, b)$ can be written as $x = Q_k y$ with
    $y in RR^k$, and every such $Q_k y$ is in the subspace. So the
    constrained problem in $x$ becomes an unconstrained problem in $y$:
    we minimize $norm(A Q_k y - b)_2$ over $y in RR^k$. By
    @eq:arnoldi-decomposition, $A Q_k y = Q_(k+1) underline(H)_k y$.
    Since $q_1 = b \/ norm(b)_2$ is the first column of $Q_(k+1)$, we
    have $b = norm(b)_2 Q_(k+1) e_1$. Therefore
    $ A Q_k y - b = Q_(k+1) (underline(H)_k y - norm(b)_2 e_1). $
    <nonum-eq>
    The matrix $Q_(k+1)$ has orthonormal columns, so it does not change
    the 2-norm (@prop:orthonormal-columns):
    $norm(A Q_k y - b)_2 = norm(underline(H)_k y - norm(b)_2 e_1)_2$.
    Minimizing the left side over $y$ is the same as minimizing the
    right side.
  ]

  The problem @eq:gmres-small-ls is a least squares problem with a
  $(k+1) times k$ matrix, tiny compared with the original $n times n$
  system. Its matrix has full column rank: if
  $underline(H)_k y = 0$, then $A Q_k y = 0$, so $Q_k y = 0$ because
  $A$ is invertible, and $y = 0$ because $Q_k$ has orthonormal
  columns.#extra So $y_k$ is unique, and we can compute it with the QR
  method of @sec:lsq-qr.

  #algorithm(title: "GMRES")[
    Input: $A in RR^(n times n)$ invertible, $b in RR^n$ with
    $b != 0$, a tolerance $"tol"$. Output: an approximate solution of
    $A x = b$.
    + Set $q_1 = b \/ norm(b)$.
    + For $k = 1, 2, dots$:
      + Perform step $k$ of @alg:arnoldi: compute $q_(k+1)$ and the
        last column of $underline(H)_k$.
      + Solve the small least squares problem @eq:gmres-small-ls for
        $y_k$.
      + If $norm(underline(H)_k y_k - norm(b) e_1) <= "tol" norm(b)$,
        or if a breakdown occurred, stop.
    + Return $x_k = Q_k y_k$.
  ] <alg:gmres>

  The stopping test uses the relative residual
  $norm(A x_k - b) \/ norm(b)$, which @prop:gmres-small-ls gives for
  free from the small problem, so $x_k = Q_k y_k$ needs to be formed
  only at the end. (Forming it at every step costs $O(n k)$ flops per
  step, which does not change the order of the total cost below.)#extra

  === Solving the small problems with Givens rotations

  Solving a $(k+1) times k$ least squares problem with Householder QR
  costs $O(k^3)$ flops. Here we can do better, because
  $underline(H)_k$ is upper Hessenberg: each column has only one
  nonzero entry below the diagonal. To make the matrix upper
  triangular we only need to remove these $k$ entries, and for that a
  Householder reflector, which acts on a whole column, is more than
  we need. A _Givens rotation_ acts on two rows only. It equals the
  identity except for the four entries in rows and columns $i$ and
  $i + 1$, which form the block
  $ mat(c, s; -s, c), quad c = a / sqrt(a^2 + beta^2), quad
    s = beta / sqrt(a^2 + beta^2). $ <nonum-eq>
  It is orthogonal, since $c^2 + s^2 = 1$, and it maps a vector with
  entries $a$ and $beta$ in positions $i$ and $i + 1$ to a vector with
  entries $sqrt(a^2 + beta^2)$ and $0$ there.#extra Applied to a matrix it
  changes only rows $i$ and $i + 1$, so it costs $O(k)$ flops for a
  matrix with $k$ columns. With $k$ rotations, one per column, the QR
  factorization of $underline(H)_k$ costs $O(k^2)$ flops instead of
  $O(k^3)$.

  There is a further saving. The matrix $underline(H)_(k+1)$ is
  $underline(H)_k$ with one new column (and a new last row, which is
  zero except in the new column). So the QR factorization of step $k$
  can be updated instead of recomputed: we apply the $k$ previous
  rotations to the new column and compute one new rotation, at a cost
  of $O(k)$ flops. This is a reason to prefer the QR method here: an
  SVD cannot be updated in this way, since adding a column changes all
  the singular values, and the normal equations, which could be
  updated, are less accurate (@sec:lsq-normal-equations).

  #proposition(title: "Cost of GMRES")[
    $L$ iterations of GMRES cost $O(L op("nnz")(A) + n L^2)$ flops and
    store about $n (L + 1)$ numbers for the basis.#extra
  ] <prop:gmres-cost>

  #proof[
    The Arnoldi algorithm costs $O(L op("nnz")(A) + n L^2)$ flops
    (@prop:arnoldi-cost). The small least squares problems cost $O(k^2)$
    each with Givens rotations, so $O(L^3)$ in total (even $O(L^2)$ with
    updating; solving each one from scratch with Householder QR would
    give $O(L^4)$). Since $L <= n$, $L^3 <= n L^2$. Forming $x_L$ costs
    $O(n L)$. So the Arnoldi algorithm dominates.
  ]

  When $A$ is symmetric, we replace the Arnoldi algorithm by the
  Lanczos algorithm and keep everything else; the resulting method is
  called MINRES (minimal residual). It computes the same
  approximations as GMRES, with a cheaper basis.

  #example(title: "GMRES by hand", extra: true)[
    Continue @ex:kr-arnoldi, with $A = diag(1, 2, 3)$,
    $b = (1, 1, 1)^T$ and $norm(b) = sqrt(3)$. For $k = 1$ the small
    problem is
    $ min_(y in RR) norm(vec(2, sqrt(2 \/ 3)) y - vec(sqrt(3), 0))_2, $
    <nonum-eq>
    whose solution is
    $y_1 = 2 sqrt(3) \/ (4 + 2 \/ 3) = 3 sqrt(3) \/ 7$. So
    $x_1 = y_1 q_1 = (3 \/ 7) (1, 1, 1)^T$. As a check, this is the
    multiple $c b$ that minimizes $norm(c A b - b)$, namely
    $c = (A b)^T b \/ norm(A b)^2 = 6 \/ 14$. The residual is
    $A x_1 - b = (-4, -1, 2)^T \/ 7$, with relative norm
    $1 \/ sqrt(7) approx 0.378$. For $k = 2$, solving the $3 times 2$
    problem gives $x_2 = (16, 11, 6)^T \/ 19$, with
    $A x_2 - b = (-3, 3, -1)^T \/ 19$ and relative residual
    $1 \/ sqrt(57) approx 0.132$. For $k = 3$ a lucky breakdown occurs
    and $x_3 = x^* = (1, 1 \/ 2, 1 \/ 3)^T$.
  ] <ex:kr-gmres>

  #important-box[
    Direct methods cost $O(n^3)$ flops for a dense matrix, and for a
    sparse matrix the factors may fill in. GMRES builds an orthonormal
    basis of $cal(K)_k (A, b)$ with the Arnoldi algorithm and picks the
    vector of minimal residual by solving a small
    $(k+1) times k$ least squares problem. Its cost,
    $O(k op("nnz")(A) + n k^2)$, is dominated by the Arnoldi algorithm.
    Even for a dense matrix, if $20$ iterations give a good
    approximation, the cost is of order $20 n^2$ flops, far below
    $n^3$.
  ]

  == Convergence of GMRES <sec:kr-gmres-convergence>

  The third question is when the GMRES approximations are good. The
  answer involves a number that measures how close a matrix is to
  being singular.

  #definition(title: "Condition number")[
    The _condition number_ of an invertible matrix
    $B in RR^(n times n)$ is
    $ kappa(B) = norm(B)_2 norm(B^(-1))_2
      = (sigma_1 (B)) / (sigma_n (B)), $ <nonum-eq>
    the ratio between the largest and the smallest singular value of
    $B$.
  ] <def:condition-number>

  The two expressions agree because $norm(B)_2 = sigma_1 (B)$
  (@thm:spectral-norm) and $norm(B^(-1))_2 = 1 \/ sigma_n (B)$
  (@eq:spectral-norm-inverse). Always $kappa(B) >= 1$, since
  $1 = norm(I)_2 = norm(B B^(-1))_2 <= norm(B)_2 norm(B^(-1))_2$, and
  $kappa(B) = 1$ for an orthogonal matrix.#extra A large condition number is
  bad news: by the Eckart--Young theorem (@thm:eckart-young), the
  nearest singular matrix is at distance $sigma_n (B)$ from $B$ in the
  2-norm, which relative to $norm(B)_2$ is $1 \/ kappa(B)$.#extra The
  condition number will play a central role when we study how errors
  in the data affect the solution of a problem.

  Before we bound the GMRES residual, we rewrite the minimization
  problem of GMRES in terms of polynomials. Let $cal(P)_k$ be the set
  of polynomials of degree at most $k$. By @prop:kr-polynomial, the
  vectors of $cal(K)_k (A, b)$ are exactly the vectors $x = p(A) b$
  with $p in cal(P)_(k-1)$, and by @eq:kr-residual-polynomial the
  residual of such a vector is $b - A x = q(A) b$ with
  $q(t) = 1 - t p(t)$. This $q$ lies in $cal(P)_k$ and satisfies
  $q(0) = 1$. Conversely, every $q in cal(P)_k$ with $q(0) = 1$
  arises in this way: the polynomial $q(t) - 1$ vanishes at $t = 0$,
  so it is divisible by $t$, and $q(t) - 1 = -t p(t)$ with
  $p in cal(P)_(k-1)$. So, as $x$ runs over the Krylov subspace, $q$
  runs over all polynomials of degree at most $k$ with $q(0) = 1$, and
  $ norm(A x_k - b)_2 = min_(q in cal(P)_k, q(0) = 1)
    norm(q(A) b)_2. $ <eq:gmres-polynomial>
  In other words, GMRES finds, among all polynomials of degree at most
  $k$ that take the value $1$ at the origin, the one that makes the
  vector $q(A) b$ as short as possible. The algorithm never computes
  this polynomial: it is a tool for the analysis. The condition
  $q(0) = 1$ is essential, since without it the choice $q = 0$ would
  give a zero residual for free.

  #theorem(title: "Convergence bound for GMRES")[
    Let $A in RR^(n times n)$ be invertible and diagonalizable,
    $A = V D V^(-1)$ with $D = diag(lambda_1, dots, lambda_n)$, and
    let $x_k$ be the $k$-th GMRES approximation of the solution of
    $A x = b$, $b != 0$. Then
    $ norm(A x_k - b)_2 / norm(b)_2 <= kappa(V)
      min_(q in cal(P)_k, q(0) = 1) max_(i = 1, dots, n)
      abs(q(lambda_i)), $ <eq:gmres-bound>
    where $cal(P)_k$ is the set of polynomials of degree at most $k$.
  ] <thm:gmres-bound>

  #proof[
    The idea is to bound $norm(q(A) b)_2$ for each admissible
    polynomial with the eigendecomposition of $A$. Fix
    $q in cal(P)_k$ with $q(0) = 1$. By @eq:gmres-polynomial,
    $norm(A x_k - b)_2 <= norm(q(A) b)_2$. Next,
    $q(A) = V q(D) V^(-1)$ (@prop:eig-polynomial): indeed
    $(V D V^(-1))^j = V D^j V^(-1)$, because in the product of $j$
    factors each inner pair $V^(-1) V$ cancels, and summing these
    powers with the coefficients of $q$ gives the claim. Applying the
    inequality $norm(M y) <= norm(M) norm(y)$ of @eq:norm-compatible
    three times (a vector is a matrix with one column, and the spectral
    norm is induced by the 2-norm),
    $ norm(q(A) b)_2 = norm(V q(D) V^(-1) b)_2
      <= norm(V)_2 norm(q(D))_2 norm(V^(-1))_2 norm(b)_2
      = kappa(V) norm(q(D))_2 norm(b)_2. $ <nonum-eq>
    The matrix $q(D) = diag(q(lambda_1), dots, q(lambda_n))$ is
    diagonal. Its singular values are the square roots of the
    eigenvalues of $q(D)^T q(D) = diag(q(lambda_1)^2, dots,
    q(lambda_n)^2)$, that is, the numbers $abs(q(lambda_i))$. So
    $norm(q(D))_2 = max_i abs(q(lambda_i))$: the spectral norm of a
    diagonal matrix is its largest entry in absolute value. Dividing
    by $norm(b)_2$ gives the bound for this $q$. It holds for every
    admissible $q$, so it holds for the best one.
  ]

  The minimum in @eq:gmres-bound is usually hard to compute, but we
  never need it. The minimum over a set of polynomials is no larger
  than the value at any particular polynomial of the set, so every
  $q in cal(P)_k$ with $q(0) = 1$ that we can write down gives an
  upper bound $kappa(V) max_i abs(q(lambda_i))$ for the relative
  residual. To show that GMRES converges fast, it is enough to
  exhibit one good polynomial.

  If some eigenvalues are complex, $V$ and $D$ are complex and the
  norms are those of $CC^n$; the statement and the proof do not change.
  The bound has two factors. The factor $kappa(V)$ depends on the
  eigenvectors: it amplifies the bound, and with the same eigenvalues a
  large $kappa(V)$ can make the bound useless. For a symmetric matrix
  $V$ can be chosen orthogonal, so $kappa(V) = 1$ and only the
  eigenvalues matter. The second factor is a question about
  polynomials: find a polynomial of degree at most $k$ that passes
  through the point $(0, 1)$ and is as small as possible at all the
  eigenvalues of $A$.

  The simplest case is a matrix with few distinct eigenvalues. A
  matrix can be very large and still have only a handful of distinct
  eigenvalues, each repeated many times.

  #corollary(title: "Few distinct eigenvalues")[
    Let $A in RR^(n times n)$ be invertible and diagonalizable with
    only $m$ distinct eigenvalues $mu_1, dots, mu_m$. Then GMRES
    finds the exact solution of $A x = b$ in at most $m$ steps:
    $x_m = x^*$.
  ] <cor:gmres-distinct-eigenvalues>

  #proof[
    The idea is to choose a polynomial that vanishes at all the
    eigenvalues. The polynomial $(t - mu_1) dots.c (t - mu_m)$ vanishes
    at every eigenvalue, but its value at $0$ is
    $(-1)^m mu_1 dots.c mu_m$, not $1$. Since $A$ is invertible, no
    eigenvalue is zero, so we may divide by this value and obtain
    $ q(t) = (1 - t / mu_1)(1 - t / mu_2) dots.c (1 - t / mu_m). $
    <nonum-eq>
    It has degree $m$, satisfies $q(0) = 1$, and $q(lambda_i) = 0$ for
    every eigenvalue $lambda_i$ of $A$. With this $q$ the right-hand
    side of @eq:gmres-bound is $kappa(V) dot 0 = 0$. The residual norm
    is nonnegative and at most $0$, so $A x_m = b$.
  ]

  This may look surprising: the method uses only $m$ products with
  $A$, yet it returns the exact solution of a system of size $n$. The
  reason is visible in the proof: for the polynomial $q$ above,
  $q(A) = V q(D) V^(-1) = 0$. Expanding $q(A) b = 0$ writes $A^m b$
  as a linear combination of $b, A b, dots, A^(m-1) b$, so the Krylov
  subspaces stop growing at dimension $m$ at the latest, and $x^*$
  already lies in $cal(K)_m (A, b)$ (@prop:kr-invariant).#extra

  #figure(diagram(plot.plot(..fig-plot-style, x-label: $t$,
    y-label: $q(t)$, x-min: 0, x-max: 3.3, y-min: -0.4, y-max: 1.1, {
      plot.add(((0, 0), (3.3, 0)),
        style: (stroke: fig-colors.muted + 0.5pt))
      plot.add(domain: (0, 3.3), samples: 50, t => 1 - t / 2,
        style: (stroke: fig-colors.secondary + 1pt), label: $k = 1$)
      plot.add(domain: (0, 3.3), samples: 100,
        t => 1 - 8 * t / 7 + 2 * t * t / 7,
        style: (stroke: fig-colors.tertiary + 1pt), label: $k = 2$)
      plot.add(((1, 0), (2, 0), (3, 0)), mark: "o", mark-size: 0.12,
        style: (stroke: none), mark-style: (fill: fig-colors.primary,
          stroke: fig-colors.primary))
    })), caption: [The best polynomials of @ex:kr-gmres-bound for the
    eigenvalues $1, 2, 3$ (dots).#extra Both pass through $(0, 1)$. The line
    ($k = 1$) has values of absolute value at most $1 \/ 2$ at the
    eigenvalues; the parabola ($k = 2$) only $1 \/ 7$. A
    higher degree allows the polynomial to stay smaller on the
    eigenvalues.]) <fig:kr-gmres-polynomials>

  #example(title: "The bound in a small case", extra: true)[
    For $A = diag(1, 2, 3)$ of @ex:kr-gmres, $V = I$ and
    $kappa(V) = 1$. For $k = 1$, $q(t) = 1 - c t$, and the largest of
    $abs(1 - c)$, $abs(1 - 2 c)$, $abs(1 - 3 c)$ is smallest for
    $c = 1 \/ 2$, where it equals $1 \/ 2$. The bound $0.5$ is above
    the actual relative residual $0.378$. For $k = 2$, the best
    polynomial takes the values $1 \/ 7$, $-1 \/ 7$, $1 \/ 7$ at the
    three eigenvalues; solving these three conditions together with
    $q(0) = 1$ gives $q(t) = 1 - 8 t \/ 7 + 2 t^2 \/ 7$. The bound
    $1 \/ 7 approx 0.143$ is above the actual $0.132$. For $k = 3$ the
    polynomial $(1 - t)(1 - t \/ 2)(1 - t \/ 3)$ gives the bound $0$,
    and indeed $x_3 = x^*$. @fig:kr-gmres-polynomials shows the two
    polynomials.
  ] <ex:kr-gmres-bound>

  === Eigenvalue distribution and convergence

  A general matrix has many distinct eigenvalues, so
  @cor:gmres-distinct-eigenvalues rarely applies as it is. The bound
  stays informative, however, when the eigenvalues are _clustered_,
  that is, gathered in a few small regions. Suppose first that all
  eigenvalues lie in an interval $[a, b]$ with $0 < a < b$. The
  polynomial of degree one $q(t) = 1 - 2 t \/ (a + b)$ satisfies
  $q(0) = 1$ and $abs(q(t)) <= (b - a) \/ (b + a)$ on $[a, b]$. This
  is small when the interval is narrow compared with its distance
  from the origin.#extra A parabola does much better. For eigenvalues in
  $[2, 3]$, the best line gives $0.2$, while the parabola
  $q(t) = (2 (5 - 2 t)^2 - 1) \/ 49$ has $q(0) = 1$ and
  $abs(q(t)) <= 1 \/ 49 approx 0.02$ on the whole interval
  (@fig:kr-gmres-clusters).#extra So after only two steps the relative
  residual is at most $0.02 kappa(V)$, however large $n$ is. A few
  tight clusters away from $0$ are also favorable: a product with one
  factor $(1 - t \/ c_i)$ for each cluster center $c_i$ has low degree
  and is small at every eigenvalue, because each eigenvalue is close
  to the root of one of the factors.

  The unfavorable case is a cluster of eigenvalues close to $0$. Now
  the polynomial must equal $1$ at $t = 0$ and be nearly $0$ at points
  very close to $0$, so it must drop from $1$ to almost $0$ over a
  very short distance. Polynomials of low degree are smooth and cannot
  change so fast. For eigenvalues in $[0.1, 0.4]$, the best line gives
  only $0.6$ and the best parabola about $0.22$, ten times worse than
  for $[2, 3]$ (@fig:kr-gmres-clusters).#extra In such cases GMRES may
  converge slowly. Note that the size of the eigenvalues alone does not
  matter: multiplying $A$ by a nonzero constant leaves the Krylov
  subspaces unchanged and scales all eigenvalues, so the interval
  $[0.1, 0.4]$ is as hard as $[1, 4]$. What matters is the width of the
  clusters compared with their distance from the origin.#extra

  #figure(diagram(plot.plot(..fig-plot-style, x-label: $t$,
    y-label: $q(t)$, x-min: 0, x-max: 3.3, y-min: -0.4, y-max: 1.1, {
      plot.add(((0, 0), (3.3, 0)),
        style: (stroke: fig-colors.muted + 0.5pt))
      plot.add(domain: (0, 3.3), samples: 100,
        t => (2 * calc.pow(5 - 2 * t, 2) - 1) / 49,
        style: (stroke: fig-colors.primary + 1pt))
      plot.add(domain: (0, 0.5), samples: 100,
        t => (2 * calc.pow((0.5 - 2 * t) / 0.3, 2) - 1) * 9 / 41,
        style: (stroke: fig-colors.secondary + 1pt))
      plot.add(((2, 0), (2.25, 0), (2.5, 0), (2.75, 0), (3, 0)),
        mark: "o", mark-size: 0.12, style: (stroke: none),
        mark-style: (fill: fig-colors.primary,
          stroke: fig-colors.primary))
      plot.add(((0.1, 0), (0.2, 0), (0.3, 0), (0.4, 0)),
        mark: "o", mark-size: 0.12, style: (stroke: none),
        mark-style: (fill: fig-colors.secondary,
          stroke: fig-colors.secondary))
    })), caption: [Two clusters of eigenvalues (dots) and a good
    polynomial of degree two for each, with $q(0) = 1$. For the cluster
    in $[2, 3]$, far from the origin, the polynomial decreases slowly
    and stays below $1 \/ 49$ on the cluster. For the cluster in
    $[0.1, 0.4]$, near the origin, the polynomial must drop very
    steeply and still reaches values up to $9 \/ 41 approx 0.22$ on
    the cluster.]) <fig:kr-gmres-clusters>

  When the eigenvalues of $A$ are unfavorable, it is sometimes possible
  to replace the system by an equivalent one, with the same solution
  $x^*$, whose matrix has a better eigenvalue distribution: for
  instance $P A x = P b$ for a suitable invertible matrix $P$. This
  idea is called _preconditioning_ (@sec:cg-preconditioning).

  #important-box[
    For a diagonalizable $A = V D V^(-1)$, the relative GMRES residual
    after $k$ steps is at most $kappa(V)$ times the smallest possible
    maximum of $abs(q(lambda_i))$ over the eigenvalues, among the
    polynomials $q$ of degree at most $k$ with $q(0) = 1$. GMRES
    converges fast when $kappa(V)$ is moderate and such polynomials
    can be small on the whole spectrum: with $m$ distinct eigenvalues
    it is exact after $m$ steps, and it is fast when the eigenvalues
    form a few tight clusters far from $0$. Eigenvalues close to $0$
    make convergence slow.
  ]
]
