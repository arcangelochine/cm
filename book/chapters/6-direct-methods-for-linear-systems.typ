#import "../lib.typ": *

#let chapter-abstract = [
  Solving a linear system $A x = b$ is the most common task of numerical
  linear algebra. This chapter first explains when a system has no
  solution, infinitely many solutions or exactly one, and why the
  inverse matrix should never be formed to solve it. It then treats the
  systems that are easy to solve: diagonal, triangular (by forward and
  backward substitution, in $n^2$ flops) and orthogonal ones, and it
  contrasts direct and iterative methods. The core of the chapter is
  the LU factorization: we show how Gaussian elimination computes it,
  with elementary Gauss matrices that record the row operations, and
  that it costs about $2/3 n^3$ flops. Elimination can break down on a
  zero pivot and becomes inaccurate with small pivots; row exchanges,
  described by permutation matrices, fix both problems and lead to the
  factorization $P A = L U$ with partial pivoting. Finally we solve
  systems with the QR factorization and the SVD and compare the costs.
]

#chapter(
  title: "Direct Methods for Linear Systems",
  abstract: chapter-abstract,
  toc: true,
)[
  == Linear Systems <sec:ls-linear-systems>

  Many problems in science, engineering and data analysis end with the
  same question: given a matrix and a vector, find the unknown vector
  that the matrix maps to the given one. This chapter studies how to
  answer it on a computer, accurately and at a low cost.

  #definition(title: "Linear system")[
    Let $A in RR^(m times n)$ and $b in RR^m$ be given. The _linear
    system_ with _coefficient matrix_ $A$ and _right-hand side_ $b$ is
    the problem of finding the vectors $x in RR^n$ such that
    $ A x = b. $ <nonum-eq>
    Each such $x$ is a _solution_ of the system.
  ] <def:linear-system>

  Writing out the product $A x$ row by row gives $m$ scalar equations in
  the $n$ unknowns $x_1, dots, x_n$, the form usually met in school. The
  column view of the matrix--vector product (@eq:matvec-columns) gives
  a more useful picture. If $a_1, dots, a_n in RR^m$ are the columns of
  $A$, then
  $ A x = x_1 a_1 + x_2 a_2 + dots.c + x_n a_n. $ <nonum-eq>
  So solving $A x = b$ means finding the coefficients of a linear
  combination of the columns of $A$ that equals $b$. In particular, a
  solution exists if and only if $b in Im(A)$, the span of the columns.

  #example(title: "Infinitely many solutions, or none")[
    Consider
    $ A = mat(2, 0, 1; 0, 1, 1; 0, 0, 0; 0, 0, 0) in RR^(4 times 3),
      quad b = vec(4, 4, 0, 0). $ <nonum-eq>
    The vector $x = (1, 2, 2)^T$ is a solution: $A x = (2 + 2, 2 + 2, 0,
    0)^T = b$. But so are $(0, 0, 4)^T$ and $(2, 4, 0)^T$, as a direct
    check shows. In fact there are infinitely many solutions, for a
    reason explained in @prop:ls-solution-set below.

    Now keep the same $A$ and take $b = (4, 4, 1, 0)^T$. Every vector
    $A x$ has zeros in its last two entries, whatever $x$ is, because
    the last two rows of $A$ are zero. So $Im(A)$ contains only vectors
    of the form $(*, *, 0, 0)^T$, the new $b$ is not in $Im(A)$, and the
    system has no solution.
  ] <ex:ls-solution-cases>

  #proposition(title: "Solutions differ by kernel vectors")[
    Let $x$ be a solution of $A x = b$. Then $tilde(x)$ is also a
    solution if and only if $tilde(x) = x + w$ for some $w in ker(A)$.
  ] <prop:ls-solution-set>

  #proof[
    If $w in ker(A)$, then $A (x + w) = A x + A w = b + 0 = b$, so
    $x + w$ is a solution. Conversely, if $A tilde(x) = b$, then
    $w = tilde(x) - x$ satisfies $A w = b - b = 0$, so $w in ker(A)$
    and $tilde(x) = x + w$.
  ]

  In @ex:ls-solution-cases the kernel of $A$ contains $w = (1, 2,
  -2)^T$, since $A w = (2 - 2, 2 - 2, 0, 0)^T = 0$. Every multiple
  $t w$ is also in the kernel, so $x + t w$ is a solution for every
  real $t$: this is why there are infinitely many. The three solutions
  found above correspond to $t = 0$, $t = -1$ and $t = 1$.

  So a linear system has either no solution, or infinitely many, or
  exactly one. The last case is the one we want, and it is guaranteed
  when $A$ is square and invertible. Recall from @sec:la-matrix-product
  that $A in RR^(n times n)$ is invertible if there is a matrix $A^(-1)$
  with $A A^(-1) = A^(-1) A = I$. Invertibility has several equivalent
  descriptions, which we use freely in this chapter.

  #proposition(title: "Invertible matrices")[
    For a square matrix $A in RR^(n times n)$ the following statements
    are equivalent: (i) $A$ is invertible; (ii) $rank(A) = n$; (iii)
    the columns of $A$ are linearly independent; (iv) the rows of $A$
    are linearly independent; (v) $ker(A) = {0}$. If they hold, then
    for every $b in RR^n$ the system $A x = b$ has exactly one
    solution, namely $x = A^(-1) b$.
  ] <prop:ls-invertible>

  #proof[
    By @def:rank the rank is the dimension of the span of the columns,
    so (ii) and (iii) are the same statement: $n$ vectors span a space
    of dimension $n$ exactly when they are independent. A dependence
    $x_1 a_1 + dots.c + x_n a_n = 0$ with $x != 0$ is the same as a
    nonzero vector $x in ker(A)$, so (iii) and (v) are equivalent. The
    equivalence of (ii) and (iv) follows from $rank(A^T) = rank(A)$
    (shown with the SVD in @sec:svd-subspaces). If $A$ is invertible
    and $A x = 0$, then $x = A^(-1) A x = 0$, so (i) implies (v).
    Conversely, if the $n$ columns are independent, they form a basis
    of $RR^n$, so each $e_j$ is a combination of them: $A c_j = e_j$
    for some $c_j$. The matrix $C = [c_1, dots, c_n]$ satisfies
    $A C = I$; then $A (C A - I) = A C A - A = 0$, and since $ker(A) =
    {0}$ every column of $C A - I$ is zero, so also $C A = I$ and
    $C = A^(-1)$. Finally, $x = A^(-1) b$ is a solution because
    $A A^(-1) b = b$, and it is the only one by @prop:ls-solution-set,
    since the kernel is ${0}$.
  ]

  The formula $x = A^(-1) b$ is mathematically correct, but it is not
  how a linear system should be solved on a computer. Computing the
  inverse costs more than solving the system directly, and, as we will
  see when we study the stability of algorithms, it is also less
  accurate. Every serious numerical environment has a routine that
  computes the vector $A^(-1) b$ without ever forming the matrix
  $A^(-1)$. In Octave (and in MATLAB) it is the backslash operator:

  ```octave
  x = A \ b;      % solves A x = b: the right way
  x = inv(A) * b; % forms the inverse first: avoid
  ```

  In Python the same job is done by `scipy.linalg.solve`. The rest of
  this chapter explains what such routines do inside.

  #important-box[
    Never compute $A^(-1)$ explicitly to solve $A x = b$. The expression
    $A^(-1) b$ denotes the solution, not an algorithm: use a solver
    (`A \ b` in Octave) or a factorization of $A$, as described in this
    chapter.
  ]

  == Systems That Are Easy to Solve <sec:ls-easy>

  Before attacking a general matrix, we look at matrices with a special
  structure, for which the system can be solved quickly. They matter
  for their own sake, and they are the building blocks of all the
  general methods: the idea of a direct method is to reduce a general
  system to a few easy ones.

  === Diagonal matrices

  If $A = diag(a_(1 1), dots, a_(n n))$ with all $a_(i i) != 0$, the
  system $A x = b$ consists of the $n$ separate equations
  $a_(i i) x_i = b_i$, so
  $ x_i = b_i / a_(i i), quad i = 1, dots, n. $ <nonum-eq>
  Equivalently, $A^(-1) = diag(1 \/ a_(1 1), dots, 1 \/ a_(n n))$ and
  $x = A^(-1) b$. This costs $n$ divisions, that is, $O(n)$ flops. In a
  program one does not store the $n times n$ array, which would waste
  $n^2$ memory cells on zeros: one stores only the vector of the
  diagonal entries.

  === Lower triangular matrices: forward substitution

  A square matrix $L$ is _lower triangular_ if $ell_(i j) = 0$ whenever
  $i < j$, that is, all entries above the main diagonal are zero; it is
  _unit lower triangular_ if, in addition, all its diagonal entries are
  equal to $1$. (Upper triangular matrices were defined in
  @def:upper-triangular.) The determinant of a triangular matrix is the
  product of its diagonal entries, so a triangular matrix is invertible
  if and only if all its diagonal entries are nonzero.

  Let $L in RR^(n times n)$ be lower triangular and invertible. Written
  as equations, the system $L x = b$ reads
  $ ell_(1 1) x_1 &= b_1, \
    ell_(2 1) x_1 + ell_(2 2) x_2 &= b_2, \
    ell_(3 1) x_1 + ell_(3 2) x_2 + ell_(3 3) x_3 &= b_3, \
    &dots.v \
    ell_(n 1) x_1 + ell_(n 2) x_2 + dots.c + ell_(n n) x_n &= b_n. $
  <nonum-eq>
  Each equation has one more unknown than the previous one. The first
  equation contains only $x_1$, so $x_1 = b_1 \/ ell_(1 1)$. Once $x_1$
  is known, the only unknown in the second equation is $x_2$, and
  $x_2 = (b_2 - ell_(2 1) x_1) \/ ell_(2 2)$. Then the only unknown in
  the third equation is $x_3$, and so on: at step $i$ we substitute the
  values already found into equation $i$ and solve it for $x_i$,
  $ x_i = 1 / ell_(i i) (b_i - sum_(j=1)^(i-1) ell_(i j) x_j). $
  <eq:forward-substitution>
  The method is called _forward substitution_: "substitution" because
  known values are substituted into the following equations, "forward"
  because it goes from the first equation to the last.

  #algorithm(title: "Forward substitution")[
    Input: an invertible lower triangular $L in RR^(n times n)$ and
    $b in RR^n$. Output: the solution $x$ of $L x = b$.
    + For $i = 1, dots, n$:
    + #h(1em) set $s = b_i - sum_(j=1)^(i-1) ell_(i j) x_j$;
    + #h(1em) set $x_i = s \/ ell_(i i)$.
    + Return $x$.
  ] <alg:forward-substitution>

  #example(title: "Forward substitution")[
    Solve
    $ mat(2, 0, 0; 1, 3, 0; -1, 2, 4) x = vec(2, 7, 11). $ <nonum-eq>
    The first equation gives $x_1 = 2 \/ 2 = 1$. The second gives
    $x_2 = (7 - 1 dot 1) \/ 3 = 2$. The third gives
    $x_3 = (11 - (-1) dot 1 - 2 dot 2) \/ 4 = 8 \/ 4 = 2$. So
    $x = (1, 2, 2)^T$, and multiplying back confirms
    $L x = (2, 7, 11)^T$.
  ] <ex:ls-forward-substitution>

  #proposition(title: "Cost of triangular solves")[
    Forward substitution with an invertible lower triangular
    $L in RR^(n times n)$ costs exactly $n^2$ flops.
  ] <prop:ls-cost-triangular>

  #proof[
    Computing $x_i$ with @eq:forward-substitution takes $i - 1$
    multiplications, $i - 1$ subtractions and one division, so
    $2 i - 1$ flops. The total is
    $ sum_(i=1)^n (2 i - 1) = 2 dot (n (n + 1)) / 2 - n = n^2. $
    <nonum-eq>
  ]

  The identity $1 + 3 + 5 + dots.c + (2 n - 1) = n^2$ has a pleasant
  picture: start with one dot, add an L-shaped layer of three dots to
  make a $2 times 2$ square, then a layer of five dots to make a
  $3 times 3$ square, and so on (@fig:odd-squares). The cost $n^2$
  cannot be improved by much: the matrix has about $n^2 \/ 2$ entries
  that may be nonzero, and any method must at least read them.

  #figure(diagram(length: 0.7cm, {
    import cetz.draw: *
    let cols = (fig-colors.primary, fig-colors.secondary,
      fig-colors.tertiary, fig-colors.quaternary)
    for k in range(1, 5) {
      let c = cols.at(k - 1)
      // Layer k: the dots with max(i, j) = k, an L-shaped path.
      if k > 1 { line((k, 1), (k, k), (1, k), stroke: c + 0.5pt) }
      for i in range(1, k + 1) {
        circle((k, i), radius: 0.12, fill: c, stroke: none)
        circle((i, k), radius: 0.12, fill: c, stroke: none)
      }
      content((k + 0.25, k + 0.25), text(fill: c, $#(2 * k - 1)$),
        anchor: "south-west")
    }
  }), caption: [Why $1 + 3 + 5 + 7 = 4^2$: each L-shaped layer of
    $2 k - 1$ dots turns a $(k - 1) times (k - 1)$ square into a
    $k times k$ square.]) <fig:odd-squares>

  === Upper triangular matrices: backward substitution

  If $U in RR^(n times n)$ is upper triangular and invertible, the same
  idea works from the bottom up. The last equation is
  $u_(n n) x_n = b_n$, so $x_n = b_n \/ u_(n n)$. Substituting $x_n$
  into equation $n - 1$ leaves only $x_(n-1)$ unknown; substituting
  $x_(n-1)$ and $x_n$ into equation $n - 2$ gives $x_(n-2)$; and so on
  until the first equation gives $x_1$. In formulas,
  $ x_i = 1 / u_(i i) (b_i - sum_(j=i+1)^n u_(i j) x_j),
    quad i = n, n - 1, dots, 1. $ <eq:backward-substitution>
  This is _backward substitution_. The count of
  @prop:ls-cost-triangular applies with the equations taken in reverse
  order, so it also costs $n^2$ flops.

  #algorithm(title: "Backward substitution")[
    Input: an invertible upper triangular $U in RR^(n times n)$ and
    $b in RR^n$. Output: the solution $x$ of $U x = b$.
    + For $i = n, n - 1, dots, 1$:
    + #h(1em) set $s = b_i - sum_(j=i+1)^n u_(i j) x_j$;
    + #h(1em) set $x_i = s \/ u_(i i)$.
    + Return $x$.
  ] <alg:backward-substitution>

  === Orthogonal matrices

  If $Q in RR^(n times n)$ is orthogonal, then $Q^(-1) = Q^T$
  (@def:orthogonal-matrix). Multiplying $Q x = b$ on the left by $Q^T$
  gives $Q^T Q x = Q^T b$, that is,
  $ x = Q^T b. $ <nonum-eq>
  The solution costs one matrix--vector product, $2 n^2 - n$ flops by
  @prop:cost-matvec. Here using the inverse is fine, because it is
  available for free: it is just the transpose.

  The lesson of this section is that diagonal, triangular and
  orthogonal systems cost at most $O(n^2)$ flops. Keep these three
  shapes in mind: every method in the rest of the chapter turns a
  general system into a sequence of systems of these kinds.

  == Direct and Iterative Methods <sec:ls-direct-iterative>

  When $A$ has none of the special forms above, there are two families
  of methods. To choose between them, one asks two questions about the
  matrix: does it have some structure that can be exploited, and is it
  of moderate size or very large?

  _Direct methods_ are based on a factorization of $A$ into a product
  of easy matrices, such as triangular or orthogonal ones. For a matrix
  without special structure they cost $O(n^3)$ flops. In exact
  arithmetic, that is, with no rounding errors, they give the exact
  solution after a finite number of operations. This chapter is about
  them.

  _Iterative methods_ produce a sequence of approximations
  $x_0, x_1, x_2, dots$ that converges to the solution. Each iteration
  typically needs one product of $A$ with a vector, which costs $O(n^2)$
  flops for a dense matrix, plus lower-order work. So if the method
  reaches the required accuracy in far fewer than $n$ iterations, it
  is much cheaper than a direct method; an iterative method that needs
  about $n$ iterations is the wrong choice for that problem. Iterative
  methods are also attractive when a moderately accurate solution is
  enough.

  As a rule of thumb, direct methods are the method of choice for small
  and medium-sized matrices, while very large matrices call for
  iterative methods. A second kind of structure, _sparsity_ (most
  entries are zero), also changes the picture, since it makes products
  with $A$ much cheaper than $n^2$ flops. Some methods of both families
  work for every invertible matrix; others apply only to special
  classes of matrices.

  == The LU Factorization <sec:ls-lu>

  The easy cases of @sec:ls-easy suggest a strategy: write $A$ as a
  product of triangular matrices, and solve the system one triangular
  factor at a time.

  #definition(title: "LU factorization")[
    An _LU factorization_ of a square matrix $A in RR^(n times n)$ is a
    factorization
    $ A = L U, $ <nonum-eq>
    where $L in RR^(n times n)$ is unit lower triangular and
    $U in RR^(n times n)$ is upper triangular.
  ] <def:lu>

  (Requiring $L$ to have ones on the diagonal fixes a scaling freedom:
  otherwise we could multiply a column of $L$ by $2$ and divide the
  corresponding row of $U$ by $2$. Gaussian elimination, described
  next, produces exactly this form.)

  Suppose an LU factorization of $A$ is known, and we want to solve
  $A x = b$. Then $L U x = b$. If we give the vector $U x$ a name,
  $y = U x$, the system splits into two triangular systems:
  $ L y = b, quad U x = y. $ <eq:lu-solve>
  We first solve $L y = b$ for $y$ by forward substitution, and then
  $U x = y$ for $x$ by backward substitution. The order matters: the
  second system needs $y$, which comes from the first. Each solve costs
  at most $n^2$ flops (@prop:ls-cost-triangular), so the two together
  cost about $2 n^2$ flops. Computing the factorization itself, as we
  will see in @prop:lu-cost, costs about $2/3 n^3$ flops.

  #important-box[
    The work splits into an expensive part done once and a cheap part
    done for each right-hand side: computing $A = L U$ costs $O(n^3)$
    flops, and then every system $A x = b$ is solved with
    two triangular systems in $O(n^2)$ flops. When many systems share
    the same matrix $A$, the factorization is computed only once.
  ]

  == Gaussian Elimination as a Factorization <sec:ls-gaussian-elimination>

  Gaussian elimination is the familiar method that removes unknowns one
  at a time by subtracting multiples of one equation from the others.
  We now see that it computes an LU factorization: $U$ is the matrix
  left at the end of the elimination, and $L$ simply records the
  multiples that were used. We start with an example.

  #example(title: "Gaussian elimination on a 3 by 3 matrix")[
    Let
    $ A = mat(2, 1, -1; 1, 0, 2; -4, 3, 2). $ <nonum-eq>
    _Step 1._ The _pivot_ is the entry $a_(1 1) = 2$: we use the first
    row to create zeros below it in the first column. We subtract
    $1/2$ times row 1 from row 2, and $-2$ times row 1 from row 3 (that
    is, we add twice row 1):
    $ A_1 = mat(2, 1, -1; 0, -1/2, 5/2; 0, 5, 0). $ <nonum-eq>
    _Step 2._ The new pivot is the entry $-1/2$ in position $(2, 2)$. To
    create a zero below it we subtract $-10$ times row 2 from row 3
    (that is, we add ten times row 2), since $5 - (-10)(-1/2) = 0$:
    $ U = mat(2, 1, -1; 0, -1/2, 5/2; 0, 0, 25). $ <nonum-eq>
    The result is upper triangular. The numbers we multiplied the pivot
    rows by, $1/2$, $-2$ and $-10$, are the _multipliers_. Placing them
    below the diagonal of the identity, in the position of the entry
    they eliminated, gives
    $ L = mat(1, 0, 0; 1/2, 1, 0; -2, -10, 1), $ <nonum-eq>
    and a direct multiplication confirms that $L U = A$.
  ] <ex:ls-lu-3x3>

  To see why this works in general, we write each elimination step as a
  matrix product. Multiplying $A$ on the left by a matrix acts on the
  rows of $A$: row $i$ of $E A$ is the combination of the rows of $A$
  with coefficients taken from row $i$ of $E$. In the example, step 1
  leaves row 1 unchanged, replaces row 2 by $-1/2$ row 1 $+$ row 2, and
  row 3 by $2$ row 1 $+$ row 3. So $A_1 = E_1 A$ with
  $ E_1 = mat(1, 0, 0; -1/2, 1, 0; 2, 0, 1), $ <nonum-eq>
  and similarly $U = E_2 A_1 = E_2 E_1 A$ with
  $ E_2 = mat(1, 0, 0; 0, 1, 0; 0, 10, 1). $ <nonum-eq>
  Matrices of this kind have a name.

  #definition(title: "Elementary Gauss matrix")[
    Let $1 <= k <= n - 1$ and let $ell_k = (0, dots, 0, ell_(k+1, k),
    dots, ell_(n k))^T in RR^n$ be a vector whose first $k$ entries are
    zero. The _elementary Gauss matrix_ associated with $ell_k$ is
    $ E_k = I - ell_k e_k^T. $ <eq:gauss-matrix>
    It is the identity with the entries $-ell_(i k)$, $i > k$, placed
    below the diagonal in column $k$.
  ] <def:gauss-matrix>

  Multiplying by $E_k$ subtracts $ell_(i k)$ times row $k$ from row
  $i$, for every $i > k$, and leaves rows $1, dots, k$ unchanged. In
  the example, $ell_1 = (0, 1/2, -2)^T$ and $ell_2 = (0, 0, -10)^T$. To
  obtain $A = L U$ from $U = E_2 E_1 A$ we need the inverses of the
  Gauss matrices, and these turn out to be trivial to compute.

  #proposition(title: "Inverses and products of Gauss matrices")[
    Let $E_k = I - ell_k e_k^T$ be elementary Gauss matrices, for
    $k = 1, dots, n - 1$. Then (i) $E_k^(-1) = I + ell_k e_k^T$, that
    is, the inverse is obtained by changing the signs of the entries
    below the diagonal; and (ii)
    $ E_1^(-1) E_2^(-1) dots.c E_(n-1)^(-1)
      = I + sum_(k=1)^(n-1) ell_k e_k^T, $ <nonum-eq>
    the unit lower triangular matrix whose column $k$ below the
    diagonal contains the entries of $ell_k$.
  ] <prop:gauss-matrix-inverse>

  #proof[
    The key fact is that $e_j^T ell_k = 0$ whenever $j <= k$, because
    $e_j^T ell_k$ is entry $j$ of $ell_k$, and the first $k$ entries of
    $ell_k$ are zero.

    (i) We multiply and expand:
    $ (I - ell_k e_k^T)(I + ell_k e_k^T)
      = I - ell_k e_k^T + ell_k e_k^T - ell_k (e_k^T ell_k) e_k^T
      = I, $ <nonum-eq>
    since $e_k^T ell_k = 0$. So $I + ell_k e_k^T$ is the inverse.

    (ii) We show by induction on $m$ that
    $E_1^(-1) dots.c E_m^(-1) = I + sum_(k=1)^m ell_k e_k^T$. For
    $m = 1$ this is part (i). If it holds for $m - 1$, then
    $ (I + sum_(k=1)^(m-1) ell_k e_k^T)(I + ell_m e_m^T)
      = I + sum_(k=1)^(m-1) ell_k e_k^T + ell_m e_m^T
        + sum_(k=1)^(m-1) ell_k (e_k^T ell_m) e_m^T. $ <nonum-eq>
    In the last sum $k < m$, so $e_k^T ell_m = 0$ and the sum vanishes.
    This is the claim for $m$; for $m = n - 1$ it is (ii).
  ]

  Be careful with the order of the factors. From $U = E_2 E_1 A$ we get
  $A = (E_2 E_1)^(-1) U = E_1^(-1) E_2^(-1) U$, because the inverse of
  a product is the product of the inverses in the reverse order
  (@prop:transpose-inverse-product). Part (ii) of
  @prop:gauss-matrix-inverse says that this product, in this order,
  needs no computation: in the example
  $ E_1^(-1) = mat(1, 0, 0; 1/2, 1, 0; -2, 0, 1), quad
    E_2^(-1) = mat(1, 0, 0; 0, 1, 0; 0, -10, 1), quad
    E_1^(-1) E_2^(-1) = mat(1, 0, 0; 1/2, 1, 0; -2, -10, 1) = L. $
  <nonum-eq>
  (The product in the other order, $E_2^(-1) E_1^(-1)$, has the entry
  $-7$ instead of $-2$ in position $(3, 1)$, so it is not $L$.)

  === The general algorithm

  For a general $A in RR^(n times n)$, step $k$ of Gaussian elimination
  uses the pivot in position $(k, k)$ of the current matrix. For each
  row $i > k$ it computes the multiplier
  $ell_(i k) = a_(i k) \/ a_(k k)$ and subtracts $ell_(i k)$ times row
  $k$ from row $i$, which creates a zero in position $(i, k)$. After
  $n - 1$ steps,
  $ U = E_(n-1) dots.c E_2 E_1 A, quad
    A = E_1^(-1) E_2^(-1) dots.c E_(n-1)^(-1) U = L U, $ <nonum-eq>
  where, by @prop:gauss-matrix-inverse, $L$ is unit lower triangular
  with the multiplier $ell_(i k)$ in position $(i, k)$.

  In practice no Gauss matrix is ever formed. The matrix $A$ is
  transformed step by step into $U$, and $L$ is filled in column by
  column, one column per step. Since the entries that become zero are
  exactly the positions where the multipliers go, $L$ can even be
  stored in the lower part of the same array: the algorithm works _in
  place_, with no extra memory.

  #algorithm(title: "LU factorization by Gaussian elimination")[
    Input: $A in RR^(n times n)$ such that no zero pivot occurs.
    Output: $U$ in the upper triangle of $A$ and the multipliers
    $ell_(i k)$ (the entries of $L$ below the diagonal) in the strict
    lower triangle.
    + For $k = 1, dots, n - 1$:
    + #h(1em) for $i = k + 1, dots, n$:
    + #h(2em) set $ell_(i k) = a_(i k) \/ a_(k k)$ and store it in
      position $(i, k)$;
    + #h(2em) for $j = k + 1, dots, n$, set
      $a_(i j) = a_(i j) - ell_(i k) a_(k j)$.
  ] <alg:lu>

  #proposition(title: "Cost of the LU factorization")[
    @alg:lu costs $2/3 n^3 + O(n^2)$ flops.
  ] <prop:lu-cost>

  #proof[
    At step $k$ there are $n - k$ rows below the pivot. For each of
    them the algorithm computes one multiplier (one division) and
    updates $n - k$ entries, with one multiplication and one
    subtraction each. So step $k$ costs $(n - k) + 2 (n - k)^2$ flops.
    The first step costs about $2 n^2$, the next about $2 (n - 1)^2$,
    and so on. Summing over $k$ and writing $j = n - k$,
    $ sum_(j=1)^(n-1) (j + 2 j^2)
      = ((n - 1) n) / 2 + ((n - 1) n (2 n - 1)) / 3
      = 2/3 n^3 + O(n^2). $ <nonum-eq>
  ]

  So solving a system with a dense matrix by LU costs about $2/3 n^3$
  flops for the factorization plus $2 n^2$ for the two triangular
  solves: the factorization dominates. The cubic growth sets a
  practical limit: doubling $n$ multiplies the time by eight. On an
  ordinary laptop, dense systems up to a size of roughly $5000$ to
  $8000$ are practical, but not much larger ones. In exact
  arithmetic the computed solution is exact; what happens with rounding
  errors is the subject of the next section.

  == Pivoting <sec:ls-pivoting>

  === Zero pivots and row exchanges

  @alg:lu divides by the pivot $a_(k k)$, so it breaks down if a pivot
  is zero. This can happen even for an invertible matrix. For example,
  $ A = mat(0, 1, 2; 3, 4, 5; 6, 7, 9) $ <nonum-eq>
  is invertible ($det(A) = -3$), but elimination is stuck at the first
  step: no multiple of the first row can remove the entries $3$ and $6$
  below a zero.

  The remedy is simple. The rows of $A x = b$ are equations, and the
  order in which equations are written does not change the solutions.
  If we exchange the first two equations, that is, the first two rows
  of $A$ and the first two entries of $b$, we get the equivalent system
  $ mat(3, 4, 5; 0, 1, 2; 6, 7, 9) vec(x_1, x_2, x_3)
    = vec(b_2, b_1, b_3), $ <nonum-eq>
  whose first pivot is $3 != 0$. If a zero pivot appears at a later
  step $k$, we exchange row $k$ with a row below it that has a nonzero
  entry in column $k$. Row exchanges are described by matrices too.

  #definition(title: "Permutation matrix")[
    A _permutation matrix_ $P in RR^(n times n)$ is a matrix obtained by
    reordering the rows of the identity $I_n$. Equivalently, every row
    and every column of $P$ contains exactly one entry equal to $1$,
    and all other entries are $0$.
  ] <def:permutation-matrix>

  If row $i$ of $P$ is $e_(pi(i))^T$, then row $i$ of $P A$ is row
  $pi(i)$ of $A$: multiplying on the left reorders the rows of $A$ in
  the same way as the rows of $I$. Multiplying on the right, $A P$,
  reorders the columns of $A$. For instance,
  $ P = mat(0, 1, 0; 1, 0, 0; 0, 0, 1) $ <nonum-eq>
  exchanges the first two rows: $P A$ is the matrix of the reordered
  system above. The columns of $P$ are orthonormal, so every permutation
  matrix is orthogonal and $P^(-1) = P^T$.

  #theorem(title: "LU factorization with row exchanges")[
    For every invertible $A in RR^(n times n)$ there exist a permutation
    matrix $P$, a unit lower triangular matrix $L$ and an upper
    triangular matrix $U$ such that
    $ P A = L U. $ <eq:plu>
  ] <thm:plu-existence>

  #proof[
    We give a sketch. The main point is that, for an invertible matrix,
    a nonzero pivot can always be found by a row exchange. Suppose that
    $k - 1$ elimination steps (with exchanges) have been done, and call
    $tilde(A)$ the current matrix. It is the product of $A$ with Gauss
    and permutation matrices, all invertible, so $tilde(A)$ is
    invertible. Its first $k - 1$ columns have zeros below the
    diagonal. If column $k$ also had zeros in all rows $k, dots, n$,
    then the first $k$ columns of $tilde(A)$ would all lie in the
    subspace of vectors whose entries $k, dots, n$ are zero. That
    subspace has dimension $k - 1$, so $k$ vectors in it are linearly
    dependent, and $tilde(A)$ would not be invertible. Hence some row
    $i >= k$ has a nonzero entry in column $k$, and exchanging it with
    row $k$ allows the step to proceed. The remaining part of the
    proof, which we omit, is bookkeeping: one checks that an exchange
    performed at step $k$ can be moved to the beginning, provided the
    multipliers already stored in the two rows are exchanged too. The
    result is the same as running @alg:lu without exchanges on $P A$,
    where $P$ collects all the exchanges.
  ]

  An LU factorization of $A$ itself may not exist, as the example with
  $a_(1 1) = 0$ shows: if $A = L U$, then
  $u_(1 1) = ell_(1 1) u_(1 1) = a_(1 1) = 0$, so $U$ would be singular,
  and then so would $A = L U$. But up to a reordering of the rows
  it always exists, and this is all we need. Since $P$ is invertible,
  $A x = b$ is equivalent to $P A x = P b$, which is the same system
  with the equations reordered. With @eq:plu it becomes $L U x = P b$,
  and as in @eq:lu-solve we solve
  $ L y = P b, quad U x = y. $ <nonum-eq>
  Computing $P b$ costs nothing: it only reorders the entries of $b$.

  === Small pivots

  Exchanging rows is useful even when no pivot is exactly zero.
  Consider the matrix
  $ A = mat(10^(-10), 1, 2; 1, 4, 5; 6, 7, 8), $ <nonum-eq>
  which is invertible, and whose first pivot $10^(-10)$ is tiny but
  nonzero. Elimination without exchanges uses the multipliers
  $ell_(2 1) = 10^10$ and $ell_(3 1) = 6 dot 10^10$, and after the
  first step
  $ A_1 = mat(10^(-10), 1, 2; 0, 4 - 10^10, 5 - 2 dot 10^10;
    0, 7 - 6 dot 10^10, 8 - 12 dot 10^10). $ <nonum-eq>
  A tiny pivot is followed by huge entries. The pivots are the diagonal
  entries of $U$, so the factors $L$ and $U$ have entries of order
  $10^10$, even though all entries of $A$ are at most $8$.

  Why is this bad? A computer does not work in exact arithmetic: it
  stores numbers in floating point, for instance in double precision,
  and rounds the result of each operation. The size of these rounding
  errors is measured by the _machine precision_ $u$, about $10^(-16)$
  for double precision; floating-point arithmetic is studied in detail
  later. For Gaussian elimination one can prove the following result,
  which we state without proof.

  #proposition(title: "Backward error of Gaussian elimination")[
    Let $tilde(L)$ and $tilde(U)$ be the factors computed by @alg:lu in
    floating-point arithmetic with machine precision $u$. Then they are
    the exact LU factors of a nearby matrix: $tilde(L) tilde(U) =
    tilde(A)$ with
    $ norm(A - tilde(A)) <= c_n norm(tilde(L)) norm(tilde(U)) u, $
    <eq:lu-backward-error>
    where $c_n$ is a modest constant that depends only on $n$.
  ] <prop:lu-backward-error>

  In words, the computed factors are exact for a slightly perturbed
  matrix, and the perturbation is small _only if_ $norm(tilde(L))$ and
  $norm(tilde(U))$ are not large compared with $norm(A)$. In the
  example the product $norm(tilde(L)) norm(tilde(U))$ exceeds $10^20$,
  so the bound allows a perturbation of size $10^4 c_n$ or more, much
  larger than the entries of $A$: the bound is useless, and in practice
  the factors are inaccurate. Indeed, if we take $b = A (1, 1, 1)^T$ and
  solve $A x = b$ in double precision with this LU factorization, the
  computed solution has errors of about $10^(-6)$ to $10^(-5)$ in each
  entry, instead of about $10^(-16)$. With $10^(-20)$ in place of
  $10^(-10)$, the computed $U$ even has $u_(3 3) = 0$ and the method
  fails completely. The goal is therefore clear: the factors $L$ and
  $U$ should not have large entries.

  === Partial pivoting

  The strategy that achieves this in practice is _partial pivoting_:
  at each step of Gaussian elimination, among the rows that have not
  been used as pivot rows yet, choose the one whose entry in the
  current column has the largest absolute value, and exchange it with
  the current row. Then every multiplier satisfies $abs(ell_(i k)) <= 1$,
  because it is an entry of the column divided by the largest entry
  (in absolute value) of the same column. In the small-pivot example
  the first pivot would be $6$, not $10^(-10)$.

  #algorithm(title: "LU factorization with partial pivoting")[
    Input: an invertible $A in RR^(n times n)$. Output: $U$ and the
    multipliers of $L$ stored in $A$, and the row order that defines
    $P$, with $P A = L U$.
    + For $k = 1, dots, n - 1$:
    + #h(1em) find $r >= k$ such that $abs(a_(r k))$ is the largest
      among $abs(a_(k k)), dots, abs(a_(n k))$;
    + #h(1em) exchange rows $k$ and $r$ of the whole array (including
      the multipliers already stored) and record the exchange;
    + #h(1em) perform step $k$ of @alg:lu.
  ] <alg:lu-partial-pivoting>

  The search for the largest entry scans part of one column, which
  costs $O(n)$ comparisons per step and $O(n^2)$ in total: negligible
  next to the $2/3 n^3$ flops of the elimination. The gain in accuracy
  is large, and this is the algorithm used in practice by standard
  solvers.

  #example(title: "Partial pivoting on a 3 by 3 matrix")[
    We repeat @ex:ls-lu-3x3 with partial pivoting, on
    $ A = mat(2, 1, -1; 1, 0, 2; -4, 3, 2). $ <nonum-eq>
    _Step 1._ In the first column the largest entry in absolute value
    is $-4$, in row 3, so row 3 becomes the pivot row. The multipliers
    are $2 \/ (-4) = -1/2$ for the old row 1 and $1 \/ (-4) = -1/4$ for
    the old row 2. Adding $1/2$ of the pivot row to the old row 1 gives
    $(0, 5/2, 0)$; adding $1/4$ of it to the old row 2 gives
    $(0, 3/4, 5/2)$.

    _Step 2._ The candidate pivots are $5/2$ (old row 1) and $3/4$ (old
    row 2). The larger is $5/2$, so the old row 1 is the next pivot row.
    The multiplier is $(3/4) \/ (5/2) = 3/10$, and the old row 2 becomes
    $(0, 3/4, 5/2) - 3/10 (0, 5/2, 0) = (0, 0, 5/2)$.

    The rows were used in the order 3, 1, 2. So the result is the plain
    LU factorization of the reordered matrix $P A$:
    $ P = mat(0, 0, 1; 1, 0, 0; 0, 1, 0), quad
      L = mat(1, 0, 0; -1/2, 1, 0; -1/4, 3/10, 1), quad
      U = mat(-4, 3, 2; 0, 5/2, 0; 0, 0, 5/2), $ <nonum-eq>
    and one checks that $L U = P A$. All multipliers are at most $1$ in
    absolute value. Without pivoting, @ex:ls-lu-3x3 had a multiplier
    $-10$ and a pivot $25$; here the largest entries of $L$ and $U$ are
    smaller.
  ] <ex:ls-partial-pivoting>

  #warning-box[
    Partial pivoting keeps the entries of $L$ bounded by $1$, but it
    does not fully control $U$. There exist matrices for which the
    entries of $U$ grow like $2^k$ during the elimination, so that the
    last pivot can be $2^(n-1)$ times larger than the largest entry of
    $A$. Such matrices are extremely rare in practice. When this growth
    is a concern, one can use _complete pivoting_: at each step, look
    for the largest entry in the whole remaining submatrix and exchange
    both rows and columns to bring it to the pivot position. This gives
    $P A Q = L U$ with two permutation matrices, at the price of a much
    more expensive search ($O(n^3)$ comparisons in total).
  ]

  #remark(title: "Singular matrices")[
    Everything in this chapter assumes that $A$ is invertible, and in
    applications one should know that this is the case before solving a
    system in this way. Elimination with row exchanges can still be
    carried out on a singular matrix: at some step all candidate pivots
    are zero, the step is skipped, and $U$ has a zero on its diagonal.
    The resulting factorization can be used to decide whether $b$ lies
    in $Im(A)$ and to describe $ker(A)$, and hence all solutions
    (@prop:ls-solution-set). Often, however, a system with a singular
    or rectangular matrix is better reformulated as a different
    problem, solved by different algorithms.
  ]

  == Solving Systems with Other Factorizations <sec:ls-other-factorizations>

  The LU factorization is not the only one that makes systems easy. In
  @thm:qr-existence and @thm:svd-existence we met two factorizations
  whose factors are orthogonal, triangular or diagonal. Suppose that
  one of them has already been computed for an invertible
  $A in RR^(n times n)$. Can we use it to solve $A x = b$, without going
  back to $A$?

  #proposition(title: "Solving with the QR factorization")[
    Let $A = Q R$ be invertible, with $Q$ orthogonal and $R$ upper
    triangular. Then the solution of $A x = b$ is the solution of the
    upper triangular system
    $ R x = Q^T b. $ <eq:ls-qr-solve>
    Computing $Q^T b$ and then solving by backward substitution costs
    about $3 n^2$ flops.
  ] <prop:ls-solve-qr>

  #proof[
    Multiply $Q R x = b$ on the left by $Q^T$ and use $Q^T Q = I$. The
    matrix $R$ is invertible, because $R = Q^T A$ is a product of
    invertible matrices, so backward substitution applies. The product
    $Q^T b$ costs $2 n^2 - n$ flops (@prop:cost-matvec) and backward
    substitution $n^2$ flops.
  ]

  #proposition(title: "Solving with the SVD")[
    Let $A = U Sigma V^T$ be the SVD of an invertible $A in RR^(n times
    n)$, so that $sigma_n > 0$. Then
    $ x = V Sigma^(-1) U^T b. $ <eq:ls-svd-solve>
    It is computed in three steps: $c = U^T b$; $d_i = c_i \/ sigma_i$
    for $i = 1, dots, n$; $x = V d$. The cost is about $4 n^2$ flops.
  ] <prop:ls-solve-svd>

  #proof[
    By @prop:transpose-inverse-product,
    $A^(-1) = (V^T)^(-1) Sigma^(-1) U^(-1) = V Sigma^(-1) U^T$, since
    $U$ and $V$ are orthogonal. So $x = A^(-1) b = V Sigma^(-1) U^T b$.
    This is a formula, not yet an algorithm; we evaluate it from right
    to left, as matrix--vector products, and never form a matrix
    product. The two products with $U^T$ and $V$ cost about $2 n^2$
    flops each, and multiplying by the diagonal matrix $Sigma^(-1)$
    means dividing entry $i$ by $sigma_i$, which costs $n$ flops.
  ]

  These two results illustrate a general principle: once $A$ has been
  written as a product of diagonal, triangular and orthogonal factors,
  a linear system costs only $O(n^2)$ flops. Which factorization should
  we compute, then? All of them cost $O(n^3)$ flops for a dense matrix,
  but the constants differ, as @tab:ls-factorization-costs shows. The QR
  factorization costs about twice as much as LU, and the SVD is more
  expensive still. A constant factor does not change the growth rate,
  but it does change the running time, and this is why LU (with partial
  pivoting) is the standard choice for solving square linear systems.

  #figure(
    table(
      columns: 3,
      align: (left, left, left),
      table.header([Factorization], [Cost to compute], [Cost per solve]),
      [$P A = L U$ (@thm:plu-existence)], [$2/3 n^3$], [$2 n^2$],
      [$A = Q R$ (@sec:qr-algorithm)], [$4/3 n^3$], [$3 n^2$],
      [$A = U Sigma V^T$ (@def:svd)], [$O(n^3)$, larger constant],
      [$4 n^2$],
    ),
    caption: [Leading costs, in flops, of using a factorization of a
      dense invertible $A in RR^(n times n)$ to solve $A x = b$.],
  ) <tab:ls-factorization-costs>

  When $A$ has more structure, for instance when it is symmetric or
  symmetric positive definite, Gaussian elimination can exploit it and
  becomes cheaper still. This is the next topic.
]
