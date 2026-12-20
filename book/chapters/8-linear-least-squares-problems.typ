#import "../lib.typ": *

#let chapter-abstract = [
  Many problems ask for a solution of a linear system $A x = b$ that does
  not exist: the matrix is tall, with more equations than unknowns, and
  $b$ is not a combination of its columns. A linear least squares problem
  asks instead for the vector $x$ that makes the residual $A x - b$ as
  short as possible in the Euclidean norm. This chapter defines the
  problem, with examples from diets, salaries and polynomial fitting,
  and derives three algorithms. The normal equations
  $A^T A x = A^T b$, solved with Cholesky, are cheap but can lose
  accuracy; the thin QR factorization is the standard choice. Both are
  explained by one picture: $A x$ is the orthogonal projection of $b$
  onto the image of $A$. The SVD works for every matrix, also without
  full column rank, and gives the minimum-norm solution $A^dagger b$.
  Finally, we see why tiny singular values make solutions unreliable,
  and how Tikhonov regularization cures this.
]

#chapter(
  title: "Linear Least Squares Problems",
  abstract: chapter-abstract,
  toc: true,
)[
  == The Least Squares Problem <sec:lsq-problem>

  In @sec:ls-linear-systems we studied linear systems $A x = b$ with a
  square, invertible matrix $A$: for every right-hand side $b$ the
  solution exists and is unique. Many practical problems do not have
  this form. Often we have many more equations than unknowns, because
  we collect many measurements to determine a few parameters. Then
  $A$ is tall, and in general no vector $x$ satisfies all the equations
  at the same time. The same can happen with a square matrix that is
  not invertible. In these cases we cannot solve the system, but we
  can try to do as well as possible: we look for the $x$ that makes the
  error $A x - b$ as small as possible.

  This idea contains the linear system as a special case. The norm
  $norm(A x - b)_2$ is never negative, and it is zero exactly when
  $A x = b$. So solving a system is the same as making this norm zero;
  when zero cannot be reached, we make it as small as possible.

  #definition(title: "Linear least squares problem")[
    Let $A in RR^(m times n)$ and $b in RR^m$ be given. The _linear least
    squares problem_ is
    $ min_(x in RR^n) norm(A x - b)_2. $ <eq:lsq-problem>
    A vector $x^*$ that attains the minimum is a _solution_ of the
    problem. For any $x$, the vector $r = A x - b in RR^m$ is the
    _residual_ of $x$.
  ] <def:least-squares>

  The problem can be written with or without the square. Since the norm
  is non-negative, and $t |-> t^2$ is increasing for $t >= 0$, a vector
  minimizes $norm(A x - b)_2$ if and only if it minimizes
  $ norm(A x - b)_2^2 = sum_(i=1)^m (a_(i 1) x_1 + dots.c + a_(i n) x_n
    - b_i)^2, $ <nonum-eq>
  where we wrote $a_(i j)$ for the entries of $A$. So the two problems
  have the same solutions, and the two minimum values differ only by a
  square. The squared form explains the name: each equation
  $a_(i 1) x_1 + dots.c + a_(i n) x_n = b_i$ may not hold exactly, so we
  measure its error, square it so that it is non-negative, and add up
  the squares of the errors of all the equations. A solution makes this
  total _sum of squares_ as small as possible. In this book we use both
  forms, whichever is more convenient.

  The word "linear" refers to the parameters: the vector $A x - b$
  depends linearly on $x$ (up to the constant vector $b$). Linear least
  squares problems are much easier to solve than _nonlinear_ ones,
  where the error depends on the parameters in a more complicated way.
  In applications the matrix is usually very tall, with $m$ much larger
  than $n$: this is the typical shape of a least squares problem, not an
  exception.

  #example(title: "A target that cannot be reached")[
    Consider the vectors
    $ a_1 = vec(2, 0, 0, 0), quad a_2 = vec(0, 1, 0, 0), quad
      a_3 = vec(1, 1, 0, 0), quad b = vec(4, 4, 1, 2). $ <nonum-eq>
    Is $b$ a linear combination $x_1 a_1 + x_2 a_2 + x_3 a_3$? No: every
    combination of $a_1, a_2, a_3$ has zeros in its third and fourth
    components, while $b$ does not. With $A = [a_1, a_2, a_3] in
    RR^(4 times 3)$, the system $A x = b$ has no solution, and we
    consider the least squares problem instead.

    The image $Im(A)$ contains exactly the vectors of the form
    $(z_1, z_2, 0, 0)^T$, because $a_1$ and $a_2$ already give any
    values in the first two components. Whatever $x$ we choose, the last
    two components of the residual are $-1$ and $-2$. The best we can do
    is to match the first two components exactly. For example,
    $x = (0, 0, 4)^T$ gives $A x = (4, 4, 0, 0)^T$ and the residual
    $r = (0, 0, -1, -2)^T$, with $norm(r)_2 = sqrt(5)$. This is optimal,
    because no residual can have a smaller norm. But $x = (2, 4, 0)^T$
    gives the same $A x$ and the same residual, so it is a solution as
    well. In fact there are infinitely many solutions: $a_3 =
    1/2 a_1 + a_2$, so $rank(A) = 2$, and we can add to any solution a
    multiple of $(1, 2, -2)^T in ker(A)$ without changing $A x$.
  ] <ex:lsq-unreachable>

  This small example already shows the two new features of least
  squares problems compared with square invertible systems: the minimum
  of the residual norm may be positive, and the solution may not be
  unique. Software routines for least squares, when several solutions
  exist, return the one with the smallest norm; for the example above
  this is $x = (8\/9, 16\/9, 20\/9)^T$. In Octave, `A \ b` solves a least
  squares problem with a tall matrix of full column rank (see
  @sec:lsq-full-rank), and the minimum-norm solution is given by
  `pinv(A) * b`, which uses the pseudo-inverse of @def:pseudo-inverse.
  We explain this choice in @sec:lsq-svd, where we study problems
  whose matrix does not have full column rank. Until then, the
  algorithms of this chapter assume full column rank, and then the
  solution is unique.

  == Examples of Least Squares Problems <sec:lsq-examples>

  Least squares problems appear whenever we fit a model with a few
  parameters to many data. We see three examples, from the simplest to
  the most common in practice.

  === A diet problem

  #example(title: "Balancing a diet with two foods")[
    Suppose that only two foods are available. Per $100$ grams, food 1
    contains $30$ g of carbohydrates, $0$ g of fat and $2$ g of
    protein, and food 2 contains $40$ g of carbohydrates, $50$ g of fat
    and $10$ g of protein. We would like a diet with $40$ units of
    carbohydrates, $20$ of fat and $40$ of protein. Let $x_1$ and $x_2$
    be the amounts of the two foods, in units of $100$ g. The wishes
    are three equations in two unknowns:
    $ 30 x_1 + 40 x_2 = 40, quad 50 x_2 = 20, quad 2 x_1 + 10 x_2 = 40,
    $ <nonum-eq>
    that is, $A x = b$ with
    $ A = mat(30, 40; 0, 50; 2, 10), quad b = vec(40, 20, 40). $
    <nonum-eq>
    The second equation forces $x_2 = 0.4$, and then the first gives
    $x_1 = 0.8$ and the third $x_1 = 18$: the system has no solution.
    The least squares problem minimizes the sum of the squared errors
    $ (30 x_1 + 40 x_2 - 40)^2 + (50 x_2 - 20)^2
      + (2 x_1 + 10 x_2 - 40)^2. $ <nonum-eq>
    Its solution, computed in @ex:lsq-diet-normal, is
    $x^* approx (0.743, 0.498)^T$. The residual is
    $r = A x^* - b approx (2.24, 4.92, -33.53)^T$, with norm about
    $33.96$. The two foods give only about $6.5$ units of protein
    instead of $40$: even the best diet is far from the target.
  ] <ex:lsq-diet>

  #important-box[
    When you solve a least squares problem, look at two things: the
    solution $x^*$, which gives the quantities you want, and the
    residual $A x^* - b$, whose norm is the minimum value. A large
    residual means that the model cannot describe the data well, even
    with the best parameters.
  ]

  === Fitting a linear model to data

  #example(title: "Estimating salaries from performance")[
    Suppose that we have data on about $400$ basketball players over
    one season: for player $i$, the number of rebounds $g_i$, of fouls
    $f_i$ and of points $p_i$, and the salary $s_i$. A very simple model
    assumes that the salary is roughly a linear combination of the
    three statistics:
    $ s_i approx x_1 g_i + x_2 f_i + x_3 p_i, quad i = 1, dots, 400, $
    <nonum-eq>
    with unknown coefficients $x_1, x_2, x_3$. These are $400$ equations
    in $3$ unknowns. We compute the coefficients by solving
    $ min_(x in RR^3) norm(A x - s)_2, quad
      A = mat(g_1, f_1, p_1; g_2, f_2, p_2; dots.v, dots.v, dots.v;
        g_400, f_400, p_400), $ <nonum-eq>
    a least squares problem with a $400 times 3$ matrix. We expect
    $x_1 > 0$ and $x_3 > 0$, since more rebounds and points should mean
    a higher salary, and $x_2 < 0$, since fouls hurt the team; on real
    data the computed coefficients have exactly these signs.

    The residual $r = A x^* - s$ is useful too. Its entry $r_i$ is the
    difference between the salary predicted by the model and the actual
    salary of player $i$. A large positive $r_i$ means that player $i$
    earns much less than the model predicts: the player looks
    underpaid. A large negative $r_i$ suggests the opposite. Of course
    the model ignores many factors, so these are hints, not
    conclusions.
  ] <ex:lsq-salary>

  === Polynomial fitting

  The most classical example is fitting a curve to points in the plane.
  We are given $m$ data points $(t_1, y_1), dots, (t_m, y_m)$, and we
  look for the polynomial of degree at most $3$,
  $ p(t) = c_1 t^3 + c_2 t^2 + c_3 t + c_4, $ <nonum-eq>
  that best describes them. Ideally, $p(t_i) = y_i$ for every $i$,
  that is,
  $ c_1 t_i^3 + c_2 t_i^2 + c_3 t_i + c_4 = y_i, quad i = 1, dots, m. $
  <nonum-eq>
  These are $m$ equations in only $4$ unknowns $c_1, dots, c_4$. When
  there are many data points, it is very unlikely that one cubic passes
  through all of them, so we minimize the sum of squared errors
  $sum_(i=1)^m (c_1 t_i^3 + c_2 t_i^2 + c_3 t_i + c_4 - y_i)^2$
  instead. Row $i$ of the equations is row $i$ of a matrix–vector
  product, so this is the least squares problem
  $ min_(c in RR^4) norm(V c - y)_2, quad
    V = mat(t_1^3, t_1^2, t_1, 1; t_2^3, t_2^2, t_2, 1;
      dots.v, dots.v, dots.v, dots.v; t_m^3, t_m^2, t_m, 1), quad
    y = vec(y_1, y_2, dots.v, y_m). $ <eq:lsq-vandermonde>
  The matrix $V in RR^(m times 4)$, whose columns are powers of the
  points $t_i$, is called a _Vandermonde matrix_. It is very tall: here
  the typical shape of least squares problems appears naturally. For a
  polynomial of degree at most $d$ we use the $d + 1$ columns
  $t_i^d, dots, t_i, 1$; for instance, for a parabola we simply remove
  the first column of $V$ and the coefficient $c_1$.

  #important-box[
    Polynomial fitting is a _linear_ least squares problem, although
    the polynomial $p(t)$ is a nonlinear function of $t$. What matters
    is that the residual depends linearly on the unknown coefficients.
    The nonlinearity is hidden in the matrix $V$, which contains the
    powers of the data points.
  ]

  #example(title: "Fitting a cubic to noisy data")[
    We generate $m = 25$ points $t_i$ equally spaced in $[-8, 8]$, take
    $y_i = p(t_i) + epsilon_i$ with the cubic
    $p(t) = 0.02 t^3 - t + 1$, and add random errors $epsilon_i$ of size
    about $1$, so that the points do not lie on the curve. Solving
    @eq:lsq-vandermonde gives the coefficients
    $ c^* approx (0.0179, 0.0023, -0.880, 0.899)^T, $ <nonum-eq>
    close to the coefficients $(0.02, 0, -1, 1)^T$ of $p$.
    @fig:lsq-polyfit shows the data and the fitted cubic. With more
    points the errors average out further and the coefficients get
    closer to the true ones: with $100$ points they are typically
    accurate to about one more digit. The following Octave code
    generates the data and solves the problem:
  ] <ex:lsq-polyfit>

  ```octave
  m = 25;
  t = linspace(-8, 8, m)';                 % column of points
  y = 0.02 * t.^3 - t + 1 + randn(m, 1);   % noisy data
  V = [t.^3, t.^2, t, ones(m, 1)];         % Vandermonde matrix
  c = V \ y                                % least squares solution
  ```

  The operator `\`, which solves square systems as in
  @sec:ls-linear-systems, solves the least squares problem when the
  matrix is tall. The same code also runs in MATLAB. Since `randn`
  produces new random errors at every run, the coefficients change
  slightly from run to run.

  #let polyfit-t = range(25).map(i => -8 + 16 * i / 24)
  #let polyfit-y = (0.8, -2.11, 2.16, 2.11, 2.85, 3.42, 1.7, 3.36, 2.42,
    6.16, 2.51, 1.31, 0.72, -0.33, -1.34, -1.23, -0.81, -1.83, -0.76,
    -1.83, -1.27, 0.87, 0.8, 1.05, 3.06)
  #let polyfit-c = (0.01791684, 0.00229055, -0.87959041, 0.8986628)
  #figure(diagram(plot.plot(..fig-plot-style, x-label: $t$,
    y-label: $y$, y-min: -3, y-max: 7, {
      plot.add(domain: (-8.5, 8.5), samples: 100,
        t => 0.02 * calc.pow(t, 3) - t + 1,
        style: (stroke: (paint: fig-colors.muted, dash: "dashed")))
      plot.add(domain: (-8.5, 8.5), samples: 100,
        t => polyfit-c.at(0) * calc.pow(t, 3)
          + polyfit-c.at(1) * calc.pow(t, 2) + polyfit-c.at(2) * t
          + polyfit-c.at(3),
        style: (stroke: fig-colors.secondary + 1pt))
      plot.add(polyfit-t.zip(polyfit-y), mark: "o", mark-size: 0.12,
        style: (stroke: none), mark-style: (fill: fig-colors.primary,
          stroke: fig-colors.primary))
    })), caption: [Polynomial fitting (@ex:lsq-polyfit). The dots are
    the $25$ noisy data points, the solid curve is the least squares
    cubic, and the dashed curve is the cubic $0.02 t^3 - t + 1$ used to
    generate the data. The fitted curve does not pass through the
    points, but it follows their trend and stays close to the true
    curve.]) <fig:lsq-polyfit>

  == Full Column Rank and the Matrix $A^T A$ <sec:lsq-full-rank>

  To design algorithms, we first restrict ourselves to the case in
  which the least squares problem has a unique solution. This happens
  when the columns of $A$ are linearly independent.

  #definition(title: "Full column rank")[
    A matrix $A in RR^(m times n)$ has _full column rank_ if
    $rank(A) = n$, that is, if its $n$ columns are linearly independent.
  ] <def:full-column-rank>

  Since the rank is the dimension of the span of the columns
  (@def:rank), it is at most $n$, and also at most $m$, because the
  columns live in $RR^m$. So full column rank is possible only if
  $m >= n$: the matrix is square or tall. By the column view of the
  matrix–vector product (@eq:matvec-columns), $A x = x_1 a_1 + dots.c +
  x_n a_n$, so the columns are linearly independent exactly when
  $A x = 0$ only for $x = 0$. In other words, $A$ has full column rank
  if and only if $ker(A) = \{0\}$.

  The key matrix of this chapter is $A^T A in RR^(n times n)$. It is
  square even when $A$ is rectangular, and by @prop:gram-spsd it is
  always symmetric positive semidefinite. Full column rank is exactly
  what makes it positive definite.

  #lemma(title: [Full column rank and $A^T A$])[
    Let $A in RR^(m times n)$. Then $A$ has full column rank if and only
    if $A^T A$ is symmetric positive definite.
  ] <lem:lsq-full-rank-spd>

  #proof[
    The idea is to read the quadratic form of $A^T A$ as a squared
    norm. The matrix $A^T A$ is symmetric, because
    $(A^T A)^T = A^T (A^T)^T = A^T A$. By @prop:spd-quadratic-form, it is
    positive definite if and only if $x^T A^T A x > 0$ for every
    $x != 0$. Now $x^T A^T A x = (A x)^T (A x) = norm(A x)_2^2$, and a
    vector has positive norm exactly when it is not zero. So $A^T A$ is
    SPD if and only if $A x != 0$ for every $x != 0$, that is, if and
    only if $ker(A) = \{0\}$. As shown above, this is equivalent to full
    column rank.
  ]

  In @ex:lsq-unreachable the matrix has rank $2 < 3$, and indeed
  $A^T A$ is singular there: it maps the kernel vector $(1, 2, -2)^T$ of
  $A$ to zero. This is the algebraic reason why that problem has many
  solutions.

  == The Normal Equations <sec:lsq-normal-equations>

  The first method turns the least squares problem into a square linear
  system. Instead of the norm, we minimize its square, which is a
  smooth function of $x$:
  $ f(x) = norm(A x - b)_2^2, quad x in RR^n. $ <nonum-eq>
  This is an unconstrained minimization problem. To see what kind of
  function $f$ is, we expand it with @eq:norm2-inner-product, using
  $(A x - b)^T = x^T A^T - b^T$:
  $ f(x) & = (A x - b)^T (A x - b) \
    & = x^T A^T A x - x^T A^T b - b^T A x + b^T b \
    & = x^T A^T A x - 2 x^T A^T b + b^T b. $ <nonum-eq>
  In the last step we used that $x^T A^T b$ and $b^T A x$ are numbers
  and transposes of each other, so they are equal. So $f$ is a
  _quadratic function_ of $x$: it has a quadratic term
  $x^T (A^T A) x$, a linear term $-2 (A^T b)^T x$ and a constant term
  $b^T b$.

  We find its minimum by setting the gradient to zero. For a symmetric
  matrix $M$, the partial derivative of $x^T M x =
  sum_(i, j) m_(i j) x_i x_j$ with respect to $x_k$ is
  $sum_j m_(k j) x_j + sum_i m_(i k) x_i = 2 (M x)_k$, so the gradient
  of $x^T M x$ is $2 M x$; the gradient of $c^T x$ is $c$. With
  $M = A^T A$ and $c = -2 A^T b$ this gives
  $ nabla f(x) = 2 A^T A x - 2 A^T b, $ <nonum-eq>
  and $nabla f(x) = 0$ if and only if $A^T A x = A^T b$. Differentiating
  once more, the Hessian is $nabla^2 f(x) = 2 A^T A$, the same at every
  point. If $A$ has full column rank, it is SPD by
  @lem:lsq-full-rank-spd, so $f$ is a _strictly convex_ quadratic: its
  graph is a bowl, and the only point with zero gradient is its unique
  minimum. The following theorem states this precisely and proves it
  without calculus.

  #theorem(title: "Normal equations")[
    Let $A in RR^(m times n)$ and $b in RR^m$. A vector $x^* in RR^n$ is
    a solution of the least squares problem @eq:lsq-problem if and only
    if it solves the _normal equations_
    $ A^T A x = A^T b. $ <eq:normal-equations>
    If $A$ has full column rank, the normal equations are a square
    system with an SPD matrix, and the least squares problem has the
    unique solution $x^* = (A^T A)^(-1) A^T b$.
  ] <thm:normal-equations>

  #proof(extra: true)[
    The idea is to compare $f$ at $x$ and at a nearby point $x + y$.
    For any $x, y in RR^n$, expanding the square as above gives
    $ f(x + y) = norm((A x - b) + A y)_2^2
      = f(x) + 2 y^T A^T (A x - b) + norm(A y)_2^2. $
    <eq:lsq-expansion>
    Let $g = A^T (A x - b)$, which is $1/2 nabla f(x)$.

    Suppose first that $g = 0$, that is, $x$ solves the normal
    equations. Then @eq:lsq-expansion reads
    $f(x + y) = f(x) + norm(A y)_2^2 >= f(x)$ for every $y$, so $x$ is a
    minimizer. Conversely, suppose that $g != 0$, and take
    $y = -t g$ with a small $t > 0$. Then
    $f(x + y) = f(x) - 2 t norm(g)_2^2 + t^2 norm(A g)_2^2$, which is
    smaller than $f(x)$ as soon as $t norm(A g)_2^2 < 2 norm(g)_2^2$. So
    $x$ is not a minimizer. This proves the equivalence.

    If $A$ has full column rank, $A^T A$ is SPD by
    @lem:lsq-full-rank-spd, hence invertible (its eigenvalues are
    positive), and the normal equations have exactly one solution.
    Uniqueness is also visible in @eq:lsq-expansion: for $y != 0$ we
    have $A y != 0$, so $f(x^* + y) > f(x^*)$.
  ]

  Note that the first part of the theorem does not need full column
  rank: the minimizers are always the solutions of the normal
  equations.#extra Without full column rank, however, $A^T A$ is singular and
  the solution is not unique, as in @ex:lsq-unreachable. The name
  "normal" anticipates a geometric fact that we prove in
  @sec:lsq-geometry: the equations $A^T (A x - b) = 0$ say that the
  residual is orthogonal (normal) to every column of $A$.

  Since $A^T A$ is SPD, the natural way to solve the normal equations is
  the Cholesky factorization of @thm:cholesky.

  #algorithm(title: "Least squares via the normal equations")[
    Input: $A in RR^(m times n)$ with full column rank and $b in RR^m$.
    Output: the solution $x^*$ of @eq:lsq-problem.
    + Compute $tilde(A) = A^T A in RR^(n times n)$ and
      $tilde(b) = A^T b in RR^n$.
    + Compute the Cholesky factorization $tilde(A) = L L^T$.
    + Solve $L z = tilde(b)$ by forward substitution.
    + Solve $L^T x = z$ by backward substitution, and return $x$.
  ] <alg:lsq-normal-equations>

  #example(title: "The diet problem via the normal equations", extra: true)[
    For the diet problem of @ex:lsq-diet,
    $ A^T A = mat(30, 0, 2; 40, 50, 10) mat(30, 40; 0, 50; 2, 10)
      = mat(904, 1220; 1220, 4200), quad
      A^T b = vec(1280, 3000). $ <nonum-eq>
    The matrix has full column rank, and $A^T A$ is SPD: its diagonal
    entries are positive and $det(A^T A) = 904 dot 4200 - 1220^2 =
    2308400 > 0$. For a $2 times 2$ system we can solve directly:
    $ x_1^* = (1280 dot 4200 - 1220 dot 3000) / 2308400 approx 0.743,
      quad
      x_2^* = (904 dot 3000 - 1220 dot 1280) / 2308400 approx 0.498. $
    <nonum-eq>
    These are the values given in @ex:lsq-diet.
  ] <ex:lsq-diet-normal>

  #proposition(title: "Cost of the normal equations")[
    For $A in RR^(m times n)$ with $m >= n$, @alg:lsq-normal-equations
    costs about $m n^2 + 1/3 n^3$ flops. For $m >> n$ the dominant step
    is the product $A^T A$.
  ] <prop:lsq-normal-cost>

  #proof[
    We count each step. Entry $(i, j)$ of $A^T A$ is the inner product of
    columns $i$ and $j$ of $A$, which costs $2 m - 1$ flops
    (@prop:cost-inner-product). Equivalently, $A^T A$ is $n$
    matrix–vector products $A^T a_j$, each costing about $2 m n$ flops,
    so about $2 m n^2$ flops in total. Since $A^T A$ is symmetric, only
    the $n (n + 1) \/ 2$ entries on and above the diagonal need to be
    computed, which halves the cost to about $m n^2$ flops. The product
    $A^T b$ costs about $2 m n$ flops. The Cholesky factorization of an
    $n times n$ matrix costs about $1/3 n^3$ flops, and the two
    triangular solves cost about $n^2$ flops each
    (@prop:ls-cost-triangular). The terms $m n^2$ and $1/3 n^3$
    dominate, and for $m >> n$ the first is the largest.
  ]

  The count of flops is not the whole story. Matrix–matrix products
  are among the most optimized operations in numerical software,
  because so many algorithms rely on them, and on a real computer they
  run much faster per flop than most other operations. So when $m$ and
  $n$ are comparable, the Cholesky factorization may well be the
  bottleneck in practice.

  #warning-box[
    The normal equations are cheap and simple, but they are not always
    accurate. Forming $A^T A$ in floating point can destroy information
    that is present in $A$. For example, let $epsilon = 10^(-8)$ and
    $ A = mat(1, 1; epsilon, 0; 0, epsilon), quad
      A^T A = mat(1 + epsilon^2, 1; 1, 1 + epsilon^2). $ <nonum-eq>
    The matrix $A$ has full column rank. But $epsilon^2 = 10^(-16)$ is
    below the machine precision $u approx 1.1 dot 10^(-16)$, so the
    computed value of $1 + epsilon^2$ is exactly $1$, and the computed
    $A^T A$ is the singular matrix with all entries equal to $1$. The
    Cholesky factorization then breaks down.#extra A precise analysis needs
    the notion of conditioning (@sec:cs-least-squares); the QR method
    of the next section avoids forming $A^T A$ and is the standard
    choice.
  ]

  == Least Squares via the QR Factorization <sec:lsq-qr>

  The second method uses the QR factorization of @thm:qr-existence.
  The key fact is that orthogonal matrices do not change Euclidean norms
  (@thm:orthogonal-norm). So we can multiply the residual by $Q^T$
  without changing the quantity we minimize, and the problem becomes
  triangular.

  Let $A in RR^(m times n)$ have full column rank, so that $m >= n$, and
  let $A = Q R$ be a full QR factorization. We split the factors into
  blocks:
  $ Q = mat(Q_0, Q_1), quad R = mat(R_0; 0), $ <nonum-eq>
  where $Q_0 in RR^(m times n)$ contains the first $n$ columns of $Q$,
  $Q_1 in RR^(m times (m - n))$ the remaining ones, $R_0 in
  RR^(n times n)$ is upper triangular and $0$ is the
  $(m - n) times n$ zero block. Then $A = Q_0 R_0$ is a thin QR
  factorization (@def:thin-qr), and $R_0$ is invertible by
  @prop:qr-image, because $A$ has full column rank.

  #theorem(title: "Least squares via QR")[
    Let $A in RR^(m times n)$ have full column rank, and let
    $A = Q R$ with the blocks above. Then the solution of the least
    squares problem @eq:lsq-problem is the solution of the square
    upper triangular system
    $ R_0 x = Q_0^T b, $ <eq:lsq-qr>
    and the minimum value is $norm(A x^* - b)_2 = norm(Q_1^T b)_2$.
  ] <thm:lsq-qr>

  #proof[
    The idea is to remove $Q$ from the residual. For every $x$,
    $ norm(A x - b)_2 = norm(Q^T (Q R x - b))_2 = norm(R x - Q^T b)_2. $
    <nonum-eq>
    The first equality holds because $Q^T$ is orthogonal and so
    preserves the 2-norm (@thm:orthogonal-norm); the second because
    $Q^T Q = I$. Now we compute $R x - Q^T b$ block by block, using
    $Q^T = mat(Q_0^T; Q_1^T)$:
    $ R x - Q^T b = mat(R_0 x; 0) - mat(Q_0^T b; Q_1^T b)
      = mat(R_0 x - Q_0^T b; -Q_1^T b). $ <nonum-eq>
    The squared 2-norm of a vector split into two blocks is the sum of
    the squared norms of the blocks, so
    $ norm(A x - b)_2^2 = norm(R_0 x - Q_0^T b)_2^2
      + norm(Q_1^T b)_2^2. $ <eq:lsq-qr-split>
    The second term does not depend on $x$: nothing we choose can make
    it smaller. The first term is non-negative, and it is zero exactly
    when $R_0 x = Q_0^T b$. Since $R_0$ is invertible, this system has
    exactly one solution $x^*$, which therefore is the unique minimizer,
    and the minimum of the squared norm is $norm(Q_1^T b)_2^2$.
  ]

  The full factorization was useful in the proof, but the solution
  @eq:lsq-qr needs only $Q_0$ and $R_0$, that is, the thin QR
  factorization. The block $Q_1$ appears only in the minimum value.

  #algorithm(title: "Least squares via QR")[
    Input: $A in RR^(m times n)$ with full column rank and $b in RR^m$.
    Output: the solution $x^*$ of @eq:lsq-problem.
    + Compute a thin QR factorization $A = Q_0 R_0$ (for example with
      Householder reflectors, @alg:householder-qr).
    + Compute $c = Q_0^T b$.
    + Solve $R_0 x = c$ by backward substitution, and return $x$.
  ] <alg:lsq-qr>

  #proposition(title: "Cost of the QR method")[
    For $A in RR^(m times n)$ with $m >= n$, @alg:lsq-qr with
    Householder QR costs about $2 m n^2 - 2/3 n^3$ flops. The dominant
    step is the QR factorization.
  ] <prop:lsq-qr-cost>

  #proof[
    Householder QR costs about $2 m n^2 - 2/3 n^3$ flops
    (@sec:qr-algorithm). The vector $Q_0^T b$ is the first $n$ entries
    of $Q^T b$, which is computed by applying the stored reflectors to
    $b$ in $O(m n)$ flops, without forming $Q$. Backward substitution
    with the $n times n$ matrix $R_0$ costs about $n^2$ flops
    (@prop:ls-cost-triangular). The last two steps are of lower order.
  ]

  A triangular solve cannot cost less than order $n^2$, because it must
  at least read the roughly $n^2 \/ 2$ nonzero entries of the triangle.
  Both methods cost $O(m n^2)$, linear in the large dimension $m$. For
  $m >> n$ the QR method costs about $2 m n^2$ flops and the normal
  equations about $m n^2$, so QR is roughly twice as expensive; for
  $m = n$ both cost about $4/3 n^3$. In exchange, QR never forms
  $A^T A$ and works directly with $A$ through orthogonal
  transformations, which do not amplify errors. This makes it much
  more accurate on difficult problems, and it is the method of choice
  in most situations.

  The two methods solve the same equation, and we can see this
  directly. Insert the thin factorization $A = Q_0 R_0$ into the
  normal equations @eq:normal-equations. Since
  $A^T = R_0^T Q_0^T$, they become
  $ R_0^T Q_0^T Q_0 R_0 x = R_0^T Q_0^T b. $ <nonum-eq>
  The columns of $Q_0$ are orthonormal, so $Q_0^T Q_0 = I_n$ (note that
  $Q_0 Q_0^T$ is not the identity, but it does not appear here). This
  leaves $R_0^T R_0 x = R_0^T Q_0^T b$. Because $A$ has full column
  rank, $R_0$ is invertible (@prop:qr-image), and so is $R_0^T$. We
  multiply both sides on the left by $(R_0^T)^(-1)$ and obtain exactly
  @eq:lsq-qr, $R_0 x = Q_0^T b$. The computation also shows that
  $A^T A = R_0^T R_0$ with $R_0^T$ lower triangular: if the diagonal of
  $R_0$ is positive, $R_0^T$ is the Cholesky factor of $A^T A$
  (@thm:cholesky). So the QR method obtains the Cholesky factor of
  $A^T A$ without ever forming $A^T A$, and so it avoids the loss of
  information described in the warning of @sec:lsq-normal-equations.

  #important-box[
    For $A$ with full column rank, the least squares solution solves
    the normal equations $A^T A x = A^T b$ (via Cholesky, about
    $m n^2 + 1/3 n^3$ flops) and equivalently $R_0 x = Q_0^T b$ (via
    thin QR, about $2 m n^2 - 2/3 n^3$ flops). The normal equations are
    cheaper but can lose accuracy; the QR method is the standard choice.
  ]

  #example(title: "A least squares problem solved with QR", extra: true)[
    Let
    $ A = mat(1, 1; 1, -1; 1, 1; 1, -1), quad b = vec(1, 2, 3, 4). $
    <nonum-eq>
    The two columns of $A$ are orthogonal and both have norm $2$, so a
    thin QR factorization is immediate: $Q_0 = 1/2 A$, with orthonormal
    columns, and $R_0 = 2 I_2$. Then
    $ Q_0^T b = 1/2 vec(1 + 2 + 3 + 4, 1 - 2 + 3 - 4) = vec(5, -1),
      quad x^* = R_0^(-1) Q_0^T b = vec(2.5, -0.5). $ <nonum-eq>
    The residual is $r = A x^* - b = (2, 3, 2, 3)^T - (1, 2, 3, 4)^T =
    (1, 1, -1, -1)^T$, with norm $2$. We can check the minimum value
    of @thm:lsq-qr without computing $Q_1$: since $Q$ is orthogonal,
    $norm(Q_1^T b)_2^2 = norm(Q^T b)_2^2 - norm(Q_0^T b)_2^2 =
    norm(b)_2^2 - norm(Q_0^T b)_2^2 = 30 - 26 = 4$, so
    $norm(Q_1^T b)_2 = 2$, as found. Note also that $A^T r = (0, 0)^T$:
    the residual is orthogonal to both columns of $A$, as the normal
    equations require.
  ] <ex:lsq-qr>

  == The Geometry of Least Squares <sec:lsq-geometry>

  The QR method also explains what least squares does geometrically.
  Whatever $x$ we choose, the vector $A x$ lies in the image $Im(A)$,
  the subspace spanned by the columns of $A$. When $b$ is not in this
  subspace, the problem asks for the point of $Im(A)$ closest to $b$.
  In the plane or in space, the answer is familiar: drop a
  perpendicular from $b$ to the subspace. The foot of the perpendicular
  is the _orthogonal projection_ of $b$ onto $Im(A)$: the point $p$ of
  the subspace such that $b - p$ is orthogonal to every vector of the
  subspace. @fig:lsq-projection shows the case of $RR^3$ with a plane
  as image.

  #let lsq-proj(p) = (p.at(0) + 0.55 * p.at(1), 0.35 * p.at(1) + p.at(2))
  #figure(diagram(length: 1.2cm, {
    import cetz.draw: *
    let P = lsq-proj
    line(P((-0.5, -0.6, 0)), P((4.6, -0.6, 0)), P((4.6, 2.6, 0)),
      P((-0.5, 2.6, 0)), close: true, fill: fig-fill(fig-colors.muted),
      stroke: fig-colors.muted + 0.5pt)
    content(P((4.6, 2.6, 0)), text(fill: fig-colors.muted, $Im(A)$),
      anchor: "south-west")
    let o = P((0, 0, 0))
    let bb = P((2, 1.6, 1.8))
    let pb = P((2, 1.6, 0))
    let q = 0.25
    line(P((2 - q, 1.6, 0)), P((2 - q, 1.6, q)), P((2, 1.6, q)),
      stroke: fig-colors.muted + 0.5pt)
    fig-vector(o, bb, label: $b$, label-anchor: "south-east")
    fig-vector(o, pb, label: $A x^* = Q_0 Q_0^T b$,
      color: fig-colors.secondary, label-anchor: "west")
    fig-vector(bb, pb, label: none, color: fig-colors.tertiary)
    content(P((2, 1.6, 0.9)), text(fill: fig-colors.tertiary,
      $r = A x^* - b$), anchor: "west")
    fig-point(o, label: $0$, label-anchor: "north-east")
  }), caption: [The geometry of least squares in $RR^3$ when $Im(A)$ is
    a plane (shaded). The vector $b$ sticks out of the plane, so
    $A x = b$ has no solution. The closest point of the plane is the
    orthogonal projection $A x^* = Q_0 Q_0^T b$, and the residual
    $r = A x^* - b$ is perpendicular to the plane. Any other point of
    the plane is farther from $b$.]) <fig:lsq-projection>

  #proposition(title: "Least squares as orthogonal projection")[
    Let $A in RR^(m times n)$ have full column rank, let $A = Q R$ with
    the blocks $Q = mat(Q_0, Q_1)$, $R = mat(R_0; 0)$ of @sec:lsq-qr, and
    let $x^*$ be the least squares solution. Then:
    (i) $A x^* = Q_0 Q_0^T b$ and $A x^* - b = -Q_1 Q_1^T b$;
    (ii) the residual $r^* = A x^* - b$ is orthogonal to $Im(A)$, that
    is, $A^T r^* = 0$;
    (iii) for every $z in Im(A)$,
    $norm(z - b)_2^2 = norm(z - A x^*)_2^2 + norm(r^*)_2^2$, so
    $A x^*$ is the point of $Im(A)$ closest to $b$.
  ] <prop:lsq-projection>

  #proof[
    (i) By @thm:lsq-qr, $R_0 x^* = Q_0^T b$, so
    $A x^* = Q_0 R_0 x^* = Q_0 Q_0^T b$. Since $Q$ is orthogonal,
    $I = Q Q^T = Q_0 Q_0^T + Q_1 Q_1^T$ (multiply the blocks), so
    $b = Q_0 Q_0^T b + Q_1 Q_1^T b$ and $A x^* - b = -Q_1 Q_1^T b$.

    (ii) The columns of $Q$ are orthonormal, so $Q_0^T Q_1 = 0$. Then
    $A^T r^* = -R_0^T Q_0^T Q_1 Q_1^T b = 0$. Since $A^T r^* = 0$ means
    that $r^*$ is orthogonal to every column of $A$, it is orthogonal
    to every combination of them, that is, to $Im(A)$. This is the same
    as the normal equations $A^T (A x^* - b) = 0$.#extra

    (iii) Write $z - b = (z - A x^*) + r^*$. The first vector lies in
    $Im(A)$, because both $z$ and $A x^*$ do, and by (ii) it is
    orthogonal to $r^*$. By the theorem of Pythagoras for orthogonal
    vectors, $norm(z - b)_2^2 = norm(z - A x^*)_2^2 + norm(r^*)_2^2 >=
    norm(r^*)_2^2$, with equality only for $z = A x^*$.#extra
  ]

  The proposition splits $b$ into two orthogonal pieces:
  $Q_0 Q_0^T b$, which lies in $Im(A)$ because the columns of $Q_0$ are
  an orthonormal basis of $Im(A)$ (@prop:qr-image), and
  $Q_1 Q_1^T b$, which lies in its orthogonal complement. Least squares
  matches the first piece exactly, through $A x^*$, and leaves the
  second piece as the residual, whose norm $norm(Q_1^T b)_2$ is the
  constant term of @eq:lsq-qr-split. The matrix $Q_0 Q_0^T$ is the
  matrix of the orthogonal projection onto $Im(A)$. In
  @ex:lsq-unreachable, for instance, $Im(A)$ is the set of vectors with
  zero third and fourth components, the projection of
  $b = (4, 4, 1, 2)^T$ is $(4, 4, 0, 0)^T$, and the residual
  $(0, 0, -1, -2)^T$ is orthogonal to it.

  #important-box[
    Least squares finds the point $A x^*$ of $Im(A)$ closest to $b$:
    the orthogonal projection of $b$ onto $Im(A)$. The residual is
    orthogonal to $Im(A)$, and this orthogonality, $A^T (A x^* - b) =
    0$, is exactly the normal equations.
  ]

  == Least Squares via the SVD <sec:lsq-svd>

  The normal equations and the QR method both assume that $A$ has full
  column rank. The singular value decomposition gives a third method,
  which is more expensive but works for every matrix. It also tells us
  which solution to choose when there are infinitely many. We first
  derive it in the full column rank case, with the same idea as the QR
  method: orthogonal factors do not change the Euclidean norm, so we
  can move them away from $x$.

  Let $A in RR^(m times n)$ with $m >= n$, and let $A = U Sigma V^T$ be
  a full SVD (@def:svd). We split the factors into blocks:
  $ U = mat(U_0, U_1), quad Sigma = mat(Sigma_0; 0), $ <nonum-eq>
  where $U_0 in RR^(m times n)$ contains the first $n$ columns of $U$,
  $U_1 in RR^(m times (m - n))$ the remaining ones, and
  $Sigma_0 = diag(sigma_1, dots, sigma_n)$. Then $A = U_0 Sigma_0 V^T$
  is the thin SVD (@def:thin-svd). The rank of $A$ is the number of
  nonzero singular values (@thm:svd-subspaces), so $Sigma_0$ is
  invertible if and only if $A$ has full column rank.

  For every $x in RR^n$ we multiply the residual by the orthogonal
  matrix $U^T$, which does not change its norm (@thm:orthogonal-norm),
  and use $U^T U = I$:
  $ norm(A x - b)_2^2 = norm(U^T (U Sigma V^T x - b))_2^2
    = norm(Sigma V^T x - U^T b)_2^2. $ <nonum-eq>
  With $U^T = mat(U_0^T; U_1^T)$, the vector inside the norm is
  $ Sigma V^T x - U^T b = mat(Sigma_0 V^T x; 0)
    - mat(U_0^T b; U_1^T b)
    = mat(Sigma_0 V^T x - U_0^T b; -U_1^T b). $ <nonum-eq>
  The squared norm of a vector split into two blocks is the sum of the
  squared norms of the blocks, so
  $ norm(A x - b)_2^2 = norm(Sigma_0 V^T x - U_0^T b)_2^2
    + norm(U_1^T b)_2^2. $ <eq:lsq-svd-split>
  This is the same structure as @eq:lsq-qr-split. Note that we have not
  used the rank of $A$ yet: @eq:lsq-svd-split holds for every $A$ with
  $m >= n$.

  #theorem(title: "Least squares via the SVD")[
    Let $A in RR^(m times n)$ have full column rank, with thin SVD
    $A = U_0 Sigma_0 V^T$, and let $b in RR^m$. Then the unique solution
    of the least squares problem @eq:lsq-problem is
    $ x^* = V Sigma_0^(-1) U_0^T b
      = sum_(i=1)^n (u_i^T b) / sigma_i v_i, $ <eq:lsq-svd>
    and it equals $A^dagger b$, where $A^dagger$ is the pseudo-inverse
    (@def:pseudo-inverse). The minimum value is
    $norm(A x^* - b)_2 = norm(U_1^T b)_2$.
  ] <thm:lsq-svd>

  #proof[
    In @eq:lsq-svd-split the second term does not depend on $x$, and
    the first term is non-negative. So $x$ is a minimizer exactly when
    the first term is zero, that is, when $Sigma_0 V^T x = U_0^T b$.
    The matrix $Sigma_0 V^T$ is invertible, because $Sigma_0$ is
    (full column rank) and $V^T$ is orthogonal. Its inverse is
    $(V^T)^(-1) Sigma_0^(-1) = V Sigma_0^(-1)$
    (@prop:transpose-inverse-product, and $(V^T)^(-1) = V$ because $V$
    is orthogonal). So the unique minimizer is
    $x^* = V Sigma_0^(-1) U_0^T b$. Writing the product column by column
    gives the sum in @eq:lsq-svd: the vector $U_0^T b$ has entries
    $u_i^T b$, $Sigma_0^(-1)$ divides the $i$-th entry by $sigma_i$, and
    $V$ combines its columns $v_i$ with these coefficients. Finally,
    with $r = n$ nonzero singular values, $Sigma^dagger = mat(Sigma_0^(-1),
    0) in RR^(n times m)$, so
    $A^dagger = V Sigma^dagger U^T = V Sigma_0^(-1) U_0^T$. The minimum
    value is the second term of @eq:lsq-svd-split.
  ]

  In words: the solution is a combination of the right singular vectors
  $v_i$, and the coefficient of $v_i$ is the component of $b$ along the
  left singular vector $u_i$, divided by $sigma_i$. As with QR, the full
  SVD was useful in the proof, because we needed the square orthogonal
  matrix $U$; the solution itself needs only the thin SVD.

  #algorithm(title: "Least squares via the SVD")[
    Input: $A in RR^(m times n)$ with full column rank and $b in RR^m$.
    Output: the solution $x^*$ of @eq:lsq-problem.
    + Compute a thin SVD $A = U_0 Sigma_0 V^T$.
    + Compute $c = U_0^T b$.
    + Compute $y_i = c_i \/ sigma_i$ for $i = 1, dots, n$.
    + Compute $x = V y$, and return $x$.
  ] <alg:lsq-svd>

  The order of the operations matters. Evaluating
  $V Sigma_0^(-1) U_0^T b$ from right to left, as in
  @alg:lsq-svd, uses only matrix--vector products: $U_0^T b$ costs
  about $2 m n$ flops, the division by the diagonal matrix $Sigma_0$
  costs $n$ flops, and the product with the $n times n$ matrix $V$
  costs about $2 n^2$ flops. So, once the SVD is known, the solution
  costs $O(m n)$ flops. Forming the matrix $A^dagger$ first would cost
  $O(m n^2)$ flops and is never needed.#extra The dominant cost is the thin
  SVD itself, which costs $O(m n^2)$ flops (@sec:svd-thin) with a
  larger constant than Householder QR. So for a matrix with full column
  rank the three methods rank, from cheapest to most expensive: normal
  equations, QR, SVD. The SVD pays off in the case we study next.

  === Rank-deficient problems

  If $A$ does not have full column rank, the normal equations and the
  QR method break down: $A^T A$ is singular and so is $R_0$. The
  problem itself is still well posed, but its solution is no longer
  unique, as we saw in @ex:lsq-unreachable. The function
  $f(x) = norm(A x - b)_2^2$ explains why. In @sec:lsq-normal-equations
  we saw that its graph is a bowl with a unique lowest point when
  $A^T A$ is SPD. When $A$ has a nonzero kernel, $f$ is constant along
  every direction $d in ker(A)$: indeed $A (x + t d) = A x$ for every
  $t$, so $f(x + t d) = f(x)$. The graph is then a valley with a flat
  floor. The minimum value is still unique, but it is reached at
  infinitely many points, which form a line, a plane, or a
  higher-dimensional flat set, parallel to $ker(A)$.

  Among all these minimizers, the standard choice is the one with the
  smallest norm. It is unique, as we show below, it contains no
  component that the matrix cannot see (no component in $ker(A)$), and
  it is the solution returned by software. The SVD finds it directly.

  #theorem(title: "Minimum-norm least squares solution")[
    Let $A in RR^(m times n)$ be any matrix, of rank $r$, with SVD
    $A = U Sigma V^T$, and let $b in RR^m$. Then:
    (i) $x$ solves the least squares problem @eq:lsq-problem if and only
    if $x = A^dagger b + w$ for some $w in ker(A)$;#extra
    (ii) among all solutions, $x^dagger = A^dagger b$ is the unique one
    of minimum norm, and
    $ x^dagger = A^dagger b = sum_(i=1)^r (u_i^T b) / sigma_i v_i; $
    <eq:lsq-min-norm>
    (iii) the minimum value is given by
    $norm(A x^dagger - b)_2^2 = sum_(i=r+1)^m (u_i^T b)^2$.
  ] <thm:lsq-min-norm>

  #proof[
    The idea is to change variables so that the problem splits into
    independent scalar problems. Let $y = V^T x$ and $c = U^T b$. Since
    $V$ is orthogonal, $x = V y$, every $y in RR^n$ corresponds to
    exactly one $x$, and $norm(x)_2 = norm(y)_2$. As before, multiplying
    by $U^T$ does not change the norm, so
    $norm(A x - b)_2^2 = norm(Sigma y - c)_2^2$. The matrix
    $Sigma in RR^(m times n)$ has the entries
    $sigma_1, dots, sigma_r > 0$ on its diagonal and zeros everywhere
    else, so $(Sigma y)_i = sigma_i y_i$ for $i <= r$ and
    $(Sigma y)_i = 0$ for $r < i <= m$. Therefore
    $ norm(A x - b)_2^2 = sum_(i=1)^r (sigma_i y_i - c_i)^2
      + sum_(i=r+1)^m c_i^2. $ <nonum-eq>
    The second sum does not depend on $y$, and the entries
    $y_(r+1), dots, y_n$ do not appear at all. Each term of the first
    sum is non-negative and is zero exactly when $y_i = c_i \/ sigma_i$.
    So $x = V y$ is a minimizer if and only if $y_i = c_i \/ sigma_i$
    for $i <= r$, while $y_(r+1), dots, y_n$ are arbitrary, and the
    minimum value is the second sum, with $c_i = u_i^T b$. This proves
    (iii).

    Among the minimizers, $norm(x)_2^2 = norm(y)_2^2 =
    sum_(i=1)^r (c_i \/ sigma_i)^2 + sum_(i=r+1)^n y_i^2$. The first sum
    is the same for all of them, so the norm is smallest exactly when
    $y_(r+1) = dots.c = y_n = 0$. This $y$ is $Sigma^dagger c$, because
    $Sigma^dagger$ divides the first $r$ entries by $sigma_i$ and sets
    the others to zero. So the minimum-norm solution is
    $x = V Sigma^dagger U^T b = A^dagger b$, and writing $V y$ column
    by column gives the sum in @eq:lsq-min-norm. This proves (ii).
    Finally, a general minimizer is
    $x = A^dagger b + sum_(i=r+1)^n y_i v_i$, and the vectors
    $v_(r+1), dots, v_n$ are a basis of $ker(A)$
    (@thm:svd-subspaces), so the second part is an arbitrary vector of
    $ker(A)$. This proves (i).#extra
  ]

  The theorem holds for every shape and every rank. When $A$ has full
  column rank, $r = n$, the kernel is ${0}$ and we recover
  @thm:lsq-svd. When $A$ is wide with $r = m$, the minimum value is
  zero: the system $A x = b$ has infinitely many exact solutions, and
  $A^dagger b$ is the one of minimum norm.#extra The sum @eq:lsq-min-norm
  also gives a geometric picture. The vector $A^dagger b$ is a
  combination of $v_1, dots, v_r$, so it is orthogonal to
  $v_(r+1), dots, v_n$, that is, to $ker(A)$. The set of solutions is a
  copy of $ker(A)$ shifted to pass through $A^dagger b$, and
  $A^dagger b$ is the point of this set where it meets the orthogonal
  complement of $ker(A)$, which is the point closest to the origin.#extra
  @fig:lsq-min-norm shows this in the plane.

  #example(title: "A rank-deficient problem", extra: true)[
    Let
    $ A = mat(1, 1; 1, 1), quad b = vec(1, 3). $ <nonum-eq>
    Both equations ask for a value of $x_1 + x_2$, one asks for $1$ and
    the other for $3$. With $s = x_1 + x_2$,
    $f(x) = (s - 1)^2 + (s - 3)^2$, which depends only on $s$ and is
    smallest for $s = 2$, with value $2$. So every point of the line
    $x_1 + x_2 = 2$ is a solution. Now use the SVD. The matrix has rank
    one, and $A = 2 u_1 v_1^T$ with $u_1 = v_1 = (1, 1)^T \/ sqrt(2)$, so
    $sigma_1 = 2$ and $sigma_2 = 0$; we complete the bases with
    $u_2 = v_2 = (1, -1)^T \/ sqrt(2)$. By @eq:lsq-min-norm,
    $ x^dagger = (u_1^T b) / sigma_1 v_1
      = (4 \/ sqrt(2)) / 2 dot 1 / sqrt(2) vec(1, 1) = vec(1, 1). $
    <nonum-eq>
    The minimum value is $(u_2^T b)^2 = (-2 \/ sqrt(2))^2 = 2$, as found
    above. The kernel is spanned by $v_2$, so the solutions are
    $(1, 1)^T + t (1, -1)^T$, with squared norm $2 + 2 t^2$: the
    smallest is at $t = 0$.
  ] <ex:lsq-rank-deficient>

  #figure(diagram(length: 1.5cm, {
    import cetz.draw: *
    fig-axes((-0.8, -0.8), (3.2, 3.2))
    line((0.4, 2.6), (2.6, 0.4), stroke: (paint: fig-colors.muted,
      dash: "dashed", thickness: 0.6pt))
    content((0.4, 2.6), text(fill: fig-colors.muted, $f = 4$),
      anchor: "south")
    line((-0.6, 2.6), (2.6, -0.6), stroke: fig-colors.primary + 1pt)
    content((2.6, -0.6), text(fill: fig-colors.primary,
      $x_1 + x_2 = 2$), anchor: "west")
    let q = 0.15
    let a = (q / calc.sqrt(2), -q / calc.sqrt(2))
    let c = (-q / calc.sqrt(2), -q / calc.sqrt(2))
    line((1 + a.at(0), 1 + a.at(1)),
      (1 + a.at(0) + c.at(0), 1 + a.at(1) + c.at(1)),
      (1 + c.at(0), 1 + c.at(1)), stroke: fig-colors.muted + 0.5pt)
    fig-vector((0, 0), (1, 1), color: fig-colors.secondary)
    content((0.5, 0.5), text(fill: fig-colors.secondary, $x^dagger$),
      anchor: "south-east")
    fig-point((-0.2, 2.2), label: $x^dagger + t v_2$,
      color: fig-colors.primary, label-anchor: "east")
  }), caption: [The rank-deficient problem of @ex:lsq-rank-deficient.
    The function $f(x) = norm(A x - b)_2^2$ is constant along lines
    parallel to $ker(A)$ (the dashed line is a level line), and its
    minimum is reached on the whole solid line $x_1 + x_2 = 2$. Every
    point $x^dagger + t v_2$ of this line is a solution. The minimum-norm
    solution $x^dagger = A^dagger b$ is the point of the line closest
    to the origin: it is orthogonal to the line, that is, to
    $ker(A)$.]) <fig:lsq-min-norm>

  For @ex:lsq-unreachable, the solutions are $(0, 0, 4)^T + t
  (1, 2, -2)^T$. Their squared norm is $t^2 + 4 t^2 + (4 - 2 t)^2 =
  9 t^2 - 16 t + 16$, smallest at $t = 8 \/ 9$, which gives the
  minimum-norm solution $(8\/9, 16\/9, 20\/9)^T$ announced there. One
  checks that it is orthogonal to the kernel vector $(1, 2, -2)^T$:
  $8 + 32 - 40 = 0$.#extra

  #important-box[
    For every matrix $A$, the least squares solution of minimum norm is
    $x^dagger = A^dagger b = sum_(i <= r) (u_i^T b \/ sigma_i) v_i$; it
    is the only solution orthogonal to $ker(A)$. If $A$ has full column
    rank, it is the unique solution. Given a thin SVD, it costs
    $O(m n)$ flops, evaluated from right to left; computing the SVD is
    the expensive part.
  ]

  == Numerical Rank and Regularization <sec:lsq-regularization>

  In exact arithmetic the line between full column rank and rank
  deficiency is sharp: a singular value is either zero or not. In
  floating-point arithmetic this line is blurred, and singular values
  that are tiny but nonzero cause serious trouble. This section
  explains the trouble and a standard cure.

  === Numerical rank

  #example(title: "Rank in exact and in floating-point arithmetic")[
    Let $U, V in RR^(3 times 3)$ be orthogonal and
    $ A = U Sigma V^T, quad Sigma = diag(1, 10^(-9), 10^(-20)). $
    <nonum-eq>
    Mathematically, $A$ has three nonzero singular values, so
    $rank(A) = 3$. In double precision the machine precision is
    $u approx 1.1 dot 10^(-16)$ (@sec:ls-pivoting), so storing the
    entries of $A$ already changes them by relative errors of order
    $u$, that is, by much more than $10^(-20)$. The matrix
    $U diag(1, 10^(-9), 0) V^T$, of rank two, differs from $A$ by a
    matrix of 2-norm $10^(-20)$ (@cor:spectral-unitary-invariance), and
    in double precision the two cannot be told apart. Software asked
    for the rank of $A$ answers $2$. In single precision, where
    $u approx 6 dot 10^(-8)$, also the singular value $10^(-9)$ is
    lost in the rounding errors, and the answer is $1$.
  ] <ex:lsq-numerical-rank>

  Software therefore computes the rank from the singular values and
  ignores those below a tolerance.

  #definition(title: "Numerical rank")[
    Let $A in RR^(m times n)$ have singular values
    $sigma_1 >= dots.c >= sigma_p$ and let $tau > 0$ be a tolerance.
    The _numerical rank_ of $A$ with tolerance $tau$ is the number of
    singular values larger than $tau$.
  ] <def:numerical-rank>

  The Eckart--Young theorem (@thm:eckart-young) justifies this
  definition: the closest matrix of rank $k$ is at distance
  $sigma_(k+1)$ in the 2-norm, so the numerical rank with tolerance
  $tau$ is the smallest rank of a matrix $B$ with
  $norm(A - B)_2 <= tau$. In words, it is the rank that $A$ has "up to
  perturbations of size $tau$". In Octave, `rank(A)` uses by default
  $tau = max(m, n) dot sigma_1 dot 2 u$, where
  $2 u approx 2.2 dot 10^(-16)$ is the value returned by `eps`; a
  different tolerance can be passed as `rank(A, tau)`.#extra

  === Sensitivity to small singular values

  Small singular values matter so much because the solution
  @eq:lsq-min-norm divides by them. Take the matrix of
  @ex:lsq-numerical-rank and a vector $b$ with
  $U^T b = (1, 1, 1)^T$. In exact arithmetic,
  $ A^dagger b = v_1 + 10^9 v_2 + 10^(20) v_3, $ <nonum-eq>
  a vector of norm about $10^(20)$, dominated by the direction $v_3$
  that $A$ almost ignores. If instead we decide that $10^(-20)$ is
  rounding noise and set it to zero, which changes $A$ by only
  $10^(-20)$, the minimum-norm solution becomes
  $v_1 + 10^9 v_2$, of norm about $10^9$. A tiny change in the matrix
  produced a huge change in the solution. Note also that a singular
  value that is zero in exact arithmetic is usually computed as a
  small nonzero number, of order $u sigma_1$; dividing by it turns it
  into a huge coefficient, about $10^(16)$ for $sigma_1 = 1$.

  #warning-box[
    The smallest nonzero singular values have the largest influence on
    the least squares solution, because they appear as $1 \/ sigma_i$
    in @eq:lsq-min-norm. When $A$ has singular values close to zero,
    a tiny perturbation of $A$ or $b$ can change the solution
    enormously. Such a solution is not reliable.
  ]

  The same effect explains the inaccuracy of the normal equations seen
  in @sec:lsq-normal-equations. From $A = U Sigma V^T$ we get
  $A^T A = V Sigma^T Sigma V^T$, so the eigenvalues of $A^T A$, which
  are also its singular values, are $sigma_i^2$ (@prop:svd-gram):
  forming $A^T A$ squares the singular values. Take, for example,
  $A = U diag(1, 10^(-9)) V^T$ with $U in RR^(m times 2)$ having
  orthonormal columns and $V in RR^(2 times 2)$ orthogonal. Its
  smallest singular value $10^(-9)$ is far above the rounding level,
  so $A$ has rank two also in double precision, and QR or the SVD
  solve the least squares problem without difficulty. But
  $A^T A = V diag(1, 10^(-18)) V^T$, and $10^(-18)$ is below $u$: the
  computed $A^T A$ has numerical rank one, and a linear solver reports
  it as singular. Trouble starts as soon as $sigma_n$ is about
  $sqrt(u) approx 10^(-8)$, which is exactly the case of the warning in
  @sec:lsq-normal-equations: there the singular values of $A$ are
  $sqrt(2 + epsilon^2)$ and $epsilon = 10^(-8)$. Methods that work on
  $A$ directly, such as QR and the SVD, get into difficulty only when
  $sigma_n$ approaches $u sigma_1$.

  === Tikhonov regularization

  In applications the matrix often comes from measured data, so its
  small singular values are partly noise. We do not want a solution
  that depends so strongly on them. A standard remedy is to change the
  problem slightly, so that large solutions are penalized.

  #definition(title: "Tikhonov regularization")[
    Let $A in RR^(m times n)$, $b in RR^m$, and let $alpha > 0$ be a
    _regularization parameter_. The _Tikhonov-regularized_ least
    squares problem is
    $ x_alpha = argmin_(x in RR^n) (norm(A x - b)_2^2
      + alpha^2 norm(x)_2^2). $ <eq:tikhonov>
  ] <def:tikhonov>

  The first term asks for a small residual, the second for a small
  solution, and $alpha$ sets the balance between the two. In
  statistics and machine learning the same method is called _ridge
  regression_.#extra For $alpha > 0$ it is a different problem from the
  original one, but it is again a least squares problem.

  #proposition(title: "Tikhonov regularization as least squares")[
    For $alpha > 0$, $x_alpha$ is the solution of the least squares
    problem with the $(m + n) times n$ matrix and the vector
    $ min_(x in RR^n) norm(mat(A; alpha I_n) x - vec(b, 0))_2, $
    <eq:tikhonov-augmented>
    where $0 in RR^n$. The matrix $mat(A; alpha I_n)$ has full column
    rank, so $x_alpha$ is unique, and it is the solution of
    $ (A^T A + alpha^2 I_n) x_alpha = A^T b. $ <eq:tikhonov-normal>
  ] <prop:tikhonov-augmented>

  #proof[
    The vector inside the norm is
    $mat(A x - b; alpha x)$, and its squared norm is the sum of the
    squared norms of the two blocks,
    $norm(A x - b)_2^2 + alpha^2 norm(x)_2^2$. So the two problems have
    the same objective. If $mat(A; alpha I_n) x = 0$, then in
    particular $alpha x = 0$, so $x = 0$: the kernel is ${0}$ and the
    matrix has full column rank (@def:full-column-rank). The normal
    equations of @eq:tikhonov-augmented (@thm:normal-equations) need
    the transpose of a block matrix. The transpose of a block matrix
    transposes both the arrangement of the blocks and each block:
    $mat(X, Y; Z, W)^T = mat(X^T, Z^T; Y^T, W^T)$, so
    $mat(A; alpha I_n)^T = mat(A^T, alpha I_n)$. Block products are
    computed like products of matrices of numbers, as long as the block
    sizes match, so
    $ mat(A^T, alpha I_n) mat(A; alpha I_n) = A^T A + alpha^2 I_n,
      quad
      mat(A^T, alpha I_n) vec(b, 0) = A^T b, $ <nonum-eq>
    which gives @eq:tikhonov-normal.
  ]

  Compared with the normal equations @eq:normal-equations, the only
  change is the term $alpha^2 I_n$. The augmented matrix is only
  slightly larger than $A$: with Householder QR the cost becomes about
  $2 (m + n) n^2 - 2/3 n^3$ flops, a moderate increase when $m >= n$.#extra
  Since it has full column rank, any of the methods of this chapter can
  be used. To see what the regularization does, we look at singular
  values.

  #proposition(title: "Singular values of the regularized matrix")[
    Let $A in RR^(m times n)$ have singular values
    $sigma_1 >= dots.c >= sigma_n$, where we set $sigma_i = 0$ for
    $i > min(m, n)$. Then the singular values of $mat(A; alpha I_n)$
    are
    $ sqrt(sigma_i^2 + alpha^2), quad i = 1, dots, n. $ <nonum-eq>
    In particular, all of them are at least $alpha$.
  ] <prop:tikhonov-singular-values>

  #proof[
    By @prop:svd-gram, the singular values of a matrix $M$ are the
    square roots of the eigenvalues of $M^T M$. Here
    $M^T M = A^T A + alpha^2 I_n$, as in the proof above. With the SVD
    $A = U Sigma V^T$ and $V V^T = I_n$,
    $ A^T A + alpha^2 I_n = V Sigma^T Sigma V^T + alpha^2 V V^T
      = V (Sigma^T Sigma + alpha^2 I_n) V^T, $ <nonum-eq>
    where $Sigma^T Sigma = diag(sigma_1^2, dots, sigma_n^2)$. This is
    an eigendecomposition, so the eigenvalues are
    $sigma_i^2 + alpha^2$.
  ]

  If $sigma_i$ is much larger than $alpha$, then
  $sqrt(sigma_i^2 + alpha^2) approx sigma_i$: large singular values are
  almost unchanged. If $sigma_i$ is much smaller than $alpha$, then
  $sqrt(sigma_i^2 + alpha^2) approx alpha$: small singular values, and
  zero ones, are lifted to about $alpha$. The same computation gives an
  explicit formula for the solution. From @eq:tikhonov-normal and the
  decomposition above,
  $x_alpha = V (Sigma^T Sigma + alpha^2 I_n)^(-1) Sigma^T U^T b$, and
  since the matrices in the middle are diagonal,
  $ x_alpha = sum_(i=1)^p sigma_i / (sigma_i^2 + alpha^2)
    (u_i^T b) v_i, quad p = min(m, n). $ <eq:tikhonov-svd>
  Compare this with @eq:lsq-min-norm: the factor $1 \/ sigma_i$ has been
  replaced by $sigma_i \/ (sigma_i^2 + alpha^2)$. For
  $sigma_i >> alpha$ the two factors are almost equal. For
  $sigma_i << alpha$ the new factor is about $sigma_i \/ alpha^2$, which
  tends to zero instead of exploding. Since
  $sigma^2 + alpha^2 >= 2 alpha sigma$, the new factor is never larger
  than $1 \/ (2 alpha)$, whatever the singular values
  (@fig:lsq-tikhonov-filter). As $alpha -> 0$, each factor with
  $sigma_i > 0$ tends to $1 \/ sigma_i$ and the terms with
  $sigma_i = 0$ vanish, so $x_alpha -> A^dagger b$: the regularized
  solution is a smoothed version of the minimum-norm solution.#extra

  #figure(diagram(plot.plot(..fig-plot-style, x-label: $sigma$,
    y-label: [factor], y-min: 0, y-max: 4, x-min: 0, x-max: 3, {
      plot.add(domain: (0.25, 3), samples: 100, s => 1 / s,
        style: (stroke: (paint: fig-colors.muted, dash: "dashed")),
        label: $1 \/ sigma$)
      plot.add(domain: (0, 3), samples: 100,
        s => s / (s * s + 0.25),
        style: (stroke: fig-colors.secondary + 1pt),
        label: $sigma \/ (sigma^2 + alpha^2)$)
    })), caption: [The factor that multiplies $u_i^T b$ in the
    minimum-norm solution (dashed, $1 \/ sigma$) and in the Tikhonov
    solution (solid, $alpha = 0.5$). For large $sigma$ the two curves
    almost agree. For small $sigma$ the first explodes, while the
    second stays below $1 \/ (2 alpha) = 1$ and goes to zero.])
  <fig:lsq-tikhonov-filter>

  #example(title: "Regularizing a rank-deficient problem", extra: true)[
    For the problem of @ex:lsq-rank-deficient, $A^T A = mat(2, 2; 2, 2)$
    and $A^T b = (4, 4)^T$. By symmetry we try $x = s (1, 1)^T$ in
    @eq:tikhonov-normal: $(4 + alpha^2) s = 4$, so
    $ x_alpha = 4 / (4 + alpha^2) vec(1, 1). $ <nonum-eq>
    The same result follows from @eq:tikhonov-svd with $sigma_1 = 2$,
    $sigma_2 = 0$ and $u_1^T b = 4 \/ sqrt(2)$. For $alpha = 1$,
    $x_alpha = (0.8, 0.8)^T$, slightly shorter than $x^dagger$; as
    $alpha -> 0$, $x_alpha -> (1, 1)^T = A^dagger b$. The regularized
    problem has a unique solution even though $A$ is singular.
  ] <ex:lsq-tikhonov>

  How should $alpha$ be chosen? There is no universal answer: it
  depends on the problem, on how uncertain the data are and on how
  large a residual is acceptable. A larger $alpha$ gives a solution
  that is less sensitive to the data but fits them less well; a smaller
  $alpha$ fits the data better but brings back the sensitivity. If the
  matrix is known exactly and its smallest singular value is safely
  above the rounding level, one can solve the original problem. If the
  matrix comes from data with some uncertainty, it is better to
  regularize.

  #figure(
    table(
      columns: 4,
      align: (left, left, left, left),
      table.header([Method], [Requires], [Leading cost], [Remarks]),
      [Normal equations (@alg:lsq-normal-equations)],
      [full column rank], [$m n^2 + 1/3 n^3$],
      [cheapest; squares the singular values],
      [Thin QR (@alg:lsq-qr)], [full column rank],
      [$2 m n^2 - 2/3 n^3$], [the standard choice],
      [Thin SVD (@thm:lsq-min-norm)], [any $A$],
      [$2 m n^2 + 11 n^3$],
      [minimum-norm solution; shows the numerical rank],
      [Tikhonov, via QR (@eq:tikhonov-augmented)], [$alpha > 0$],
      [$2 (m + n) n^2 - 2/3 n^3$#extra],
      [changes the problem; less sensitive to small $sigma_i$],
    ),
    caption: [Methods for the least squares problem with
      $A in RR^(m times n)$, $m >= n$.],
  ) <tab:lsq-methods>

  #important-box[
    @tab:lsq-methods summarizes the methods of this chapter. Tiny
    singular values make the least squares solution extremely sensitive
    to the data, because it divides by them; forming $A^T A$ makes this
    worse by squaring them. Tikhonov regularization replaces each
    factor $1 \/ sigma_i$ by $sigma_i \/ (sigma_i^2 + alpha^2)$, which
    is bounded by $1 \/ (2 alpha)$; equivalently, it raises every
    singular value of the problem matrix to at least $alpha$.
  ]
]
