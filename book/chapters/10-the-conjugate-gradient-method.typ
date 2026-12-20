#import "../lib.typ": *

#let chapter-abstract = [
  The conjugate gradient method is the Krylov subspace method of choice
  for linear systems with a symmetric positive definite matrix. We
  introduce it as an optimization method. We define the energy norm of
  an SPD matrix and show that solving $A x = b$ is the same as
  minimizing a convex quadratic function, whose distance from its
  minimum is measured exactly by the energy norm. Gradient descent with
  exact line search solves this problem, but it zigzags, and its
  convergence depends on the condition number of $A$. The conjugate
  gradient method chooses search directions that are orthogonal in the
  energy inner product, at the same cost of one matrix--vector product
  per step. Its iterates lie in the Krylov subspaces and minimize the
  energy norm of the error over them. This gives a polynomial
  convergence bound, a bound in terms of the square root of the
  condition number, and finite termination.
]

#chapter(
  title: "The Conjugate Gradient Method",
  abstract: chapter-abstract,
  toc: true,
)[
  == SPD Systems and the Energy Norm <sec:cg-energy-norm>

  GMRES (@sec:kr-gmres) works for every invertible matrix, and MINRES
  exploits symmetry by replacing the Arnoldi algorithm with the Lanczos
  algorithm (@sec:kr-lanczos). When the matrix is symmetric positive
  definite (SPD, @def:spd) there is a third method, the _conjugate
  gradient method_ (CG), which is cheaper still and has a natural
  interpretation as an optimization algorithm (@tab:kr-methods). It
  requires an SPD matrix: for a matrix that is not SPD, the method and
  its theory break down. Throughout this chapter
  $ A in RR^(n times n) "is SPD", quad b in RR^n, quad
    x^* = A^(-1) b. $ <nonum-eq>
  An SPD matrix is invertible, because all its eigenvalues are
  positive, so $x^*$ exists and is unique.

  The analysis of CG measures vectors with a norm built from $A$
  itself. The idea is simple: the Euclidean inner product $x^T y$
  becomes $x^T A y$, with $A$ placed in the middle.

  #definition(title: "Energy norm and A-orthogonality")[
    Let $A in RR^(n times n)$ be SPD. The _energy norm_, or _A-norm_,
    of a vector $x in RR^n$ is
    $ norm(x)_A = sqrt(x^T A x). $ <eq:energy-norm>
    Two vectors $x, y in RR^n$ are _A-orthogonal_ (or _conjugate_) if
    $x^T A y = 0$.
  ] <def:energy-norm>

  The name comes from physics, where expressions like
  $1/2 x^T A x$ often describe the energy stored in a system, for
  instance in a network of springs. For $A = I$ we recover the 2-norm
  and the usual orthogonality. The expression $x^T A y$ is an inner
  product (@def:inner-product): it is linear in each argument,
  symmetric because $A = A^T$, and $x^T A x > 0$ for $x != 0$ because
  $A$ is positive definite. So @eq:energy-norm is the norm associated
  with this inner product, exactly as $norm(x)_2 = sqrt(x^T x)$, and it
  satisfies the norm axioms.

  How different is the energy norm from the 2-norm? Not very, up to
  constants that depend on the eigenvalues of $A$.

  #proposition(title: "Equivalence with the 2-norm")[
    Let $A in RR^(n times n)$ be SPD, with smallest and largest
    eigenvalues $lambda_min > 0$ and $lambda_max$. Then for every
    $x in RR^n$
    $ sqrt(lambda_min) norm(x)_2 <= norm(x)_A
      <= sqrt(lambda_max) norm(x)_2. $ <eq:energy-norm-equivalence>
    Both constants are the best possible: equality holds when $x$ is
    an eigenvector for $lambda_min$ or for $lambda_max$, respectively.
  ] <prop:energy-norm-equivalence>

  #proof[
    The idea is to use the bounds on the quadratic form and take
    square roots. By @thm:quadratic-form-bounds,
    $lambda_min norm(x)_2^2 <= x^T A x <= lambda_max norm(x)_2^2$. To
    recall why: write $A = U D U^T$ with $U$ orthogonal
    (@thm:spectral) and set $y = U^T x$, so that
    $norm(y)_2 = norm(x)_2$ and
    $x^T A x = y^T D y = lambda_1 y_1^2 + dots.c + lambda_n y_n^2$.
    This sum lies between $lambda_min sum_i y_i^2$ and
    $lambda_max sum_i y_i^2$. All three quantities are nonnegative, so
    taking square roots keeps the inequalities. If $A x = lambda x$,
    then $x^T A x = lambda norm(x)_2^2$, which gives the equality
    cases.
  ]

  The positivity of $A$ is essential. If $A$ is symmetric and
  invertible but indefinite, it has a negative eigenvalue
  $lambda < 0$ with eigenvector $v$, and $v^T A v = lambda norm(v)_2^2
  < 0$: the square root in @eq:energy-norm is not even defined, so
  $norm(dot.op)_A$ is not a norm.

  #example(title: "Energy norm of a diagonal matrix")[
    Let $A = diag(1, 4)$, so $lambda_min = 1$, $lambda_max = 4$, and
    $norm(x)_A = sqrt(x_1^2 + 4 x_2^2)$. For $x = (2, 1)$ we get
    $norm(x)_2 = sqrt(5) approx 2.24$ and
    $norm(x)_A = sqrt(8) approx 2.83$, which indeed lies between
    $1 dot sqrt(5)$ and $2 dot sqrt(5)$. The vectors $x = (2, 1)$ and
    $y = (2, -1)$ satisfy $x^T A y = 4 - 4 = 0$, so they are
    A-orthogonal, although $x^T y = 3 != 0$: they are not orthogonal
    in the usual sense.
  ] <ex:cg-energy-norm>

  The unit ball of the energy norm is an ellipsoid, squeezed between two
  Euclidean balls, as @fig:cg-energy-ball shows. A-orthogonal vectors
  look orthogonal if we stretch the plane so that this ellipse becomes
  a circle.

  #figure(diagram(length: 2.2cm, {
    import cetz.draw: *
    fig-axes((-1.3, -1.1), (1.3, 1.1))
    let dashed = (paint: fig-colors.muted, thickness: 0.5pt,
      dash: "dashed")
    circle((0, 0), radius: 1, stroke: dashed)
    circle((0, 0), radius: 0.5, stroke: dashed)
    circle((0, 0), radius: (1, 0.5), stroke: fig-colors.primary + 1pt,
      fill: fig-fill(fig-colors.primary))
    fig-vector((0, 0), (0.7071, 0.3536), label: $u$,
      color: fig-colors.secondary)
    fig-vector((0, 0), (0.7071, -0.3536), label: $w$,
      color: fig-colors.tertiary, label-anchor: "north-west")
  }), caption: [The unit ball $norm(x)_A <= 1$ of the energy norm for
  $A = diag(1, 4)$ (shaded ellipse) lies between the Euclidean balls of
  radius $1 \/ sqrt(lambda_max) = 1 \/ 2$ and
  $1 \/ sqrt(lambda_min) = 1$ (dashed), as
  @prop:energy-norm-equivalence predicts. The vectors
  $u = (2, 1) \/ sqrt(8)$ and $w = (2, -1) \/ sqrt(8)$ of
  @ex:cg-energy-norm have energy norm $1$ and are A-orthogonal, although
  the angle between them is not a right angle.]) <fig:cg-energy-ball>

  == Linear Systems as Minimization Problems <sec:cg-minimization>

  GMRES turns the linear system into the minimization of the residual.
  For an SPD matrix there is a different minimization problem, whose
  minimizer is also $x^*$ and which leads to CG. Consider the quadratic
  function
  $ f(x) = 1/2 x^T A x - b^T x, quad x in RR^n. $ <eq:cg-quadratic>

  #proposition(title: "The linear system as a quadratic problem")[
    Let $A in RR^(n times n)$ be SPD and $f$ as in @eq:cg-quadratic.
    Then $nabla f(x) = A x - b$ and $nabla^2 f(x) = A$, so $f$ is
    strictly convex. Moreover, for every $x in RR^n$,
    $ f(x) - f(x^*) = 1/2 norm(x - x^*)_A^2. $ <eq:cg-energy-identity>
    In particular, $x^* = A^(-1) b$ is the unique minimizer of $f$:
    minimizing $f$ is equivalent to solving $A x = b$.
  ] <prop:cg-quadratic>

  #proof[
    The gradient and the Hessian follow by differentiating
    $f(x) = 1/2 sum_(i, j) a_(i j) x_i x_j - sum_i b_i x_i$: the
    partial derivative with respect to $x_k$ is
    $1/2 sum_j a_(k j) x_j + 1/2 sum_i a_(i k) x_i - b_k
    = (A x)_k - b_k$, using $a_(i k) = a_(k i)$. Differentiating again
    gives the constant Hessian $A$, which is positive definite, so $f$
    is strictly convex. For the identity, write $x = x^* + h$ and
    expand, using $A x^* = b$:
    $ f(x^* + h) = 1/2 x^(* T) A x^* + h^T A x^* + 1/2 h^T A h
      - b^T x^* - b^T h = f(x^*) + 1/2 h^T A h, $ <nonum-eq>
    because $h^T A x^* = h^T b = b^T h$. Since $h^T A h = norm(h)_A^2$
    is positive for every $h != 0$, $f(x) > f(x^*)$ for every
    $x != x^*$.
  ]

  The identity @eq:cg-energy-identity is the key to this chapter. It
  says that the graph of $f$ is a bowl with its lowest point at $x^*$,
  that the level sets ${x : f(x) = c}$ are ellipsoids centered at $x^*$
  (the same shape as the unit ball of @fig:cg-energy-ball), and that the
  height above the bottom is exactly half the squared energy norm of
  the error $x - x^*$. So any method that decreases $f$ brings the
  iterates closer to $x^*$ in the energy norm, even though $x^*$ is
  unknown. We call
  $ r(x) = A x - b = nabla f(x) $ <nonum-eq>
  the _residual_ of $x$, with the same sign as in least squares
  (@def:least-squares): for this problem the residual is the gradient.

  Most optimization algorithms follow one pattern. Start from a guess
  $x_0$. At step $j$, choose a _search direction_ $d_(j-1)$, find the
  best point on the line $x_(j-1) + alpha d_(j-1)$, and move there. The
  methods differ in the choice of the directions. For a quadratic
  function the best step along a line has a formula.

  #proposition(title: "Exact line search")[
    Let $f$ be as in @eq:cg-quadratic, $x in RR^n$ with residual
    $r = A x - b$, and $d != 0$. The function
    $phi(alpha) = f(x + alpha d)$ is minimized by
    $ alpha^* = - (d^T r) / (d^T A d), $ <eq:cg-line-search>
    and the residual at the new point $x + alpha^* d$ is orthogonal to
    $d$.
  ] <prop:cg-line-search>

  #proof[
    Expanding,
    $phi(alpha) = f(x) + alpha d^T (A x - b) + 1/2 alpha^2 d^T A d$,
    a parabola in $alpha$ with positive leading coefficient, because
    $d^T A d > 0$. Its derivative $d^T r + alpha d^T A d$ vanishes at
    $alpha^*$. At the new point the residual is
    $r + alpha^* A d$, and $d^T (r + alpha^* A d) = 0$ by the choice
    of $alpha^*$.
  ]

  Geometrically, the new point is where the line touches a level set
  of $f$ tangentially: moving further along $d$ would climb the bowl
  again.

  == Gradient Descent <sec:cg-gradient-descent>

  The simplest choice of direction is the direction of steepest
  descent, $d_(j-1) = - nabla f(x_(j-1)) = -r_(j-1)$. With the exact
  step of @eq:cg-line-search this is _gradient descent_ (also called
  steepest descent) for the linear system. The residual can be updated
  without a second product with $A$:
  $r_j = A x_j - b = r_(j-1) - alpha_j A r_(j-1)$.

  #algorithm(title: "Gradient descent for an SPD system")[
    Input: $A in RR^(n times n)$ SPD, $b in RR^n$, an initial guess
    $x_0$ (e.g. $x_0 = 0$), a tolerance $"tol"$.
    + Set $r_0 = A x_0 - b$ (for $x_0 = 0$, $r_0 = -b$).
    + For $j = 1, 2, dots$:
      + Compute $w = A r_(j-1)$.
      + Set $alpha_j = (r_(j-1)^T r_(j-1)) \/ (r_(j-1)^T w)$.
      + Set $x_j = x_(j-1) - alpha_j r_(j-1)$.
      + Set $r_j = r_(j-1) - alpha_j w$.
      + If $norm(r_j)_2 <= "tol" norm(b)_2$, stop and return $x_j$.
  ] <alg:gradient-descent>

  The step $alpha_j$ is @eq:cg-line-search with $d = -r_(j-1)$. Each
  iteration costs one product with $A$, two inner products and two
  vector updates, about $2 op("nnz")(A) + 8 n$ flops. By
  @prop:cg-line-search, each new residual is orthogonal to the previous
  one: consecutive steps are at right angles. When the level sets are
  elongated ellipses, this makes the iterates zigzag across the valley,
  as @fig:cg-zigzag shows. The convergence speed depends on how
  elongated the ellipses are, that is, on the condition number
  $kappa(A) = lambda_max \/ lambda_min$ (@def:condition-number; for an
  SPD matrix the singular values are the eigenvalues).

  #theorem(title: "Convergence of gradient descent")[
    Let $A in RR^(n times n)$ be SPD and let $x_k$ be the $k$-th
    iterate of @alg:gradient-descent from any $x_0$. Then
    $ norm(x_k - x^*)_A <= ((kappa(A) - 1) / (kappa(A) + 1))^k
      norm(x_0 - x^*)_A. $ <eq:gd-bound>
  ] <thm:gd-convergence>

  We omit the proof, which needs an inequality on quadratic forms
  (the Kantorovich inequality) that we do not use elsewhere. The next
  example shows that the bound cannot be improved: there are starting
  points for which every step reduces the error by exactly the factor
  in @eq:gd-bound. Since $kappa(A) >= 1$, the factor
  $(kappa - 1) \/ (kappa + 1)$ is smaller than $1$, so gradient descent
  always converges. But when $kappa(A)$ is large the factor is very
  close to $1$, and the number of iterations needed is roughly
  proportional to $kappa(A)$: for $kappa(A) = 100$ the factor is about
  $0.98$, and reducing the bound by $10^(-6)$ takes about $690$
  iterations.

  #example(title: "Gradient descent zigzags")[
    Let $A = diag(1, 4)$, $b = (4, 4)$, so $x^* = (4, 1)$ and
    $kappa(A) = 4$; start from $x_0 = 0$, with $r_0 = -b$. Then
    $alpha_1 = 32 \/ 80 = 0.4$, $x_1 = (1.6, 1.6)$ and
    $r_1 = (-2.4, 2.4)$, which is orthogonal to $r_0 = (-4, -4)$. Next
    $alpha_2 = 11.52 \/ 28.8 = 0.4$ and $x_2 = (2.56, 0.64)$. The errors
    $x_j - x^*$ are $(-4, -1)$, $(-2.4, 0.6)$, $(-1.44, -0.36)$, with
    energy norms $sqrt(20)$, $sqrt(7.2)$, $sqrt(2.592)$: each step
    multiplies the energy norm of the error by exactly
    $0.6 = (4 - 1) \/ (4 + 1)$, the factor of @eq:gd-bound. After two
    steps the error is the initial one scaled by $0.36$, and the pattern
    repeats forever: the iterates approach $x^*$ but never reach it.
  ] <ex:cg-gradient-descent>

  #figure(diagram(length: 0.85cm, {
    import cetz.draw: *
    for c in (20, 7.2, 2.592) {
      circle((4, 1), radius: (calc.sqrt(c), calc.sqrt(c) / 2),
        stroke: fig-colors.muted + 0.5pt)
    }
    line((0, 0), (1.6, 1.6), (2.56, 0.64), (3.136, 1.216),
      (3.4816, 0.8704), (3.689, 1.0778), (3.8134, 0.9533),
      stroke: fig-colors.secondary + 1pt)
    line((0, 0), (1.6, 1.6), (4, 1), stroke: fig-colors.primary + 1pt)
    fig-point((0, 0), label: $x_0$, label-anchor: "north-east")
    fig-point((1.6, 1.6), label: $x_1$, label-anchor: "south")
    fig-point((4, 1), label: $x^*$, label-anchor: "west")
  }), caption: [Level sets of $f$ for $A = diag(1, 4)$ and
  $b = (4, 4)$ (ellipses through $x_0$, $x_1$ and the second gradient
  descent iterate), with the iterates of @ex:cg-gradient-descent and
  @ex:cg-small. Gradient descent (zigzag line) turns by a right angle at
  every step and approaches $x^*$ slowly. The conjugate gradient method
  makes the same first step, then goes straight to $x^*$ in the second
  one.]) <fig:cg-zigzag>

  == The Conjugate Gradient Algorithm <sec:cg-algorithm>

  Gradient descent wastes work because it keeps returning to directions
  it has already used: in @fig:cg-zigzag, every second step points in
  the same direction as before. The conjugate gradient method avoids
  this. Its first direction is the steepest descent direction, but each
  later direction is the negative gradient corrected so that it is
  A-orthogonal to all previous directions:
  $ d_j^T A d_i = 0 quad "for" i < j. $ <eq:cg-conjugate-directions>
  To see why this helps, stretch the space so that the level sets of
  $f$ become spheres; then A-orthogonal directions become orthogonal
  ones. Minimizing a function with spherical level sets along
  orthogonal directions settles one direction for good at each step:
  a later step never undoes the progress made along an earlier
  direction. In $RR^n$ this suggests that at most $n$ steps are needed,
  and we shall see that this is the case.

  #algorithm(title: "Conjugate gradient (CG)")[
    Input: $A in RR^(n times n)$ SPD, $b in RR^n$, an initial guess
    $x_0$ (e.g. $x_0 = 0$), a tolerance $"tol"$.
    + Set $r_0 = A x_0 - b$ and $d_0 = -r_0$.
    + For $j = 1, 2, dots$:
      + Compute $w = A d_(j-1)$.
      + Set $alpha_j = (r_(j-1)^T r_(j-1)) \/ (d_(j-1)^T w)$.
      + Set $x_j = x_(j-1) + alpha_j d_(j-1)$.
      + Set $r_j = r_(j-1) + alpha_j w$.
      + If $norm(r_j)_2 <= "tol" norm(b)_2$, stop and return $x_j$.
      + Set $beta_j = (r_j^T r_j) \/ (r_(j-1)^T r_(j-1))$.
      + Set $d_j = -r_j + beta_j d_(j-1)$.
  ] <alg:cg>

  The update of $r_j$ follows from
  $A x_j - b = A x_(j-1) - b + alpha_j A d_(j-1)$. The two scalars have
  a clear meaning. The step $alpha_j$ is the exact line search step
  @eq:cg-line-search along $d_(j-1)$: its general form is
  $-d_(j-1)^T r_(j-1) \/ (d_(j-1)^T A d_(j-1))$, and since
  $d_(j-1) = -r_(j-1) + beta_(j-1) d_(j-2)$ with $r_(j-1)$ orthogonal
  to $d_(j-2)$ (@prop:cg-line-search), the numerator equals
  $r_(j-1)^T r_(j-1)$. The coefficient $beta_j$ is the one that makes
  $d_j$ A-orthogonal to $d_(j-1)$; the expression in @alg:cg is a
  simplified form of $r_j^T A d_(j-1) \/ (d_(j-1)^T A d_(j-1))$, valid
  thanks to the orthogonality relations among the residuals. The
  remarkable fact is that A-orthogonality to $d_(j-1)$ alone implies
  A-orthogonality to all older directions, so that
  @eq:cg-conjugate-directions holds with no extra work. This is proved
  by induction on $j$ from the recurrences; the computation is long and
  we omit it. (Many texts write the method with the opposite signs,
  $r = b - A x$ and directions $p_j = -d_j$; the iterates are the
  same.)

  #example(title: "CG on a small system")[
    Take again $A = diag(1, 4)$, $b = (4, 4)$, $x_0 = 0$. Then
    $r_0 = (-4, -4)$, $d_0 = (4, 4)$, $alpha_1 = 32 \/ 80 = 0.4$,
    $x_1 = (1.6, 1.6)$ and $r_1 = (-2.4, 2.4)$, exactly as for gradient
    descent. Now $beta_1 = 11.52 \/ 32 = 0.36$ and
    $d_1 = (2.4, -2.4) + 0.36 (4, 4) = (3.84, -0.96)$. This direction is
    A-orthogonal to $d_0$: $d_1^T A d_0 = 3.84 dot 4 - 0.96 dot 16 = 0$.
    Then $alpha_2 = 11.52 \/ 18.432 = 0.625$ and
    $x_2 = (1.6, 1.6) + 0.625 (3.84, -0.96) = (4, 1) = x^*$. CG finds
    the exact solution in $n = 2$ steps (@fig:cg-zigzag), while
    gradient descent never does.
  ] <ex:cg-small>

  === Cost

  #proposition(title: "Cost of CG")[
    Each iteration of @alg:cg costs one product of $A$ with a vector,
    two inner products and three vector updates, that is, about
    $2 op("nnz")(A) + 10 n$ flops. So $k$ iterations cost
    $O(k op("nnz")(A) + k n)$ flops (plus one product with $A$ for
    $r_0$ if $x_0 != 0$), and the method stores only four vectors of
    length $n$ besides $A$: $x_j$, $r_j$, $d_j$ and $w$.
  ] <prop:cg-cost>

  #proof[
    The product $w = A d_(j-1)$ is computed once per iteration and used
    twice, in $alpha_j$ and in the update of $r_j$; it costs at most
    $2 op("nnz")(A)$ flops (@prop:sp-operations). The inner products are
    $d_(j-1)^T w$ and $r_j^T r_j$, about $2 n$ flops each; the value
    $r_(j-1)^T r_(j-1)$ was computed in the previous iteration, and
    $r_j^T r_j$ also serves the stopping test. The updates of $x_j$,
    $r_j$ and $d_j$ cost about $2 n$ flops each. All vectors of older
    iterations can be overwritten.
  ]

  The cost is dominated by the products with $A$, so CG is especially
  attractive for sparse matrices. Compared with GMRES, which needs
  $O(n k^2)$ flops and $k + 1$ stored vectors for $k$ steps
  (@prop:gmres-cost), CG has constant cost and memory per iteration,
  like the Lanczos algorithm (@sec:kr-lanczos). Gradient descent costs
  about the same per iteration, but converges much more slowly, as we
  show next.

  == Conjugate Gradient and Krylov Subspaces <sec:cg-krylov>

  As presented, CG looks like an optimization method that moves from
  point to point. It is in fact a Krylov subspace method, closely
  related to GMRES. In this section and the next we take $x_0 = 0$.

  #proposition(title: "CG iterates lie in Krylov subspaces")[
    Let $x_0 = 0$ in @alg:cg. Then for every $j >= 1$ (as long as the
    algorithm runs)
    $ d_(j-1), quad r_(j-1), quad x_j in cal(K)_j (A, b). $ <nonum-eq>
  ] <prop:cg-krylov>

  #proof[
    We use induction on $j$ and the fact that
    $A cal(K)_j (A, b) subset.eq cal(K)_(j+1) (A, b)$, since $A$ maps
    $A^i b$ to $A^(i+1) b$. For $j = 1$: $r_0 = -b$, $d_0 = b$ and
    $x_1 = alpha_1 b$ lie in $cal(K)_1 = span(b)$. Assume the claim
    for $j$. Then $r_j = r_(j-1) + alpha_j A d_(j-1)$ is in
    $cal(K)_(j+1)$, because $r_(j-1) in cal(K)_j subset.eq
    cal(K)_(j+1)$ and $A d_(j-1) in A cal(K)_j subset.eq
    cal(K)_(j+1)$. Next $d_j = -r_j + beta_j d_(j-1)$ is in
    $cal(K)_(j+1)$, and so is $x_(j+1) = x_j + alpha_(j+1) d_j$.
  ]

  So CG, like GMRES, picks its $j$-th approximation in
  $cal(K)_j (A, b)$. GMRES picks the vector with the smallest residual.
  CG picks a different one: the vector closest to the solution in the
  energy norm. This is surprising at first, because the algorithm does
  not know $x^*$. The explanation is @eq:cg-energy-identity: minimizing
  $norm(x - x^*)_A$ is the same as minimizing $f(x)$, which the
  algorithm can evaluate. We first characterize the minimizer over a
  subspace.

  #lemma(title: "Best approximation in the energy norm")[
    Let $A in RR^(n times n)$ be SPD, $S subset.eq RR^n$ a subspace and
    $hat(x) in S$. Then $hat(x)$ minimizes $norm(x - x^*)_A$ over
    $x in S$ if and only if its residual $A hat(x) - b$ is orthogonal
    to $S$.
  ] <lem:cg-galerkin>

  #proof[
    The idea is to expand the error around $hat(x)$, as in the proof of
    @prop:cg-quadratic. Every $x in S$ can be written $x = hat(x) + h$
    with $h in S$, and
    $ norm(x - x^*)_A^2 = norm(hat(x) - x^*)_A^2
      + 2 h^T A (hat(x) - x^*) + norm(h)_A^2, $ <nonum-eq>
    where $A (hat(x) - x^*) = A hat(x) - b$. If this residual is
    orthogonal to $S$, the middle term vanishes for every $h in S$, and
    the error is smallest for $h = 0$. Conversely, if
    $s^T (A hat(x) - b) != 0$ for some $s in S$, take $h = t s$ with
    $abs(t)$ small and $t$ of the sign opposite to
    $s^T (A hat(x) - b)$: the middle term is negative and proportional
    to $abs(t)$, the last term is proportional to $t^2$, so for small
    $abs(t)$ the error is smaller than at $hat(x)$.
  ]

  #theorem(title: "Optimality of CG")[
    Let $x_0 = 0$ in @alg:cg, and suppose $r_0, dots, r_(j-1) != 0$.
    Then, in exact arithmetic,
    $ x_j = argmin_(x in cal(K)_j (A, b)) norm(x - x^*)_A
      = argmin_(x in cal(K)_j (A, b)) f(x). $ <eq:cg-optimality>
  ] <thm:cg-optimality>

  #proof[
    The two minimization problems have the same solution by
    @eq:cg-energy-identity. The recurrences of @alg:cg imply, by an
    induction on $j$ that we omit (the same computation that gives
    @eq:cg-conjugate-directions), that the residuals are mutually
    orthogonal: $r_j^T r_i = 0$ for $i < j$. The residuals
    $r_0, dots, r_(j-1)$ are nonzero and orthogonal, hence linearly
    independent, and they lie in $cal(K)_j (A, b)$ by
    @prop:cg-krylov, a subspace of dimension at most $j$. So they form
    a basis of $cal(K)_j (A, b)$, and $r_j$, being orthogonal to all
    of them, is orthogonal to $cal(K)_j (A, b)$. Since
    $x_j in cal(K)_j (A, b)$ (@prop:cg-krylov), @lem:cg-galerkin shows
    that $x_j$ is the minimizer.
  ]

  In other words, CG is not a method that only looks at one direction
  at a time: after $j$ steps it has found the best point of the whole
  $j$-dimensional Krylov subspace for the quadratic function $f$, and
  it did so with short recurrences that store only a few vectors.
  Gradient descent produces iterates in the same Krylov subspaces (the
  same induction applies), but it does not choose the best one.

  #corollary(title: "Finite termination")[
    In exact arithmetic, CG with $x_0 = 0$ finds $x^*$ in at most $n$
    steps.
  ] <cor:cg-finite-termination>

  #proof[
    The nonzero residuals $r_0, r_1, dots$ are mutually orthogonal
    vectors of $RR^n$, and there can be at most $n$ of them. So
    $r_j = 0$, that is $x_j = x^*$, for some $j <= n$.
  ]

  This property matters for the theory more than for practice. Running
  $n$ steps on a dense matrix costs about $n dot 2 n^2 = 2 n^3$ flops,
  more than the $1/3 n^3$ of the Cholesky factorization
  (@sec:ls-symmetric). In floating point arithmetic the orthogonality
  of the residuals is gradually lost, as for the Lanczos algorithm, and
  exact termination does not occur. CG is useful because it usually
  reaches the required accuracy in far fewer than $n$ steps.

  == Convergence of the Conjugate Gradient Method <sec:cg-convergence>

  The optimality property @eq:cg-optimality allows the same polynomial
  analysis as for GMRES (@thm:gmres-bound). Since $A$ is symmetric, its
  eigenvectors can be chosen orthonormal, and no factor $kappa(V)$
  appears.

  #theorem(title: "Polynomial bound for CG")[
    Let $A in RR^(n times n)$ be SPD with eigenvalues
    $lambda_1, dots, lambda_n$, and let $x_j$ be the $j$-th iterate of
    @alg:cg with $x_0 = 0$. Then
    $ norm(x_j - x^*)_A <= min_(q in cal(P)_j, q(0) = 1)
      max_(i = 1, dots, n) abs(q(lambda_i)) dot norm(x_0 - x^*)_A, $
    <eq:cg-polynomial-bound>
    where $cal(P)_j$ is the set of polynomials of degree at most $j$.
  ] <thm:cg-polynomial-bound>

  #proof[
    The idea is to write the error of each vector of the Krylov
    subspace with a polynomial, as for GMRES. Let $e_0 = x_0 - x^* =
    -x^*$. Fix $q in cal(P)_j$ with $q(0) = 1$, and write
    $q(t) = 1 - t p(t)$ with $p in cal(P)_(j-1)$ (as before
    @eq:gmres-polynomial). The vector $x = p(A) b$ lies in
    $cal(K)_j (A, b)$ (@prop:kr-polynomial), and since $b = A x^*$,
    $ x - x^* = p(A) A x^* - x^* = -(I - A p(A)) x^* = q(A) e_0. $
    <nonum-eq>
    By @thm:cg-optimality, $norm(x_j - x^*)_A <= norm(q(A) e_0)_A$.
    Now write $A = U D U^T$ with $U$ orthogonal (@thm:spectral), and
    $c = U^T e_0$. Then $q(A) = U q(D) U^T$ (@prop:eig-polynomial), and
    $ norm(q(A) e_0)_A^2 = e_0^T q(A) A q(A) e_0
      = c^T q(D) D q(D) c = sum_(i=1)^n lambda_i q(lambda_i)^2 c_i^2. $
    <nonum-eq>
    Each $q(lambda_i)^2$ is at most $M^2 = max_i q(lambda_i)^2$, and
    the $lambda_i$ are positive, so the sum is at most
    $M^2 sum_i lambda_i c_i^2 = M^2 e_0^T A e_0 = M^2 norm(e_0)_A^2$.
    Taking square roots gives the bound for this $q$, hence for the
    best one.
  ]

  Everything said about GMRES in @sec:kr-gmres-convergence applies.
  With $m$ distinct eigenvalues the polynomial
  $q(t) = (1 - t \/ mu_1) dots.c (1 - t \/ mu_m)$ gives the bound $0$,
  so CG is exact after at most $m$ steps, which sharpens
  @cor:cg-finite-termination. Eigenvalues gathered in a few tight
  clusters give fast convergence. For SPD matrices all eigenvalues are
  positive, and the worst case is again a spread of eigenvalues close to
  $0$ compared with the largest one, which means a large condition
  number. Choosing for $q$ a rescaled Chebyshev polynomial, the
  polynomial of degree $j$ with $q(0) = 1$ that is smallest on the
  whole interval $[lambda_min, lambda_max]$, gives a bound that depends
  only on $kappa(A)$.

  #theorem(title: "CG bound with the condition number")[
    Under the hypotheses of @thm:cg-polynomial-bound, with
    $kappa = kappa(A) = lambda_max \/ lambda_min$,
    $ norm(x_j - x^*)_A <= 2 ((sqrt(kappa) - 1) / (sqrt(kappa) + 1))^j
      norm(x_0 - x^*)_A. $ <eq:cg-kappa-bound>
  ] <thm:cg-kappa-bound>

  We omit the proof, which consists of evaluating the Chebyshev
  polynomial mentioned above on $[lambda_min, lambda_max]$ and
  inserting it in @eq:cg-polynomial-bound. The result has the same
  shape as @eq:gd-bound for gradient descent, with one decisive
  difference: $kappa$ is replaced by $sqrt(kappa)$. Since
  $kappa >= 1$, the factor $(sqrt(kappa) - 1) \/ (sqrt(kappa) + 1)$ is
  always smaller than $(kappa - 1) \/ (kappa + 1)$, and the number of
  iterations grows like $sqrt(kappa)$ instead of $kappa$.
  @tab:cg-iterations shows how large the difference is. For the matrix
  of @ex:cg-small, $kappa = 4$: the polynomial $q(t) = 1 - 2 t \/ 5$
  takes the values $0.6$ and $-0.6$ at the eigenvalues $1$ and $4$, so
  the bound of @thm:cg-polynomial-bound for $j = 1$ is $0.6$, exactly
  the observed reduction; for $j = 2$ the bound is $0$.

  #figure(
    table(
      columns: 3,
      align: (center, center, center),
      table.header([$kappa(A)$], [gradient descent], [CG]),
      [$10$], [$69$], [$23$],
      [$100$], [$691$], [$73$],
      [$1000$], [$6908$], [$230$],
    ),
    caption: [Number of iterations after which the bounds
      @eq:gd-bound and @eq:cg-kappa-bound guarantee a reduction of the
      energy norm of the error by a factor $10^(-6)$.],
  ) <tab:cg-iterations>

  #important-box[
    For an SPD matrix, CG minimizes the energy norm of the error over
    the Krylov subspace $cal(K)_j (A, b)$, at the cost of one
    matrix--vector product per step and with only four stored vectors.
    Its error after $j$ steps is bounded by the best polynomial
    $q in cal(P)_j$ with $q(0) = 1$ on the eigenvalues, and by
    $2 ((sqrt(kappa) - 1) \/ (sqrt(kappa) + 1))^j$, against
    $((kappa - 1) \/ (kappa + 1))^j$ for gradient descent. For an SPD
    linear system, use CG; never use plain gradient descent.
  ]
]
