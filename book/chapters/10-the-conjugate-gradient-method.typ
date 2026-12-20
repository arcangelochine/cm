#import "../lib.typ": *
#import "../figures/7-sparse-linear-systems/patterns.typ": *

#let chapter-abstract = [
  The conjugate gradient method (CG) is the Krylov subspace method of
  choice for linear systems with a symmetric positive definite matrix.
  We introduce it as an optimization method: solving $A x = b$ is the
  same as minimizing a convex quadratic function, whose distance from
  its minimum is measured by the energy norm. Gradient descent zigzags
  toward the minimum, while CG uses search directions that are
  orthogonal in the energy inner product, at the cost of one
  matrix--vector product per step. Its iterates minimize the energy
  norm of the error over the Krylov subspaces, which gives a polynomial
  convergence bound and a bound in terms of the square root of the
  condition number; experiments show that the latter is only a worst
  case. When convergence is too slow, preconditioning, for instance
  with incomplete factorizations, improves the eigenvalues. The chapter
  ends with a guide to choosing a method for a linear system.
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
  satisfies the norm axioms.#extra

  How different is the energy norm from the 2-norm? Not very, up to
  constants that depend on the eigenvalues of $A$.

  #proposition(title: "Equivalence with the 2-norm")[
    Let $A in RR^(n times n)$ be SPD, with smallest and largest
    eigenvalues $lambda_min > 0$ and $lambda_max$. Then for every
    $x in RR^n$
    $ sqrt(lambda_min) norm(x)_2 <= norm(x)_A
      <= sqrt(lambda_max) norm(x)_2. $ <eq:energy-norm-equivalence>
    Both constants are the best possible: equality holds when $x$ is
    an eigenvector for $lambda_min$ or for $lambda_max$, respectively.#extra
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
    cases.#extra
  ]

  The positivity of $A$ is essential. If $A$ is symmetric and
  invertible but indefinite, it has a negative eigenvalue
  $lambda < 0$ with eigenvector $v$, and $v^T A v = lambda norm(v)_2^2
  < 0$: the square root in @eq:energy-norm is not even defined, so
  $norm(dot.op)_A$ is not a norm.

  #example(title: "Energy norm of a diagonal matrix", extra: true)[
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
  a circle.#extra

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
  @prop:energy-norm-equivalence predicts.#extra The vectors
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
    $ f(x) - f(x^*) = 1/2 norm(x - x^*)_A^2. #extra $ <eq:cg-energy-identity>
    In particular, $x^* = A^(-1) b$ is the unique minimizer of $f$:
    minimizing $f$ is equivalent to solving $A x = b$.
  ] <prop:cg-quadratic>

  #proof(extra: true)[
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
  unknown.#extra We call
  $ r(x) = A x - b = nabla f(x) $ <nonum-eq>
  the _residual_ of $x$, with the same sign as in least squares
  (@def:least-squares): for this problem the residual is the gradient.

  Most optimization algorithms follow one pattern. Start from a guess
  $x_0$. At step $j$, choose a _search direction_ $d_(j-1)$, find the
  best point on the line $x_(j-1) + alpha d_(j-1)$, and move there. The
  methods differ in the choice of the directions. For a quadratic
  function the best step along a line has a formula.

  #proposition(title: "Exact line search", extra: true)[
    Let $f$ be as in @eq:cg-quadratic, $x in RR^n$ with residual
    $r = A x - b$, and $d != 0$. The function
    $phi(alpha) = f(x + alpha d)$ is minimized by
    $ alpha^* = - (d^T r) / (d^T A d), $ <eq:cg-line-search>
    and the residual at the new point $x + alpha^* d$ is orthogonal to
    $d$.
  ] <prop:cg-line-search>

  #proof(extra: true)[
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
  again.#extra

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
  vector updates, about $2 op("nnz")(A) + 8 n$ flops.#extra By
  @prop:cg-line-search, each new residual is orthogonal to the previous
  one: consecutive steps are at right angles.#extra When the level sets are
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

  The proof rests on an inequality on quadratic forms, which says how
  far apart $x^T A x$ and $x^T A^(-1) x$ can be.

  #lemma(title: "Kantorovich inequality", extra: true)[
    Let $A in RR^(n times n)$ be SPD with smallest and largest
    eigenvalues $lambda_min$ and $lambda_max$. Then for every
    $x in RR^n$,
    $ (x^T A x) (x^T A^(-1) x)
      <= (lambda_min + lambda_max)^2 / (4 lambda_min lambda_max)
      (x^T x)^2. $ <eq:kantorovich>
  ] <lem:kantorovich>

  #proof(extra: true)[
    The idea is to pass to the eigenvector basis, where both quadratic
    forms become weighted averages, and to use a one-line inequality on
    numbers. For $x = 0$ there is nothing to prove, and both sides
    scale like $norm(x)^4$, so we may assume $norm(x)_2 = 1$. Write
    $A = U D U^T$ with $U$ orthogonal and $D = diag(lambda_1, dots,
    lambda_n)$ (@thm:spectral), and let $c = U^T x$. Then
    $A^(-1) = U D^(-1) U^T$, and with the weights $w_i = c_i^2$, which
    are nonnegative and sum to $norm(c)^2 = norm(x)^2 = 1$,
    $ x^T A x = sum_i w_i lambda_i, quad
      x^T A^(-1) x = sum_i w_i / lambda_i. $ <nonum-eq>
    Write $a = lambda_min$ and $B = lambda_max$. Every eigenvalue
    lies in $[a, B]$, so $(lambda_i - a)(lambda_i - B) <= 0$, that is
    $lambda_i^2 - (a + B) lambda_i + a B <= 0$. Dividing by
    $lambda_i > 0$ gives $lambda_i + a B \/ lambda_i <= a + B$.
    Multiplying by $w_i$ and summing over $i$:
    $ sum_i w_i lambda_i + a B sum_i w_i / lambda_i <= a + B. $
    <nonum-eq>
    For two nonnegative numbers $p, q$ we have $2 sqrt(p q) <= p + q$
    (because $(sqrt(p) - sqrt(q))^2 >= 0$). With
    $p = sum_i w_i lambda_i$ and $q = a B sum_i w_i \/ lambda_i$ this
    gives $2 sqrt(a B (x^T A x)(x^T A^(-1) x)) <= a + B$. Squaring and
    dividing by $4 a B$ gives @eq:kantorovich.
  ]

  #proof(title: [of @thm:gd-convergence], extra: true)[
    The idea is to compute exactly how much one step reduces the error,
    and then to bound this reduction with @lem:kantorovich. Let
    $e_k = x_k - x^*$, so that $r_k = A x_k - b = A e_k$. If
    $r_(k-1) = 0$ then $x_(k-1) = x^*$ and the bound is trivial, so let
    $r = r_(k-1) != 0$ and $alpha = r^T r \/ (r^T A r)$. One step gives
    $e_k = e_(k-1) - alpha r$, hence
    $ norm(e_k)_A^2 = norm(e_(k-1))_A^2 - 2 alpha r^T A e_(k-1)
      + alpha^2 r^T A r. $ <nonum-eq>
    Since $A e_(k-1) = r$, the middle term is $-2 alpha r^T r$; with
    the value of $alpha$, the last two terms add up to
    $-(r^T r)^2 \/ (r^T A r)$. Moreover
    $norm(e_(k-1))_A^2 = e_(k-1)^T A e_(k-1) = r^T A^(-1) r$, because
    $e_(k-1) = A^(-1) r$. Therefore
    $ norm(e_k)_A^2 = norm(e_(k-1))_A^2 (1 - (r^T r)^2 /
      ((r^T A r)(r^T A^(-1) r))). $ <nonum-eq>
    By @lem:kantorovich the fraction is at least
    $4 lambda_min lambda_max \/ (lambda_min + lambda_max)^2$, so the
    bracket is at most
    $ 1 - (4 lambda_min lambda_max) / (lambda_min + lambda_max)^2
      = ((lambda_max - lambda_min) / (lambda_max + lambda_min))^2
      = ((kappa(A) - 1) / (kappa(A) + 1))^2, $ <nonum-eq>
    where in the last step we divided numerator and denominator by
    $lambda_min$. Taking square roots, each step reduces
    $norm(e)_A$ by at least the factor $(kappa - 1) \/ (kappa + 1)$,
    and applying this $k$ times gives @eq:gd-bound.
  ]

  The next example shows that the bound cannot be improved: there are starting
  points for which every step reduces the error by exactly the factor
  in @eq:gd-bound.#extra Since $kappa(A) >= 1$, the factor
  $(kappa - 1) \/ (kappa + 1)$ is smaller than $1$, so gradient descent
  always converges. But when $kappa(A)$ is large the factor is very
  close to $1$, and the number of iterations needed is roughly
  proportional to $kappa(A)$: for $kappa(A) = 100$ the factor is about
  $0.98$, and reducing the bound by $10^(-6)$ takes about $690$
  iterations.#extra

  #example(title: "Gradient descent zigzags", extra: true)[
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

  The picture gets worse quickly as $kappa(A)$ grows. For
  $A = diag(1, 100)$ the level sets are ellipses ten times longer than
  they are wide (the ratio of the axes is $sqrt(kappa(A))$). Gradient
  descent then makes many short zigzag steps across the narrow valley,
  and after $30$ steps it can still be far from $x^*$. The conjugate
  gradient method, introduced next, still reaches $x^*$ in two steps,
  as it does for every $2 times 2$ SPD system
  (@cor:cg-finite-termination).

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
  $r_(j-1)^T r_(j-1)$.#extra The coefficient $beta_j$ is the one that makes
  $d_j$ A-orthogonal to $d_(j-1)$; the expression in @alg:cg is a
  simplified form of $r_j^T A d_(j-1) \/ (d_(j-1)^T A d_(j-1))$, valid
  thanks to the orthogonality relations among the residuals.#extra The
  remarkable fact is that A-orthogonality to $d_(j-1)$ alone implies
  A-orthogonality to all older directions, so that
  @eq:cg-conjugate-directions holds with no extra work. This is proved
  by induction on $j$ in @prop:cg-orthogonality below. (Many texts
  write the method with the opposite signs, $r = b - A x$ and
  directions $p_j = -d_j$; the iterates are the same.)

  #proposition(title: "Orthogonality relations of CG", extra: true)[
    Run @alg:cg in exact arithmetic and suppose
    $r_0, dots, r_(j-1) != 0$, so that the vectors
    $r_0, dots, r_j$ and $d_0, dots, d_j$ are defined by the
    recurrences. Then for all $0 <= i < k <= j$
    $ r_k^T r_i = 0, quad r_k^T d_i = 0, quad d_k^T A d_i = 0. $
    <eq:cg-orthogonality>
    Moreover $beta_k = r_k^T A d_(k-1) \/ (d_(k-1)^T A d_(k-1))$ for
    $1 <= k <= j$.
  ] <prop:cg-orthogonality>

  #proof(extra: true)[
    The idea is to check the three relations for the newest vectors
    $r_(k+1)$ and $d_(k+1)$, assuming them for all older ones; each
    check uses one recurrence of @alg:cg and the hypothesis. We use
    the recurrences $r_(k+1) = r_k + alpha_(k+1) A d_k$ and
    $d_(k+1) = -r_(k+1) + beta_(k+1) d_k$, with
    $alpha_(k+1) = r_k^T r_k \/ (d_k^T A d_k)$,
    $beta_(k+1) = r_(k+1)^T r_(k+1) \/ (r_k^T r_k)$ and $d_0 = -r_0$.

    _Two preliminary facts._ First, $r_k^T d_k = -r_k^T r_k$ for
    every $k$: for $k = 0$ because $d_0 = -r_0$, and for $k >= 1$
    because $r_k^T d_k = -r_k^T r_k + beta_k r_k^T d_(k-1)$ and the
    last product is $0$ by the hypothesis below. Second, if
    $r_k != 0$ then $d_k != 0$ (since $r_k^T d_k != 0$), so
    $d_k^T A d_k > 0$ and $alpha_(k+1) > 0$ is well defined.

    _Induction._ For $j = 0$ there is nothing to prove. Assume
    @eq:cg-orthogonality for all indices up to $k < j$; we prove it
    for pairs $(i, k + 1)$ with $i <= k$.

    The residual against old directions. We have
    $r_(k+1)^T d_i = r_k^T d_i + alpha_(k+1) d_k^T A d_i$. For $i < k$
    both terms vanish by hypothesis. For $i = k$ the sum is
    $-r_k^T r_k + alpha_(k+1) d_k^T A d_k = -r_k^T r_k + r_k^T r_k = 0$
    by the first preliminary fact and the value of $alpha_(k+1)$.

    The residual against old residuals. From the recurrence for the
    directions, $r_i = -d_i + beta_i d_(i-1)$ (with $r_0 = -d_0$), so
    $r_(k+1)^T r_i$ is a combination of $r_(k+1)^T d_i$ and
    $r_(k+1)^T d_(i-1)$, which we just proved to be $0$.

    The new direction against old directions. For $i <= k$,
    $A d_i = (r_(i+1) - r_i) \/ alpha_(i+1)$, so
    $ r_(k+1)^T A d_i = (r_(k+1)^T r_(i+1) - r_(k+1)^T r_i) /
      alpha_(i+1). $ <nonum-eq>
    For $i < k$ both products vanish (just proved), and
    $d_(k+1)^T A d_i = -r_(k+1)^T A d_i + beta_(k+1) d_k^T A d_i = 0$.
    For $i = k$ only the first product survives:
    $r_(k+1)^T A d_k = r_(k+1)^T r_(k+1) \/ alpha_(k+1)
    = beta_(k+1) d_k^T A d_k$, after inserting $alpha_(k+1)$ and
    $beta_(k+1)$. Hence
    $d_(k+1)^T A d_k = -beta_(k+1) d_k^T A d_k + beta_(k+1) d_k^T A d_k
    = 0$, and the last identity is exactly the claimed formula for
    $beta_(k+1)$.
  ]

  In words: CG needs to make each new direction A-orthogonal only to the
  previous one, and the short recurrences take care of all the others.
  This is why the method stores only a few vectors.#extra

  #example(title: "CG on a small system", extra: true)[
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
    length $n$ besides $A$: $x_j$, $r_j$, $d_j$ and $w$.#extra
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
  like the Lanczos algorithm (@sec:kr-lanczos).#extra Gradient descent costs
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

  #proof(extra: true)[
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
  algorithm can evaluate.#extra We first characterize the minimizer over a
  subspace.

  #lemma(title: "Best approximation in the energy norm", extra: true)[
    Let $A in RR^(n times n)$ be SPD, $S subset.eq RR^n$ a subspace and
    $hat(x) in S$. Then $hat(x)$ minimizes $norm(x - x^*)_A$ over
    $x in S$ if and only if its residual $A hat(x) - b$ is orthogonal
    to $S$.
  ] <lem:cg-galerkin>

  #proof(extra: true)[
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

  #proof(extra: true)[
    The two minimization problems have the same solution by
    @eq:cg-energy-identity. By @prop:cg-orthogonality the residuals
    are mutually orthogonal: $r_j^T r_i = 0$ for $i < j$. The residuals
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
  same induction applies), but it does not choose the best one.#extra

  #corollary(title: "Finite termination")[
    In exact arithmetic, CG with $x_0 = 0$ finds $x^*$ in at most $n$
    steps.
  ] <cor:cg-finite-termination>

  #proof(extra: true)[
    The nonzero residuals $r_0, r_1, dots$ are mutually orthogonal
    vectors of $RR^n$, and there can be at most $n$ of them. So
    $r_j = 0$, that is $x_j = x^*$, for some $j <= n$.
  ]

  This property matters for the theory more than for practice. Running
  $n$ steps on a dense matrix costs about $n dot 2 n^2 = 2 n^3$ flops,
  more than the $1/3 n^3$ of the Cholesky factorization
  (@sec:ls-symmetric). In floating point arithmetic the orthogonality
  of the residuals is gradually lost, as for the Lanczos algorithm, and
  exact termination does not occur.#extra CG is useful because it usually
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

  #proof(extra: true)[
    The idea is to insert into @eq:cg-polynomial-bound one good
    polynomial: a rescaled Chebyshev polynomial, which stays small on
    the whole interval $[lambda_min, lambda_max]$ while being $1$ at
    $0$. If $kappa = 1$, then $A = lambda I$ and
    $q(t) = 1 - t \/ lambda$ gives the bound $0$ for every $j >= 1$, as
    claimed; so let $kappa > 1$.

    _Chebyshev polynomials._ Define $T_0(t) = 1$, $T_1(t) = t$ and
    $T_(j+1)(t) = 2 t T_j(t) - T_(j-1)(t)$. By induction $T_j$ is a
    polynomial of degree $j$. For every nonzero $z$ (real or complex)
    we have
    $ T_j (1/2 (z + z^(-1))) = 1/2 (z^j + z^(-j)), $ <eq:chebyshev-z>
    because both sides are equal for $j = 0, 1$ and satisfy the same
    recurrence:
    $(z + z^(-1)) dot 1/2 (z^j + z^(-j)) - 1/2 (z^(j-1) + z^(-(j-1)))
    = 1/2 (z^(j+1) + z^(-(j+1)))$. For $t in [-1, 1]$ write
    $t = cos theta$ and take $z = e^(i theta)$: then
    $1/2 (z + z^(-1)) = cos theta$ and @eq:chebyshev-z gives
    $T_j (cos theta) = cos(j theta)$, so $abs(T_j (t)) <= 1$ on
    $[-1, 1]$.

    _The polynomial._ Let $a = lambda_min$, $B = lambda_max$ and
    $tau = (B + a) \/ (B - a) = (kappa + 1) \/ (kappa - 1) > 1$. The
    map $lambda |-> (B + a - 2 lambda) \/ (B - a)$ sends $[a, B]$ onto
    $[-1, 1]$ and $0$ to $tau$. So
    $ q(lambda) = T_j ((B + a - 2 lambda) / (B - a)) / T_j (tau) $
    <nonum-eq>
    has degree $j$, satisfies $q(0) = 1$, and
    $abs(q(lambda_i)) <= 1 \/ T_j (tau)$ for every eigenvalue.

    _Evaluating $T_j (tau)$._ Choose $z > 1$ with
    $1/2 (z + z^(-1)) = tau$, that is
    $z = tau + sqrt(tau^2 - 1)$. Since
    $tau^2 - 1 = 4 kappa \/ (kappa - 1)^2$,
    $ z = (kappa + 1 + 2 sqrt(kappa)) / (kappa - 1)
      = (sqrt(kappa) + 1)^2 / ((sqrt(kappa) - 1)(sqrt(kappa) + 1))
      = (sqrt(kappa) + 1) / (sqrt(kappa) - 1). $ <nonum-eq>
    By @eq:chebyshev-z, $T_j (tau) = 1/2 (z^j + z^(-j)) >= 1/2 z^j$, so
    $ max_i abs(q(lambda_i)) <= 2 z^(-j)
      = 2 ((sqrt(kappa) - 1) / (sqrt(kappa) + 1))^j. $ <nonum-eq>
    Inserting this $q$ in @eq:cg-polynomial-bound gives
    @eq:cg-kappa-bound.
  ]

  The bound has the same
  shape as @eq:gd-bound for gradient descent, with one decisive
  difference: $kappa$ is replaced by $sqrt(kappa)$. Since
  $kappa >= 1$, the factor $(sqrt(kappa) - 1) \/ (sqrt(kappa) + 1)$ is
  always smaller than $(kappa - 1) \/ (kappa + 1)$, and the number of
  iterations grows like $sqrt(kappa)$ instead of $kappa$.
  @tab:cg-iterations shows how large the difference is.#extra For the matrix
  of @ex:cg-small, $kappa = 4$: the polynomial $q(t) = 1 - 2 t \/ 5$
  takes the values $0.6$ and $-0.6$ at the eigenvalues $1$ and $4$, so
  the bound of @thm:cg-polynomial-bound for $j = 1$ is $0.6$, exactly
  the observed reduction; for $j = 2$ the bound is $0$.#extra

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
      energy norm of the error by a factor $10^(-6)$.#extra],
  ) <tab:cg-iterations>

  === The condition number bound is only a worst case

  @thm:cg-kappa-bound is easy to remember, but it can mislead. The only
  information about $A$ it uses is $kappa(A)$, that is, the largest
  and the smallest eigenvalue. Everything in between is ignored, while
  @thm:cg-polynomial-bound shows that CG depends on all the
  eigenvalues. Consider three SPD matrices with the same extreme
  eigenvalues $1$ and $1000$, so with the same $kappa = 1000$
  (@fig:cg-spectra). In $A_1$ the eigenvalues are spread evenly over
  $[1, 1000]$. In $A_2$ they form two tight groups, one near $1$ and one
  near $1000$, with nothing in between. In $A_3$ they are spaced
  logarithmically: many of them are close to $1$, the rest thin out
  toward $1000$.

  #figure(diagram({
    import cetz.draw: *
    let sx(l) = 7 * (l - 1) / 999
    let rows = (
      (array.range(20).map(i => 1 + 999 * i / 19), fig-colors.primary,
        $A_1$),
      (array.range(20).map(i => if i < 10 { 1 + i / 9 }
        else { 990 + 10 * (i - 10) / 9 }), fig-colors.tertiary, $A_2$),
      (array.range(20).map(i => calc.pow(10, 3 * i / 19)),
        fig-colors.secondary, $A_3$),
    )
    for (k, (ls, c, name)) in rows.enumerate() {
      let y = -0.6 * k
      line((0, y), (7, y), stroke: fig-colors.muted + 0.5pt)
      for l in ls { circle((sx(l), y), radius: 0.05, fill: c,
        stroke: none) }
      content((-0.1, y), text(fill: c, name), anchor: "east")
    }
    line((0, -1.45), (7, -1.45), stroke: fig-colors.muted + 0.5pt,
      mark: (end: "stealth"))
    for t in (1, 250, 500, 750, 1000) {
      line((sx(t), -1.4), (sx(t), -1.5), stroke: fig-colors.muted + 0.5pt)
      content((sx(t), -1.5), $#t$, anchor: "north")
    }
    content((7.1, -1.45), $lambda$, anchor: "west")
  }), caption: [Twenty eigenvalues of three SPD matrices with the same
  condition number $kappa = 1000$: spread evenly ($A_1$), in two tight
  clusters at the ends of the interval ($A_2$), and spaced
  logarithmically ($A_3$). The bound @eq:cg-kappa-bound is the same for
  the three matrices, but CG is fastest on $A_2$ and slowest on
  $A_3$.]) <fig:cg-spectra>

  On which matrix does CG converge fastest? By @thm:cg-polynomial-bound
  we need a polynomial $q$ with $q(0) = 1$ that is small at the
  eigenvalues, and only there. For $A_2$ this is easy: $q$ must be small
  near $1$ and near $1000$, but between the two clusters it may take any
  value, even very large ones, because there are no eigenvalues there.
  So CG converges fast on $A_2$, as in @fig:kr-gmres-clusters for GMRES.
  For $A_1$, $q$ must be small on points spread over the whole
  interval. For $A_3$ the task is hardest: $q$ must be small at many
  eigenvalues close to the smallest one, so it must fall from $q(0) = 1$
  to almost $0$ in a very short distance, and polynomials of low degree
  cannot fall so steeply. The bound @eq:cg-kappa-bound is the same for
  all three matrices.

  @fig:cg-convergence shows an experiment with $n = 200$, the
  eigenvalues of $A_1$ and $A_3$ chosen as above (200 of them),
  $b = (1, dots, 1)$ and $x_0 = 0$. We use diagonal matrices: CG depends
  only on the eigenvalues of $A$ and on the components of $b$ along
  the eigenvectors, so this is no loss of generality. On both matrices
  the error stays below the bound, as it must. On $A_3$ the bound
  describes the behavior rather well. On $A_1$ CG is much faster than
  predicted: it reduces the error by $10^(-6)$ after $77$ steps, while
  the bound guarantees this only after $230$ steps
  (@tab:cg-iterations). The convergence also accelerates as the
  iterations proceed. A matrix of type $A_2$, with $100$ eigenvalues in
  $[1, 2]$ and $100$ in $[990, 1000]$, needs only $19$ steps for the
  same reduction.#extra Gradient descent on $A_1$ has barely started
  after $100$ steps: its error is still about $0.57$ times the initial
  one. GMRES applied to the same two matrices shows the same ranking:
  after $80$ steps its relative residual is about $2 dot 10^(-7)$ for
  $A_1$ and about $10^(-3)$ for $A_3$. For an SPD matrix, however, CG is
  the right choice, because it needs only a few vectors and constant
  work per step, while the cost and storage of GMRES grow with the
  number of steps (@prop:gmres-cost).

  #figure(diagram(plot.plot(..fig-plot-style,
    legend: "inner-south-west",
    x-label: $j$, y-label: $log_(10) e_j$,
    x-min: 0, x-max: 100, y-min: -8.5, y-max: 0.5, {
    plot.add(((0, 0.00), (4, -0.11), (8, -0.17), (12, -0.22),
      (16, -0.28), (20, -0.36), (24, -0.47), (28, -0.62), (32, -0.83),
      (36, -1.09), (40, -1.39), (44, -1.74), (48, -2.12), (52, -2.55),
      (56, -3.01), (60, -3.51), (64, -4.06), (68, -4.64), (72, -5.27),
      (76, -5.93), (80, -6.64), (84, -7.39), (88, -8.18)),
      style: (stroke: fig-colors.primary + 1pt), label: [CG, $A_1$])
    plot.add(((0, 0.00), (4, -0.07), (8, -0.16), (12, -0.26),
      (16, -0.37), (20, -0.48), (24, -0.59), (28, -0.71), (32, -0.83),
      (36, -0.96), (40, -1.09), (44, -1.22), (48, -1.37), (52, -1.49),
      (56, -1.62), (60, -1.75), (64, -1.89), (68, -2.03), (72, -2.17),
      (76, -2.31), (80, -2.47), (84, -2.60), (88, -2.74), (92, -2.90),
      (96, -3.03), (100, -3.16)),
      style: (stroke: fig-colors.secondary + 1pt), label: [CG, $A_3$])
    plot.add(domain: (0, 100), samples: 50, j => calc.log(2 * calc.pow(
      (calc.sqrt(1000) - 1) / (calc.sqrt(1000) + 1), j)),
      style: (stroke: (paint: fig-colors.muted, thickness: 1pt,
        dash: "dashed")), label: [bound])
    plot.add(((0, 0.00), (4, -0.08), (8, -0.11), (12, -0.12),
      (16, -0.13), (20, -0.14), (24, -0.15), (28, -0.16), (32, -0.16),
      (36, -0.17), (40, -0.18), (44, -0.18), (48, -0.19), (52, -0.19),
      (56, -0.20), (60, -0.20), (64, -0.21), (68, -0.21), (72, -0.22),
      (76, -0.22), (80, -0.22), (84, -0.23), (88, -0.23), (92, -0.24),
      (96, -0.24), (100, -0.24)),
      style: (stroke: fig-colors.tertiary + 1pt), label: [GD, $A_1$])
  })), caption: [Relative error
  $e_j = norm(x_j - x^*)_A \/ norm(x_0 - x^*)_A$ (logarithmic scale)
  for $n = 200$ and $kappa = 1000$: CG on the evenly spread spectrum
  $A_1$ and on the logarithmic spectrum $A_3$ of @fig:cg-spectra, the
  bound @eq:cg-kappa-bound (dashed, the same for both), and gradient
  descent on $A_1$. Both CG curves stay below the bound; on $A_1$ CG
  is far faster than the bound predicts, while gradient descent hardly
  moves.]) <fig:cg-convergence>

  The lesson is practical. A large condition number is a warning sign,
  and in general it does make CG slower, but the bound
  @eq:cg-kappa-bound describes the worst case over all matrices with
  that condition number. On a given problem CG may converge much
  faster, so it is always worth trying.

  #important-box[
    For an SPD matrix, CG minimizes the energy norm of the error over
    the Krylov subspace $cal(K)_j (A, b)$, at the cost of one
    matrix--vector product per step and with only four stored vectors.
    Its error after $j$ steps is bounded by the best polynomial
    $q in cal(P)_j$ with $q(0) = 1$ on the eigenvalues, and by
    $2 ((sqrt(kappa) - 1) \/ (sqrt(kappa) + 1))^j$, against
    $((kappa - 1) \/ (kappa + 1))^j$ for gradient descent. The bound
    with $kappa$ is a worst case: the actual speed depends on all the
    eigenvalues, and clustered eigenvalues give fast convergence. For
    an SPD linear system, use CG; never use plain gradient descent.
  ]

  == Preconditioning <sec:cg-preconditioning>

  The previous sections showed that Krylov methods are fast when the
  eigenvalues of the matrix are favorable (a few clusters, far from
  $0$) and slow when they are not (many eigenvalues close to $0$, or a
  large condition number). When CG, MINRES or GMRES converge too
  slowly, we cannot change the method's polynomial machinery, but we can
  change the problem: we replace $A x = b$ by an equivalent system, with
  the same solution $x^*$, whose matrix has better eigenvalues. This is
  called _preconditioning_.

  Let $A in RR^(n times n)$ be invertible, not necessarily symmetric,
  and let $P in RR^(n times n)$ be invertible. Multiplying both sides of
  $A x = b$ by $P$ gives
  $ P A x = P b, $ <eq:left-preconditioning>
  which has exactly the same solutions as $A x = b$, because $P$ can be
  undone by multiplying by $P^(-1)$. We may therefore run GMRES on the
  matrix $tilde(A) = P A$ and the vector $tilde(b) = P b$ instead of on
  $A$ and $b$. In exact arithmetic the solution is the same, but if
  $P A$ has better eigenvalues than $A$ (moved away from $0$, more
  concentrated, clustered), GMRES converges in fewer steps. The matrix
  $P$ is called a _preconditioner_, and since it acts from the left,
  @eq:left-preconditioning is _left preconditioning_. In
  _right preconditioning_ $P$ acts on the unknown:
  $ A P y = b, quad x = P y. $ <eq:right-preconditioning>
  We first solve for $y$ with GMRES, then recover $x = P y$; indeed
  $A (P y) = b$. The two versions lead to the same eigenvalues, because
  $A P = P^(-1) (P A) P$ is similar to $P A$; they differ in which
  residual GMRES minimizes.#extra

  === What makes a good preconditioner

  The two obvious choices are both bad, and they show what we want.
  With $P = I$ nothing changes. With $P = A^(-1)$ we get $P A = I$,
  whose condition number is $1$, the best possible, and GMRES would
  converge in one step. But every step of GMRES multiplies a vector by
  $tilde(A) = P A$, so it must apply $A^(-1)$ to a vector: this is
  solving a linear system with $A$, the problem we started from, and at
  every step. Note that the condition number of $P$ itself plays no
  role; what matters is the eigenvalue distribution of $P A$. A good
  preconditioner balances two requirements. First, applying $P$ to a
  vector must be cheap, much cheaper than solving $A x = b$; usually
  $P^(-1)$ is the matrix we know, and applying $P$ means solving a
  simple linear system with $P^(-1)$. Second, the preconditioned matrix
  ($P A$, $A P$, or $P A P^T$ below) must have favorable eigenvalues: a
  few clusters, away from $0$, a small condition number.

  In other words, $P^(-1)$ should be an approximation of $A$ that is
  easy to invert. There is no universal recipe. For some classes of
  problems it is known which preconditioners work; for others, finding
  one is an open research problem. Simple choices take for $P^(-1)$ a
  part of $A$ that leads to easy systems: its diagonal,
  $P^(-1) = diag(a_(1 1), dots, a_(n n))$ (the _Jacobi
  preconditioner_), or its upper (or lower) triangular part, which is
  applied by a backward (or forward) substitution (@sec:ls-easy).

  === Incomplete factorizations

  A more powerful idea, for sparse matrices, starts from the LU
  factorization. A factorization $A = L U$ would solve the problem
  completely, with one forward and one backward substitution. For a
  sparse matrix, however, the factors suffer from fill-in
  (@def:fill-in): they can have far more nonzeros than $A$, too many to
  store or to compute with. An _incomplete LU factorization_ (ILU) runs
  Gaussian elimination but keeps only some of the entries of the
  factors and discards the others. Two common rules are: keep only the
  entries in positions where $A$ itself is nonzero (a very aggressive
  rule, called ILU(0)); or keep all entries except those whose absolute
  value is below a tolerance such as $10^(-3)$. The result is a pair
  $tilde(L)$, $tilde(U)$ of sparse triangular matrices with
  $ A approx tilde(L) tilde(U). $ <nonum-eq>
  This is not a factorization of $A$: the approximation can be good or
  bad, depending on the matrix. We then use
  $P = tilde(U)^(-1) tilde(L)^(-1)$, so that $P^(-1) = tilde(L)
  tilde(U) approx A$ and $P A approx I$.

  #warning-box[
    Never form the preconditioner $P$ explicitly. GMRES only needs
    products of $tilde(A) = P A$ with vectors. Even when $tilde(L)$ and
    $tilde(U)$ are very sparse, their inverses are in general dense, so
    computing $P = tilde(U)^(-1) tilde(L)^(-1)$ would cost $O(n^3)$
    flops and $n^2$ memory. To compute $z = P v$, solve
    $tilde(L) w = v$ by forward substitution and then $tilde(U) z = w$
    by backward substitution; this costs about
    $2 op("nnz")(tilde(L)) + 2 op("nnz")(tilde(U))$ flops
    (@prop:sp-triangular-solve).
  ]

  === Symmetric preconditioning for CG

  For CG there is a difficulty. CG requires an SPD matrix, but if $A$
  is SPD, $P A$ is in general not even symmetric, also when $P$ is SPD.
  We want to keep the structure, so we precondition symmetrically:
  $ P A P^T y = P b, quad x = P^T y. $ <eq:symmetric-preconditioning>
  Indeed, multiplying the first equation by $P^(-1)$ gives
  $A (P^T y) = b$. The matrix $P A P^T$ is symmetric, and it is
  positive definite: for $y != 0$ we have $P^T y != 0$ ($P$ is
  invertible), so $y^T P A P^T y = (P^T y)^T A (P^T y) > 0$.#extra So we can
  apply CG to the matrix $P A P^T$ and the vector $P b$, and recover
  $x = P^T y$ at the end. Its eigenvalues are those of
  $P^T P A = P^T (P A P^T) P^(-T)$, so the goal is now
  $P^T P approx A^(-1)$.#extra

  The common choice is the _incomplete Cholesky factorization_: the
  Cholesky algorithm (@thm:cholesky) run with the same dropping rules
  as ILU, which gives a sparse lower triangular $tilde(L)$ with
  $A approx tilde(L) tilde(L)^T$. (For some SPD matrices the dropping
  can produce a nonpositive pivot, and the incomplete factorization
  breaks down; for matrices such as the one of @ex:cg-poisson this does
  not happen.)#extra Then $P = tilde(L)^(-1)$ and
  $ P A P^T = tilde(L)^(-1) A tilde(L)^(-T) approx I, quad
    P^T P = (tilde(L) tilde(L)^T)^(-1) approx A^(-1). $ <nonum-eq>
  As before, $P$ is never formed. Each CG step computes
  $P A P^T d$ as follows: solve $tilde(L)^T u = d$ (backward
  substitution), compute $w = A u$, solve $tilde(L) z = w$ (forward
  substitution). This adds about $4 op("nnz")(tilde(L))$ flops to the
  cost of a step of CG.#extra

  #example(title: "The two-dimensional Poisson matrix")[
    The discretization of the Poisson equation on a square grid of
    $m times m$ points gives an SPD matrix of order $n = m^2$ with
    entries $4$ on the diagonal and $-1$ for each pair of neighboring
    grid points:
    $ A = mat(T, -I, , ; -I, T, dots.down, ; , dots.down, dots.down,
      -I; , , -I, T), quad
      T = mat(4, -1, , ; -1, 4, dots.down, ; , dots.down, dots.down,
      -1; , , -1, 4) in RR^(m times m). $ <nonum-eq>
    So $A$ is banded, with bandwidth $m$, and has at most five nonzeros
    per row. Its Cholesky factor fills the whole band (@thm:sp-banded-lu,
    @fig:cg-poisson-pattern). The matrix has many eigenvalues close to
    $0$ compared with the largest one, so plain CG is slow. For $m = 30$
    ($n = 900$) the eigenvalues lie in $[0.0205, 7.98]$, so
    $kappa(A) approx 389$, and CG with $x_0 = 0$ and
    $b = (1, dots, 1)$ needs $55$ steps to reduce the relative residual
    below $10^(-8)$.#extra The Jacobi preconditioner does nothing here: the
    diagonal of $A$ is $4 I$, and scaling by a constant does not change
    the iterates.#extra Incomplete Cholesky with the pattern of $A$ keeps
    $2640$ nonzeros in $tilde(L)$, against $26986$ in the exact Cholesky
    factor.#extra With it, the preconditioned matrix has
    $kappa(P A P^T) approx 35$, and CG needs $28$ steps.#extra Each step costs
    about $1.5$ times a step of plain CG, so the total work still
    decreases; incomplete factorizations that drop fewer entries give
    larger gains at a higher cost per step.#extra
  ] <ex:cg-poisson>

  #figure(diagram(length: 1cm, {
    import cetz.draw: *
    let low = ((1, 1), (2, 1), (2, 2), (3, 2), (3, 3), (4, 1), (4, 4),
      (5, 2), (5, 4), (5, 5), (6, 3), (6, 5), (6, 6), (7, 4), (7, 7),
      (8, 5), (8, 7), (8, 8), (9, 6), (9, 8), (9, 9))
    let fill = ((4, 2), (4, 3), (5, 3), (6, 4), (7, 5), (7, 6), (8, 6),
      (9, 7))
    fig-spy(9, origin: (0, 0), cell: 0.3,
      layers: ((fig-colors.primary, low),), label: $tilde(L)$)
    fig-spy(9, origin: (4, 0), cell: 0.3,
      layers: ((fig-colors.primary, low), (fig-colors.secondary, fill)),
      label: $L$)
  }), caption: [Sparsity patterns for the Poisson matrix with $m = 3$
  ($n = 9$). Left: the incomplete Cholesky factor $tilde(L)$ with the
  pattern of $A$, that is, the $21$ nonzeros of the lower triangle of
  $A$. Right: the exact Cholesky factor $L$, which also has $8$ fill-in
  entries (second color) and fills the band. For larger $m$ the
  difference grows: about $m^3$ nonzeros against $3 m^2$.])
  <fig:cg-poisson-pattern>

  #important-box[
    Preconditioning replaces $A x = b$ by an equivalent system with
    better eigenvalues: $P A x = P b$ (left), $A P y = b$ with
    $x = P y$ (right), or, for CG, $P A P^T y = P b$ with $x = P^T y$,
    which keeps the matrix SPD. A good preconditioner is cheap to apply
    and makes the eigenvalues of the preconditioned matrix favorable;
    $P = A^(-1)$ is perfect for the second requirement and useless for
    the first. Incomplete LU and incomplete Cholesky factorizations are
    standard choices for sparse matrices. The matrix $P$ is never
    formed: it is applied to vectors by triangular solves.
  ]

  == Choosing a Method for a Linear System <sec:cg-choosing-method>

  We have now seen the main methods for a square linear system
  $A x = b$ with $A$ invertible. Which one should we use? Two questions
  decide: how large is $A$, and what structure does it have (symmetric,
  SPD, sparse)? One rule holds in all cases: never compute $A^(-1)$
  (@sec:ls-linear-systems). @tab:cg-choosing-method summarizes the
  choice.

  #figure(
    table(
      columns: 3,
      align: (left, left, left),
      table.header([Structure of $A$], [small or dense], [large and
        sparse]),
      [general], [LU with partial pivoting], [GMRES],
      [symmetric], [$L D L^T$ (with symmetric pivoting)], [MINRES],
      [SPD], [Cholesky], [CG],
    ),
    caption: [Default choice of method for $A x = b$. For large sparse
      matrices, a direct method is also fine when the factors stay
      sparse after a reordering; an iterative method that converges too
      slowly needs a preconditioner.],
  ) <tab:cg-choosing-method>

  For a matrix of moderate size, a direct method is the natural choice
  (@sec:ls-direct-iterative). Without special structure, use the LU
  factorization with partial pivoting (@sec:ls-pivoting). For a
  symmetric matrix use the $L D L^T$ factorization, and for an SPD
  matrix the Cholesky factorization (@sec:ls-symmetric), which is half
  as expensive as LU and stable without pivoting. The QR factorization
  also solves square systems (@prop:ls-solve-qr) and is sometimes chosen
  for its stability, but LU gives the same solution at about half the
  cost (@tab:ls-factorization-costs). This is why general-purpose
  solvers, such as the backslash operator of Octave, use LU.

  For a large matrix, a dense factorization is out of reach
  (@sec:kr-iterative), and we use a Krylov method chosen by structure:
  GMRES in general (@sec:kr-gmres), MINRES for symmetric matrices
  (@sec:kr-lanczos), CG for SPD matrices. There is one important
  exception. If $A$ is very sparse and its LU or Cholesky factors stay
  sparse, possibly after a reordering with approximate minimum degree or
  reverse Cuthill--McKee (@sec:sp-orderings), a sparse direct method is
  fast and gives the solution to full accuracy. In practice one runs
  the reordering and looks at the resulting pattern: if the nonzeros are
  concentrated in a narrow band or envelope, the factor stays inside it
  (@thm:sp-envelope); if many nonzeros remain far from the diagonal,
  the factor will be nearly dense and an iterative method is the better
  choice. Finding the best ordering is NP-hard, and for some matrices no
  ordering avoids heavy fill-in. Finally, when the Krylov method chosen
  converges too slowly, the remedy is a preconditioner
  (@sec:cg-preconditioning).
]
