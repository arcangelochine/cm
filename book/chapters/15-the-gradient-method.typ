#import "../lib.typ": *

#let chapter-abstract = [
  For very large problems, minimizing a convex quadratic function by
  solving a linear system costs too much. The gradient method builds
  instead a minimizing sequence: the gradient $g = Q x + q$ is both a
  cheap optimality test and a direction along which the function
  decreases, and the best step along it costs one matrix--vector
  product. For a positive definite $Q$ the error is a quadratic form
  in $x - x^*$, each step reduces it by an exact factor, and this
  factor is bounded in terms of the condition number: convergence is
  linear, with a speed that does not depend on the number of
  variables but degrades as the level sets become elongated. The
  chapter then defines linear, sublinear, superlinear and quadratic
  convergence and their cost in iterations, and studies singular and
  indefinite matrices, where the method can certify unboundedness and
  only a sublinear guarantee survives.
]

#chapter(
  title: "The Gradient Method",
  abstract: chapter-abstract,
  toc: true,
)[
  == Iterative Algorithms <sec:gm-iterative>

  By @thm:lq-quadratic-optimality, minimizing the quadratic function
  $ f(x) = 1/2 x^T Q x + q^T x, quad Q succ.eq 0, $ <nonum-eq>
  is the same as solving the linear system $Q x = -q$. Part I gives
  direct methods for this: with the Cholesky factorization
  (@sec:ls-symmetric) the cost grows like $n^3$. For a small system
  this is no problem at all, and for a fairly large one it is still
  possible. For an extremely large system it is out of the question.
  Often there is not even enough memory: we may be able to store $Q$
  only because it is sparse, and the factorization may destroy the
  sparsity through fill-in (@sec:sp-envelope), so that its factors
  need far more memory than we have. In optimization, as in machine
  learning, the interesting problems are the large ones.

  The alternative is the same as in @sec:kr-iterative: compute the
  solution only approximately. Start from some point $x_0$ that is
  not a solution; without any information, the natural choice is
  $x_0 = 0$. Then apply a process that takes a point which is not
  optimal and moves it a little closer to an optimal one, and repeat.
  This produces a sequence of _iterates_ $x_0, x_1, x_2, dots$ that
  should get closer and closer to an optimal solution. Almost every
  algorithm in this part of the book has this form.

  We do not ask for an exact solution after finitely many steps. In
  floating-point arithmetic we never expect to compute an optimal
  solution exactly (@sec:mo-approximate). We ask instead that the
  iterates approach the optimum, so that at some point we can decide
  that we are close enough, and stop.

  === Minimizing sequences

  How do we measure the progress of the iterates? The most natural
  way, though not the only one, is to look at the objective. Our goal
  is a point with the smallest possible value of $f$, so we look at
  the sequence of numbers $f(x_0), f(x_1), f(x_2), dots$ and we want
  it to converge to the optimal value $f^*$. Recall that a sequence of
  real numbers $a_k$ converges to a limit $a$ if, however close to $a$
  we want to be, from some index on the sequence is that close and
  never moves farther away. In symbols: for every $epsilon > 0$ there
  is an index $K$ with $abs(a_k - a) <= epsilon$ for all $k >= K$. The
  sequence diverges to $-infinity$ if for every number $M$ there is an
  index $K$ with $a_k <= M$ for all $k >= K$.#extra

  #definition(title: "Minimizing sequence")[
    Let $f^*$ be the optimal value of the problem
    $min_(x in X) f(x)$. A sequence of feasible points
    $x_0, x_1, x_2, dots in X$ is a _minimizing sequence_ if
    $ lim_(k -> infinity) f(x_k) = f^*. $ <nonum-eq>
    If $f^* = -infinity$, this means that $f(x_k)$ diverges to
    $-infinity$.
  ] <def:minimizing-sequence>

  The optimal value may be finite or $-infinity$, and the two cases
  behave quite differently, as we will see at the end of this chapter.

  A sequence need not have a limit at all. The sequence $(-1)^k$, that
  is $-1, 1, -1, 1, dots$, never settles near any number. So the
  algorithm must be designed with care. Fortunately, in optimization
  there is an obvious way to make the values converge: at each step,
  move to a point with a strictly smaller objective value,
  $ f(x_(k+1)) < f(x_k). $ <eq:gm-descent>
  An algorithm with this property is called _monotone_ (or a descent
  method). Its values form a decreasing sequence of real numbers, and
  a non-increasing sequence of real numbers always has a limit, which
  may be $-infinity$. This limit is the infimum of the values.#extra
  If the limit is $-infinity$, then $f$ is unbounded below. This can
  happen, and we must accept it as a possible outcome; the difficult
  part is to recognize that it is happening. Note also that a limit
  is not yet the right limit: the values could decrease towards a
  number larger than $f^*$, for instance if the steps become too small
  too quickly. Whether they reach $f^*$ is exactly the question of
  convergence, which must be answered for each algorithm.#extra

  == The Gradient as an Optimality Test <sec:gm-gradient>

  Suppose we have an iterate $x_k$. Thanks to
  @thm:lq-quadratic-optimality we can tell exactly whether it is
  optimal: it is optimal if and only if $Q x_k + q = 0$. This test is
  cheap. It needs one product of $Q$ with a vector, which we must be
  able to compute anyway, since it is needed to evaluate $f$. So the
  optimality condition gives a candidate solution a clear answer: yes,
  this is the point we are looking for, or no, it is not. The vector
  in this test deserves a name.

  #definition(title: "Gradient of a quadratic function")[
    The _gradient_ of the quadratic function
    $f(x) = 1/2 x^T Q x + q^T x$ at the point $x in RR^n$ is the
    vector
    $ g(x) = Q x + q. $ <eq:gm-gradient>
    Along a sequence of iterates we write $g_k = g(x_k)$.
  ] <def:gm-gradient>

  For now "gradient" is only a name for this vector. In
  @sec:mv-partial we will see that it is the vector of partial
  derivatives of $f$, as computed in @prop:cg-quadratic for the same
  function with $A = Q$ and $b = -q$.

  In floating-point arithmetic we cannot expect $g_k$ to be exactly
  zero, because the linear system is never solved exactly. So we
  accept a point when the system is solved accurately enough: we fix a
  tolerance $epsilon > 0$ and stop as soon as
  $ norm(g_k) <= epsilon $ <eq:gm-stopping>
  in some norm, usually the 2-norm. How to choose $epsilon$ is an
  important question, which we postpone.

  === Moving against the gradient

  Here is what makes optimality conditions so useful. When the test
  fails, it does not only say "not optimal": it also says how to find
  a better point. If $g_k != 0$, then moving from $x_k$ in the
  direction $-g_k$, by the right amount, decreases $f$.

  To see why, we use the tomography of @def:tomography at $x_k$ along
  $-g_k$, shifted down by the constant $f(x_k)$ so that it starts at
  $0$:
  $ phi(alpha) = f(x_k - alpha g_k) - f(x_k), quad alpha >= 0. $ <nonum-eq>
  It tells how much $f$ changes when we take a step of length $alpha$
  (times $norm(g_k)$) against the gradient. A negative value means
  that the new point is better than $x_k$.

  #proposition(title: "The anti-gradient is a descent direction")[
    Let $Q succ 0$, let $x in RR^n$ with $g = Q x + q != 0$. Then
    $ f(x - alpha g) - f(x) = 1/2 alpha^2 g^T Q g - alpha norm(g)_2^2 $ <eq:gm-tomography>
    for every $alpha in RR$. This is a parabola in $alpha$ with
    positive curvature $g^T Q g$ and negative slope $-norm(g)_2^2$ at
    $alpha = 0$, so $f(x - alpha g) < f(x)$ for every $alpha$ with
    $0 < alpha < 2 norm(g)_2^2 \/ (g^T Q g)$.
  ] <prop:gm-descent>

  #proof[
    Expand $f(x - alpha g)$, treating $x$ and $g$ as constants and
    $alpha$ as the variable:
    $ f(x - alpha g) & = 1/2 (x - alpha g)^T Q (x - alpha g)
        + q^T (x - alpha g) \
      & = (1/2 x^T Q x + q^T x) - alpha g^T (Q x + q)
        + 1/2 alpha^2 g^T Q g. $ <nonum-eq>
    As in @sec:lq-nonhomogeneous, we used $x^T Q g = g^T Q x$, which
    holds because $Q$ is symmetric. The first bracket is exactly
    $f(x)$, and $Q x + q = g$, so the middle term is
    $-alpha g^T g = -alpha norm(g)_2^2$. This proves
    @eq:gm-tomography. Since $Q succ 0$ and $g != 0$, the curvature
    $g^T Q g$ is positive, and the slope $-norm(g)_2^2$ is negative.
    The parabola is zero at $alpha = 0$ and at
    $alpha = 2 norm(g)_2^2 \/ (g^T Q g)$, and negative in
    between.#extra
  ]

  In words: for small $alpha$, the term $alpha^2$ is much smaller than
  $alpha$, so the negative linear term wins over the positive quadratic
  term. There is always a small enough step along $-g$ that makes $f$
  decrease. @fig:gm-tomography shows this parabola for the first step
  of @ex:lq-nonhomogeneous. If $Q$ is only positive semidefinite, the
  curvature $g^T Q g$ may be $0$; then the tomography is the line
  $-alpha norm(g)_2^2$, and $f$ decreases without end along $-g$
  (@sec:gm-not-pd).

  #figure(diagram(plot.plot(..fig-plot-style,
    x-label: $alpha$, y-label: $phi(alpha)$,
    x-min: 0, x-max: 0.5, y-min: -16, y-max: 8,
    x-tick-step: 0.1, y-tick-step: 4, legend: none, {
    plot.add(domain: (0, 0.5), samples: 60,
      a => 275 * a * a - 125 * a,
      style: (stroke: fig-colors.primary + 1pt))
    plot.add(domain: (0, 0.125), samples: 2, a => -125 * a,
      style: (stroke: (paint: fig-colors.muted, thickness: 0.8pt,
        dash: "dashed")))
    plot.add(((5 / 22, -14.2045),), mark: "o", mark-size: 0.12,
      mark-style: (fill: fig-colors.secondary, stroke: none))
  })), caption: [The tomography
  $phi(alpha) = f(x_0 - alpha g_0) - f(x_0) = 275 alpha^2 - 125 alpha$
  for @ex:lq-nonhomogeneous at $x_0 = 0$, where $g_0 = q = [10, 5]^T$,
  $g_0^T Q g_0 = 550$ and $norm(g_0)_2^2 = 125$. Near $alpha = 0$ the
  parabola follows its tangent line $-125 alpha$ (dashed), so it goes
  below zero; its lowest point, at $alpha = 5 \/ 22 approx 0.227$, is
  the best step along $-g_0$.]) <fig:gm-tomography>

  == The Gradient Method <sec:gm-method>

  We now have all the pieces of an algorithm. If $g_k = 0$, or
  numerically close enough to $0$, we stop: $x_k$ is an (approximately)
  optimal solution. Otherwise we move to $x_(k+1) = x_k - alpha_k g_k$
  for a suitable step $alpha_k > 0$, and repeat. The only question
  left is the choice of the step.

  The tomography @eq:gm-tomography answers it. The more negative
  $phi(alpha)$ is, the lower the new point, so the natural choice is
  the step that makes $phi$ as small as possible. This means
  minimizing a quadratic function of one variable, and we know the
  answer from @prop:lq-quadratic-min: the minimum of $a alpha^2 + b
  alpha$ with $a > 0$ is at $-b \/ (2 a)$. Here $a = 1/2 g_k^T Q g_k$
  and $b = -norm(g_k)_2^2$, so
  $ alpha_k = norm(g_k)_2^2 / (g_k^T Q g_k). $ <eq:gm-step>
  This step is positive, and it is the _exact line search_ of
  @prop:cg-line-search with direction $d = -g_k$. Putting it back into
  @eq:gm-tomography gives the decrease
  $f(x_(k+1)) - f(x_k) = -1/2 norm(g_k)_2^4 \/ (g_k^T Q g_k) < 0$,
  so the algorithm is monotone.#extra

  A naive implementation computes two matrix--vector products per
  iteration: $Q x_k$ for the gradient and $Q g_k$ for the step. One
  is enough. Since $x_(k+1) = x_k - alpha_k g_k$, the new gradient is
  $ g_(k+1) = Q x_(k+1) + q = (Q x_k + q) - alpha_k Q g_k
    = g_k - alpha_k Q g_k, $ <eq:gm-gradient-update>
  and $Q g_k$ is already available from the step.

  #algorithm(title: "Gradient method for a quadratic function")[
    Input: $Q in RR^(n times n)$ symmetric (positive definite for
    the convergence theory), $q in RR^n$, a starting point $x_0$ (by
    default $x_0 = 0$), a tolerance $epsilon > 0$.
    + Compute $g_0 = Q x_0 + q$.
    + For $k = 0, 1, 2, dots$:
      + If $norm(g_k)_2 <= epsilon$, stop and return $x_k$.
      + Compute $w_k = Q g_k$.
      + If $g_k^T w_k <= 0$, stop: $f$ is unbounded below.
      + Set $alpha_k = (g_k^T g_k) \/ (g_k^T w_k)$.
      + Set $x_(k+1) = x_k - alpha_k g_k$.
      + Set $g_(k+1) = g_k - alpha_k w_k$.
  ] <alg:gradient-method>

  This is the gradient descent of @alg:gradient-descent, seen from the
  side of optimization: with $A = Q$ and $b = -q$, the residual
  $r = A x - b$ of @sec:cg-gradient-descent is exactly the gradient
  $g = Q x + q$. The only difference is the stopping test, which
  there is relative to $norm(b)_2$. The returned point is an
  approximate optimal solution; how good it is depends on $epsilon$,
  and we will discuss this later. If $Q$ is not positive definite,
  the algorithm can still be run, as long as $g_k^T w_k > 0$. If
  instead $g_k^T w_k <= 0$ with $g_k != 0$, then by @eq:gm-tomography
  $f$ decreases without end along $-g_k$: the algorithm has found a
  proof that $f$ is unbounded below, and it stops with this answer
  (@sec:gm-not-pd).

  === Cost

  The cost of the method is the cost of one iteration times the number
  of iterations. In each iteration, the main cost is the product
  $Q g_k$, which costs $O(n^2)$ flops for a dense matrix; everything
  else (two inner products, two vector updates, the norm) costs $O(n)$.
  More precisely, an iteration costs about $2 n^2 + 8 n$ flops, or
  $2 op("nnz")(Q) + 8 n$ for a sparse matrix (@prop:cost-matvec,
  @prop:sp-operations), and $g_k^T g_k$ gives the norm for the
  stopping test at no extra cost.#extra The memory is a few vectors of
  length $n$ besides $Q$, and $Q$ is never modified, so its sparsity
  is never lost.

  Is this competitive with a direct method, which costs $O(n^3)$? It
  depends on the number of iterations. If the method stops after fewer
  than $n$ iterations, the total cost is below $n^3$, and the gradient
  method can win; if it needs many more, the direct method is better.
  The constants matter too: against the $1/3 n^3$ flops of Cholesky
  (@sec:ls-symmetric), $k$ iterations at $2 n^2$ flops each are cheaper
  only if $k < n \/ 6$ or so.#extra

  So we must answer two questions about @alg:gradient-method, and
  later about every other algorithm. The first is _convergence_: if we
  let it run long enough, does $norm(g_k)$ become smaller than any
  given $epsilon$, so that the algorithm stops? The second is
  _efficiency_: how fast does this happen? For $Q succ 0$,
  @thm:gd-convergence already gives an answer, which we revisit in
  @sec:gm-convergence.
  Before any theory, let us watch the algorithm at work.

  #important-box[
    The optimality condition $g(x) = Q x + q = 0$ does two jobs. It is
    the stopping test, $norm(g_k) <= epsilon$, and when the test fails,
    $-g_k$ is a direction along which $f$ decreases. Moving along
    $-g_k$ with the best step $alpha_k = norm(g_k)_2^2 \/ (g_k^T Q g_k)$
    is the gradient method, at the cost of one matrix--vector product
    per iteration.
  ]

  == Numerical Experiments <sec:gm-experiments>

  We run @alg:gradient-method in two variables, where we can draw the
  iterates on the level sets. In all the experiments $q = [10, 5]^T$
  and $x_0 = 0$, so $f(x_0) = 0$ and $g_0 = q$, with
  $norm(g_0)_2 = sqrt(125) approx 11.18$, whatever $Q$ is.

  The easiest case is $Q = I$. The level sets are circles, because
  every direction is an eigenvector with eigenvalue $1$. The first
  step is $alpha_0 = 125 \/ 125 = 1$, and it leads to
  $x_1 = -q = [-10, -5]^T$ with $f(x_1) = -62.5$ and
  $norm(g_1)_2 approx 10^(-15)$, that is, zero up to rounding errors.
  The algorithm stops after one step at the optimal solution. Of
  course, here no algorithm was needed: the system $Q x = -q$ is just
  $x = -q$. On circles, the direction $-g$ points straight at the
  center. More generally, whenever $g_k$ is an eigenvector of $Q$,
  with $Q g_k = lambda g_k$, the step is $alpha_k = 1 \/ lambda$ and
  @eq:gm-gradient-update gives $g_(k+1) = g_k - g_k = 0$: one step
  is enough.#extra

  #example(title: "Elliptical level sets")[
    Take $Q = mat(6, -2; -2, 6)$ and $q = [10, 5]^T$, the function of
    @ex:lq-nonhomogeneous, with eigenvalues $8$ and $4$, minimum
    $x^* = [-2.1875, -1.5625]^T$ and optimal value
    $f^* = -14.84375$. The first iterations of @alg:gradient-method
    are in @tab:gm-iterates. The first step is
    $alpha_0 = 125 \/ 550 = 5 \/ 22 approx 0.227$ (@fig:gm-tomography)
    and lowers $f$ from $0$ to $-14.2045$. Then the direction
    changes, the gradient norm drops from $11.18$ to $3.05$ and to
    $0.48$, and $f$ moves to $-14.816$ and $-14.843$. With the
    tolerance $epsilon = 10^(-6)$, the algorithm stops after $11$
    steps, and the value it returns agrees with $f^*$ to $14$
    significant digits.
  ] <ex:gm-ellipses>

  #figure(table(columns: 5, align: right, stroke: none,
    table.hline(),
    table.header([$k$], [$x_k$], [$f(x_k)$], [$norm(g_k)_2$],
      [$alpha_k$]),
    table.hline(stroke: 0.5pt),
    [$0$], [$(0, 0)$], [$0$], [$11.18$], [$0.2273$],
    [$1$], [$(-2.2727, -1.1364)$], [$-14.204545$], [$3.049$],
      [$0.1316$],
    [$2$], [$(-2.0933, -1.4952)$], [$-14.816224$], [$0.4815$],
      [$0.2273$],
    [$3$], [$(-2.1912, -1.5441)$], [$-14.842565$], [$0.1313$],
      [$0.1316$],
    [$4$], [$(-2.1834, -1.5596)$], [$-14.843699$], [$0.02073$],
      [$0.2273$],
    [$5$], [$(-2.1877, -1.5617)$], [$-14.843748$], [$0.005654$],
      [$0.1316$],
    table.hline(),
  ), caption: [The first iterations of the gradient method on
  @ex:gm-ellipses, from $x_0 = 0$. The values $f(x_k)$ approach
  $f^* = -14.84375$, the gradient norm decreases, and the step sizes
  alternate between two values.]) <tab:gm-iterates>

  #figure(diagram(length: 1.2cm, {
    import cetz.draw: *
    fig-axes((-4.8, -4.2), (0.9, 1.1))
    let cx = -2.1875
    let cy = -1.5625
    let r = 1 / calc.sqrt(2)
    for c in (14.84375, 4, 0.6392) {
      let a1 = calc.sqrt(2 * c / 8)
      let a2 = calc.sqrt(2 * c / 4)
      let pts = range(0, 73).map(k => {
        let t = k * 2 * calc.pi / 72
        let s1 = a1 * calc.cos(t)
        let s2 = a2 * calc.sin(t)
        (cx + (s1 + s2) * r, cy + (s2 - s1) * r)
      })
      line(..pts, stroke: fig-colors.muted)
    }
    fig-vector((0, 0), (-2.2727, -1.1364), color: fig-colors.primary)
    fig-vector((-2.2727, -1.1364), (-2.0933, -1.4952),
      color: fig-colors.primary)
    line((-2.0933, -1.4952), (-2.1912, -1.5441), (-2.1834, -1.5596),
      stroke: fig-colors.primary + 1pt)
    fig-point((0, 0), label: $x_0$, color: fig-colors.primary,
      label-anchor: "south-west")
    fig-point((-2.2727, -1.1364), label: $x_1$,
      color: fig-colors.primary, label-anchor: "south-east")
    fig-point((cx, cy), label: $x^*$, color: fig-colors.secondary,
      label-anchor: "north")
  }), caption: [The gradient method on @ex:gm-ellipses. The ellipses
  are level sets of $f$ centered at the minimum $x^*$, with the short
  axis along the eigenvector $[1, -1]^T$ (eigenvalue $8$). The first
  step goes from $x_0$ against the gradient and stops where the line
  touches a smaller level set; each following step is at a right
  angle to the previous one, and the steps quickly become too short to
  see.]) <fig:gm-path>

  @fig:gm-path shows the path. Three things are worth noticing. First,
  the direction changes at every step. In fact each step turns by a
  right angle, as explained in @sec:cg-gradient-descent.#extra Second,
  the step sizes stay about the same, alternating between $0.227$ and
  $0.132$, yet the points move less and less, because the length of a
  step is $alpha_k norm(g_k)_2$ and the gradient norm shrinks. The
  gradient norm is the quantity that says "I am far from the optimum",
  so its decrease tells that the iterates approach $x^*$. Third, the
  values of $f$ confirm it: after about seven steps they change only
  beyond the eighth significant digit, invisible in a short printout.
  Moreover, $f(x_k) - f^*$ shrinks by the same factor, about $0.043$,
  at every step.

  The method works, but it is not fast for such a small problem: $11$
  iterations for $n = 2$, while solving the $2 times 2$ system directly
  costs a handful of flops ($n^3 = 8$).

  Now make the smallest eigenvalue smaller, so that the ellipses are
  more elongated: take $Q = mat(5, -3; -3, 5)$, with eigenvalues $8$
  and $2$, the same $q$, minimum $x^* = [-4.0625, -3.4375]^T$ and
  $f^* = -28.90625$. The algorithm still converges, but more slowly:
  with $epsilon = 10^(-7)$ it needs $22$ iterations, against $12$ for
  @ex:gm-ellipses with the same tolerance. @fig:gm-convergence
  compares the two runs. In both, the gradient norm decreases by a
  roughly constant factor every two steps, but the factor is worse when
  the ellipses are more elongated. This agrees with
  @thm:gd-convergence, whose rate depends on
  $kappa(Q) = lambda_max \/ lambda_min$, which is $2$ in the first case
  and $4$ in the second.

  #figure(diagram(plot.plot(..fig-plot-style,
    x-label: $k$, y-label: $log_(10) norm(g_k)_2$,
    x-min: 0, x-max: 22, y-min: -8, y-max: 2,
    x-tick-step: 4, y-tick-step: 2, legend: "inner-north-east", {
    plot.add(((0, 1.05), (1, 0.48), (2, -0.32), (3, -0.88),
      (4, -1.68), (5, -2.25), (6, -3.05), (7, -3.61), (8, -4.42),
      (9, -4.98), (10, -5.78), (11, -6.35), (12, -7.15)),
      mark: "o", mark-size: 0.1,
      style: (stroke: fig-colors.primary + 1pt),
      mark-style: (fill: fig-colors.primary, stroke: none),
      label: [eigenvalues $8, 4$])
    plot.add(((0, 1.05), (1, 0.89), (2, 0.27), (3, 0.12), (4, -0.5),
      (5, -0.66), (6, -1.27), (7, -1.43), (8, -2.05), (9, -2.21),
      (10, -2.82), (11, -2.98), (12, -3.59), (13, -3.75),
      (14, -4.37), (15, -4.53), (16, -5.14), (17, -5.3), (18, -5.91),
      (19, -6.07), (20, -6.69), (21, -6.85), (22, -7.46)),
      mark: "o", mark-size: 0.1,
      style: (stroke: fig-colors.secondary + 1pt),
      mark-style: (fill: fig-colors.secondary, stroke: none),
      label: [eigenvalues $8, 2$])
  })), caption: [Gradient norm (on a logarithmic scale) along the
  gradient method for $Q = mat(6, -2; -2, 6)$ and
  $Q = mat(5, -3; -3, 5)$, with $q = [10, 5]^T$, $x_0 = 0$ and
  $epsilon = 10^(-7)$. Both lines go down steadily, but the second,
  whose level sets are more elongated, goes down more slowly and needs
  almost twice as many iterations.]) <fig:gm-convergence>

  === Singular matrices

  What happens when $Q$ is singular? Take $Q_2 = mat(4, 4; 4, 4)$, with
  eigenvalues $8$ and $0$, and the two vectors $q$ of
  @ex:lq-singular-quadratic.

  With $q = [4, 4]^T$, the vector $q$ lies in the image of $Q_2$, so a
  minimum exists, and there is a whole line of them,
  $x_1 + x_2 = -1$ (@fig:lq-singular, left). The algorithm takes the
  step $alpha_0 = 1 \/ 8$ and reaches $x_1 = [-0.5, -0.5]^T$, where
  $f = -2$ and the gradient is zero: it stops after one step at one of
  the optimal solutions. We do not care which one: any optimal
  solution will do, and the algorithm has found one. (The single step
  is no accident: $g_0 = q$ is an eigenvector of $Q_2$, as in the case
  $Q = I$.)#extra

  With $q = [4, 0]^T$, the vector $q$ is not in the image, so $f$ has
  no minimum and is unbounded below (@fig:lq-singular, right). The
  algorithm takes steps of size $alpha_k = 1 \/ 4$ through the points
  $[-1, 0]^T$, $[-1, 1]^T$, $[-2, 1]^T$, $[-2, 2]^T$, ..., and the
  objective decreases by $2$ at each step: $f(x_k) = -2 k$. So the
  algorithm does exactly the right thing: it produces a minimizing
  sequence, because $f(x_k) -> -infinity = f^*$. But the gradient norm
  stays equal to $4$ at every step, and the algorithm never stops,
  because no point has the best value.

  The gradient norm cannot go to zero here, for a simple reason. Every
  $Q x_k$ lies in $Im(Q)$, so the kernel component of
  $g_k = Q x_k + q$ is always the kernel component $q_0 = [2, -2]^T$ of
  $q$, and by @prop:lq-kernel-image $norm(g_k)_2 >= norm(q_0)_2 =
  2 sqrt(2) approx 2.83$ for every $k$.#extra With any tolerance
  $epsilon$ below this value, the test @eq:gm-stopping never succeeds.

  This shows why unbounded problems are nastier than bounded ones.
  When an optimal solution exists, the gradient norm goes to zero and
  tells us when to stop. When $f^* = -infinity$, the values keep
  improving, and from inside the algorithm this looks just like slow
  progress towards a finite optimum. Deciding that we have "reached
  $-infinity$" requires a different argument, to which we will return.

  #important-box[
    The gradient method produces a minimizing sequence in all the
    cases above. When the minimum exists, it reaches the stopping test
    $norm(g_k) <= epsilon$, quickly if the level sets are round and
    more slowly if they are elongated. When $f$ is unbounded below, the
    values decrease forever and the gradient does not go to zero, so
    the method never stops by itself.
  ]

  == Convergence of the Gradient Method <sec:gm-convergence>

  The experiments of @sec:gm-experiments are encouraging, but examples
  are not enough: a few successful runs do not prove that the method
  always works. Since the method is monotone, the values $f(x_k)$ form
  a non-increasing sequence, so they always have a limit. The question
  is whether this limit is $f^*$, or whether the method may slow down
  and stall far from it. We now answer the two questions raised in
  @sec:gm-method: _convergence_ (does the method always get as close
  to the optimum as we like?) and _efficiency_ (how many iterations
  does this take?).

  The two questions are related. Suppose we can prove that, for every
  accuracy $epsilon > 0$, the method reaches accuracy $epsilon$ within a
  finite number of iterations, and we can say how this number depends
  on $epsilon$. This is an efficiency result, and it also proves
  convergence, because it holds for every $epsilon$. In general it is
  easier to prove that an algorithm converges than to say how fast it
  does. For the gradient method on a quadratic function, however, the
  setting is simple enough to go straight to efficiency.

  The method has one weak point. The step @eq:gm-step divides by
  $g_k^T Q g_k$, so it needs this number to be positive. This is
  guaranteed when $Q succ 0$, and in this section we assume it: $Q$ is
  symmetric positive definite, so the minimum $x^* = -Q^(-1) q$ exists
  and is unique (@thm:lq-quadratic-optimality). Other matrices are
  treated in @sec:gm-not-pd.

  === The error in homogeneous form

  We measure the quality of a point $x$ by its absolute gap
  $f(x) - f^*$ (@sec:mo-approximate), which in this section we simply
  call the _error_ of $x$. A simple formula for it is the key to the
  whole analysis.

  #proposition(title: "Error and gradient in homogeneous form")[
    Let $Q in RR^(n times n)$ be symmetric, $q in RR^n$,
    $f(x) = 1/2 x^T Q x + q^T x$, and let $x^*$ be a point with
    $Q x^* + q = 0$ (for $Q succ 0$, the minimum of $f$). Then, for
    every $x in RR^n$,
    $ f(x) - f(x^*) = 1/2 (x - x^*)^T Q (x - x^*) quad "and" quad
      g(x) = Q (x - x^*). $ <eq:gm-homogeneous>
  ] <prop:gm-homogeneous>

  #proof[
    The idea is to use the only property of $x^*$ that matters: its
    gradient is zero, so $q = -Q x^*$. For the gradient,
    $g(x) = Q x + q = Q x - Q x^* = Q (x - x^*)$. For the error, note
    that $q^T x = -(Q x^*)^T x = -(x^*)^T Q x$, because $Q$ is
    symmetric. Substituting in $f$,
    $ f(x) = 1/2 x^T Q x - (x^*)^T Q x, quad
      f(x^*) = 1/2 (x^*)^T Q x^* - (x^*)^T Q x^*
      = -1/2 (x^*)^T Q x^*. $ <nonum-eq>
    Subtracting,
    $ f(x) - f(x^*) = 1/2 x^T Q x - (x^*)^T Q x + 1/2 (x^*)^T Q x^*
      = 1/2 (x - x^*)^T Q (x - x^*), $ <nonum-eq>
    where the last equality expands the product on the right and uses
    $x^T Q x^* = (x^*)^T Q x$ once more.
  ]

  The formula looks strange at first: the vector $q$ has disappeared.
  It is in fact hidden in $x^*$, and it drops out of the formula
  exactly because the gradient at $x^*$ is zero. In other words, seen
  from its minimum, every quadratic function with $Q succ 0$ is a
  quadratic form of the displacement $x - x^*$. Its level sets are the
  ellipses of @sec:lq-quadratic-shape, centered at $x^*$ instead of
  at $0$. The same identity appears in @eq:cg-energy-identity, where
  the error is written with the energy norm:
  $f(x) - f^* = 1/2 norm(x - x^*)_Q^2$.

  === One step of the method

  One step moves from $x_k$ to $x_(k+1) = x_k - alpha_k g_k$ with the
  exact step @eq:gm-step. Everything about $x_(k+1)$ is fixed once
  $x_k$ is known, so we can compute the new error from the old one.
  The result is an exact formula, not an estimate.

  #theorem(title: "Error reduction in one step")[
    Let $Q succ 0$ and let $x_k$ be an iterate of
    @alg:gradient-method with $g_k != 0$. Then
    $ f(x_(k+1)) - f^* = (1 - norm(g_k)_2^4 /
      ((g_k^T Q g_k)(g_k^T Q^(-1) g_k))) (f(x_k) - f^*). $
    <eq:gm-one-step>
  ] <thm:gm-one-step>

  #proof(extra: true)[
    The idea is to write both errors with @eq:gm-homogeneous in terms
    of $e = x_k - x^*$ and $g = g_k = Q e$. One step gives
    $x_(k+1) - x^* = e - alpha g$ with $alpha = alpha_k$, so
    $ f(x_(k+1)) - f^* = 1/2 (e - alpha g)^T Q (e - alpha g)
      = 1/2 e^T Q e - alpha g^T Q e + 1/2 alpha^2 g^T Q g. $
    <nonum-eq>
    The first term is $f(x_k) - f^*$. In the second, $Q e = g$, so
    $g^T Q e = norm(g)_2^2$. With $alpha = norm(g)_2^2 \/ (g^T Q g)$,
    the last two terms add up to $-1/2 norm(g)_2^4 \/ (g^T Q g)$, the
    decrease computed in @sec:gm-method. Finally $e = Q^(-1) g$, so
    $f(x_k) - f^* = 1/2 e^T Q e = 1/2 g^T Q^(-1) g$, that is,
    $1/2 = (f(x_k) - f^*) \/ (g^T Q^(-1) g)$. Using this to replace
    the factor $1/2$ in the decrease,
    $ f(x_(k+1)) - f^* = (f(x_k) - f^*)
      (1 - norm(g)_2^4 / ((g^T Q g)(g^T Q^(-1) g))). $ <nonum-eq>
    This is the same computation as in the proof of
    @thm:gd-convergence, written in the notation of this chapter.
  ]

  In words: each step multiplies the error by the number in brackets.
  This number is at least $0$, because errors are never negative, and
  it is smaller than $1$, because $Q$ and $Q^(-1)$ are positive
  definite and $g_k != 0$, so the fraction is positive. Hence the error
  strictly decreases at every step. Note that $Q^(-1)$ appears in the
  formula: here the non-singularity of $Q$ is essential. But how much
  smaller than $1$ is the bracket? The fraction depends on $g_k$, which
  we do not know in advance, so we need a bound that holds for every
  vector $g$.

  === A bound with the condition number

  #theorem(title: "Linear convergence of the gradient method")[
    Let $Q in RR^(n times n)$ be symmetric positive definite with
    largest and smallest eigenvalues $lambda_max$ and $lambda_min$,
    and let $kappa = kappa(Q) = lambda_max \/ lambda_min$ be its
    condition number (@def:condition-number). The iterates of
    @alg:gradient-method satisfy, for every $k$,
    $ f(x_(k+1)) - f^* <= (1 - 1 / kappa) (f(x_k) - f^*), $
    <eq:gm-simple-rate>
    and therefore $f(x_k) - f^* <= (1 - 1 \/ kappa)^k (f(x_0) - f^*)$.
  ] <thm:gm-linear>

  #proof[
    The idea is to split the fraction in @eq:gm-one-step into two
    factors and to bound each one with the extreme eigenvalues. If
    $g_k = 0$, then $x_k = x^*$ and there is nothing to prove, so let
    $g = g_k != 0$. Write
    $ norm(g)_2^4 / ((g^T Q g)(g^T Q^(-1) g))
      = norm(g)_2^2 / (g^T Q g) dot norm(g)_2^2 / (g^T Q^(-1) g). $
    <nonum-eq>
    By the variational characterization of eigenvalues
    (@prop:lq-rayleigh), $g^T Q g <= lambda_max norm(g)_2^2$, so the
    first factor is at least $1 \/ lambda_max$. The matrix $Q^(-1)$ is
    also symmetric positive definite, and its eigenvalues are the
    numbers $1 \/ lambda_i$, so its largest eigenvalue is
    $1 \/ lambda_min$. The same argument gives
    $g^T Q^(-1) g <= norm(g)_2^2 \/ lambda_min$, so the second factor
    is at least $lambda_min$. The fraction is therefore at least
    $lambda_min \/ lambda_max = 1 \/ kappa$, and the bracket in
    @eq:gm-one-step is at most $1 - 1 \/ kappa$. This proves
    @eq:gm-simple-rate. Applying it $k$ times, from $x_0$ to $x_k$,
    gives the second inequality.
  ]

  In other words, every iteration removes at least the fraction
  $1 \/ kappa$ of the current error. The condition number is always at
  least $1$, and it measures how elongated the level sets are: by
  @prop:lq-ellipse-axes the half-axes of the ellipses are proportional
  to $1 \/ sqrt(lambda_i)$, so the longest axis is $sqrt(kappa)$ times
  the shortest one. A small $lambda_min$ compared with $lambda_max$
  means a long, thin valley.

  The best case is $kappa = 1$: all the eigenvalues are equal, so
  $Q = lambda I$, the level sets are circles, and the bound says that
  the error after one step is $(1 - 1) (f(x_0) - f^*) = 0$, from any
  starting point. This is what we saw with $Q = I$ in
  @sec:gm-experiments: on a circle, the anti-gradient points straight
  at the center, and one exact step reaches it. For every other
  positive definite matrix the factor $r = 1 - 1 \/ kappa$ is smaller
  than $1$, and applying the bound $k$ times gives
  $f(x_k) - f^* <= r^k (f(x_0) - f^*)$. Since $r^k -> 0$, the method
  always converges, and fast: the error decreases exponentially in
  the number of iterations.

  The bound @eq:gm-simple-rate is easy to prove, but it is not the
  best possible. A finer inequality on the fraction in @eq:gm-one-step,
  the Kantorovich inequality (@lem:kantorovich), gives the stronger
  result
  $ f(x_(k+1)) - f^*
    <= ((lambda_max - lambda_min) / (lambda_max + lambda_min))^2
    (f(x_k) - f^*)
    = ((kappa - 1) / (kappa + 1))^2 (f(x_k) - f^*). $
  <eq:gm-kantorovich-rate>
  This is @thm:gd-convergence in another form, and its proof is given
  there: by @eq:cg-energy-identity the error $f(x) - f^*$ is half the
  square of the energy-norm error, which explains the square. The new
  factor is never larger than the old one, since
  $((kappa - 1) \/ (kappa + 1))^2 = 1 - 4 kappa \/ (kappa + 1)^2$ and
  $4 kappa \/ (kappa + 1)^2 >= 1 \/ kappa$ is the same as
  $(2 kappa)^2 >= (kappa + 1)^2$, true because $kappa >= 1$.#extra For
  $kappa = 2$ the two factors are $0.5$ and $1 \/ 9 approx 0.111$; for
  $kappa = 100$ they are $0.99$ and $0.9608$.

  === The rate in practice

  To watch the bound at work, we run the method on problems whose
  optimal value we know in advance. The algorithm itself does not know
  $f^*$, but we can use it to print, at each iteration, the error
  $f(x_k) - f^*$ and the ratio $(f(x_(k+1)) - f^*) \/ (f(x_k) - f^*)$,
  which we compare with the factor of @eq:gm-kantorovich-rate.
  @tab:gm-rates collects the results for three $2 times 2$ matrices,
  all with $q = [10, 5]^T$ and tolerance $epsilon = 10^(-6)$. The third
  matrix has the same eigenvectors as the first two, with eigenvalues
  $100$ and $1$.

  #figure(table(columns: 6, align: right, stroke: none,
    table.hline(),
    table.header([$Q$], [eigenvalues],
      [bound @eq:gm-kantorovich-rate], [$x_0$], [observed ratio],
      [iterations]),
    table.hline(stroke: 0.5pt),
    [$mat(6, -2; -2, 6)$], [$8, 4$], [$0.111$], [$(0, 0)$],
      [$0.0431$], [$11$],
    [], [], [], [$(1, 1)$], [$0.0211$], [$9$],
    [], [], [], [$(1, 0)$], [$0.0980$], [$15$],
    [$mat(5, -3; -3, 5)$], [$8, 2$], [$0.360$], [$(0, 0)$],
      [$0.1684$], [$19$],
    [], [], [], [$(1, 0)$], [$0.3438$], [$32$],
    [$mat(50.5, 49.5; 49.5, 50.5)$], [$100, 1$], [$0.9608$],
      [$(0, 0)$], [$0.8982$], [$283$],
    table.hline(),
  ), caption: [The gradient method on three quadratic functions with
  $q = [10, 5]^T$ and $epsilon = 10^(-6)$. In each run the ratio
  between consecutive errors is the same at every iteration. It is
  always below the bound @eq:gm-kantorovich-rate, and it depends on the
  starting point.]) <tab:gm-rates>

  Several things stand out. First, in these small problems the ratio
  is the same at every iteration (except the last ones, where the
  error reaches the level of rounding errors). So on a plot of the
  error in logarithmic scale against the iteration number, each run is
  a straight line, as in @fig:gm-linear-rates; such a plot is called a
  _convergence plot_. For the first matrix from $x_0 = 0$, the error
  starts at $14.84$, which is 100% of $abs(f^*)$, and is multiplied
  by $0.043$ at every step. This is a bit more than one order of
  magnitude per iteration (a factor $0.1$ would give exactly one
  decimal digit per iteration). A double has about $16$ significant
  digits, so fewer than $16$ iterations are enough, and in fact $11$
  are.

  #figure(diagram(plot.plot(..fig-plot-style,
    x-label: $k$, y-label: $log_(10) (f(x_k) - f^*)$,
    x-min: 0, x-max: 40, y-min: -15, y-max: 2,
    x-tick-step: 5, y-tick-step: 5, legend: "inner-south-east", {
    plot.add(range(0, 12).map(k =>
      (k, calc.log(14.84375) + k * calc.log(0.0430622))),
      mark: "o", mark-size: 0.1,
      style: (stroke: fig-colors.primary + 1pt),
      mark-style: (fill: fig-colors.primary, stroke: none),
      label: [eigenvalues $8, 4$])
    plot.add(range(0, 20).map(k =>
      (k, calc.log(28.90625) + k * calc.log(0.1683992))),
      mark: "o", mark-size: 0.1,
      style: (stroke: fig-colors.secondary + 1pt),
      mark-style: (fill: fig-colors.secondary, stroke: none),
      label: [eigenvalues $8, 2$])
    plot.add(range(0, 41).map(k =>
      (k, calc.log(6.8125) + k * calc.log(0.8981763))),
      mark: "o", mark-size: 0.1,
      style: (stroke: fig-colors.tertiary + 1pt),
      mark-style: (fill: fig-colors.tertiary, stroke: none),
      label: [eigenvalues $100, 1$])
  })), caption: [Convergence plots of the gradient method for the three
  matrices of @tab:gm-rates, from $x_0 = 0$: the error
  $f(x_k) - f^*$ on a logarithmic scale against the iteration $k$.
  Each run is a straight line, because the error is multiplied by the
  same factor at every step. The larger the condition number, the
  flatter the line: for eigenvalues $100$ and $1$ the error has lost
  less than two orders of magnitude after $40$ iterations.])
  <fig:gm-linear-rates>

  Second, the observed ratio is always smaller than the bound. This is
  no contradiction: @eq:gm-kantorovich-rate is a worst-case result. It
  guarantees that the method is never slower than this, but it can be
  faster, depending on the starting point. From $x_0 = [1, 0]^T$ the
  ratio comes close to the bound ($0.098$ against $0.111$, and $0.344$
  against $0.360$).

  Third, the condition number matters a lot. With eigenvalues $8$ and
  $2$ the method removes less of the error at each step, and it needs
  up to two iterations per order of magnitude. With eigenvalues $100$
  and $1$ each step removes only about 10% of the error, and the
  method needs $283$ iterations: an order of magnitude more than
  before, for a problem with just two variables.

  Larger problems show one more feature. On a randomly generated
  $100 times 100$ positive definite matrix with $lambda_max approx 50$
  and $lambda_min approx 0.04$ (more than three orders of magnitude
  apart), the method needed about $4000$ iterations to reach
  $norm(g_k)_2 <= 10^(-6)$, and the final error was only about
  $10^(-13)$, against about $10^(-16)$ in the well-conditioned
  $2 times 2$ case. The size is not the reason: a $2 times 2$ matrix
  with the same condition number would be just as slow. Moreover, the
  convergence plot was not a straight line. In the first few
  iterations the error dropped by three orders of magnitude, then the
  decrease slowed down almost to a halt, and the remaining ten orders
  of magnitude took thousands of iterations. A constant ratio is a
  feature of tiny, very easy examples; in general the ratio changes
  along the run, and the bound only says that it never exceeds
  @eq:gm-kantorovich-rate.

  Recall from @sec:gm-method that an iteration costs $O(n^2)$ flops, so
  the gradient method beats a direct method only if it needs fewer
  than about $n$ iterations. For $n = 2$ this never happens unless
  $kappa = 1$. For large $n$ it depends on the condition number, and
  this leads to the most important property of the bound.

  #important-box[
    The convergence bounds @eq:gm-simple-rate and
    @eq:gm-kantorovich-rate depend only on the condition number
    $kappa = lambda_max \/ lambda_min$, not on the number $n$ of
    variables. A well-conditioned problem is solved in few iterations
    whether it has $2$, $100$ or $10^9$ variables: the number of
    iterations is governed by the spectrum of $Q$, not by its size.
    This _dimension-independent_ convergence is what makes the method
    useful for very large problems. The price is paid in
    ill-conditioned problems, where the factor is close to $1$ and the
    method becomes slow.
  ]

  == Rates of Convergence <sec:gm-rates>

  The analysis of the gradient method is the first example of a pattern
  that we will follow for every algorithm: describe how fast the error
  goes to zero, and deduce how many iterations are needed for a given
  accuracy. This section introduces the words used for this.

  The error can be measured in two places. In the _output space_ we
  look at the objective values: how fast $f(x_k)$ approaches $f^*$,
  as we did in @sec:gm-convergence. In the _input space_ we look at
  the points: how fast the distance $norm(x_k - x^*)$ to an optimal
  solution goes to zero. The first measure is often easier to handle,
  because $f^*$ is one number, while there may be many optimal
  solutions, and then it is not clear from which one the distance
  should be measured. We also measure the error in absolute terms,
  $f(x_k) - f^*$, even if the relative gap
  $(f(x_k) - f^*) \/ abs(f^*)$ is easier to interpret
  (@sec:mo-approximate): dividing by $f^*$ only makes the formulas
  more complicated, and the two differ just by the constant factor
  $abs(f^*)$.

  === Complexity of a linearly convergent method

  Suppose the errors $e_k$ (gap or distance) of a method satisfy
  $e_k <= r^k e_0$ for some $r < 1$, as for the gradient method. Then
  $e_k <= epsilon$ is guaranteed as soon as $r^k e_0 <= epsilon$, that
  is, taking logarithms,
  $ k >= log(e_0 \/ epsilon) / log(1 \/ r)
    approx 1 / (1 - r) log(e_0 / epsilon), $ <eq:gm-linear-complexity>
  where the approximation holds when $r$ is close to $1$, because then
  $log(1 \/ r) approx 1 - r$ (natural logarithm). For the gradient
  method with the factor $r = 1 - 1 \/ kappa$ of @eq:gm-simple-rate,
  $1 \/ (1 - r) = kappa$: the number of iterations grows like
  $kappa log(e_0 \/ epsilon)$.#extra

  This formula is good news in two ways. The number of iterations
  depends on the accuracy only through $log(1 \/ epsilon)$: asking for
  one more correct digit (dividing $epsilon$ by $10$) adds a constant
  number of iterations, $log 10 \/ log(1 \/ r)$. It also depends only
  logarithmically on the initial error $e_0$: starting farther away
  costs some more iterations, starting closer saves some. For instance,
  on the first matrix of @tab:gm-rates, starting at $1.0001 x^*$
  instead of $0$ the method needs $5$ iterations instead of $11$, and
  starting at $x^*$ it stops at once.

  The bad news is the factor $1 \/ (1 - r)$. It does not depend on
  $epsilon$, but it depends on the problem, and it grows without bound
  as $r -> 1$. To reduce the error by a factor $10^6$, a method with
  $r = 0.111$ needs $7$ iterations, while a method with $r = 0.9608$
  needs $346$.

  === Rates and orders of convergence

  As we have seen, the error ratio $e_(k+1) \/ e_k$ is usually not
  constant along a run, and it may behave strangely while the iterates
  are far from the optimum. Close to the optimum, algorithms tend to
  settle down: the steps become small and the behavior becomes
  regular. So the speed of an algorithm is described by what happens
  in the _tail_ of the run, when the iterates are already close to an
  optimal solution, that is, by a limit.

  #definition(title: "Rate and order of convergence")[
    Let $e_k > 0$ be the errors of an iterative method (gaps or
    distances), with $e_k -> 0$, and suppose that for some $p >= 1$
    the limit
    $ lim_(k -> infinity) e_(k+1) / e_k^p = r $ <eq:gm-rate-limit>
    exists. The convergence is _linear_ if $p = 1$ and $0 < r < 1$;
    then $r$ is the _rate of convergence_. It is _sublinear_ if
    $p = 1$ and $r = 1$. It is _superlinear_ if $p = 1$ and $r = 0$,
    which is the case whenever the limit is finite for some $p > 1$.
    It is _quadratic_ if $p = 2$ and $r$ is finite.
  ] <def:convergence-rate>

  _Linear convergence_ is what we found for the gradient method with
  $Q succ 0$: every iteration removes at least a fixed fraction of the
  error, and the convergence plot is a straight line, steeper when
  $r$ is smaller. A rate close to $1$ gives an almost flat line.

  _Sublinear convergence_ means that the fraction of the error removed
  at each iteration tends to zero, even though the error itself still
  goes to zero, only more slowly than any exponential. Three forms
  will appear in later chapters: errors that behave like $C \/ k$,
  like $C \/ k^2$, and like $C \/ sqrt(k)$, for a constant $C$. (For
  all three, $e_(k+1) \/ e_k -> 1$.) If $e_k <= C \/ k$, then
  $e_k <= epsilon$ as soon as $k >= C \/ epsilon$: each extra digit of
  accuracy multiplies the number of iterations by $10$. If $100$
  iterations reach $10^(-3)$, about $1000$ are needed for $10^(-4)$.
  Compare this with the additive constant of the linear case: the
  logarithm grows exponentially more slowly than its argument. With
  $e_k <= C \/ k^2$ the count is $k >= sqrt(C \/ epsilon)$, so each
  digit costs a factor $sqrt(10) approx 3.2$ more iterations, which is
  better. With $e_k <= C \/ sqrt(k)$ it is $k >= (C \/ epsilon)^2$:
  if $100$ iterations reach $10^(-3)$, then $10^(-4)$ needs $10^4$
  iterations and $10^(-5)$ needs $10^6$. Such methods do converge, and
  given enough iterations they reach any accuracy allowed by floating
  point, but very slowly.

  #figure(diagram(plot.plot(..fig-plot-style,
    x-label: $k$, y-label: $log_(10) e_k$,
    x-min: 0, x-max: 5000, y-min: -9, y-max: 0,
    x-tick-step: 1000, y-tick-step: 3, legend: "inner-south-west", {
    plot.add(domain: (1, 5000), samples: 120,
      k => -0.5 * calc.log(k),
      style: (stroke: fig-colors.primary + 1pt),
      label: [$1 \/ sqrt(k)$])
    plot.add(domain: (1, 5000), samples: 120,
      k => -calc.log(k),
      style: (stroke: fig-colors.secondary + 1pt),
      label: [$1 \/ k$])
    plot.add(domain: (1, 5000), samples: 120,
      k => -2 * calc.log(k),
      style: (stroke: fig-colors.tertiary + 1pt),
      label: [$1 \/ k^2$])
    plot.add(domain: (1, 5000), samples: 120,
      k => k * calc.log(0.999),
      style: (stroke: (paint: fig-colors.quaternary, thickness: 1pt,
        dash: "dashed")),
      label: [$0.999^k$])
    plot.add(domain: (1, 5000), samples: 120,
      k => k * calc.log(0.996),
      style: (stroke: (paint: fig-colors.quaternary, thickness: 1pt,
        dash: "dotted")),
      label: [$0.996^k$])
  })), caption: [Sublinear (solid) against linear (dashed and dotted)
  convergence over $5000$ iterations, with the error on a logarithmic
  scale. The sublinear curves drop fast at first and then flatten more
  and more. The linear ones are straight lines, and even with the poor
  rates $0.999$ and $0.996$ they eventually go below every sublinear
  curve: at $k = 5000$, $0.996^k$ is below all three, and $0.999^k$
  has just passed $1 \/ sqrt(k)$.])
  <fig:gm-rates>

  @fig:gm-rates compares the two kinds. At the beginning, a good
  sublinear method may beat a poor linear one. But a linear method
  removes the same fraction of the error at every iteration, even if
  only 0.4% or 0.1%, while a sublinear method removes a fraction
  that keeps shrinking: perhaps 1%, then 0.5%, then 0.33%, and
  so on. So in the long run a linearly convergent method always wins.

  Things can also go much better than linear. In _quadratic
  convergence_ the new error is about $r$ times the _square_ of the
  old one, and the square of a small number is much smaller than the
  number itself. With $r = 1$ and $e_0 = 0.1$, for example, the errors
  are $10^(-2)$, $10^(-4)$, $10^(-8)$, $10^(-16)$: the number of
  correct digits doubles at every iteration, $1, 2, 4, 8, 16$, and
  after that a double cannot hold more. The error decreases doubly
  exponentially, like $c^(2^k)$ with $c < 1$, and the number of
  iterations to reach accuracy $epsilon$ grows like
  $log log(1 \/ epsilon)$, which in practice is a small constant. A
  quadratically convergent method reaches the best accuracy floating
  point allows in a fixed, small number of iterations; its convergence
  plot is almost vertical after a few steps. _Superlinear_ convergence
  lies in between: faster than any linear rate, but not as fast as
  quadratic. Its errors may behave, for instance, like $c^(k^2)$ with
  $c < 1$, a linear rate with a polynomial in the exponent. Opposite to
  the sublinear case, the convergence plot gets steeper and steeper:
  the closer the method is to the minimum, the larger the fraction of
  the error it removes. By comparison, a linear method that halves the
  error at every step needs about $40$ iterations to reduce it by a
  factor $10^(12)$.

  #important-box[
    Linear convergence ($e_(k+1) approx r e_k$, $r < 1$) needs a
    number of iterations proportional to $log(1 \/ epsilon)$, with a
    constant $1 \/ (1 - r)$ that is large when $r$ is close to $1$.
    Sublinear convergence ($C \/ k$, $C \/ k^2$, $C \/ sqrt(k)$)
    needs a number of iterations that grows like a power of
    $1 \/ epsilon$: every extra digit is expensive. Quadratic
    convergence doubles the number of correct digits at each
    iteration. Being able to recognize these behaviors on a
    convergence plot (straight line, flattening curve, nearly vertical
    drop) is an essential practical skill.
  ]

  == When $Q$ Is Not Positive Definite <sec:gm-not-pd>

  The analysis of @sec:gm-convergence needs $lambda_min > 0$. If
  $Q succ.eq 0$ is singular, then $lambda_min = 0$ and the condition
  number is $kappa = lambda_max \/ 0 = +infinity$: the matrix is
  "infinitely ill-conditioned". The factor $1 - 1 \/ kappa$ becomes
  $1$, and @thm:gm-linear says nothing. This does not mean that the
  method fails. The method does not care about zero eigenvalues: as
  long as $g_k^T Q g_k > 0$, the anti-gradient is a descent direction,
  the step is well defined and $f$ decreases. Only the theorem is
  unable to say how fast.

  === Detecting an unbounded problem

  First, what happens when the step cannot be computed, because
  $g_k^T Q g_k <= 0$? The answer is pleasant: this is not a failure,
  it is a certificate.

  #proposition(title: "Unboundedness test")[
    Let $Q in RR^(n times n)$ be symmetric and let $g = g(x) != 0$ at
    some point $x$. If $g^T Q g <= 0$, then
    $f(x - alpha g) -> -infinity$ as $alpha -> +infinity$, so $f$ is
    unbounded below and $f^* = -infinity$.
  ] <prop:gm-unbounded-test>

  #proof[
    The tomography formula @eq:gm-tomography uses only the symmetry of
    $Q$, so $f(x - alpha g) = f(x) - alpha norm(g)_2^2 + 1/2 alpha^2
    g^T Q g$. If $g^T Q g = 0$, this is $f(x) - alpha norm(g)_2^2$, a
    line with negative slope, which goes to $-infinity$. If
    $g^T Q g < 0$, both terms that depend on $alpha$ are negative for
    $alpha > 0$, and the function goes to $-infinity$ even faster.
  ]

  The two cases have a clear meaning. If $Q succ.eq 0$, then
  $g^T Q g = 0$ happens only when $Q g = 0$. Indeed, writing
  $Q = U D U^T$ and $z = U^T g$, we have
  $g^T Q g = sum_i lambda_i z_i^2$ with all $lambda_i >= 0$; this sum
  is zero only if $z_i = 0$ whenever $lambda_i > 0$, and then
  $Q g = U D z = 0$.#extra So $g$ is a direction of the kernel of $Q$,
  along which $f$ is linear. Since $g != 0$, the slope along it is not
  zero, and $f$ decreases forever: the algorithm has found the
  direction of @thm:lq-quadratic-optimality along which a positive
  semidefinite quadratic function is unbounded. If instead
  $g^T Q g < 0$, then $g$ is a _direction of negative curvature_, which
  exists only when $Q$ has a negative eigenvalue, and again $f$ has no
  minimum. This is why @alg:gradient-method checks the sign of
  $g_k^T w_k$: when it is positive the method takes a step, otherwise
  it stops and reports $f^* = -infinity$. With this check, the method
  can be applied to any symmetric matrix.

  The test has limits, however. It only looks at the curvature
  along the current gradient, so it may never be triggered on an
  unbounded problem. For the singular example of @sec:gm-experiments
  with $q = [4, 0]^T$, one finds $g_k^T Q_2 g_k = 64$ at every step,
  while $f(x_k) = -2 k -> -infinity$. With an indefinite matrix the
  method may even stop at a saddle point: for $Q = mat(1, 0; 0, -1)$,
  $q = 0$ and $x_0 = [1, 0]^T$, the first step has
  $g_0^T Q g_0 = 1 > 0$ and $alpha_0 = 1$, and it lands at
  $x_1 = 0$, where the gradient is zero, although $f$ is unbounded
  below along $x_2$.#extra

  === Convergence when $Q$ is singular

  When $Q succ.eq 0$ is singular and $f$ does have a minimum, a
  different argument gives a guarantee that does not involve
  $lambda_min$ at all. Recall from @thm:lq-quadratic-optimality that a
  minimum exists exactly when $q in Im(Q)$, and that the minima then
  form the set $x^* + ker(Q)$.

  #theorem(title: "Sublinear bound for singular matrices")[
    Let $Q in RR^(n times n)$ be symmetric positive semidefinite and
    nonzero, with largest eigenvalue $lambda_max$, and let
    $q in Im(Q)$. Let $hat(x)$ be a minimum of $f$, and let $R$ be a
    number such that $norm(x_k - hat(x))_2 <= R$ for all iterates of
    @alg:gradient-method. Then, for every $k >= 1$,
    $ f(x_k) - f^* <= (lambda_max R^2) / (2 k). $ <eq:gm-sublinear>
  ] <thm:gm-sublinear>

  #proof(extra: true)[
    The idea is to show that each step removes an amount proportional
    to the _square_ of the current error, and then to turn this into a
    bound on $1 \/ e_k$. Let $e_k = f(x_k) - f^*$ and $g = g_k$. By
    @prop:gm-homogeneous (which only needs $Q hat(x) + q = 0$),
    $e_k = 1/2 (x_k - hat(x))^T Q (x_k - hat(x)) = 1/2 g^T
    (x_k - hat(x))$, so by the Cauchy--Schwarz inequality
    $e_k <= 1/2 norm(g)_2 R$, that is, $norm(g)_2 >= 2 e_k \/ R$. If
    $g = 0$ the method has stopped at a minimum. Otherwise
    $g^T Q g > 0$: if it were $0$, then $Q g = 0$ as shown above, but
    $g = Q (x_k - hat(x))$ lies in $Im(Q)$, and the only vector in both
    $ker(Q)$ and $Im(Q)$ is $0$ (@prop:lq-kernel-image). The decrease
    of one step (@sec:gm-method), together with
    $g^T Q g <= lambda_max norm(g)_2^2$, gives
    $ e_(k+1) = e_k - 1/2 norm(g)_2^4 / (g^T Q g)
      <= e_k - norm(g)_2^2 / (2 lambda_max)
      <= e_k - c e_k^2, quad c = 2 / (lambda_max R^2). $ <nonum-eq>
    If $e_(k+1) = 0$ the bound holds trivially from then on. Otherwise,
    dividing by $e_k e_(k+1) > 0$ gives
    $1 \/ e_(k+1) >= 1 \/ e_k + c e_k \/ e_(k+1) >= 1 \/ e_k + c$,
    because $e_(k+1) <= e_k$. Adding these inequalities from $0$ to
    $k - 1$ gives $1 \/ e_k >= 1 \/ e_0 + c k >= c k$, which is
    @eq:gm-sublinear.
  ]

  The bound has the form $C \/ k$ of @sec:gm-rates: it is the
  prototype of sublinear convergence. The constant depends on how far
  the iterates are from a minimum and on $lambda_max$, which is
  positive because $Q != 0$, but not on the smallest eigenvalues. So
  the behavior of the method changes in nature: for positive definite
  matrices it converges linearly, perhaps with a rate very close to
  $1$; as soon as zero eigenvalues appear, the guarantee that survives
  is only sublinear.

  #remark(title: "Exact zero eigenvalues", extra: true)[
    In exact arithmetic, exactly zero eigenvalues are harmless. All
    gradients $g_k = Q (x_k - hat(x))$ lie in $Im(Q)$, so the iterates
    never move along $ker(Q)$, and the method behaves as on a positive
    definite problem restricted to $Im(Q)$. There it converges
    linearly, with the condition number $lambda_max \/ lambda_+$,
    where $lambda_+$ is the smallest _positive_ eigenvalue. The same
    argument shows that a bound $R$ as in @thm:gm-sublinear always
    exists, for the minimum $hat(x)$ with $x_0 - hat(x) in Im(Q)$:
    $norm(x_k - hat(x))_2^2 <= 2 (f(x_0) - f^*) \/ lambda_+$. What
    really hurts is positive eigenvalues very close to zero, which
    make $lambda_max \/ lambda_+$ huge, and in floating point they
    cannot be told apart from zero eigenvalues. The value
    of @thm:gm-sublinear is that it holds however small $lambda_+$ is.
  ]

  An experiment shows this behavior. Take a $1000 times 1000$ positive
  semidefinite matrix with 10% of its eigenvalues equal to zero and
  largest eigenvalue about $10^5$. The eigenvalues computed in
  floating point that should be zero come out around $10^(-14)$, and
  some of them are even slightly negative. This is rounding: they are
  $19$ orders of magnitude below $lambda_max$, more than the $16$
  digits a double can hold (@sec:cs-floating-point), so compared with
  $lambda_max$ they are numerically zero. To know $f^*$ in advance, we
  choose the optimal solution $x^*$ first and then set $q = -Q x^*$,
  so that $Q x^* + q = 0$. This is a useful general trick for building
  test problems with a known solution, and it avoids solving a
  singular linear system. Started at $x^*$, the method stops at once.
  Started at a random point, the ratio $e_(k+1) \/ e_k$ keeps growing
  towards $1$, and the convergence plot is not a line but a curve that
  becomes flatter and flatter after a faster initial phase: the
  signature of sublinear convergence.

  This also shows that convergence estimates must not be taken too
  literally. Letting $lambda_min -> 0$ in @thm:gm-linear suggests that
  the line becomes flatter and flatter until nothing happens at all,
  but this is not what the algorithm does. Estimates give an idea of
  the behavior, often a good one, but they are approximate: to know
  what really happens, one must implement the method and watch it run.

  #important-box[
    The gradient method minimizes a quadratic function, which is the
    same as solving the linear system $Q x = -q$. It is efficient when
    $Q$ is well conditioned, it becomes slower as $kappa(Q)$ grows, and
    it can become desperately slow when $Q$ has zero or nearly zero
    eigenvalues, where only a sublinear $C \/ k$ guarantee survives.
    The number of iterations grows mildly with the accuracy and the
    starting error, but badly with the conditioning. These are limits
    of this algorithm, not of the problem: faster methods for the same
    problem exist, such as the conjugate gradient method of
    @sec:cg-algorithm.
  ]

  Looking for a better algorithm when a simple one works only in some
  cases is the pattern we will follow throughout this part of the book.
  There are, however, limits that no algorithm can overcome. Some
  problems cannot be solved at all, and for some classes of problems
  one can prove that every algorithm, whatever it does, converges at
  best like $C \/ sqrt(k)$, the slowest of the sublinear rates above.
  Such lower bounds are theorems, not opinions, and they have
  practical consequences that we will meet later.
]
