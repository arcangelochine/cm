#import "../lib.typ": *

#let chapter-abstract = [
  Minimizing a convex quadratic function means solving a linear
  system, but for very large problems direct methods cost too much
  time and memory. Optimization algorithms take another route: they
  build a sequence of points whose objective values decrease towards
  the optimal value, a minimizing sequence. The optimality condition
  $Q x + q = 0$ of the previous chapter serves twice. It is a cheap
  test that tells when to stop, and when it fails, the vector
  $g = Q x + q$, the gradient, gives a direction along which the
  function decreases. Moving against the gradient with the best
  possible step gives the gradient method, whose iterations cost one
  matrix--vector product each. Experiments on small examples show that
  it finds the minimum in one step in easy cases, needs more steps
  when the level sets are elongated, and never stops when the function
  is unbounded below.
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

  For now "gradient" is only a name for this vector. Later we will
  see that it is the vector of partial derivatives of $f$, as computed
  in @prop:cg-quadratic for the same function with $A = Q$ and
  $b = -q$.#extra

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
  $-alpha norm(g)_2^2$, and $f$ decreases without end along $-g$.#extra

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
    Input: $Q in RR^(n times n)$ symmetric positive definite,
    $q in RR^n$, a starting point $x_0$ (by default $x_0 = 0$), a
    tolerance $epsilon > 0$.
    + Compute $g_0 = Q x_0 + q$.
    + For $k = 0, 1, 2, dots$:
      + If $norm(g_k)_2 <= epsilon$, stop and return $x_k$.
      + Compute $w_k = Q g_k$.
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
  and we will discuss this later. If $Q$ is only positive
  semidefinite, the algorithm can still be run, as long as
  $g_k^T w_k > 0$. If instead $g_k^T w_k = 0$ with $g_k != 0$, then
  $g_k in ker(Q)$, and by @eq:gm-tomography $f$ decreases without end
  along $-g_k$: the algorithm has found a proof that $f$ is unbounded
  below.#extra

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
  @thm:gd-convergence already gives an answer, which we will revisit.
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
  at every step.#extra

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
]
