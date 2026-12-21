#import "../lib.typ": *

#let chapter-abstract = [
  The KKT conditions describe an optimal point together with its
  multipliers. This chapter turns the roles around: if someone gave us
  the right multipliers, could we find the optimal point? Fixing the
  multipliers and minimizing the Lagrangian function without constraints
  gives a relaxation of the problem, and so a lower bound on its optimal
  value. The best of these bounds is the optimal value of the Lagrangian
  dual problem, whose objective is always concave and has an easily
  computed supergradient. For convex problems that satisfy a constraint
  qualification the bound is exact (strong duality), and the optimal
  multipliers can even give back the optimal solution. The chapter then
  derives the duals of linear programs and of convex quadratic programs
  in closed form, explains why a dual can be much smaller than the
  original problem, interprets multipliers as prices, and closes with
  conic programs.
]

#chapter(title: "Lagrangian Duality", abstract: chapter-abstract, toc: true)[
  == Fixing the Multipliers <sec:du-motivation>

  We study the constrained problem
  $ min {f(x) : g_i (x) <= 0, thick i = 1, dots, m, quad h_j (x) = 0,
    thick j = 1, dots, p}, $ <eq:du-primal>
  with feasible set $X$ and optimal value $f^*$, and its Lagrangian
  function $L(x; lambda, mu) = f(x) + lambda^T g(x) + mu^T h(x)$
  (@def:co-lagrangian). The KKT conditions (@def:co-kkt) say that, at a
  candidate solution $overline(x)$, there are multipliers $lambda >= 0$
  and $mu$ such that $overline(x)$ is a stationary point of
  $L(dot.op; lambda, mu)$.

  Many algorithms use these conditions as follows. They move in the
  space of the variables $x$. At each point they try to find
  multipliers that satisfy the KKT conditions. If they succeed, the
  multipliers prove that the point satisfies the first-order optimality
  condition, and the algorithm stops. If they fail, Farkas' lemma
  (@lem:co-farkas) guarantees a feasible descent direction, and the
  algorithm moves along it to a better point. In this view the variables
  $x$ drive the process, and the multipliers only serve to prove that
  $x$ is optimal, or to discover that it is not.

  What if we went the other way around? Imagine that someone offers to
  sell us the right multipliers $lambda$ and $mu$. Could we use them to
  find the solution $x$? If the multipliers are the right ones, some
  optimal $x$ is a stationary point of $L(dot.op; lambda, mu)$. Among
  stationary points, the ones we like best are minima. So a natural
  idea is to fix $lambda$ and $mu$ and minimize the Lagrangian over $x$,
  with no constraints at all:
  $ psi(lambda, mu) = min_(x in RR^n) L(x; lambda, mu) = min_(x in RR^n)
    {f(x) + lambda^T g(x) + mu^T h(x)}. $ <eq:du-dual-function>
  The minimizer is a candidate solution of @eq:du-primal. This looks
  strange: instead of the true objective, we minimize the objective plus
  a weighted sum of the constraint functions. The next section shows that
  it makes a lot of sense. (When the minimum is not attained, we use the
  infimum, which may be $-oo$.)

  == Relaxations and Lower Bounds <sec:du-relaxation>

  Suppose a problem is too hard to solve. We would like to replace it
  by a simpler one with the same optimal value, but this is usually too
  much to ask. A weaker but very useful request is that the simpler
  problem gives a value that is guaranteed to be below the true optimal
  value.

  #definition(title: "Relaxation")[
    The problem $min {r(x) : x in R}$ is a _relaxation_ of
    $min {f(x) : x in X}$ if $X subset.eq R$ and $r(x) <= f(x)$ for
    every $x in X$.
  ] <def:du-relaxation>

  A relaxation has more feasible points, and on the original feasible
  points its objective is not larger. The relaxed objective does not
  need to be below $f$ everywhere: only on $X$.

  #proposition(title: "Relaxations give lower bounds")[
    If $min {r(x) : x in R}$ is a relaxation of $min {f(x) : x in X}$,
    its optimal value is a lower bound on the optimal value of the
    original problem: $inf_(x in R) r(x) <= inf_(x in X) f(x)$.
  ] <prop:du-relaxation>

  #proof[
    For every $x in X$ we have $x in R$, so
    $inf_(y in R) r(y) <= r(x) <= f(x)$. Taking the infimum over
    $x in X$ gives the claim.
  ]

  Why do we care about lower bounds? Upper bounds on $f^*$ are easy to
  find: every feasible point $x$ gives one, $f(x) >= f^*$. But an upper
  bound alone does not tell us how good $x$ is. If we also have a lower
  bound $ell <= f^*$, the gap $f(x) - ell$ bounds the error
  $f(x) - f^*$; if the gap is zero, $x$ is optimal. Lower bounds are what
  allow us to prove optimality. We already used this idea with the
  convex lower models of @sec:ov-convexity, which were relaxations of
  the original problem.

  #proposition(title: "Lagrangian relaxation")[
    For every $lambda in RR^m$ with $lambda >= 0$ and every
    $mu in RR^p$, the problem $min_(x in RR^n) L(x; lambda, mu)$ is a
    relaxation of @eq:du-primal. Hence
    $ psi(lambda, mu) <= f^*. $ <eq:du-weak>
  ] <prop:du-lagrangian-relaxation>

  #proof[
    The feasible set of the relaxation is all of $RR^n$, which contains
    $X$. Let $x in X$. Then $h(x) = 0$, so the term $mu^T h(x)$
    vanishes whatever the sign of $mu$; and $g_i (x) <= 0$ with
    $lambda_i >= 0$, so each term $lambda_i g_i (x)$ is non-positive.
    Therefore $L(x; lambda, mu) = f(x) + lambda^T g(x) <= f(x)$, and
    @prop:du-relaxation applies.
  ]

  The sign condition $lambda >= 0$ is essential: with a negative
  multiplier, a feasible point with $g_i (x) < 0$ would get a positive
  extra term, and the Lagrangian could exceed $f$ on $X$. The problem
  of computing $psi(lambda, mu)$ is called the _Lagrangian relaxation_
  of @eq:du-primal.

  == The Lagrangian Dual <sec:du-dual>

  Every choice of $lambda >= 0$ and $mu$ gives a lower bound. Which
  multipliers are best? Lower bounds are better when they are larger: if
  one choice gives $psi = -100$ and another $psi = -10$, the second one
  tells us more, since we now know that $f^* >= -10$; a third choice
  with $psi = 0$ would be better still. So the best multipliers are
  those that give the largest lower bound.

  #definition(title: "Lagrangian dual")[
    The function $psi$ in @eq:du-dual-function is the _dual function_
    of @eq:du-primal. The _Lagrangian dual problem_ is
    $ max {psi(lambda, mu) : lambda in RR^m, thick lambda >= 0, thick
      mu in RR^p}, $ <eq:du-dual>
    and its optimal value is denoted $psi^*$. In this context
    @eq:du-primal is called the _primal problem_, and $(lambda, mu)$ are
    the _dual variables_.
  ] <def:du-dual>

  #theorem(title: "Weak duality")[
    $psi^* <= f^*$. Moreover, if $x in X$ and $lambda >= 0$, $mu$ are
    such that $psi(lambda, mu) = f(x)$, then $x$ is optimal for the
    primal problem and $(lambda, mu)$ is optimal for the dual.
  ] <thm:du-weak>

  #proof[
    The first claim follows from @eq:du-weak, taking the supremum over
    $lambda >= 0$ and $mu$. For the second, every feasible $y$ has
    $f(y) >= psi(lambda, mu) = f(x)$, and every dual feasible pair has
    $psi(lambda', mu') <= f^* <= f(x) = psi(lambda, mu)$.
  ]

  The dual problem collects an infinite family of lower bounds and
  selects the best one. Two questions arise. Can we solve the dual
  problem? And is its value equal to $f^*$, so that the dual gives
  another way to compute the optimal value? We answer the first one now,
  the second in @sec:du-strong.

  === The dual function is concave

  The dual problem is a maximization, so we would like $psi$ to be
  concave, just as we want convex functions when we minimize. This is
  always the case, without any assumption on $f$, $g$ or $h$. For a
  fixed $x$, the value $L(x; lambda, mu) = f(x) + lambda^T g(x) +
  mu^T h(x)$ is an affine function of $(lambda, mu)$: the numbers
  $f(x)$, $g_i (x)$ and $h_j (x)$ are just coefficients. So $psi$ is the
  pointwise minimum of a family of affine functions, one for each $x$.
  Think of $x$ as an index: if there were only four possible points
  $x_1, dots, x_4$, we would draw four lines in the
  $(lambda, psi)$-plane and take, for each $lambda$, the lowest one
  (@fig:du-dual-function). The result is a concave, piecewise linear
  function.

  #proposition(title: "Concavity of the dual function")[
    The dual function $psi$ is concave on
    ${(lambda, mu) : lambda >= 0}$.
  ] <prop:du-concave>

  #proof[
    The idea is that a minimum of affine functions inherits their
    concavity. Let $y = (lambda, mu)$ and $y' = (lambda', mu')$ be two
    pairs of dual variables, and $theta in [0, 1]$. Since $L(x; dot.op)$
    is affine, for every $x$
    $ L(x; theta y + (1 - theta) y') = theta L(x; y) + (1 - theta)
      L(x; y') >= theta psi(y) + (1 - theta) psi(y'). $ <nonum-eq>
    Taking the minimum over $x$ on the left gives
    $psi(theta y + (1 - theta) y') >= theta psi(y) + (1 - theta)
    psi(y')$, which is concavity.
  ]

  #example(title: "A dual function with four points", extra: true)[
    Suppose $x$ can take only four values, with one inequality
    constraint, and
    $(f(x_k), g(x_k)) = (1, 2), (2, 0.5), (3, -0.5), (4.5, -1.5)$ for
    $k = 1, dots, 4$. Only $x_3$ and $x_4$ are feasible, so
    $f^* = f(x_3) = 3$. The dual function is
    $ psi(lambda) = min {1 + 2 lambda, thick 2 + 0.5 lambda, thick
      3 - 0.5 lambda, thick 4.5 - 1.5 lambda}. $ <nonum-eq>
    It is made of four pieces, with kinks at $lambda = 2\/3$, $1$ and
    $1.5$, and its maximum is $psi^* = psi(1) = 2.5$. Every value of
    $psi$ is below $f^* = 3$, as weak duality promises, but even the best
    bound is not exact: there is a _duality gap_ $f^* - psi^* = 0.5$.
    This problem is far from convex, and @sec:du-strong will show that
    convexity is what closes the gap.
  ] <ex:du-four-points>

  #figure(diagram(plot.plot(..fig-plot-style, x-label: $lambda$,
    y-label: $L$, x-min: 0, x-max: 3, y-min: 0, y-max: 4,
    x-tick-step: 1, y-tick-step: 1, legend: "inner-south", {
      let fk = (1, 2, 3, 4.5)
      let gk = (2, 0.5, -0.5, -1.5)
      for k in (0, 1, 2, 3) {
        plot.add(domain: (0, 3), samples: 2,
          t => fk.at(k) + t * gk.at(k),
          style: (stroke: (paint: fig-colors.muted, thickness: 0.6pt)))
      }
      plot.add(domain: (0, 3), samples: 2, t => 3,
        style: (stroke: (paint: fig-colors.secondary, dash: "dashed")),
        label: $f^*$)
      plot.add(domain: (0, 3), samples: 181,
        t => calc.min(1 + 2 * t, 2 + 0.5 * t, 3 - 0.5 * t, 4.5 - 1.5 * t),
        style: (stroke: fig-colors.primary + 1.5pt), label: $psi(lambda)$)
      plot.add(((1, 2.5),), mark: "o", mark-size: 0.12,
        style: (stroke: none),
        mark-style: (fill: fig-colors.primary, stroke: fig-colors.primary))
    })), caption: [The dual function of @ex:du-four-points. Each gray
  line is $L(x_k; lambda) = f(x_k) + lambda g(x_k)$ for one of the four
  points; the dual function $psi$ (blue) is their lower envelope, which
  is concave and has kinks. Its maximum $psi^* = 2.5$ (dot) is a lower
  bound on $f^* = 3$ (red dashed line), but not an exact one, because
  this problem is not convex.]) <fig:du-dual-function>

  === Supergradients of the dual function

  The figure also shows that $psi$ is in general not differentiable: it
  has kinks where the minimizing $x$ changes. But it comes with
  something almost as good. For a concave function, the analogue of a
  subgradient (@def:subgradient) is a _supergradient_: a vector $v$
  such that $psi(y') <= psi(y) + v^T (y' - y)$ for all $y'$, that is, a
  linear model that lies above the function. And a supergradient is
  available for free once we have computed $psi$.

  #proposition(title: "Supergradient of the dual function")[
    Let $lambda >= 0$, $mu$, and let $overline(x)$ be a minimizer of
    $L(dot.op; lambda, mu)$, so that
    $psi(lambda, mu) = L(overline(x); lambda, mu)$. Then the vector of
    constraint values $(g(overline(x)), h(overline(x)))$ is a
    supergradient of $psi$ at $(lambda, mu)$.
  ] <prop:du-supergradient>

  #proof[
    The idea is to use the same $overline(x)$ at another point of the
    dual space, where it is a feasible but possibly not optimal choice.
    For every $lambda' >= 0$ and $mu'$,
    $ psi(lambda', mu') & <= L(overline(x); lambda', mu') = f(overline(x))
      + lambda'^T g(overline(x)) + mu'^T h(overline(x)) \
      & = psi(lambda, mu) + (lambda' - lambda)^T g(overline(x)) +
      (mu' - mu)^T h(overline(x)), $ <nonum-eq>
    which is the supergradient inequality.
  ]

  In words: to compute the dual function we find a minimizer
  $overline(x)$, and the derivative of $L(overline(x); lambda, mu)$ with
  respect to the multipliers, for this fixed $overline(x)$, is simply
  the vector of constraint values. If the Lagrangian has several
  minimizers, each gives a supergradient. If the minimizer is always
  unique, for instance because $L(dot.op; lambda, mu)$ is strictly
  convex, then $psi$ is differentiable, with gradient
  $(g(overline(x)), h(overline(x)))$.#extra

  So the dual problem is the maximization of a concave function, and we
  can compute its value and a supergradient. This is exactly the setting
  of the methods of @sec:nd-subgradient-method and the following sections for non-differentiable convex functions,
  applied to $-psi$; when $psi$ is differentiable, the smooth methods of
  the previous chapters apply.

  #warning-box[
    There is a catch. To compute $psi(lambda, mu)$ we need the global
    minimum of $L(dot.op; lambda, mu)$, not just a stationary point or a
    local minimum. Otherwise the computed value is not $psi(lambda, mu)$,
    and the "lower bound" may be larger than $f^*$. When the Lagrangian
    is not convex in $x$, this inner problem can be as hard as the
    original one.
  ]

  The obvious good case is the convex one. If $f$ and the $g_i$ are
  convex and the $h_j$ are affine, then for $lambda >= 0$ the Lagrangian
  is a convex function, plus a non-negative combination of convex
  functions, plus a combination of affine functions, so it is convex
  in $x$. Its global minimum can then be found by local methods, the
  supergradients come for free, and the dual problem can be solved
  efficiently. Note the asymmetry: the dual function is concave for every
  problem, but it is easy to evaluate only for convex ones.

  == Strong Duality <sec:du-strong>

  For convex problems the dual gives not only a lower bound, but the
  exact optimal value, provided that the KKT theory works, that is,
  under a constraint qualification.

  #theorem(title: "Strong duality")[
    Let $f$ and $g_1, dots, g_m$ be convex functions in $C^1$ and let
    $h_1, dots, h_p$ be affine. Let $x^*$ be a minimum of @eq:du-primal
    at which the constraint qualification holds (for instance, all
    constraints are linear, or the Slater condition holds; see
    @def:co-cq). Then $psi^* = f^*$, and the KKT multipliers
    $(lambda^*, mu^*)$ of $x^*$ are an optimal solution of the dual
    problem.
  ] <thm:du-strong>

  #proof(extra: true)[
    The idea is that, for convex problems, the KKT multipliers make
    $x^*$ a global minimizer of the Lagrangian. By @thm:co-kkt there are
    $lambda^* >= 0$ and $mu^*$ satisfying the KKT conditions at $x^*$.
    The function $L(dot.op; lambda^*, mu^*)$ is convex and, by the
    gradient condition, has a stationary point at $x^*$, so $x^*$ is its
    global minimum (@cor:mv-convex-stationary). Hence
    $ psi(lambda^*, mu^*) = L(x^*; lambda^*, mu^*) = f(x^*) +
      sum_(i=1)^m lambda_i^* g_i (x^*) + sum_(j=1)^p mu_j^* h_j (x^*)
      = f(x^*), $ <nonum-eq>
    because each $lambda_i^* g_i (x^*) = 0$ by complementary slackness
    and each $h_j (x^*) = 0$ by feasibility. By weak duality
    (@thm:du-weak), $(lambda^*, mu^*)$ is dual optimal and
    $psi^* = f^*$.
  ]

  Without convexity or without the constraint qualification, a duality
  gap $f^* - psi^* > 0$ is possible, as in @ex:du-four-points. With both,
  the primal and the dual problem have the same value.

  Things can go even better: the dual solution may give back the primal
  solution.

  #proposition(title: "Recovering the primal solution")[
    Assume that $psi^* = f^*$, that $x^*$ is optimal for the primal
    problem and $(lambda^*, mu^*)$ for the dual. Then $x^*$ minimizes
    $L(dot.op; lambda^*, mu^*)$. In particular, if this function has a
    unique minimizer, that minimizer is the optimal solution of the
    primal problem.
  ] <prop:du-recovery>

  #proof(extra: true)[
    Using $psi^* = f^*$, the definition of $psi$, and
    @prop:du-lagrangian-relaxation,
    $ f(x^*) = psi(lambda^*, mu^*) <= L(x^*; lambda^*, mu^*) = f(x^*) +
      (lambda^*)^T g(x^*) <= f(x^*). $ <nonum-eq>
    So all the inequalities are equalities, and
    $L(x^*; lambda^*, mu^*) = psi(lambda^*, mu^*)$ is the minimum value
    of the Lagrangian. If the minimizer is unique, it is $x^*$.
  ]

  So we can solve the dual problem, and then, by minimizing the
  Lagrangian once more at the optimal multipliers, obtain the solution of
  the primal problem.

  === Why duality is useful

  At first sight this looks like a bad deal. We started with a problem
  with an objective and some constraints. We now have to maximize a
  function $psi$, and each evaluation of $psi$ requires the solution of
  another optimization problem. But look at the two problems involved.
  The Lagrangian relaxation is completely unconstrained, so we can use
  the gradient method, Newton's method, quasi-Newton methods, or any
  method for large-scale unconstrained problems. The dual problem does
  have constraints, but very simple ones: only $lambda >= 0$. This is
  almost an unconstrained problem, and methods very close to the
  gradient method can handle it. Simple sign constraints are much easier
  to deal with than a large number of arbitrary nonlinear constraints.
  So a complicated constrained problem can be solved as a sequence of
  unconstrained, or almost unconstrained, problems.

  This gives two families of algorithms. _Primal methods_ move in the
  space of $x$ and, at each point, try to build multipliers that prove
  optimality. _Dual methods_ move in the space of the multipliers and,
  at each point, compute a solution $x$ of the Lagrangian relaxation; if
  it happens to be feasible (and complementary slackness holds), it is
  optimal by @thm:du-weak, and both problems are solved. In some cases
  the dual approach is much more efficient than the primal one.

  #important-box[
    Duality turns one problem into two. The primal problem
    @eq:du-primal and the Lagrangian dual @eq:du-dual are built from the
    same data and look completely different, but for convex problems
    that satisfy a constraint qualification they have the same optimal
    value, and solving one of them essentially solves the other. The
    dual function is always concave, and each evaluation also gives a
    supergradient (@prop:du-supergradient); the catch is that each
    evaluation needs a global minimization of the Lagrangian.
  ]

  === Multipliers as prices

  The optimal multipliers have a useful interpretation. Read each
  inequality constraint $g_i (x) <= 0$ as a limited resource: it
  prevents us from doing everything we want and from decreasing the
  objective further. If we could buy a small amount of extra resource,
  relaxing the constraint to $g_i (x) <= epsilon$, the feasible set would
  become larger and the optimal value would decrease. The optimal
  multiplier $lambda_i^*$ estimates how fast: it is the _shadow price_ of
  the resource, the most we should be willing to pay for one more unit
  of it. Precisely, under suitable regularity assumptions, the optimal
  value $f^*(epsilon)$ of the perturbed problem satisfies
  $f^*(epsilon) approx f^* - lambda_i^* epsilon$ for small
  $epsilon$.#extra A constraint that is inactive at the solution has
  $lambda_i^* = 0$: more of a resource that we do not use up is worth
  nothing. Economists build many of their models on this idea, because
  it produces prices automatically; it works, however, only for convex
  problems.

  == Duality for Linear Programs <sec:du-lp>

  For general problems the dual function is defined through an inner
  minimization. For problems with enough structure, this minimization
  can be done by hand, and the dual problem has a closed form. The
  simplest case is the _linear program_ (LP), where the objective and
  all the constraints are linear:
  $ min {c^T x : A x >= b}, quad A in RR^(m times n), thick b in RR^m,
    thick c in RR^n. $ <eq:du-lp>
  We write the constraints in the form $b - A x <= 0$, with
  multipliers $lambda >= 0$. The Lagrangian is
  $ L(x; lambda) = c^T x + lambda^T (b - A x) = b^T lambda +
    (c - A^T lambda)^T x. $ <nonum-eq>
  The first term does not depend on $x$; the second is a linear
  function of $x$. Minimizing a linear function over all of $RR^n$ is
  usually hopeless: it is unbounded below, and the minimum is $-oo$.
  There is exactly one exception: when the linear function is
  identically zero, that is, when $c - A^T lambda = 0$. Then the minimum
  is $0$. So
  $ psi(lambda) = cases(b^T lambda & "if" A^T lambda = c,
    -oo & "otherwise".) $ <nonum-eq>
  Since we want to maximize $psi$, the multipliers with
  $psi(lambda) = -oo$ are useless, and we keep only those that satisfy
  $A^T lambda = c$. The dual problem becomes
  $ max {b^T lambda : A^T lambda = c, thick lambda >= 0}. $
    <eq:du-lp-dual>
  This is again a linear program, now in the space of the multipliers.

  The primal and the dual are made of exactly the same data, arranged
  differently (@tab:du-lp). The primal has one variable per column of
  $A$, the dual one per row: the matrix is transposed. The right-hand
  side $b$ of the primal constraints becomes the objective of the dual,
  and the objective $c$ of the primal becomes the right-hand side of the
  dual constraints. Building the dual is a purely algebraic
  transformation; no thinking is required.

  #figure(table(
    columns: 3,
    align: (left, center, center),
    table.header([], [Primal @eq:du-lp], [Dual @eq:du-lp-dual]),
    [variables], [$x in RR^n$ (columns of $A$)],
      [$lambda in RR^m$ (rows of $A$)],
    [objective], [$min c^T x$], [$max b^T lambda$],
    [constraints], [$A x >= b$], [$A^T lambda = c$, $lambda >= 0$],
  ), caption: [The data of a linear program and of its
  dual.]) <tab:du-lp>

  Linear programs are convex and have linear constraints, so strong
  duality holds whenever the primal has an optimal solution
  (@thm:du-strong). Readers who have met linear programming before have
  probably seen the dual introduced without explanation; it is nothing
  but the Lagrangian dual. The classical algorithm for linear programs,
  the _simplex method_ (from the 1940s), is written for the primal
  problem, but it can be turned around to work on the dual (the dual
  simplex method). The two methods are completely different and give the
  same solution; in some cases solving the dual is much faster.

  #example(title: "A small linear program and its dual", extra: true)[
    Minimize $2 x_1 + 3 x_2$ subject to $x_1 + x_2 >= 4$,
    $x_1 + 2 x_2 >= 6$ and $x_1 >= 0$. Here
    $ A = mat(1, 1; 1, 2; 1, 0), quad b = vec(4, 6, 0), quad
      c = vec(2, 3). $ <nonum-eq>
    The dual problem is to maximize $4 lambda_1 + 6 lambda_2$ subject to
    $lambda_1 + lambda_2 + lambda_3 = 2$, $lambda_1 + 2 lambda_2 = 3$
    and $lambda >= 0$. From the equations, $lambda_1 = 3 - 2 lambda_2$
    and $lambda_3 = lambda_2 - 1$, so the dual feasible points have
    $1 <= lambda_2 <= 1.5$ and dual objective $12 - 2 lambda_2$. For
    instance $lambda = (0, 1.5, 0.5)$ gives the lower bound $9$, and the
    best choice $lambda^* = (1, 1, 0)$ gives $psi^* = 10$. In the primal,
    the point $x^* = (2, 2)$, where the first two constraints are active,
    is feasible with value $2 dot.op 2 + 3 dot.op 2 = 10$. Primal and
    dual values agree, so both points are optimal by @thm:du-weak. Note
    complementary slackness: the third constraint is inactive at $x^*$
    ($x_1 = 2 > 0$), and its multiplier is $lambda_3^* = 0$.
  ] <ex:du-lp>

  Linearity is convenient, because everything linear is convex, but it
  is not what makes duality work: convexity is. Convex problems with
  enough structure have duals in closed form as well.

  == Duality for Quadratic Programs <sec:du-qp>

  Consider first the problem of finding the point closest to the origin
  in an affine subspace:
  $ min {1/2 norm(x)_2^2 : A x = b}, quad A in RR^(m times n), $
    <eq:du-closest>
  with $A$ of full row rank $m$. The constraints are equalities, so the
  multipliers $mu in RR^m$ have no sign constraint. The Lagrangian
  $L(x; mu) = 1/2 norm(x)_2^2 + mu^T (A x - b)$ is a strictly convex
  quadratic function of $x$. Its gradient $x + A^T mu$ vanishes at
  $x(mu) = -A^T mu$, which is therefore its unique minimizer.
  Substituting,
  $ psi(mu) = 1/2 norm(A^T mu)_2^2 - norm(A^T mu)_2^2 - b^T mu =
    -1/2 mu^T A A^T mu - b^T mu. $ <eq:du-closest-dual>
  The dual problem is the unconstrained maximization of this concave
  quadratic function. Its stationarity condition $A A^T mu = -b$ gives
  $mu^* = -(A A^T)^(-1) b$, and by @prop:du-recovery the primal solution
  is $x^* = x(mu^*) = A^T (A A^T)^(-1) b$, the minimum-norm solution of
  $A x = b$ (compare @thm:lsq-svd).#extra

  Why should we care? Suppose $x$ has a million entries and there is a
  single constraint. The primal problem lives in a space of dimension
  $10^6$; the dual problem has one variable. In general the dual has as
  many variables as there are constraints, and when they are few, it is
  much smaller and easier to solve. Once the dual is solved, the primal
  solution comes immediately from $x^* = -A^T mu^*$. The problem is
  strictly convex with linear constraints, so strong duality holds, and
  the dual function is differentiable.

  For instance, with the single constraint $x_1 + x_2 = 2$
  (@ex:co-linear-equality), $A A^T = 2$, so $mu^* = -1$,
  $x^* = (1, 1)$, and $psi(mu^*) = -1 + 2 = 1 = 1/2 norm(x^*)_2^2$.#extra

  The same game can be played with a general convex quadratic program
  $ min {1/2 x^T Q x + q^T x : A x <= b}, $ <eq:du-qp>
  with $Q$ symmetric positive definite. The Lagrangian
  $L(x; lambda) = 1/2 x^T Q x + q^T x + lambda^T (A x - b)$ is strictly
  convex in $x$, with gradient $Q x + q + A^T lambda$, so its minimizer
  is $x(lambda) = -Q^(-1) (q + A^T lambda)$. Substituting gives
  $ psi(lambda) = -1/2 (q + A^T lambda)^T Q^(-1) (q + A^T lambda) -
    b^T lambda, $ <eq:du-qp-dual>
  and the dual problem is to maximize this concave quadratic function
  subject only to $lambda >= 0$. With equality constraints $A x = b$
  instead, the formula is the same, with free multipliers. The formula
  needs $Q$ to be positive definite, because it contains $Q^(-1)$. If
  $Q$ is only positive semidefinite, the Lagrangian is unbounded below
  for some multipliers, exactly as in the linear case, and the condition
  that this does not happen becomes a constraint of the dual problem.

  #important-box[
    Structured convex problems usually have a dual in closed form,
    obtained by writing the Lagrangian, minimizing it over $x$ by hand,
    and turning the multipliers for which the minimum is $-oo$ into dual
    constraints. Nothing has to be invented: the data of the primal
    reappear in the dual, arranged differently. The dual has one variable
    per constraint, so it can be much smaller than the primal.
  ]

  == Conic Programs <sec:du-conic>

  Linear programs are very easy: the algorithms for them are extremely
  efficient. We would like to keep working with linear programs even
  when the problem has some nonlinearity. A powerful way to do this is
  to write a problem that looks like a linear program, but where the
  nonlinearity is hidden inside the meaning of "$>=$". In a _conic
  program_ the constraint $A x >= b$ is replaced by
  $ A x - b in cal(K), $ <nonum-eq>
  where $cal(K)$ is a fixed closed convex cone. If $cal(K)$ is the
  non-negative orthant ${y : y >= 0}$, this is exactly a linear program.
  Two other cones are especially important.

  The first is the _second-order cone_, also called the Lorentz cone or
  ice-cream cone: in $RR^(k + 1)$, the set of pairs $(y, t)$ with
  $y in RR^k$, $t in RR$, and $norm(y)_2 <= t$.#extra Using it gives
  _second-order cone programs_, a family of convex problems that contains
  all convex quadratic programs with convex quadratic constraints, and
  more. The second is the cone of positive semidefinite matrices
  (@sec:co-convex-sets): constraints of the form "this symmetric matrix,
  whose entries depend linearly on $x$, is positive semidefinite" give
  _semidefinite programs_. We met a simple problem with a constraint of
  this kind in Newton's method, where a closed-form solution was
  available (@prop:nm-shift-optimal); in general, such problems are
  solved by algorithms.

  These problems can be solved efficiently because they have a dual
  that is again a conic program of the same kind, and the dual works
  exactly as for linear programs: solving the primal solves the dual,
  and solving the dual solves the primal. Some of the algorithms for
  linear programs, in particular the interior-point methods, generalize
  directly to conic programs.
]
