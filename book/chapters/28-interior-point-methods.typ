#import "../lib.typ": *

#let chapter-abstract = [
  Primal methods naturally give upper bounds on the optimal value, dual
  methods lower bounds; interior-point methods give both at every
  iteration and push them together. The chapter starts from the
  logarithmic barrier, which replaces the constraints by a smooth term
  that grows to infinity at the boundary, and from the central path
  traced by the minimizers of the barrier problems as the barrier weight
  goes to zero. Following this path with one Newton step per value of
  the weight gives a method that needs a few tens of iterations
  whatever the size of the problem. Rewriting the barrier conditions as
  perturbed KKT conditions gives the primal-dual method used in
  practice, which can even start from infeasible points. Each iteration
  needs the solution of a new linear system, so the method is powerful
  but expensive. A final comparison of all the constrained methods of
  the book on a large problem closes the chapter.
]

#chapter(title: "Interior-Point Methods", abstract: chapter-abstract,
  toc: true)[
  == Two Bounds at Once <sec:ip-motivation>

  To stop an optimization algorithm with a guarantee we need two
  numbers: an upper bound on the optimal value $f^*$, usually the value
  of a feasible point, and a lower bound, usually the value of a dual
  solution. The methods of the previous chapters naturally produce only
  one of them. Primal methods produce feasible points, hence upper
  bounds that decrease, and a proof of optimality (the multipliers) only
  at the end. Some of them do better: the Frank--Wolfe method also gives
  lower bounds (@sec:pg-frank-wolfe), so we can watch the gap. Dual
  methods work the other way around: they produce lower bounds at every
  iteration and a feasible point only at the end, unless a trick such as
  the Lagrangian heuristic (@sec:dm-projected-gradient) generates upper
  bounds as well. In both cases one bound comes naturally and the other
  needs some effort, which depends on the problem.

  What if a method could always generate both: a primal feasible
  solution, giving an upper bound, and a dual feasible solution, giving
  a lower bound, and push them towards each other until they meet at
  the optimum? This is what _primal-dual interior-point methods_ do.
  They are perhaps the most elegant numerical algorithms ever invented,
  and often among the most efficient.

  Let us write a wish list. Dual methods are attractive because their
  constraints are trivial: $lambda >= 0$, or no constraints at all for
  the multipliers of equality constraints. But their objective is in
  general only once differentiable, which rules out Newton's method, and
  their primal points are infeasible until the end. We would like a
  method that works on an _unconstrained_ problem, whose iterates are
  always _feasible_, and whose objective is _twice continuously
  differentiable_, so that Newton's method applies.

  The first two wishes can be met by the indicator function
  $iota_X$ of @eq:co-indicator: minimizing $f + iota_X$ is an
  unconstrained problem whose solutions are feasible, and $iota_X$ is
  convex if $X$ is convex. But it is not even continuous, because it
  jumps from $0$ to $+oo$ at the boundary, so no fast method can use it.
  We want something like the indicator function, but smooth. This is
  possible, at a price: the smooth function will not describe exactly
  our problem, but a problem as close to it as we like.

  == The Logarithmic Barrier <sec:ip-barrier>

  We consider the convex quadratic program
  $ min {f(x) = 1/2 x^T Q x + q^T x : A x <= b}, $ <eq:ip-qp>
  with $Q$ symmetric positive semidefinite, $A in RR^(m times n)$ with
  rows $a_i^T$. The case $Q = 0$ is a linear program. The constraint
  $A x <= b$ says that the vector $b - A x$ is nonnegative. The
  _logarithmic barrier_ of the polyhedron is
  $ B(x) = - sum_(i=1)^m log(b_i - a_i^T x), $ <eq:ip-barrier>
  defined only at the points where all constraints hold strictly, that
  is, in the interior of $X$. Each logarithm is defined only for a
  positive argument and goes to $-oo$ when the argument goes to $0$;
  because of the minus sign, $B(x)$ grows continuously to $+oo$ when
  $x$ approaches the boundary. Other barrier functions exist, but the
  logarithmic one is the standard choice.

  The barrier is not defined on the boundary, so the points we compute
  are never exactly on it. This is not a problem: a point close enough
  to the boundary is as good as a point on it. The real issue is that
  we have two contrasting goals, staying inside the feasible set and
  decreasing $f$, and as usual we combine them with a weight
  $gamma > 0$ (a scalarization):
  $ min_x f_gamma (x) = f(x) + gamma B(x). $ <eq:ip-barrier-problem>
  This is an unconstrained problem: the constraints are hidden in the
  objective, which is $+oo$ outside the interior of $X$.

  The barrier is convex and twice continuously differentiable on the
  interior of $X$: each term $-log(b_i - a_i^T x)$ is a convex
  decreasing function composed with an affine one. So $f_gamma$ is
  convex if $f$ is, and $C^2$ if $f$ is. Its gradient and Hessian are
  $ nabla B(x) = sum_(i=1)^m a_i / (b_i - a_i^T x), quad
    nabla^2 B(x) = sum_(i=1)^m (a_i a_i^T) / (b_i - a_i^T x)^2.
    $ <eq:ip-barrier-derivatives>
  The level sets of $f_gamma$ are curves that crowd together near the
  boundary: where the true problem has a vertical wall, the barrier
  problem has a curved wall that becomes almost vertical as we approach
  it.

  The Hessian of the barrier is positive definite, and the minimizer of
  @eq:ip-barrier-problem is unique, when $A$ has full column rank, for
  instance when the polyhedron is bounded, or when $Q$ is positive
  definite; if moreover $X$ is bounded with a nonempty interior, the
  minimizer exists, because $f_gamma$ grows to $+oo$ at the
  boundary.#extra We assume this from now on, and call the minimizer
  $x(gamma)$.

  #example(title: "A barrier in one dimension", extra: true)[
    Minimize $f(x) = x$ subject to $0 <= x <= 1$; the solution is
    $x^* = 0$. The barrier problem is
    $ min_(0 < x < 1) x - gamma log x - gamma log(1 - x). $ <nonum-eq>
    Setting the derivative $1 - gamma \/ x + gamma \/ (1 - x)$ to zero
    and multiplying by $x(1 - x)$ gives
    $x^2 - (1 + 2 gamma) x + gamma = 0$, whose root in $(0, 1)$ is
    $ x(gamma) = (1 + 2 gamma - sqrt(1 + 4 gamma^2)) / 2. $ <nonum-eq>
    For large $gamma$ the objective hardly matters and $x(gamma)$ is
    close to the middle $1 \/ 2$ of the interval; as $gamma -> 0$,
    $x(gamma) approx gamma$ goes to the solution $0$:

    #align(center, table(columns: 5, align: right,
      table.vline(x: 1, stroke: 0.6pt + fig-colors.muted),
      table.header([$gamma$], [$10$], [$1$], [$0.1$], [$0.01$]),
      [$x(gamma)$], [$0.4875$], [$0.3820$], [$0.0901$], [$0.0099$],
    ))
  ] <ex:ip-barrier-1d>

  == The Central Path <sec:ip-central-path>

  The weight $gamma$ decides where the minimizer $x(gamma)$ is. When
  $gamma$ is very large, the objective $f$ hardly counts, and we
  essentially minimize the barrier alone: each constraint pushes the
  point away from its boundary, and the minimizer is the point where all
  these pushes balance, a center of the polyhedron. It maximizes the
  product of the slacks $b_i - a_i^T x$, and is called the _analytic
  center_. As $gamma$ decreases, the objective counts more and more, and
  $x(gamma)$ moves towards the boundary, while staying away from it.
  The limit of $x(gamma)$ as $gamma -> 0$ is an optimal solution of
  @eq:ip-qp.

  #definition(title: "Central path")[
    The _central path_ of @eq:ip-qp is the curve
    $gamma |-> x(gamma)$, $gamma > 0$, formed by the minimizers of the
    barrier problems @eq:ip-barrier-problem. It starts, for
    $gamma -> +oo$, at the analytic center of the feasible set, and it
    ends, for $gamma -> 0$, at an optimal solution.
  ] <def:ip-central-path>

  The central path is a smooth curve. @fig:ip-central-path shows it for
  a linear program in two variables; the curve is computed exactly, not
  sketched. When the problem has many optimal solutions, for instance a
  linear program whose objective is parallel to a whole face of the
  polyhedron, the central path does not end at an arbitrary one: it ends
  at the center of the set of optimal solutions (itself a polyhedron),
  because the barrier keeps it away from the border of that set too.
  This is sometimes useful.

  #figure(diagram(length: 1.2cm, {
    import cetz.draw: *
    line((0, 0), (3, 0), (3, 1), (1, 3), (0, 3), close: true,
      stroke: fig-colors.muted + 0.8pt, fill: fig-fill(fig-colors.muted))
    line((-0.2, 3.8), (3.4, 1.4), stroke: (paint: fig-colors.muted,
      dash: "dashed"))
    line((1, 1), (1.025, 1.045), (1.059, 1.11), (1.102, 1.202),
      (1.171, 1.368), (1.257, 1.632), (1.32, 1.957), (1.309, 2.269),
      (1.232, 2.53), (1.144, 2.721), (1.082, 2.842), (1.045, 2.912),
      (1.025, 2.951), (1.01, 2.98), (1, 3),
      stroke: fig-colors.primary + 1.2pt)
    fig-point((1, 1), label: $x_c$, label-anchor: "north-east")
    fig-point((1.305, 1.845), color: fig-colors.primary)
    content((1.305, 1.845), text(fill: fig-colors.primary, $x(1)$),
      anchor: "west", padding: 0.12)
    fig-point((1, 3), label: $x^*$, label-anchor: "south-west")
    fig-vector((2.1, 0.4), (2.6, 1.15), label: $-c$,
      color: fig-colors.secondary, label-anchor: "east")
  }), caption: [The central path (blue) of the linear program
    $min {c^T x : x >= 0, thick x_1 <= 3, thick x_2 <= 3, thick
    x_1 + x_2 <= 4}$ with $c = (-1, -1.5)$. It starts at the analytic
    center $x_c = (1, 1)$, passes through $x(1)$, and ends at the
    optimal vertex $x^* = (1, 3)$, where the level line of the objective
    (dashed) touches the polygon. It first moves roughly along $-c$ and
    then turns towards $x^*$, because the barrier keeps it away from the
    constraints $x_2 <= 3$ and $x_1 + x_2 <= 4$ until the very
    end.]) <fig:ip-central-path>

  So, if we could compute $x(gamma)$ for a tiny $gamma$, we would have
  an optimal solution, or a point extremely close to one. The naive
  idea is to choose $gamma = 10^(-17)$ and solve the barrier problem
  once. It does not work. The barrier problem is unconstrained and
  $C^2$, which calls for Newton's method, but for small $gamma$ its
  minimizer is very close to the boundary, where the function grows
  enormously in some directions and stays flat in others: the Hessian
  is horribly ill-conditioned. In theory Newton's method does not care
  about conditioning (@sec:nm-metric); in practice, pushed this far, it
  dies of numerical errors. We must get there gradually.

  == Following the Central Path <sec:ip-path-following>

  The idea is to start near the analytic center, with a large $gamma$,
  and to follow the central path towards its end. The key fact, which we
  state without proof, is that the logarithmic barrier is
  _self-concordant_, a technical property (we do not define it) that
  controls how fast its Hessian can change. Its consequence is the
  following. For each $gamma$ there is a neighborhood of the point
  $x(gamma)$ of the central path, and this neighborhood is large, in
  which Newton's method on $f_gamma$ works extremely well. If $x_0$ is
  in the neighborhood for $gamma_0$, one single Newton step for
  $f_(gamma_0)$ gives a point $x_1$ much closer to the central path.
  Then we can reduce the weight, $gamma_1 = delta gamma_0$ with a fixed
  $delta in (0, 1)$, and $x_1$ is in the right neighborhood for
  $gamma_1$. We do another Newton step, for $f_(gamma_1)$, and so on: one
  Newton step per value of the weight, with
  $ gamma_(k+1) = delta gamma_k. $ <eq:ip-gamma-update>
  The factor $delta$ can range from about $0.1$ to $0.999$, depending on
  the variant.

  Since $gamma_k = delta^k gamma_0$ decreases linearly (in the sense of
  @def:convergence-rate), that is, exponentially fast, the iterates
  converge quickly to the optimal solution, even if $gamma_0$ is large.
  One can prove that this algorithm is polynomial. Its versions differ
  in how fast they reduce $gamma$: _short-step_ methods, with $delta$
  close to $1$, have the best theoretical bounds but work badly in
  practice; _long-step_ methods have worse theoretical bounds but are
  much better in practice.

  The convergence is linear, with a rate that depends only mildly on
  the number $m$ of constraints. In theory the number of iterations
  needed for a given accuracy grows like $sqrt(m)$; in practice it
  behaves rather like $log m$. Concretely, an interior-point method
  typically converges in some tens of iterations, between about $12$ and
  $100$, rarely more than $200$, almost independently of the size of the
  problem. This is more than the five or six iterations of Newton's
  method near a minimum, but it is a small number.

  The catch is that each iteration is a Newton step, and we really need
  the Newton step: it requires forming and factorizing a matrix of the
  size of the problem, about $O(n^3)$ operations. Moreover, the matrix
  changes at every iteration, so we cannot factorize it once and reuse
  it, as the dual method of @sec:dm-bcqp does. With a million variables
  this is far too expensive.

  The way of following the path just described is the intuition, and it
  is close to how these methods were understood soon after their
  invention (the first polynomial interior-point method for linear
  programs, by Karmarkar, was slightly different). The barrier method
  can be applied to the primal problem, or to the dual problem, which
  for a linear program is another linear program, just as the simplex
  method has a primal and a dual version. It then turned out that one
  can do better by working on both at the same time. Computing the
  gradient and Hessian of $f_gamma$ with @eq:ip-barrier-derivatives and
  the resulting Newton step is a good exercise, but the analysis that
  leads to the methods used in practice starts from the KKT conditions.

  #important-box[
    The barrier problem $min f + gamma B$ is unconstrained, smooth and
    convex, and its minimizer $x(gamma)$ tends to an optimal solution as
    $gamma -> 0$. Interior-point methods follow this central path with
    one Newton step per value of $gamma$, reducing $gamma$ geometrically:
    few iterations (tens, nearly independent of the size), each of them
    as expensive as a Newton step.
  ]

  == The Primal-Dual View <sec:ip-primal-dual>

  Write the KKT conditions of @eq:ip-qp (@def:co-kkt) with _slack
  variables_ $s = b - A x$. The slack $s_i$ measures how far the $i$-th
  constraint is from being active: it is $0$ if $a_i^T x = b_i$ and
  positive if the constraint is satisfied strictly. With the
  multipliers $lambda in RR^m$, the KKT conditions become
  $ A x + s = b, quad s >= 0, quad
    Q x + q + A^T lambda = 0, quad lambda >= 0, quad
    lambda_i s_i = 0 thick (i = 1, dots, m). $ <eq:ip-kkt>
  The inequality constraints $A x <= b$ have become equalities, at the
  price of the simple sign constraints $s >= 0$. The gradient condition
  is an equality with the sign constraints $lambda >= 0$. Complementary
  slackness says that, for each constraint, either the slack or the
  multiplier is zero. The first two conditions are primal feasibility;
  the third and fourth are dual feasibility, because, by
  @sec:du-qp, a multiplier vector $lambda >= 0$ for which the Lagrangian
  has a stationary point $x$ gives the dual value
  $psi(lambda) = L(x; lambda)$.

  Interior-point methods solve these conditions with one change: they
  do not ask that each product $lambda_i s_i$ be zero, but that it be
  equal to $gamma$:
  $ A x + s = b, quad Q x + q + A^T lambda = 0, quad
    lambda_i s_i = gamma thick (i = 1, dots, m), quad s > 0,
    lambda > 0. $ <eq:ip-perturbed-kkt>
  These are the _perturbed KKT conditions_, and $gamma$ is precisely the
  weight of the barrier.

  #proposition(title: "Central path and perturbed KKT conditions")[
    Let $gamma > 0$. A point $x$ in the interior of $X$ minimizes the
    barrier problem @eq:ip-barrier-problem if and only if, with
    $s = b - A x$ and $lambda_i = gamma \/ s_i$, the triple
    $(x, s, lambda)$ satisfies the perturbed KKT conditions
    @eq:ip-perturbed-kkt.
  ] <prop:ip-perturbed-kkt>

  #proof(extra: true)[
    The function $f_gamma$ is convex and differentiable on the interior
    of $X$, so $x$ minimizes it if and only if $nabla f_gamma (x) = 0$
    (@cor:mv-convex-stationary). By @eq:ip-barrier-derivatives,
    $ nabla f_gamma (x) = Q x + q + sum_(i=1)^m a_i gamma / s_i
      = Q x + q + A^T lambda. $ <nonum-eq>
    So stationarity is the second condition of @eq:ip-perturbed-kkt.
    The first one holds by the definition of $s$, and $s > 0$ because
    $x$ is interior. Finally $lambda_i s_i = gamma$ and $lambda > 0$
    hold by the definition of $lambda$. Conversely, if
    @eq:ip-perturbed-kkt holds, then $s = b - A x > 0$, $lambda_i =
    gamma \/ s_i$, and the same computation gives $nabla f_gamma (x) =
    0$.
  ]

  So everything we said about the barrier function, minimizing it for
  a fixed $gamma$, following the central path, has an algebraic
  translation: solve the KKT conditions with complementary slackness
  relaxed to $lambda_i s_i = gamma$. The algebraic view also shows where
  the bounds come from.

  #proposition(title: "The duality gap")[
    Let $(x, s, lambda)$ satisfy $A x + s = b$, $s >= 0$,
    $Q x + q + A^T lambda = 0$ and $lambda >= 0$. Then $x$ is feasible
    for @eq:ip-qp, $psi(lambda)$ is a lower bound on $f^*$, and
    $ f(x) - psi(lambda) = lambda^T s = sum_(i=1)^m lambda_i s_i. $
    <eq:ip-gap>
    In particular, on the central path the gap is
    $f(x(gamma)) - psi(lambda(gamma)) = m gamma$.
  ] <prop:ip-gap>

  #proof(extra: true)[
    Feasibility follows from $A x = b - s <= b$, and the lower bound
    from weak duality (@thm:du-weak). The Lagrangian
    $L(dot.op; lambda)$ is convex and, by the second condition, has a
    stationary point at $x$, so $x$ is a global minimizer and
    $psi(lambda) = L(x; lambda) = f(x) + lambda^T (A x - b) = f(x) -
    lambda^T s$. On the central path each of the $m$ products
    $lambda_i s_i$ equals $gamma$.
  ]

  In words: a solution of the perturbed KKT conditions gives at once a
  feasible primal point (an upper bound) and a feasible dual point (a
  lower bound), whose distance is exactly $m gamma$. Solving the
  perturbed conditions for a sequence of values of $gamma$ that goes to
  zero geometrically produces pairs of primal and dual feasible
  solutions whose gap shrinks exponentially fast. The geometry of the
  central path has become algebra.

  #example(title: "The gap in one dimension", extra: true)[
    In @ex:ip-barrier-1d the constraints are $-x <= 0$ and $x - 1 <= 0$,
    with slacks $s_1 = x$ and $s_2 = 1 - x$. On the central path the
    multipliers are $lambda_1 = gamma \/ x(gamma)$ and
    $lambda_2 = gamma \/ (1 - x(gamma))$. For $gamma = 1$, $x = 0.382$,
    $lambda_1 = 2.618$, $lambda_2 = 1.618$, and indeed
    $1 - lambda_1 + lambda_2 = 0$ (the gradient condition). The dual
    function at these multipliers is
    $psi(lambda) = min_x {x - lambda_1 x + lambda_2 (x - 1)} =
    -lambda_2 = -1.618$, and the gap is
    $f(x) - psi(lambda) = 0.382 + 1.618 = 2 = m gamma$. For
    $gamma = 0.01$ the gap is $0.02$, and the multipliers are close to
    the optimal ones, $lambda^* = (1, 0)$.
  ] <ex:ip-gap-1d>

  == The Primal-Dual Newton Step <sec:ip-newton>

  The perturbed KKT conditions @eq:ip-perturbed-kkt are a system of
  $n + 2 m$ equations in the $n + 2 m$ unknowns $(x, s, lambda)$, plus
  sign constraints. The first two groups of equations are linear. The
  third group is nonlinear, but in the simplest possible way: each
  equation is the product of two unknowns, a _bilinear_ term.

  Recall that Newton's method is, at heart, a method for solving
  systems of nonlinear equations by a sequence of linear systems (see
  @sec:nm-newton). Suppose we are at a point $(x, s, lambda)$ with
  $s > 0$ and $lambda > 0$, and we look for a move
  $(Delta x, Delta s, Delta lambda)$, in the primal and in the dual
  space at the same time, that brings us to a solution of
  @eq:ip-perturbed-kkt. Substituting the new point into the equations,
  the linear ones stay linear in the move, with the current residuals
  on the right-hand side:
  $ A Delta x + Delta s = r_p, quad r_p = b - A x - s, $ <nonum-eq>
  $ Q Delta x + A^T Delta lambda = r_d, quad
    r_d = -(Q x + q + A^T lambda). $ <nonum-eq>
  The vector $r_p$ is the _primal residual_, what is missing for primal
  feasibility, and $r_d$ is the _dual residual_. The bilinear equations
  become
  $ (lambda_i + Delta lambda_i)(s_i + Delta s_i) = lambda_i s_i +
    lambda_i Delta s_i + s_i Delta lambda_i + Delta lambda_i Delta s_i =
    gamma. $ <nonum-eq>
  Everything here is a constant, a linear term or the product
  $Delta lambda_i Delta s_i$. If this last term were not there, we would
  have a linear system. Newton's method does exactly this: it drops the
  term that makes the system nonlinear, which is the term of second
  order in the move, and solves the remaining linear system. With
  $S = diag(s)$, $Lambda = diag(lambda)$ and $e$ the vector of all ones,
  the _Newton step_ is the solution of
  $ mat(Q, 0, A^T; A, I, 0; 0, Lambda, S) vec(Delta x, Delta s,
    Delta lambda) = vec(r_d, r_p, gamma e - Lambda S e).
    $ <eq:ip-newton>
  Moving along this direction we get closer to the central path, for a
  smaller value of $gamma$.

  === Starting from infeasible points

  We said that the method keeps a primal and a dual feasible solution.
  But such points do not grow on trees: we have to find them, and they
  may not even exist. If the primal problem is empty there is no primal
  feasible point; if it is unbounded below there is no dual feasible
  point. Fortunately, the derivation of @eq:ip-newton never used
  feasibility. If the current point is primal and dual feasible, the
  residuals $r_p$ and $r_d$ are zero; otherwise they measure how far we
  are from feasibility. Since the first two groups of equations are
  linear, a full Newton step ($Delta x$, $Delta s$, $Delta lambda$
  added with step $1$) would make both residuals exactly zero. In
  practice the step is shorter, but the residuals still go to zero very
  quickly. So the method used in practice is an _infeasible_
  primal-dual interior-point method: it can start from any point,
  provided that $s > 0$ and $lambda > 0$.

  === Keeping the slacks and the multipliers positive

  The system @eq:ip-newton is made of equalities, and it knows nothing
  about the conditions $s > 0$ and $lambda > 0$. A full step could make
  some entries negative, which is not allowed: a zero slack means an
  active constraint, where the logarithm of the barrier is not even
  defined, so we must never touch the boundary. The remedy looks
  incredibly crude, and it is surprising that it works so well. We
  compute the largest step $overline(alpha)$ for which
  $s + alpha Delta s >= 0$ and $lambda + alpha Delta lambda >= 0$ (a
  ratio test, as in @sec:as-active-set). This step makes one entry
  exactly zero, so we stop a little before it: the step is
  $alpha = min(1, 0.995 thin overline(alpha))$, with a factor such as
  $0.995$, $0.999$ or $0.9995$. We move very close to the boundary, but
  not onto it.

  #algorithm(title: "Primal-dual interior-point method for QP")[
    Input: $Q$ symmetric positive semidefinite, $q$, $A$, $b$; $x_0$; $s_0 > 0$, $lambda_0 > 0$; $sigma in (0, 1)$; tolerance $epsilon$.
    + For $k = 0, 1, 2, dots$: compute the residuals $r_p = b - A x_k - s_k$, $r_d = -(Q x_k + q + A^T lambda_k)$ and the gap $lambda_k^T s_k$.
    + If $norm(r_p)$, $norm(r_d)$ and $lambda_k^T s_k$ are all at most $epsilon$, stop.
    + Set $gamma_k = sigma lambda_k^T s_k \/ m$ and solve @eq:ip-newton at $(x_k, s_k, lambda_k)$ with $gamma = gamma_k$, giving $(Delta x, Delta s, Delta lambda)$.
    + Compute the largest $overline(alpha)$ with $s_k + overline(alpha) Delta s >= 0$ and $lambda_k + overline(alpha) Delta lambda >= 0$, and set $alpha_k = min(1, 0.995 thin overline(alpha))$.
    + Set $(x_(k+1), s_(k+1), lambda_(k+1)) = (x_k, s_k, lambda_k) + alpha_k (Delta x, Delta s, Delta lambda)$.
  ] <alg:ip-primal-dual>

  The value of $gamma$ is chosen from the current point, with the
  scalar product $lambda^T s$: on the central path $lambda^T s = m
  gamma$, so $gamma_k = sigma lambda_k^T s_k \/ m$ with $sigma < 1$
  aims at a point of the central path with a smaller gap.#extra The
  initial gap can be huge; it does not matter. The behavior is
  remarkable: even from infeasible starting points, the residuals go
  to zero exponentially fast, so after a few iterations the points are
  primal and dual feasible; then the gap shrinks exponentially fast, and
  we quickly have a good upper bound and a good lower bound, and can
  stop.

  #example(title: "Interior-point method on a small box", extra: true)[
    Apply @alg:ip-primal-dual with $sigma = 0.1$ to the problem of
    @ex:dm-bcqp ($n = 2$, four constraints, solution $x^* = (1, 0)$).
    Start from the center $x_0 = (1, 0.5)$ of the box, with
    $s_0 = b - A x_0 = (1, 0.5, 1, 0.5)$ and $lambda_0 = (1, 1, 1, 1)$.
    This point is primal feasible but not dual feasible:
    $norm(r_d)_2 approx 1.1$. The iterations give:

    #align(center, table(columns: 4, align: right,
      table.header([$k$], [$x_k$], [$lambda_k^T s_k$],
        [$norm(r_d)_2$]),
      [$0$], [$(1, 0.5)$], [$3$], [$1.1$],
      [$1$], [$(0.9355, 0.3496)$], [$0.70$], [$0.21$],
      [$2$], [$(0.9634, 0.0616)$], [$0.088$], [$0$],
      [$3$], [$(0.9951, 0.0090)$], [$0.010$], [$0$],
      [$4$], [$(0.9997, 0.0006)$], [$1.1 dot.op 10^(-3)$], [$0$],
      [$12$], [$(1, 0)$], [$1.1 dot.op 10^(-11)$], [$0$],
    ))

    The first step was shortened to keep $s$ and $lambda$ positive, so
    the dual residual only decreased; the second step was a full one,
    and the dual residual became zero (up to rounding). From then on each iteration reduces the gap by the
    factor $sigma = 0.1$, and the multipliers converge to
    $(0, 0, 0, 0.5)$, the ones found in @ex:dm-bcqp.
  ] <ex:ip-small-box>

  == The Cost of an Iteration <sec:ip-cost>

  Why do we study other algorithms at all, if this one works so well?
  Because it is a Newton method, and each Newton iteration is expensive:
  it requires solving a large linear system, which changes at every
  iteration. The upper part of @eq:ip-newton is fixed, but its last row
  contains the diagonal matrices $S$ and $Lambda$ of the current slacks
  and multipliers.

  To see the structure, eliminate $Delta s$. The last row gives
  $Delta s = gamma Lambda^(-1) e - s - Lambda^(-1) S Delta lambda$;
  substituting it into the second row leaves
  $ mat(Q, A^T; A, -Lambda^(-1) S) vec(Delta x, Delta lambda) =
    vec(r_d, r_p + s - gamma Lambda^(-1) e). $ <eq:ip-augmented>
  This is the saddle-point structure of the KKT system of an
  equality-constrained QP, $mat(Q, A^T; A, 0)$ (@eq:as-kkt-system),
  except for a negative diagonal block, and this block changes at every
  iteration. The system has a unique solution. To compute it we can
  eliminate $Delta lambda$ as well, which leaves a system in $Delta x$
  alone with the matrix
  $ Q + A^T Lambda S^(-1) A. $ <eq:ip-reduced>
  This matrix must be formed and factorized at every iteration; it is
  typically completely dense even when $Q$ and $A$ are not, and it
  contains the inverses of the slacks. Near the end, some slacks go to
  zero (the active constraints), while their multipliers stay away from
  zero, so the entries $lambda_i \/ s_i$ explode and the matrix becomes
  badly conditioned. So every iteration costs a lot of computation; but
  once the direction is computed, the method converges extremely fast.

  For the box-constrained problem @eq:as-bcqp, with multipliers
  $lambda^u$ for $x <= u$ and $lambda^l$ for $x >= 0$, the slacks are
  $u - x$ and $x$, and the matrix @eq:ip-reduced is the Hessian plus a
  diagonal term:
  $ Q + diag(lambda_i^u / (u_i - x_i) + lambda_i^l / x_i).
    $ <eq:ip-bcqp-matrix>
  Now it is clear why things get hard at the end: the diagonal term
  depends on the multipliers, as it should in a primal-dual method, but
  is divided by quantities that go to zero when $x_i$ approaches one of
  its bounds. And because the diagonal changes, the factorization must
  be recomputed from scratch at each iteration. Written out in full,
  the formulas of the method look strange, a bit like the BFGS update;
  they make sense only through the theory behind them.

  The diagonal term in @eq:ip-bcqp-matrix is positive, so the matrix is
  positive definite whatever $Q$ is, as long as $Q$ is positive
  semidefinite. Unlike the dual method of @sec:dm-qp, the interior-point
  method does not need $Q$ to be positive definite: it works perfectly
  for linear programs, with $Q = 0$. For a general $A$, the matrix
  @eq:ip-reduced is positive definite if, for instance, $A$ has full
  column rank.#extra

  #important-box[
    Each interior-point iteration solves a Newton system whose matrix,
    $Q + A^T Lambda S^(-1) A$, changes at every iteration, is usually
    dense and becomes ill-conditioned near the solution. So it costs
    $O(n^3)$ operations and $O(n^2)$ memory. In exchange, the number of
    iterations is small and almost independent of the size, and each
    iteration provides a primal and a dual bound.
  ]

  === Numerical experiments

  A primal-dual interior-point method for box-constrained quadratic
  programs was tested on the random instances with $n = 100$ of
  @sec:dm-bcqp. For a box, a strictly feasible primal point and a
  feasible dual point are easy to find, so a feasible variant was
  used. At the start the gap between the bounds was about $10^(-1)$. It
  went down to about $10^(-2)$ in two iterations, then to $10^(-3)$ and
  $10^(-4)$ in two iterations each, and then by one or more orders of
  magnitude per iteration down to $10^(-11)$: $15$ iterations in all.
  With a very ill-conditioned $Q$ the method needed $28$ iterations;
  on other instances it needed between $19$ and $25$. The number of
  iterations is not always the same, but it is typically a few tens, and
  the method gains about one order of magnitude of accuracy every two or
  three iterations, however far from the optimum it starts. With a
  positive semidefinite $Q$ nothing changes, as explained above.

  == A Final Comparison <sec:ip-comparison>

  To conclude, all the methods for box-constrained quadratic programs
  in this book were run on one larger instance, with $n = 10000$
  variables and a dense $Q$ of size $10000 times 10000$. The
  implementations were simple ones, written to show how the methods
  work; all of them could be made faster.

  The active-set method (@alg:as-bcqp), even with the $O(n^2)$ update
  of the factorization instead of a new $O(n^3)$ one at each iteration
  (@sec:as-practice), is hopeless here: it changes one constraint per
  iteration, and if about half of the initial guess of the active set is
  wrong, it needs about $5000$ iterations. Without the update, each
  iteration would refactorize a $10000 times 10000$ matrix. The
  projected gradient method (@alg:pg-bcqp) has very cheap iterations,
  but, being a first-order method, it was still far from the required
  accuracy ($norm(d) <= 10^(-6)$) after $1000$ iterations. The
  Frank--Wolfe method (@alg:pg-frank-wolfe) did surprisingly better,
  with a gap of $3.5 dot.op 10^(-5)$ after $1000$ iterations, and its
  stabilized version (@sec:pg-frank-wolfe) better still, close to
  $10^(-5)$ and approaching $10^(-6)$: the best of the first-order
  methods. The dual method (@alg:dm-bcqp) spent some time on the
  initial Cholesky factorization, and then performed fast $O(n^2)$
  iterations: in $33$ iterations, about $17$ seconds, the gap was below
  $10^(-6)$, and $10^(-10)$ would have been within easy reach. The
  interior-point method had slow $O(n^3)$ iterations, but its gap went
  down even faster: $10^(-7)$ after $11$ iterations, and four more
  iterations gained four more orders of magnitude, about $34$ seconds in
  all.

  #figure(table(columns: 4, align: (left, left, left, left),
    table.header([Method], [Cost per iteration], [Iterations],
      [Outcome]),
    [Active set], [$O(n^2)$ with updates], [about $n \/ 2$ needed],
      [hopeless],
    [Projected gradient], [$O(n^2)$], [$1000$ (stopped)],
      [far from $10^(-6)$],
    [Frank--Wolfe], [$O(n^2)$], [$1000$ (stopped)],
      [gap $3.5 dot.op 10^(-5)$],
    [Frank--Wolfe, stabilized], [$O(n^2)$], [$1000$ (stopped)],
      [gap about $10^(-5)$],
    [Dual projected gradient], [$O(n^2)$ (after one $O(n^3)$)], [$33$],
      [gap $< 10^(-6)$, 17 s],
    [Interior point], [$O(n^3)$], [$15$], [gap $10^(-11)$, 34 s],
  ), caption: [All the methods for box-constrained QP on one instance
    with $n = 10000$. The two winners use second-order information in
    different ways: the dual method factorizes $Q$ once, the
    interior-point method refactorizes a modified Hessian at every
    iteration.]) <tab:ip-comparison>

  On this instance the dual method was the champion: about three times
  as many iterations as the interior-point method, but each costing
  $O(n^2)$ instead of $O(n^3)$. Still, look at the convergence of the
  interior-point method: it is not quadratic like Newton's method, but
  it is linear with a very good rate. And even the Frank--Wolfe method,
  in about $30$ seconds, arrived not far from where the interior-point
  method arrived in $34$.

  #important-box[
    There are many ways to solve a constrained optimization problem:
    primal methods (active set, projected gradient, Frank--Wolfe), dual
    methods, and primal-dual interior-point methods. Which one is best
    depends on the structure of the problem, on its size, on how many
    constraints are active at the optimum and on the accuracy required,
    and it is often hard to say in advance. Knowing the ideas behind
    each of them is what allows us to choose, and to tailor an
    algorithm to the problem at hand.
  ]
]
