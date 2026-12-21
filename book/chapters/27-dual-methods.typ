#import "../lib.typ": *

#let chapter-abstract = [
  All the constrained methods seen so far are primal: they keep a
  feasible point and improve it, and the multipliers that prove
  optimality appear only at the end. Dual methods do the opposite. They
  keep nonnegative multipliers, which is trivial, minimize the
  Lagrangian, which is an unconstrained problem, and move the
  multipliers so as to maximize the dual function. For a strictly convex
  quadratic program the dual function is differentiable, its gradient is
  the vector of constraint values, and the projected gradient method
  solves the dual with almost no effort per iteration. The primal points
  converge to the solution from outside the feasible set; projecting
  them back (the Lagrangian heuristic) gives upper bounds that, with the
  dual lower bounds, certify the accuracy. The chapter ends with partial
  relaxations, which remove only the constraints that link otherwise
  independent subproblems.
]

#chapter(title: "Dual Methods", abstract: chapter-abstract, toc: true)[
  == From Primal to Dual Methods <sec:dm-primal-dual>

  The active-set method (@sec:as-active-set), the projected gradient
  methods and the Frank--Wolfe method (@sec:pg-cone,
  @sec:pg-frank-wolfe) differ a lot in their subproblems. The
  active-set method uses a second-order model and must guess the right
  active set; its iterations can be expensive. The projected gradient
  methods solve a simple quadratic problem over the feasible set or
  over the tangent cone. The Frank--Wolfe method solves a linear program.
  But all of them share one feature: they are _primal_ methods. They
  start from a feasible point, keep it feasible, and patiently move it
  towards better and better feasible points. When they stop at an
  optimal point, they also have multipliers that satisfy the KKT
  conditions (@def:co-kkt), and for a convex problem these multipliers
  prove that the point is optimal. In the active-set method and in the
  projected gradient method the multipliers are available almost
  directly; in the Frank--Wolfe method they are less visible, but they
  exist.

  So in a primal method the invariant is _primal feasibility_, and
  _dual feasibility_ (multipliers $lambda >= 0$ satisfying the gradient
  condition) is reached only at the end. The first step is often not
  easy: finding a feasible point of a general polyhedron requires a
  phase 0 (@sec:pg-phase-zero), and if the polyhedron turns out to be
  empty this step is the whole work.

  _Dual methods_ reverse the roles. They keep dual feasibility as the
  invariant and reach primal feasibility only at the end. The tool is
  the Lagrangian relaxation of @sec:du-dual: we fix the multipliers,
  minimize the Lagrangian over $x$, and change the multipliers so as to
  maximize the dual function. Here the first step is trivial: any
  vector $lambda >= 0$ is a feasible point of the dual problem. The hard
  part comes later, when we must minimize the Lagrangian for each
  choice of the multipliers.

  #important-box[
    Primal methods keep $x$ feasible and obtain the multipliers only at
    the end. Dual methods keep the multipliers feasible ($lambda >= 0$)
    and obtain a feasible $x$ only at the end. Both stop when they have a
    feasible primal point and feasible multipliers that satisfy the KKT
    conditions together.
  ]

  == The Dual of a Strictly Convex Quadratic Program <sec:dm-qp>

  We work with the convex quadratic program @eq:du-qp,
  $ min {f(x) = 1/2 x^T Q x + q^T x : A x <= b}, $ <nonum-eq>
  with $A in RR^(m times n)$, rows $a_i^T$, and we make a strong
  assumption, kept in the whole chapter: $Q$ is symmetric _positive
  definite_. For multipliers $lambda in RR^m$, $lambda >= 0$, the
  Lagrangian is
  $ L(x; lambda) = 1/2 x^T Q x + (q + A^T lambda)^T x - b^T lambda. $
  <nonum-eq>
  The last term does not depend on $x$, so it plays no role in the
  minimization over $x$. What remains is a family of unconstrained
  quadratic problems, one for each $lambda$, whose linear term
  $q + A^T lambda$ depends on the multipliers. Once $lambda$ is fixed,
  minimizing a strictly convex quadratic function means solving a linear
  system: the minimizer $x(lambda)$ is the solution of
  $ Q x = -(q + A^T lambda). $ <eq:dm-lagrangian-system>

  The positive definiteness of $Q$ gives two important properties.
  First, the Lagrangian relaxation always has a solution. If $Q$ were
  only positive semidefinite, the Lagrangian could be unbounded below for
  some $lambda$, and the condition that this does not happen would
  become a constraint of the dual problem, as in the linear case
  (@sec:du-lp). This can be handled, but we do not do it here. Second,
  the solution $x(lambda)$ is unique. If there were several minimizers,
  each would give a different supergradient (@prop:du-supergradient),
  and the dual function would not be differentiable; we would be back to
  the difficulties of @sec:nd-subgradients. With a unique minimizer the
  dual function is differentiable, and its gradient comes for free.

  #proposition(title: "Gradient of the dual function of a QP")[
    Let $Q$ be symmetric positive definite. The dual function
    $psi(lambda) = min_x L(x; lambda)$ of @eq:du-qp is differentiable on
    $RR^m$, and its gradient is the vector of constraint values at the
    minimizer of the Lagrangian:
    $ nabla psi(lambda) = A x(lambda) - b, quad
      x(lambda) = -Q^(-1) (q + A^T lambda). $ <eq:dm-dual-gradient>
  ] <prop:dm-dual-gradient>

  #proof[
    By @eq:du-qp-dual,
    $psi(lambda) = -1/2 (q + A^T lambda)^T Q^(-1) (q + A^T lambda) -
    b^T lambda$, a quadratic function of $lambda$, hence differentiable.
    Differentiating the first term with the chain rule (the matrix
    $Q^(-1)$ is symmetric) gives
    $-A Q^(-1) (q + A^T lambda) = A x(lambda)$, and the second term gives
    $-b$.
  ]

  In words: to compute the gradient of the dual function, we solve the
  Lagrangian relaxation and put its solution into the constraints. A
  component $(nabla psi(lambda))_i > 0$ says that the $i$-th constraint
  is violated by $x(lambda)$, so its price $lambda_i$ should increase; a
  negative component says that the constraint is satisfied with room to
  spare, so its price can decrease.

  When all the constraints are relaxed, as here, the dual function is
  even a concave quadratic function, with Hessian $-A Q^(-1) A^T$. This
  Hessian is only negative semidefinite (when $m > n$ it is always
  singular), so $psi$ is in general not strictly concave. In the more
  general relaxations of @sec:dm-partial, where some constraints stay in
  the subproblem, the dual function is only piecewise quadratic: it is
  continuously differentiable, but not twice. So we do not count on
  Newton's method for the dual, and use first-order methods.

  Suppose now that we build a sequence of multipliers $lambda_k$ that
  converges to an optimal solution $lambda^*$ of the dual problem. We get
  the primal solution for free.

  #proposition(title: "Primal convergence of dual methods")[
    Let $Q$ be symmetric positive definite, let the quadratic program
    @eq:du-qp have a feasible point, and let $lambda_k -> lambda^*$, an
    optimal solution of the dual problem. Then $x(lambda_k) -> x^*$, the
    optimal solution of @eq:du-qp.
  ] <prop:dm-primal-convergence>

  #proof(extra: true)[
    The constraints are linear, so by @thm:du-strong the primal and dual
    optimal values coincide. By @prop:du-recovery the optimal solution
    $x^*$ minimizes $L(dot.op; lambda^*)$, whose minimizer is unique, so
    $x^* = x(lambda^*)$. The map $lambda |-> x(lambda) = -Q^(-1)(q +
    A^T lambda)$ is affine, hence continuous, so
    $x(lambda_k) -> x(lambda^*) = x^*$.
  ]

  There is a catch: the points $x(lambda_k)$ converge to $x^*$, but they
  are in general _not feasible_. The two families of methods approach
  the solution from opposite sides. The iterates of a primal method are
  feasible all the time and become optimal only at the end. The points
  $x(lambda_k)$ of a dual method are, in a sense, optimal all the time,
  because each of them solves a relaxation of the problem, and they
  become feasible only at the end. If we need a feasible point before
  the end, we must do something more; @sec:dm-projected-gradient shows a
  cheap way.

  == Projected Gradient on the Dual <sec:dm-projected-gradient>

  The dual problem is
  $ max {psi(lambda) : lambda >= 0}. $ <eq:dm-dual-problem>
  Its objective is differentiable, with the gradient
  @eq:dm-dual-gradient. It has constraints, but they are the simplest
  possible: sign constraints, that is, a box with only one side. This
  is exactly the situation of @sec:pg-box, and the natural method is the
  projected gradient. The only differences are that we maximize, so we
  move along the gradient and not along the anti-gradient, and that the
  box has no upper bounds.

  Look at the nonnegative orthant of two multipliers $(lambda_1,
  lambda_2)$ in @fig:dm-orthant. At a point with $lambda > 0$ every
  direction is feasible, so we simply move along $nabla psi(lambda)$.
  At a point with $lambda_1 = 0$, the first component of the gradient
  can ask to increase $lambda_1$, which is allowed, or to decrease it,
  which is not. In the second case we set that component to zero and
  keep the others. So the projected gradient is obtained from the
  gradient by removing the negative components that correspond to zero
  multipliers:
  $ d_i = cases(0 & "if" lambda_i = 0 "and" (nabla psi(lambda))_i < 0,
    (nabla psi(lambda))_i & "otherwise".) $ <eq:dm-orthant-projection>
  This is the rule of @prop:pg-box-projection, written for a
  maximization problem with lower bounds only. The projection costs
  $O(m)$ operations.

  #figure(diagram(length: 1.2cm, {
    import cetz.draw: *
    rect((0, 0), (3.6, 3.2), stroke: none,
      fill: fig-fill(fig-colors.muted))
    fig-axes((-1.6, -0.4), (3.8, 3.4), labels: ($lambda_1$, $lambda_2$))
    fig-vector((0, 2.4), (-1.2, 1.4), label: $nabla psi(lambda)$,
      label-anchor: "north-east")
    fig-vector((0, 2.4), (0, 1.4), color: fig-colors.secondary)
    content((0, 1.4), text(fill: fig-colors.secondary, $d$),
      anchor: "west", padding: 0.12)
    fig-point((0, 2.4), label: $lambda$, label-anchor: "west")
    fig-vector((2.2, 1.2), (3.1, 2.0), label: $nabla psi(lambda')$,
      label-anchor: "west")
    fig-point((2.2, 1.2), label: $lambda'$, label-anchor: "north")
  }), caption: [Projected gradient for the dual problem in the
    nonnegative orthant (shaded). At the interior point $lambda'$ the
    method moves along the gradient. At $lambda$, with $lambda_1 = 0$,
    the gradient asks to decrease $lambda_1$, which is forbidden: that
    component is removed, and the direction $d$ only decreases
    $lambda_2$.]) <fig:dm-orthant>

  Along the direction $d$ we need a step size. We can use the
  Armijo--Wolfe line search of @alg:ls-armijo-wolfe "upside down":
  maximizing $psi$ is minimizing $-psi$, so the same code works with
  the signs changed. As in @sec:pg-cone, the step is also bounded by the
  maximal feasible step: if $d_i < 0$ for some $i$, the step cannot
  exceed $lambda_i \/ (-d_i)$, otherwise $lambda_i$ becomes negative.
  A fixed step size is also possible. For the quadratic dual function
  @eq:du-qp-dual the restriction of $psi$ to the line is a concave
  parabola, so the exact maximizing step
  $alpha^* = (nabla psi(lambda)^T d) \/ (d^T A Q^(-1) A^T d)$ is also
  available; computing it needs one more solve with $Q$.#extra How fast
  the method converges depends, as always for gradient methods, on the
  conditioning of the problem, here the conditioning of the dual
  function.

  === The Lagrangian heuristic

  The dual method gives at every iteration a lower bound
  $psi(lambda_k) <= f^*$ on the optimal value (@thm:du-weak), but no
  upper bound: the points $x(lambda_k)$ are not feasible, so their
  objective values say nothing. In a primal method it is the opposite.
  To stop with a guarantee we need both bounds.

  If the feasible set $X$ is easy to project on, for instance a box
  (@prop:pg-box-projection), there is a cheap way to obtain upper bounds.
  Every iteration, or every ten iterations, we project the point
  $x(lambda_k)$ on $X$. The projected point $P_X (x(lambda_k))$ is
  feasible, so its value is an upper bound, and we get
  $ psi(lambda_k) <= f^* <= f(P_X (x(lambda_k))). $ <eq:dm-bounds>
  Since $x(lambda_k) -> x^*$ (@prop:dm-primal-convergence) and the
  projection is continuous, the projected points also converge to
  $x^* = P_X (x^*)$, so the upper bounds converge to $f^*$ as well.#extra
  This idea is called the _Lagrangian heuristic_: a heuristic, because a
  single projected point need not be optimal, but it is feasible, and it
  often is very good.

  We keep the best upper bound found so far, together with the
  corresponding point, and the best lower bound. They give a second
  stopping criterion, besides a small norm of the projected gradient:
  stop when the gap between the two bounds is small. This criterion is
  in fact better, because we stop with a feasible point and with a
  guaranteed bound on its distance from the optimal value. The price is
  one projection per use, which is negligible for a box.

  == Box-Constrained Quadratic Programs <sec:dm-bcqp>

  Let us apply the dual method to the box-constrained quadratic program
  @eq:as-bcqp, $min {f(x) : 0 <= x <= u}$ with $Q$ positive definite. As
  in @sec:as-bcqp, write the upper bounds $x - u <= 0$ with multipliers
  $lambda^u in RR^n$ and the lower bounds $-x <= 0$ with multipliers
  $lambda^l in RR^n$: there are $2 n$ multipliers, two per variable. The
  Lagrangian is
  $ L(x; lambda^u, lambda^l) = 1/2 x^T Q x + q^T x +
    (lambda^u)^T (x - u) - (lambda^l)^T x, $ <nonum-eq>
  its minimizer solves
  $ Q x = -q - lambda^u + lambda^l, $ <eq:dm-bcqp-lagrangian>
  and by @eq:dm-dual-gradient the gradient of the dual function has
  the two blocks $x(lambda) - u$ (for $lambda^u$) and $-x(lambda)$ (for
  $lambda^l$). The natural starting point is $lambda = 0$, which is dual
  feasible.

  Each iteration solves a linear system with $Q$, and this looks
  expensive. But the matrix of @eq:dm-bcqp-lagrangian never changes:
  only the right-hand side does. So we compute the Cholesky
  factorization $Q = L L^T$ (@thm:cholesky) once, at the beginning, for
  $1/3 n^3$ flops, and keep it for the whole run. Then each system costs
  two triangular solves, about $2 n^2$ flops, which is as cheap as an
  iteration with a dense matrix can be: the same order as one product
  with $Q$.

  The Lagrangian heuristic is trivial for a box: the projection of
  $x(lambda)$ sets to $0$ every negative entry and to $u_i$ every entry
  larger than $u_i$.

  #algorithm(title: "Dual projected gradient for box-constrained QP")[
    Input: $Q$ symmetric positive definite, $q$, $u > 0$, tolerance $epsilon$. Compute the Cholesky factorization of $Q$. Set $lambda^u = lambda^l = 0$, $f^"best" = +infinity$.
    + For $k = 0, 1, 2, dots$: solve @eq:dm-bcqp-lagrangian with the factorization, giving $x(lambda_k)$; compute $psi(lambda_k) = L(x(lambda_k); lambda_k)$ and $nabla psi(lambda_k) = (x(lambda_k) - u, -x(lambda_k))$.
    + Lagrangian heuristic: set $tilde(x)_k = P_X (x(lambda_k))$ by clipping each entry to $[0, u_i]$; if $f(tilde(x)_k) < f^"best"$, store $f^"best" = f(tilde(x)_k)$ and $x^"best" = tilde(x)_k$.
    + Compute $d_k$ by @eq:dm-orthant-projection. If $norm(d_k)_2 <= epsilon$ or $f^"best" - psi(lambda_k) <= epsilon thin abs(f^"best")$, stop and return $x^"best"$.
    + Compute the maximal feasible step $overline(alpha)_k$, choose $alpha_k in (0, overline(alpha)_k]$ by a line search that maximizes $psi$, and set $lambda_(k+1) = lambda_k + alpha_k d_k$.
  ] <alg:dm-bcqp>

  The multipliers live in a space of dimension $2 n$, but this space is
  larger than it looks. A variable cannot be at both bounds at once,
  because $u_i > 0$, so by complementary slackness at least one of
  $lambda_i^u$ and $lambda_i^l$ is zero at the optimum: at least half of
  the $2 n$ optimal multipliers are zero, and the multipliers of the
  constraints that are inactive at the optimum are zero as well.

  #example(title: "The dual method on a small box", extra: true)[
    Take again the problem of @ex:pg-box:
    $ Q = mat(2, 1; 1, 1), quad q = vec(-2, -0.5), quad
      0 <= x <= u = vec(2, 1), $ <nonum-eq>
    whose solution is $x^* = (1, 0)$ with $f^* = -1$. Here
    $Q^(-1) = mat(1, -1; -1, 2)$. We order the multipliers as
    $lambda = (lambda_1^u, lambda_2^u, lambda_1^l, lambda_2^l)$.

    At $lambda_0 = 0$ the Lagrangian relaxation is the unconstrained
    problem, with solution $x(lambda_0) = -Q^(-1) q = (1.5, -1)$ and
    $psi(lambda_0) = f(1.5, -1) = -1.25$: a lower bound. This point
    violates $x_2 >= 0$. The heuristic clips it to $(1.5, 0)$, with
    value $f = -0.75$: an upper bound. So we already know that
    $-1.25 <= f^* <= -0.75$.

    The gradient of $psi$ is
    $(x - u, -x) = (-0.5, -2, -1.5, 1)$. All multipliers are zero, so
    the negative components are removed, and $d_0 = (0, 0, 0, 1)$: only
    the price of the violated constraint $x_2 >= 0$ increases. Along this
    direction $psi$ is a parabola; the exact step is
    $alpha^* = (nabla psi^T d_0) \/ (d_0^T A Q^(-1) A^T d_0) = 1 \/
    (Q^(-1))_(2 2) = 0.5$, and no multiplier decreases, so there is no
    maximal step. Hence $lambda_1 = (0, 0, 0, 0.5)$.

    Now @eq:dm-bcqp-lagrangian reads $Q x = (2, 0.5) + (0, 0.5) =
    (2, 1)$, so $x(lambda_1) = (1, 0)$, which is feasible, and
    $psi(lambda_1) = f(1, 0) = -1$. The lower and upper bounds coincide:
    the gap is zero, and $x^* = (1, 0)$ is optimal, with the multiplier
    $lambda_2^l = 0.5$ found in @ex:pg-box. In this tiny example one
    dual step was enough.
  ] <ex:dm-bcqp>

  === Numerical experiments

  We tested @alg:dm-bcqp with the Armijo--Wolfe line search on randomly
  generated box-constrained problems with $n = 100$, built as in
  @sec:as-practice, so that we can choose the conditioning of $Q$ and
  the fraction of constraints active at the optimum.

  With about $40%$ of the constraints active and an ill-conditioned
  $Q$, the method stopped after $45$ iterations, with a relative gap
  between the upper and the lower bound slightly below $10^(-6)$, in
  a few hundredths of a second. The line search never had any work to
  do: the first trial step always satisfied both the Armijo and the
  Wolfe conditions. With a better conditioned $Q$, $18$ iterations were
  enough. On the same instance, the primal projected gradient method of
  @alg:pg-bcqp also found a good solution, but needed about one order of
  magnitude more iterations; since the iterations cost about the same,
  it also needed about ten times more time.

  The fraction of active constraints matters. With $90%$ of the
  constraints active at the optimum, so that about $90%$ of the
  relevant multipliers are nonzero, the dual method needed more
  iterations; with fewer active constraints it needed fewer. In the
  extreme case with no active constraints, the method stopped
  immediately: the unconstrained minimizer $x(0)$ is already feasible,
  so it is optimal. With a very badly conditioned $Q$ the dual function
  becomes badly conditioned as well, and the dual method also slows
  down, although it still provides both bounds at all times. Finally,
  switching off the Lagrangian heuristic, the method still terminated
  with a good solution, but only when the projected gradient became
  small, which took many more iterations: the gap criterion pays off.

  The conditioning of the dual has a simple explanation. The gradient
  @eq:dm-dual-gradient is Lipschitz continuous with constant
  $lambda_max (A Q^(-1) A^T)$, and for a box, where $A$ stacks $I$ and
  $-I$, this equals $2 \/ lambda_min (Q)$. So the dual depends on
  $Q^(-1)$, and the eigenvalues of $Q$ that are hard for the primal
  method are not the same that are hard for the dual one.#extra

  == Primal or Dual? <sec:dm-primal-or-dual>

  The experiment shows that the dual problem can be much easier to
  solve than the primal one. Sometimes the opposite happens. Which one
  is easier is not obvious at all, even for experts. Linear programs
  have long been solved with both a primal and a dual version of the
  simplex method (@sec:du-lp), partly for this reason. The best
  commercial solvers, given several idle processor cores, simply run
  the primal and the dual algorithm in parallel on the same problem,
  and return the result of whichever finishes first: even with all
  their experience, their developers cannot tell in advance which one
  will be faster.

  Some educated guesses are possible. The experiments suggest that
  dual methods like problems where few constraints are active at the
  optimum, because then few multipliers are nonzero, and the starting
  point $lambda = 0$ is already close to the solution. So if we know
  that very few constraints will be active, a dual approach is a good
  choice. The difficulty is that usually we do not know this in
  advance.

  #important-box[
    Neither primal nor dual methods are better in general. A dual
    method is attractive when the Lagrangian relaxation is easy to
    solve, when its matrix can be factorized once, and when few
    constraints are expected to be active at the optimum. Its natural
    by-product is a lower bound at every iteration; with the Lagrangian
    heuristic it also gives feasible points and upper bounds.
  ]

  == Relaxing Only Some Constraints <sec:dm-partial>

  So far we have moved all the constraints into the objective. This is
  not necessary, and often it is not the best choice. In many problems
  some constraints are much nastier than the others, and we think: if
  this constraint were not there, my life would be much easier. The
  Lagrangian relaxation lets us remove exactly those constraints and
  keep the easy ones.

  A typical case is an _almost separable_ problem: a problem that would
  split into many independent small problems if a few _linking
  constraints_ were not there. Consider the convex quadratic knapsack
  problem
  $ min {sum_(i=1)^n (a_i x_i^2 + b_i x_i) : 0 <= x_i <= 1 "for all" i,
    quad sum_(i=1)^n x_i = 1}, $ <eq:dm-knapsack>
  with all $a_i > 0$. Without the last constraint, each variable would
  not talk to the others: the problem would split into $n$ problems of
  one variable each, the minimization of a convex parabola on the
  interval $[0, 1]$, which is solved in $O(1)$ operations
  (@prop:lq-quadratic-box). The single constraint
  $sum_i x_i = 1$ links all the variables together.

  So we relax only this constraint, with a multiplier $mu in RR$ that is
  free, because the constraint is an equality, and keep the box:
  $ psi(mu) = min_(0 <= x <= 1) {sum_(i=1)^n (a_i x_i^2 + b_i x_i) +
    mu (sum_(i=1)^n x_i - 1)} = -mu + sum_(i=1)^n min_(0 <= x_i <= 1)
    (a_i x_i^2 + (b_i + mu) x_i). $ <eq:dm-knapsack-dual>
  The relaxation is no longer unconstrained, but it is still trivial:
  each inner problem has the solution
  $x_i (mu) = min(max(-(b_i + mu) \/ (2 a_i), 0), 1)$, the unconstrained
  minimizer clipped to $[0, 1]$, and computing $psi(mu)$ costs $O(n)$.
  All the theory of @sec:du-dual still holds when some constraints are
  kept in the relaxation: $psi$ is concave and its value is a lower
  bound on $f^*$.#extra Its derivative, by the same argument as in
  @prop:du-supergradient, is the value of the relaxed constraint,
  $psi'(mu) = sum_i x_i (mu) - 1$, and it is unique because each $x_i
  (mu)$ is unique. So instead of $2 n + 1$ multipliers we have one, and
  the dual problem is the maximization of a concave function of one
  variable. We relax only the linking constraint and not the box,
  because relaxing the box would bring back $2 n$ multipliers and all
  the work that comes with them.

  #example(title: "A small knapsack problem", extra: true)[
    Take $n = 3$, $a = (1, 1, 1)$ and $b = (0, -1, -2)$. Then
    $x_i (mu) = min(max((-b_i - mu) \/ 2, 0), 1)$, that is,
    $ x(mu) = (-mu \/ 2, (1 - mu) \/ 2, (2 - mu) \/ 2) $ <nonum-eq>
    clipped to $[0, 1]$. The derivative $psi'(mu) = sum_i x_i (mu) - 1$
    is a nonincreasing, piecewise linear function of $mu$. At
    $mu = 0.5$ we get $x(0.5) = (0, 0.25, 0.75)$, whose entries add up
    to $1$, so $psi'(0.5) = 0$ and $mu^* = 0.5$ maximizes $psi$. The
    point $x(mu^*)$ is feasible, and its value
    $f = (0.0625 - 0.25) + (0.5625 - 1.5) = -1.125$ equals
    $psi(0.5) = -0.5 + 0 - 0.0625 - 0.5625 = -1.125$. So the lower
    bound equals the value of a feasible point, and
    $x^* = (0, 0.25, 0.75)$ is optimal. Since $psi'$ is monotone, its
    zero can be found by bisection (@alg:ov-bisection).
  ] <ex:dm-knapsack>

  #let knap-dual(m) = {
    let bs = (0, -1, -2)
    let total = -m
    for bi in bs {
      let xi = calc.clamp((-bi - m) / 2, 0, 1)
      total += xi * xi + (bi + m) * xi
    }
    total
  }

  #figure(diagram(plot.plot(..fig-plot-style,
    x-label: $mu$, y-label: $psi(mu)$,
    x-min: -2, x-max: 3, y-min: -4.2, y-max: -0.6, {
    plot.add(domain: (-2, 3), samples: 201, knap-dual,
      style: (stroke: fig-colors.primary + 1pt))
    plot.add(((0.5, -1.125),), mark: "o", mark-size: 0.12,
      style: (stroke: none), mark-style: (fill: fig-colors.secondary,
        stroke: fig-colors.secondary))
    plot.add-hline(-1.125, style: (stroke: (paint: fig-colors.muted,
      dash: "dashed")))
  })), caption: [The dual function @eq:dm-knapsack-dual of
    @ex:dm-knapsack. It is concave and piecewise quadratic: its formula
    changes where some $x_i (mu)$ reaches a bound. Its maximum
    $psi(0.5) = -1.125$ (dot) equals the optimal value $f^*$ (dashed
    line).]) <fig:dm-knapsack>

  The idea is general. In an optimization problem we look for the
  _complicating constraints_, often the linking ones, without which the
  problem would separate into many independent subproblems, and we move
  only those into the objective. Then the Lagrangian relaxation splits
  into independent subproblems, and these can be solved _in parallel_.
  This matters, because most optimization algorithms parallelize badly:
  each iteration depends on the previous one. Dual methods based on
  such a decomposition are one of the few exceptions. They work best
  when the subproblems are not trivial, so that each one deserves the
  time of a processor core, while the dual problem has few variables,
  so that only a few dual iterations, and hence a few rounds of
  subproblems, are needed.

  #important-box[
    A Lagrangian relaxation does not have to remove all the constraints.
    Relax the complicating constraints, usually the ones that link
    otherwise independent parts of the problem, and keep the easy ones.
    The relaxation then splits into small independent problems, which
    can be solved in parallel, and the dual problem has only a few
    multipliers.
  ]
]
