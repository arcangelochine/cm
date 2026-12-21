#import "../lib.typ": *

#let chapter-abstract = [
  The active-set method behaves like Newton's method: few iterations,
  but each one is expensive, and it needs linear constraints. This
  chapter studies the opposite trade-off: first-order methods for
  constrained problems, whose iterations cost little more than a
  gradient. It first shows how to find a feasible starting point by
  solving an auxiliary problem of the same kind. It then presents three
  ways to combine the gradient with the constraints: projecting the
  anti-gradient on the cone of feasible directions, projecting the
  gradient step on the feasible set (Goldstein), and projecting on the
  active constraints treated as equalities (Rosen). Box constraints make
  all projections trivial. Finally, the Frank--Wolfe method replaces
  projections by linear programs: it is slow, but it gives at every
  iteration a bound on the distance from the optimal value, and a trust
  region makes it much faster.
]

#chapter(title: "Projected Gradient and Frank–Wolfe Methods",
  abstract: chapter-abstract, toc: true)[
  == First-Order Methods for Constrained Problems <sec:pg-motivation>

  The active-set method of @sec:as-active-set has much in common with
  Newton's method. When it has found the right set of active
  constraints, a single iteration gives the exact solution. Getting
  there may take many iterations, however, and each iteration is
  expensive, because it solves a linear system with a matrix built from
  the Hessian. Updating a factorization instead of computing it from
  scratch reduces this cost (@sec:as-practice), but an iteration remains
  much more expensive than a gradient step.

  In optimization, as elsewhere, every choice is a trade-off: a method
  that works well on some problems works badly on others. So, next to a
  second-order method, it is useful to have _first-order_ methods for
  constrained problems, which use only the gradient of the objective.
  Their iterations are cheap, and they work better on some problems.
  There is a second reason to look further. The active-set method needs
  linear constraints, and some problems have nonlinear constraints, or
  linear constraints of a form that makes the active-set method
  awkward.

  In this chapter the objective $f$ is any continuously differentiable
  function, not necessarily quadratic: the methods access $f$ only
  through its value and its gradient. The feasible set is a closed
  convex set $X$, most often a polyhedron
  $X = {x in RR^n : A x <= b}$, with rows $a_i^T$ (@def:co-polyhedron).
  All the methods keep their iterates feasible, so they need a feasible
  starting point. We first show how to find one.

  == Finding a Feasible Starting Point <sec:pg-phase-zero>

  The active-set method, and all the methods of this chapter, start
  from a point $x_0 in X$. Where does it come from? If somebody gives
  us a set of linear inequalities, we do not even know whether the
  polyhedron they define is empty (@sec:co-polyhedra). The answer is an
  idea called _bootstrapping_: the algorithm needs a feasible point, so
  we use the algorithm itself to find one. The name comes from the
  fictional Baron Münchhausen, who saved himself from a fall by pulling
  himself up by the straps of his own boots.

  The idea is to give every constraint some slack. For each constraint
  $a_i^T x <= b_i$ we add a new variable $v_i >= 0$, which is allowed
  to enlarge the right-hand side, and we ask that the slack be as small
  as possible:
  $ min { 1/2 norm(v)_2^2 : A x <= b + v, thick v >= 0 },
    quad x in RR^n, thick v in RR^m. $ <eq:pg-phase-zero>
  This problem belongs to the same class as the original one: its
  objective is a convex quadratic function and its constraints are
  linear. It has $m$ more variables, one for each constraint. But,
  unlike the original problem, it always has a feasible point, and an
  obvious one: $x = 0$ together with $v_i = max(0, -b_i)$. Indeed, if
  $b_i >= 0$ we can take $v_i = 0$, because $a_i^T 0 = 0 <= b_i$; if
  $b_i < 0$ we take $v_i = -b_i$, and the constraint becomes
  $0 <= 0$.

  #proposition(title: "Feasibility by optimization")[
    Let $(x^*, v^*)$ be an optimal solution of @eq:pg-phase-zero. If
    $v^* = 0$, then $x^*$ belongs to the polyhedron
    ${x : A x <= b}$. If $v^* != 0$, the polyhedron is empty.
  ] <prop:pg-phase-zero>

  #proof[
    If $v^* = 0$, the constraints of @eq:pg-phase-zero say
    $A x^* <= b$, so $x^*$ is feasible. For the second claim we show the
    contrapositive. If the polyhedron contains a point $overline(x)$,
    then $(overline(x), 0)$ is feasible for @eq:pg-phase-zero and has
    objective value $0$. The objective is nonnegative, so the optimal
    value is $0$, and $1/2 norm(v^*)_2^2 = 0$ gives $v^* = 0$.
  ]

  So the same algorithm is run in two phases. In _phase 0_ it solves
  the auxiliary problem @eq:pg-phase-zero, starting from the obvious
  feasible point. It can stop as soon as it reaches a point with
  $v = 0$, since any feasible point will do. If this never happens, the
  original problem has no feasible point. In _phase 1_ the algorithm
  starts from the point found and minimizes the true objective. (Many
  texts call the two phases "phase I" and "phase II".)#extra This is a
  general principle, often summarized by saying that optimization is as
  hard as feasibility: an algorithm that finds feasible points can be
  used to optimize (for instance by adding the constraint
  $f(x) <= c$ and moving $c$), and an algorithm that optimizes can be
  used to find feasible points, as we have just seen.

  #example(title: "An empty polyhedron", extra: true)[
    The constraints $x <= -1$ and $-x <= -1$ (that is, $x >= 1$) in one
    variable have no common solution. The auxiliary problem is
    $min 1/2 (v_1^2 + v_2^2)$ subject to $x <= -1 + v_1$,
    $-x <= -1 + v_2$, $v >= 0$. For a fixed $x$ the best slacks are
    $v_1 = max(0, x + 1)$ and $v_2 = max(0, 1 - x)$. For
    $x in [-1, 1]$ the objective is
    $1/2 ((x + 1)^2 + (1 - x)^2) = x^2 + 1$, and outside this interval
    it is even larger. So the optimum is $x^* = 0$, $v^* = (1, 1)$, with
    value $1 > 0$: the polyhedron is empty, as expected. The optimal
    slacks also say how much each constraint must be relaxed to make
    the problem feasible.
  ] <ex:pg-phase-zero>

  From now on we assume that a feasible starting point is available.

  == Projecting the Gradient on the Tangent Cone <sec:pg-cone>

  We are at a feasible point $x$ and we compute the gradient
  $nabla f(x)$. If $x$ is in the interior of $X$, nothing is new: the
  anti-gradient $-nabla f(x)$ is a feasible descent direction, and we
  can do a line search along it, as in @sec:ls-general. The only
  difference is that the line search must not leave $X$. Along a
  direction $d$ from a feasible point there is a _maximal feasible
  step_ $overline(alpha)$, the largest $alpha$ such that $x + alpha d$
  is still feasible. For a polyhedron it is given by the ratio test
  @eq:as-ratio. So we do the line search on the interval
  $[0, overline(alpha)]$ instead of $[0, +infinity)$.

  After some steps we may reach the boundary of $X$, and there the
  anti-gradient may point outside the feasible set. We cannot move
  along it. But we do not need the anti-gradient itself: any direction
  $d$ with $nabla f(x)^T d < 0$ is a descent direction
  (@def:nm-descent-direction). So a natural choice is the feasible
  direction that is _closest_ to the anti-gradient.

  === Feasible descent directions

  For a polyhedron, the feasible directions at $x$ are those of the
  first-order feasible direction cone (@eq:as-polyhedron-cone):
  $ D(x) = {d in RR^n : A_(cal(A)) d <= 0}, $ <nonum-eq>
  where $A_(cal(A))$ contains the rows $a_i^T$ of the constraints that
  are active at $x$, that is, those with $a_i^T x = b_i$. Each active
  constraint allows the directions that form an angle of at least
  $90$ degrees with its row $a_i$, a half-space of directions; $D(x)$ is
  the intersection of these half-spaces. At a corner where two
  constraints are active, a direction must satisfy both:
  @fig:pg-cone shows a direction that one constraint would accept and
  the other would not.

  The closest feasible direction to the anti-gradient is the solution
  of the _projection problem_
  $ d = argmin { norm(d + nabla f(x))_2^2 : A_(cal(A)) d <= 0 }, $
  <eq:pg-projection-cone>
  that is, the Euclidean projection of $-nabla f(x)$ on the cone
  $D(x)$. If $x$ is in the interior of $X$, no constraint is active,
  $D(x) = RR^n$, and the solution is $d = -nabla f(x)$: in the interior
  the method is the gradient method. Note that we cannot know in
  advance whether the constraints will matter. The solution may lie in
  the interior of $X$, and then the constraints do not "bite" and the
  method behaves like the unconstrained gradient method; but in
  general the iterates will hit the boundary.

  #figure(diagram(length: 1.3cm, {
    import cetz.draw: *
    line((0, 0), (2.2, -2.2), (-2.6, -2.2), (-2.6, 0), close: true,
      stroke: none, fill: fig-fill(fig-colors.muted))
    line((-2.6, 0), (0, 0), (2.2, -2.2),
      stroke: fig-colors.muted + 0.8pt)
    fig-vector((-1.6, 0), (-1.6, 0.8), label: $a_1$,
      color: fig-colors.tertiary, label-anchor: "west")
    fig-vector((1.1, -1.1), (1.67, -0.53), label: $a_2$,
      color: fig-colors.tertiary, label-anchor: "west")
    line((1.8, 0.6), (0.6, -0.6), stroke: (paint: fig-colors.muted,
      dash: "dotted"))
    fig-vector((0, 0), (1.8, 0.6), label: $-nabla f(x)$,
      label-anchor: "south")
    fig-vector((0, 0), (0.6, -0.6), label: $d$,
      color: fig-colors.secondary, label-anchor: "north-east")
    fig-point((0, 0), label: $x$, color: black, label-anchor: "south")
  }), caption: [Projection of the anti-gradient on the cone of feasible
    directions at a corner $x$ of a polyhedron (shaded), where the
    constraints with rows $a_1$ and $a_2$ are active. The anti-gradient
    agrees with neither constraint. Its projection $d$ lies on the edge
    of the polyhedron: it is the feasible direction closest to
    $-nabla f(x)$, and the dotted segment between them is parallel to
    $a_2$.]) <fig:pg-cone>

  === Stopping and optimality

  What if the projection is $d = 0$? Then there is no direction to
  move along, and the method is stuck. This is good news: it means
  that $x$ is optimal. The next proposition makes the geometric
  picture precise.

  #proposition(title: "The projected anti-gradient")[
    Let $x$ be a feasible point of the polyhedron $X$, and let $d$ be the
    solution of @eq:pg-projection-cone. Then:
    + if $d != 0$, then $nabla f(x)^T d = -norm(d)_2^2 < 0$, so $d$ is a
      feasible descent direction;
    + $d = 0$ if and only if $x$ satisfies the KKT conditions
      (@def:co-kkt) of $min {f(x) : A x <= b}$.
  ] <prop:pg-cone-direction>

  #proof(extra: true)[
    The idea is to write the KKT conditions of the projection problem
    itself. It is a convex quadratic problem with linear constraints, so
    these conditions are necessary and sufficient for its solution
    (@prop:co-linear-cq, @thm:co-kkt-sufficient). The gradient of
    $1/2 norm(d + nabla f(x))_2^2$ is $d + nabla f(x)$, so there are
    multipliers $lambda_i >= 0$, $i in cal(A)$, with
    $ d + nabla f(x) + sum_(i in cal(A)) lambda_i a_i = 0, quad
      lambda_i a_i^T d = 0 "for" i in cal(A). $ <nonum-eq>
    For the first claim, we multiply the first equation by $d^T$; the
    complementarity conditions remove the sum, and we get
    $norm(d)_2^2 + nabla f(x)^T d = 0$.

    For the second claim, suppose $d = 0$. The first equation becomes
    $nabla f(x) + sum_(i in cal(A)) lambda_i a_i = 0$ with
    $lambda_i >= 0$. Setting $lambda_i = 0$ for the inactive
    constraints, this is the gradient condition of the KKT conditions,
    and complementary slackness holds because only active constraints
    have nonzero multipliers. Conversely, suppose that $x$ satisfies
    the KKT conditions: $-nabla f(x) = sum_(i in cal(A)) lambda_i a_i$
    with $lambda >= 0$. For every $d in D(x)$ we have
    $nabla f(x)^T d = -sum_(i in cal(A)) lambda_i a_i^T d >= 0$, because
    each $a_i^T d <= 0$. So
    $norm(d + nabla f(x))_2^2 = norm(d)_2^2 + 2 nabla f(x)^T d +
    norm(nabla f(x))_2^2 >= norm(nabla f(x))_2^2$, with equality only
    for $d = 0$. So $d = 0$ is the unique solution.
  ]

  In other words, the projection is zero exactly when the anti-gradient
  is a nonnegative combination of the rows of the active constraints:
  it points "out of" the polyhedron, in the cone generated by the
  $a_i$, so every feasible direction goes uphill. This is the KKT
  condition. In floating-point arithmetic we never get exactly zero,
  so the method stops when $norm(d)_2 <= epsilon$.

  #algorithm(title: "Projected gradient on the tangent cone")[
    Input: $f$, $nabla f$, $A$, $b$, feasible $x_0$, tolerance $epsilon$.
    + For $k = 0, 1, 2, dots$: compute $nabla f(x_k)$ and the active set $cal(A)(x_k)$.
    + Compute $d_k$ by solving the projection problem @eq:pg-projection-cone at $x_k$.
    + If $norm(d_k)_2 <= epsilon$, stop: $x_k$ is (approximately) a KKT point.
    + Compute the maximal feasible step $overline(alpha)_k$ by the ratio test @eq:as-ratio.
    + Choose $alpha_k in (0, overline(alpha)_k]$ by a line search on $f(x_k + alpha d_k)$, and set $x_(k+1) = x_k + alpha_k d_k$.
  ] <alg:pg-cone>

  #important-box[
    The projected anti-gradient is the feasible direction closest to
    the anti-gradient. When it is not zero, it is a descent direction;
    when it is zero, the current point satisfies the KKT conditions. So
    its norm plays the role that the norm of the gradient plays in
    unconstrained optimization: it is the stopping test.
  ]

  === Convergence and cost

  Every direction of the method is feasible and a descent direction,
  and a line search is done along it, so the method is a descent method
  of the kind studied in @sec:nm-directions. The standard argument based
  on Zoutendijk's theorem (@thm:nm-zoutendijk) suggests that it
  converges.

  #remark(title: "A caveat on convergence", extra: true)[
    The argument above is only a sketch. Zoutendijk's theorem assumes
    that the step is chosen by an Armijo--Wolfe line search, while here
    the step may be cut by the maximal feasible step
    $overline(alpha)_k$, which can be very small when the iterate is
    close to a constraint that is not active. Moreover, the direction
    changes abruptly when a constraint becomes active. There are
    artificial examples where methods of this type take shorter and
    shorter steps and converge to a point that is not stationary
    ("zigzagging"). Robust implementations avoid this by treating as
    active also the constraints that are almost active, with
    $a_i^T x_k >= b_i - delta$ for a small $delta > 0$. In the case of
    box constraints with a quadratic objective, studied next, these
    difficulties do not arise in practice.
  ]

  The weak point of the method is the cost of an iteration. Computing
  $d_k$ means solving another optimization problem,
  @eq:pg-projection-cone, at every iteration. Fortunately, it is a
  rather simple one: a convex quadratic problem whose Hessian is the
  identity matrix, on a polyhedral cone, with zero right-hand side.
  The active-set method of @sec:as-active-set can solve it, and could
  even be streamlined for it, because systems with the identity matrix
  (or with pieces of it) are easy. This is the reason why active-set
  methods come first: the projected gradient method needs, in general,
  a way to solve simple quadratic programs.

  The projected gradient method becomes really attractive when the
  constraints have a special form that makes the projection easy. The
  most important case is a box.

  == Box Constraints <sec:pg-box>

  === Projection on a box

  Consider the box $l <= x <= u$, with $l < u$. Both the constraints
  and the objective of the projection problem are _separable_: each
  constraint involves only one variable, and
  $norm(d + nabla f(x))_2^2 = sum_i (d_i + (nabla f(x))_i)^2$. So the
  projection problem splits into $n$ independent problems in one
  variable, one for each component, each of them trivial.

  #proposition(title: "Projection on the cone of a box")[
    Let $l <= x <= u$ and $g = nabla f(x)$. The solution of
    @eq:pg-projection-cone is, component by component,
    $ d_i = cases(
      0 & "if" x_i = u_i "and" g_i < 0,
      0 & "if" x_i = l_i "and" g_i > 0,
      -g_i & "otherwise".
    ) $ <eq:pg-box-projection>
  ] <prop:pg-box-projection>

  #proof[
    For a variable strictly between its bounds there is no constraint
    on $d_i$, and the best choice is $d_i = -g_i$. For a variable at its
    upper bound, the only constraint is $d_i <= 0$: if $-g_i <= 0$ the
    unconstrained choice $d_i = -g_i$ satisfies it; if $-g_i > 0$ the
    closest admissible value to $-g_i$ is $d_i = 0$. The case of the
    lower bound, with the constraint $d_i >= 0$, is symmetric.
  ]

  In words: a variable that is not at a bound follows the
  anti-gradient. A variable at a bound also follows the anti-gradient,
  unless the anti-gradient pushes it out of the box; then its component
  is set to zero. For instance, in two dimensions, if $x_1$ is at its
  upper bound and $x_2$ is strictly inside, and the anti-gradient
  $(-g_1, -g_2)$ has $-g_1 > 0$, the projected direction is
  $(0, -g_2)$: the first variable would like to grow but cannot. If
  instead $-g_1 < 0$, the anti-gradient moves $x_1$ back into the box,
  and it is kept as it is.

  So the number of zero components of $d$ is _not_ the number of active
  constraints. An active constraint creates a zero only if the
  anti-gradient points outwards across it. The number of zeros is at
  most the number of active constraints, unless the gradient itself
  already has zero components. Note also that
  @eq:pg-box-projection uses exactly the signs that, in the
  active-set method, decide whether a fixed variable is fine
  (@eq:as-bcqp-multipliers).

  === Step sizes for a quadratic objective

  For the box-constrained quadratic program
  $f(x) = 1/2 x^T Q x + q^T x$ of @eq:as-bcqp, every other operation of
  the iteration is just as simple. The line search can be done exactly
  by a formula. Along $d$, the function
  $phi(alpha) = f(x + alpha d)$ is a quadratic polynomial in $alpha$,
  with derivative $phi'(alpha) = nabla f(x)^T d + alpha thin d^T Q d$.
  If $d^T Q d > 0$ its minimizer is
  $ alpha^* = - (nabla f(x)^T d) / (d^T Q d), $ <eq:pg-exact-step>
  which generalizes the exact step @eq:gm-step of the gradient method
  (there $d = -nabla f(x)$). The maximal feasible step is the box
  version of the ratio test, computed component by component as in
  @sec:as-bcqp: a component with $d_i > 0$ allows the step
  $(u_i - x_i) \/ d_i$, a component with $d_i < 0$ allows
  $(l_i - x_i) \/ d_i$, and $overline(alpha)$ is the smallest of these
  values. The step is $alpha = min(alpha^*, overline(alpha))$, because
  $phi$ decreases on $[0, alpha^*]$.

  If $Q$ is only positive semidefinite, $d^T Q d$ may be zero: then $f$
  is linear along $d$, and in an unconstrained problem it could
  decrease forever (@sec:gm-not-pd). In a box this cannot happen. We
  simply take $alpha = overline(alpha)$ and stop at the boundary. So the
  method does not care whether $Q$ is positive definite; the
  active-set method of @sec:as-bcqp needed it.

  #algorithm(title: "Projected gradient for box-constrained QP")[
    Input: $Q$ symmetric positive semidefinite, $q$, bounds $l < u$, tolerance $epsilon$. Set $x_0 = (l + u) \/ 2$.
    + For $k = 0, 1, 2, dots$: compute $nabla f(x_k) = Q x_k + q$ and $d_k$ by @eq:pg-box-projection.
    + If $norm(d_k)_2 <= epsilon$, stop.
    + Compute $alpha^*$ by @eq:pg-exact-step ($alpha^* = +infinity$ if $d_k^T Q d_k = 0$) and $overline(alpha)_k$ by the box ratio test.
    + Set $x_(k+1) = x_k + min(alpha^*, overline(alpha)_k) thin d_k$.
  ] <alg:pg-bcqp>

  The iteration is extremely cheap. The only expensive operation is the
  product with $Q$, which costs $O(n^2)$ for a dense matrix; the
  projection, the step sizes and the update cost $O(n)$. One product per
  iteration is enough: if we compute $w = Q d_k$, we get both
  $d_k^T Q d_k = d_k^T w$ and the new gradient
  $nabla f(x_(k+1)) = nabla f(x_k) + alpha_k w$.#extra

  #example(title: "Projected gradient on a small box", extra: true)[
    Take
    $ Q = mat(2, 1; 1, 1), quad q = vec(-2, -0.5), quad
      0 <= x <= u = vec(2, 1). $ <nonum-eq>
    The unconstrained minimizer $-Q^(-1) q = (1.5, -1)$ is outside the
    box. We start at the center $x_0 = (1, 0.5)$, with
    $f(x_0) = -0.625$ and $nabla f(x_0) = (0.5, 1)$. The point is
    interior, so $d_0 = (-0.5, -1)$. The exact step is
    $alpha^* = 1.25 \/ 2.5 = 0.5$; the variable $x_1$ allows the step
    $1 \/ 0.5 = 2$ and $x_2$ allows $0.5 \/ 1 = 0.5$, so
    $overline(alpha)_0 = 0.5$ and $x_1 = (0.75, 0)$, with
    $f(x_1) = -0.9375$.

    Now $nabla f(x_1) = (-0.5, 0.25)$. The variable $x_2$ is at its
    lower bound and the anti-gradient would decrease it, so its
    component is set to zero: $d_1 = (0.5, 0)$. The exact step is
    $alpha^* = 0.25 \/ 0.5 = 0.5$, smaller than
    $overline(alpha)_1 = 1.25 \/ 0.5 = 2.5$, so $x_2 = (1, 0)$, with
    $f(x_2) = -1$. There $nabla f(x_2) = (0, 0.5)$: the first
    component is zero and the second pushes $x_2$ below its lower bound,
    so $d_2 = 0$ and the method stops. The point $(1, 0)$ is optimal,
    and the multiplier of the bound $x_2 >= 0$ is
    $(nabla f(x_2))_2 = 0.5$.
  ] <ex:pg-box>

  === Numerical experiments

  We test the method on box-constrained quadratic programs produced by
  the generator of @sec:as-practice, which controls the conditioning of
  $Q$ and the fraction of active constraints at the solution. With
  $n = 100$, condition number of $Q$ about $1000$ and about $40%$ of
  the constraints active at the solution, the norm of the projected
  gradient decreases, not very fast, and falls below $10^(-6)$ after
  about $400$ iterations. The optimal value agrees with the one found
  by an independent solver.

  As for any gradient-type method, the conditioning of $Q$ matters: with
  a condition number of about $10$, so that the level sets are much
  rounder, the method needs far fewer iterations. The position of the
  solution matters too, but not in the obvious way. With a
  well-conditioned $Q$ and no active constraint at the solution, the
  method is the plain gradient method on a nice quadratic function, and
  it stops after $5$ iterations. With the original condition number and
  no active constraint, however, it needs about twice as many
  iterations as with $40%$ of active constraints. And with $90%$ of
  active constraints it is faster still.

  The explanation is the following. Starting from the center of the
  box, the iterates hit the bounds one after the other, and the
  variables that end at a bound are found quickly: once there, the
  gradient keeps pushing them outwards, and they stay. The difficult
  variables are those that are strictly between their bounds at the
  solution. Like the active-set method, the method eventually
  identifies the face of the box that contains the solution. On that
  face it is the gradient method applied to the quadratic function of
  the free variables, and its speed depends on the conditioning of $Q$
  restricted to them. In unconstrained optimization, the fact that the
  convergence rate does not depend on the number of variables was good
  news. Here it is bad news: even if only $10$ of the $100$ variables are
  free, the method converges slowly if the Hessian of these $10$
  variables is ill-conditioned.

  #important-box[
    The projected gradient method on a box has very cheap iterations:
    one gradient, and then only operations that cost $O(n)$. Its
    convergence depends on the conditioning of the Hessian and on how
    many variables are strictly inside the box at the solution: these
    variables must be found by a gradient method on the face of the box
    where the solution lies.
  ]

  == The Goldstein Projection Method <sec:pg-goldstein>

  Other sets also allow cheap projections: a Euclidean ball, or the
  unit simplex ${x in RR^n : x >= 0, sum_i x_i = 1}$, whose points are
  the weights of the convex combinations of $n$ points
  (@def:co-convex-hull). The simplex is a segment in two variables and
  a triangle in three, a polyhedron with only $n$ vertices. For such
  sets a different way of combining the gradient with the projection is
  often more natural.

  The method of @sec:pg-cone projects the anti-gradient on the cone of
  feasible directions, and then does a line search. _Goldstein's
  projection method_ does the opposite. It first makes a gradient step,
  $y_k = x_k - alpha_k nabla f(x_k)$. If $y_k$ is feasible, it is the
  new iterate. Otherwise, it replaces $y_k$ by the closest point of the
  feasible set.

  #definition(title: "Projection on a set")[
    Let $X subset.eq RR^n$ be a nonempty closed convex set. The
    _projection_ of $y in RR^n$ on $X$ is the point
    $ P_X (y) = argmin { norm(x - y)_2 : x in X }. $ <nonum-eq>
  ] <def:pg-projection>

  The minimizer exists because $X$ is closed, and it is unique because
  $X$ is convex and the squared distance is strictly convex.#extra
  Goldstein's method is then
  $ x_(k+1) = P_X (x_k - alpha_k nabla f(x_k)). $ <eq:pg-goldstein>
  The projection problem has changed. It is now a problem on the whole
  set $X$, not on a cone at the current point. For a general
  polyhedron this is usually harder than @eq:pg-projection-cone: all
  the constraints are present, with their right-hand sides. So the
  method is interesting only when $X$ has a special form for which the
  projection is easy.

  === Sets that are easy to project on

  For a box, the projection is obtained by clipping every component:
  $(P_X (y))_i = min(max(y_i, l_i), u_i)$. For a box, projecting on the
  set and projecting on the cone cost the same.

  The ball is a more interesting case, because there the method of
  @sec:pg-cone fails. Let $X$ be the ball of center $c$ and radius $r$,
  and let $x$ be a point on its boundary. Only one constraint is
  active, $norm(x - c)_2^2 <= r^2$, and its linearization gives a
  half-space of directions. If the anti-gradient points outwards, its
  projection on this half-space is a direction tangent to the sphere.
  But the ball is curved: moving along a tangent direction leaves the
  ball immediately, so this direction is not feasible, and the method
  cannot move. Goldstein's method has no such problem
  (@fig:pg-goldstein), and the projection on a ball is easy: a point
  outside is moved towards the center until it reaches the sphere,
  $ P_X (y) = c + r (y - c) / norm(y - c)_2 quad "if"
    norm(y - c)_2 > r. $ <nonum-eq>

  #figure(diagram(length: 1.3cm, {
    import cetz.draw: *
    circle((0, 0), radius: 2, stroke: fig-colors.muted + 0.8pt,
      fill: fig-fill(fig-colors.muted))
    let xk = (1, 1.732)
    let yk = (2.6, 2.132)
    let xn = (1.547, 1.268)
    line((0, 0), xk, stroke: (paint: fig-colors.muted, dash: "dotted"))
    line((0.134, 2.232), (2.386, 0.932), stroke: (paint: fig-colors.muted,
      dash: "dashed"))
    fig-vector(xk, (2.027, 1.139), label: $d$, color: fig-colors.tertiary,
      label-anchor: "north-west")
    fig-vector(xk, yk, label: $y_k$, label-anchor: "west")
    line(yk, xn, stroke: (paint: fig-colors.secondary, dash: "dotted"))
    fig-point(xk, label: $x_k$, color: black, label-anchor: "south-east")
    fig-point(xn, label: text(fill: fig-colors.secondary, $x_(k+1)$),
      color: fig-colors.secondary, label-anchor: "east")
  }), caption: [The ball is a case where projecting the anti-gradient on
    the cone of feasible directions fails and Goldstein's method works.
    At $x_k$ on the boundary, the linearized constraint accepts the
    half-plane below the dashed tangent line, and the projected
    direction $d$ is tangent to the circle: moving along it leaves the
    ball at once. Goldstein's method makes the gradient step to $y_k$
    and projects back along the radius, obtaining the feasible point
    $x_(k+1)$.]) <fig:pg-goldstein>

  Curved sets of this kind are not only of academic interest. An
  important example is the cone of positive semidefinite matrices
  ${Y in RR^(n times n) : Y "symmetric", Y succ.eq 0}$, the feasible set
  of semidefinite programs (@sec:du-conic). It is a curved object in a
  space of matrices, so the cone of feasible directions is not useful,
  but the projection on it can be computed efficiently. Indeed, if
  $Y = U Lambda U^T$ is the spectral decomposition of a symmetric
  matrix, its projection (in the Frobenius norm) is
  $U max(Lambda, 0) U^T$: the negative eigenvalues are replaced by
  zero, as in the eigenvalue clipping of @sec:nm-modified.#extra

  === Convergence and practice

  How should $alpha_k$ be chosen? Goldstein's method is not built as a
  descent method: there is no line search, and the projection may bring
  the point to where $f$ is larger than at $y_k$. With a large step
  size, $f(x_(k+1))$ can be larger than $f(x_k)$. Still, it converges
  with the fixed step size $alpha_k = 1 \/ L$, where $L$ is the
  Lipschitz constant of the gradient (@def:ls-l-smooth), and the
  results are essentially those of the unconstrained gradient method
  with fixed step size (@sec:ls-fixed-step). The proofs follow the same
  lines.

  #theorem(title: "Convergence of Goldstein's method")[
    Let $X$ be nonempty, closed and convex, and let $f$ be convex and
    $L$-smooth, with a minimizer $x^*$ on $X$. Goldstein's method with
    $alpha_k = 1 \/ L$ converges: $f(x_k) - f^*$ tends to zero
    sublinearly. If moreover $f$ is $tau$-convex
    (@def:strongly-convex), the convergence is linear.
  ] <thm:pg-goldstein>

  More precisely, $f(x_k) - f^* <= L norm(x_0 - x^*)_2^2 \/ (2 k)$ in
  the convex case, and
  $norm(x_k - x^*)_2^2 <= (1 - tau \/ L)^k norm(x_0 - x^*)_2^2$ in the
  $tau$-convex case. Moreover, with $alpha_k <= 1 \/ L$ the values
  $f(x_k)$ never increase. We omit the proofs, which follow those of
  @thm:ls-fixed-sublinear and @thm:ls-fixed-linear, using the fact that
  a projection never increases distances.#extra

  In practice, Goldstein's method is usually worse than the method of
  @sec:pg-cone, for two reasons. First, it uses a fixed step size
  instead of a line search, and a fixed step is worse than a good line
  search (@sec:ls-fixed-step). Second, it does not exploit the
  direction found: the other method does an exact line search along its
  feasible direction. On box-constrained quadratic programs, where both
  projections cost the same, Goldstein's method with $alpha = 1 \/ L$
  ($L$ the largest eigenvalue of $Q$) converges, but it needs many more
  iterations. On one instance, the projected gradient of @alg:pg-bcqp
  stopped after $150$ iterations, while Goldstein's method was still far
  from the solution after $1000$.

  #example(title: "Goldstein's method on the small box", extra: true)[
    On the problem of @ex:pg-box, $L = (3 + sqrt(5)) \/ 2 approx 2.618$.
    From $x_0 = (1, 0.5)$, the gradient step gives
    $y_0 = x_0 - (0.5, 1) \/ L approx (0.809, 0.118)$, which is in the
    box, so $x_1 = y_0$. The next gradient step makes $x_2$ negative,
    and the projection sets it to zero: $x_2 approx (0.910, 0)$. From
    then on the iterates stay on the face $x_2 = 0$ and approach
    $x^* = (1, 0)$ linearly; $norm(x_k - x^*)_2 < 10^(-6)$ for the first
    time at $k = 10$. The projected gradient with exact line search
    found the exact solution in two iterations.
  ] <ex:pg-goldstein>

  #important-box[
    Use Goldstein's method when projecting on the feasible set is easy
    but projecting on the cone of feasible directions is not, or is
    useless, as for a ball or the cone of positive semidefinite
    matrices. Otherwise, projecting the anti-gradient on the cone and
    doing a line search is usually better.
  ]

  == Rosen's Projection Method <sec:pg-rosen>

  A third variant projects on an even simpler set. Look again at
  @fig:pg-cone: the projected direction lies on the boundary of the
  half-space defined by $a_2$, the line $a_2^T d = 0$. _Rosen's
  projection method_ always projects on such boundaries. It keeps a
  working set $W$ of active constraints, as in @sec:as-active-set, and
  treats them as equalities: it projects the anti-gradient on the
  subspace ${d : A_W d = 0}$, where $A_W$ contains the rows $a_i^T$,
  $i in W$.

  The advantage is that the projection on a subspace is an
  equality-constrained quadratic problem, and these are much easier
  than problems with inequalities (@sec:as-equality-qp): there is a
  closed formula, with no need for an iterative method. The formula
  needs the rows of $A_W$ to be linearly independent, so that $A_W$ has
  full row rank.

  #proposition(title: "Projection on the active constraints",
    extra: true)[
    Let $A_W$ have full row rank. The solution of
    $min {norm(d + nabla f(x))_2^2 : A_W d = 0}$ is
    $ d = -(I - A_W^T (A_W A_W^T)^(-1) A_W) nabla f(x), $
    <eq:pg-rosen>
    and the multipliers of the equality constraints are
    $mu = -(A_W A_W^T)^(-1) A_W nabla f(x)$, so that
    $nabla f(x) + A_W^T mu = -d$.
  ] <prop:pg-rosen>

  #proof(extra: true)[
    The KKT conditions of this convex problem are
    $d + nabla f(x) + A_W^T mu = 0$ and $A_W d = 0$. From the first,
    $d = -nabla f(x) - A_W^T mu$; substituting into the second gives
    $A_W A_W^T mu = -A_W nabla f(x)$. The matrix $A_W A_W^T$ is
    nonsingular because $A_W$ has full row rank, so $mu$ is as stated,
    and substituting back gives @eq:pg-rosen. This is the range-space
    approach of @sec:as-equality-qp with $Q = I$.
  ]

  The formula gives both the direction and the multipliers, and this is
  essential, because now $d = 0$ no longer means that we are done. At a
  vertex, for instance, $n$ independent constraints are active, the
  only $d$ with $A_W d = 0$ is $d = 0$, and the method would stop at
  every vertex. When $d = 0$ we have $nabla f(x) + A_W^T mu = 0$: if all
  the multipliers are nonnegative, these are the KKT conditions and the
  point is optimal. If some multiplier is negative, the corresponding
  constraint is removed from the working set, exactly as in the
  active-set method, and the projection is computed again. So Rosen's
  method _is_ an active-set method, more complicated than the method of
  @sec:pg-cone. Its great advantage is that every projection is given
  by a formula. We do not give the details of the full algorithm.

  The method is interesting for one more reason. If the objective is
  linear, Rosen's method moves from vertex to vertex of the polyhedron
  along its edges, dropping one constraint and adding another at each
  step: it is the _simplex method_, the standard method for linear
  programs since the 1940s (@sec:du-lp).

  === Three projection methods

  We now have three ways to combine the gradient with a projection,
  summarized in @tab:pg-methods. In the literature, the name "projected
  gradient method" usually refers to Goldstein's and Rosen's methods;
  the projection on the cone of feasible directions is less common,
  although it is simple and works well.

  #figure(table(
    columns: 3,
    align: left,
    table.header([Method], [Projection], [Useful when]),
    [Cone (@sec:pg-cone)], [$-nabla f(x_k)$ on the cone $D(x_k)$, then
      line search], [projection on the cone is easy (e.g. boxes)],
    [Goldstein (@sec:pg-goldstein)], [the gradient step on the set $X$],
    [$X$ is curved but easy to project on (balls, PSD cone)],
    [Rosen (@sec:pg-rosen)], [$-nabla f(x_k)$ on the subspace
      $A_W d = 0$, by a formula], [linear constraints; linear objective
      (simplex method)],
  ), caption: [Three ways of projecting the gradient.]) <tab:pg-methods>

  All these methods illustrate a recurring pattern of constrained
  optimization: to solve one problem we solve a sequence of simpler
  problems. The active-set method solves problems with equality
  constraints only; the projection methods solve a projection problem
  at every iteration. Often these subproblems are unconstrained, or are
  solved with ideas from unconstrained optimization. This is why
  unconstrained optimization is studied first.

  == The Frank--Wolfe Method <sec:pg-frank-wolfe>

  === Linear programs instead of projections

  Goldstein's method solves a problem on a polyhedron by solving, at
  every iteration, the projection problem
  $min {norm(x - y_k)_2^2 : A x <= b}$, again a nonlinear problem on the
  same polyhedron. This makes sense because the projection has a much
  simpler objective than $f$. But for some polyhedra even this simple
  quadratic problem is expensive, while _linear_ programs on the same
  polyhedron are very cheap. A classical example is the minimum-cost
  flow problem, whose constraint matrix is the node-arc incidence matrix
  of a graph. Linear programs of this kind, which include assignment
  (matching) problems, can be solved by special combinatorial algorithms
  about two orders of magnitude faster than general linear programs of
  the same size. Adding even the simplest quadratic term destroys this
  advantage.

  So we look for a method whose subproblems are linear programs,
  $min {c^T x : A x <= b}$. Which vector $c$ makes sense? A natural
  answer is to use a model of $f$, and the only linear model we know is
  the first-order model (@eq:mv-first-order-model):
  $f(x_k) + nabla f(x_k)^T (x - x_k)$. The terms $f(x_k)$ and
  $-nabla f(x_k)^T x_k$ are constants, which do not change the
  minimizer. So the subproblem is
  $ v_k in argmin { nabla f(x_k)^T x : A x <= b }. $ <eq:pg-lmo>
  A procedure that solves this linear program is called a _linear
  minimization oracle_ (LMO). This is the _Frank--Wolfe method_, also
  called the _conditional gradient method_. It is an old method that
  was almost forgotten for decades, and recently came back into
  fashion because of applications in machine learning.

  === The method

  Should $v_k$ be the next iterate? No. The point $v_k$ is feasible, but
  it minimizes a linear model of $f$ over the whole polyhedron, usually
  far from $x_k$, where the model may be a very poor approximation of
  $f$. Nothing guarantees that $f(v_k) < f(x_k)$. But the direction
  $d_k = v_k - x_k$ is useful.

  #proposition(title: "The Frank–Wolfe direction is a descent direction")[
    Let $x_k in X$ and let $v_k$ solve @eq:pg-lmo. Then
    $d_k = v_k - x_k$ satisfies $nabla f(x_k)^T d_k <= 0$, and the whole
    segment ${x_k + alpha d_k : alpha in [0, 1]}$ is feasible.
  ] <prop:pg-fw-descent>

  #proof[
    The point $x_k$ is feasible for the linear program @eq:pg-lmo, and
    $v_k$ is optimal for it, so
    $nabla f(x_k)^T v_k <= nabla f(x_k)^T x_k$, that is,
    $nabla f(x_k)^T (v_k - x_k) <= 0$. The segment joins two points of
    the convex set $X$, so it lies in $X$.
  ]

  If $nabla f(x_k)^T d_k < 0$, the directional derivative of $f$ along
  $d_k$ is negative, and we do a line search on $[0, 1]$: no ratio test
  is needed, because $alpha = 1$ is already the end of the feasible
  segment. If $nabla f(x_k)^T d_k = 0$, the next section shows that
  $x_k$ is optimal (for convex $f$).

  #algorithm(title: "Frank–Wolfe method")[
    Input: $f$, $nabla f$, polyhedron $X$, feasible $x_0$, tolerance $epsilon$.
    + For $k = 0, 1, 2, dots$: compute $nabla f(x_k)$ and solve the linear program @eq:pg-lmo for $v_k$.
    + Compute the gap $gamma_k = nabla f(x_k)^T (x_k - v_k)$; if $gamma_k <= epsilon$, stop.
    + Set $d_k = v_k - x_k$, choose $alpha_k in (0, 1]$ by a line search on $f(x_k + alpha d_k)$, and set $x_(k+1) = x_k + alpha_k d_k$.
  ] <alg:pg-frank-wolfe>

  #figure(diagram(length: 1.2cm, {
    import cetz.draw: *
    line((0, 0), (3, 0), (4, 1.5), (2.5, 3), (0.3, 2.2), close: true,
      stroke: fig-colors.muted + 0.8pt, fill: fig-fill(fig-colors.muted))
    line((3.7, 0.5), (4.3, 2.5), stroke: (paint: fig-colors.muted,
      dash: "dashed"))
    fig-vector((1.5, 1), (2.5, 0.7), label: $-nabla f(x_k)$,
      label-anchor: "north")
    fig-vector((1.5, 1), (4, 1.5), color: fig-colors.secondary)
    content((2.75, 1.25), text(fill: fig-colors.secondary, $d_k$),
      anchor: "south", padding: 0.1)
    fig-point((1.5, 1), label: $x_k$, color: black,
      label-anchor: "east")
    fig-point((4, 1.5), label: text(fill: fig-colors.secondary, $v_k$),
      color: fig-colors.secondary, label-anchor: "west")
  }), caption: [One step of the Frank--Wolfe method on a polygon. The
    linear model decreases most quickly along $-nabla f(x_k)$; over the
    polygon it is minimized at the vertex $v_k$, where a level line of
    the model (dashed, orthogonal to the gradient) only touches the
    polygon. The search direction $d_k = v_k - x_k$ goes from the
    current point to this vertex, and the line search looks for the next
    iterate on this segment.]) <fig:pg-frank-wolfe>

  On a box $l <= x <= u$ the linear program @eq:pg-lmo is trivial,
  because its objective is separable: each variable can be treated
  separately, and a linear function of one variable on an interval is
  minimized at an endpoint chosen by the sign of its slope
  (@prop:lq-linear-box). So $v_(k,i) = l_i$ if $(nabla f(x_k))_i > 0$
  and $v_(k,i) = u_i$ if $(nabla f(x_k))_i < 0$ (any value in
  $[l_i, u_i]$ is fine if it is zero). With a quadratic objective, the
  line search is again the formula @eq:pg-exact-step, cut at
  $alpha = 1$. An iteration costs, as in @alg:pg-bcqp, one product with
  $Q$ plus $O(n)$ operations. On a box, projecting on the cone,
  projecting on the set and solving a linear program are all easy; on
  other sets they are easy to different degrees, and the method should
  be chosen accordingly.

  === The Frank--Wolfe gap

  On box-constrained quadratic programs the Frank--Wolfe method works,
  but slowly: it is a first-order method and cannot be faster than a
  gradient method, and in experiments it is slow whatever the
  conditioning of $Q$ and the number of active constraints. It has,
  however, a property that none of the previous methods has: at every
  iteration it tells us how far we are from the optimal value.

  #proposition(title: "The Frank–Wolfe gap")[
    Let $f$ be convex and differentiable on the convex set $X$, with
    optimal value $f^*$, and let $v_k$ solve @eq:pg-lmo. Then
    $ l_k = f(x_k) + nabla f(x_k)^T (v_k - x_k) <= f^* <= f(x_k), $
    <nonum-eq>
    and therefore
    $ 0 <= f(x_k) - f^* <= gamma_k = nabla f(x_k)^T (x_k - v_k). $
    <eq:pg-fw-gap>
  ] <prop:pg-fw-gap>

  #proof[
    The upper bound holds because $x_k$ is feasible. For the lower
    bound, let $x^*$ be an optimal solution. Since $f$ is convex, its
    first-order model is below it (@eq:mv-convex-first-order):
    $f^* = f(x^*) >= f(x_k) + nabla f(x_k)^T (x^* - x_k)$. Since $x^*$ is
    feasible for the linear program @eq:pg-lmo and $v_k$ is optimal,
    $nabla f(x_k)^T x^* >= nabla f(x_k)^T v_k$. Together,
    $f^* >= f(x_k) + nabla f(x_k)^T (v_k - x_k) = l_k$. Subtracting
    from $f(x_k)$ gives @eq:pg-fw-gap.
  ]

  In other words, the minimum of the linear model over $X$ is a lower
  bound on $f^*$, because the model is below $f$ everywhere. The
  number $gamma_k$ is called the _Frank--Wolfe gap_; it is nonnegative
  by @prop:pg-fw-descent, and it bounds the distance from the optimal
  value. In particular $gamma_k = 0$ proves that $x_k$ is optimal.
  The bound may be pessimistic, and the lower bounds $l_k$ do not
  increase monotonically. So a good implementation keeps the best lower
  bound found so far, $l_k^"best" = max {l_0, dots, l_k}$, and uses
  $f(x_k) - l_k^"best"$ as the gap. The values $f(x_k)$, instead,
  decrease, because the method is a descent method. This is the same
  idea as the lower bounds of the cutting-plane method
  (@sec:nd-cutting-plane).

  #important-box[
    For a convex objective, the Frank--Wolfe method produces at every
    iteration a lower bound on the optimal value, from the linear
    program it solves anyway. So it always knows an upper bound on its
    own error, $f(x_k) - f^* <= f(x_k) - l_k^"best"$, which is a
    reliable stopping test.
  ]

  For an $L$-smooth convex $f$ on a bounded set of diameter $D$, the
  method with exact line search (or with $alpha_k = 2 \/ (k + 2)$)
  satisfies $f(x_k) - f^* <= 2 L D^2 \/ (k + 2)$: the same sublinear
  rate as the gradient method on convex functions, and in general no
  better.#extra Several variants make it faster, among them the
  _away-step_ and the _pairwise_ Frank--Wolfe methods, which we do not
  describe.

  #example(title: "Frank–Wolfe on the small box", extra: true)[
    We apply the method to the problem of @ex:pg-box, from the same
    $x_0 = (1, 0.5)$, with exact line search. Recall that
    $x^* = (1, 0)$ and $f^* = -1$. The first iterations are:
    #align(center, table(
      columns: 5,
      align: right,
      table.header([$k$], [$x_k$], [$f(x_k)$], [$v_k$],
        [$l_k^"best"$]),
      [$0$], [$(1, 0.5)$], [$-0.625$], [$(0, 0)$], [$-1.625$],
      [$1$], [$(0.692, 0.346)$], [$-0.779$], [$(2, 0)$], [$-1.317$],
      [$2$], [$(0.960, 0.275)$], [$-0.834$], [$(0, 0)$], [$-1.223$],
      [$3$], [$(0.807, 0.232)$], [$-0.865$], [$(2, 0)$], [$-1.174$],
      [$4$], [$(0.964, 0.201)$], [$-0.885$], [$(0, 0)$], [$-1.143$],
    ))
    At $x_0$ the gradient $(0.5, 1)$ is positive, so the oracle chooses
    the lower bounds, $v_0 = (0, 0)$, and the gap is
    $gamma_0 = (0.5, 1)^T (1, 0.5) = 1$. Then the oracle alternates
    between the vertices $(0, 0)$ and $(2, 0)$, and the iterates zigzag
    towards $x^*$ with shorter and shorter steps. The lower bound
    increases towards $-1$ and $f(x_k)$ decreases towards $-1$, both
    slowly: after $5000$ iterations the gap is still about
    $4 dot.op 10^(-4)$. The projected gradient solved the same problem
    exactly in two iterations.
  ] <ex:pg-frank-wolfe>

  === Why the method is slow, and how to help it

  The slowness should not be surprising. The method does exactly what
  a model-based method should never do: it takes a local model of $f$
  and trusts it over the whole feasible set. Far from $x_k$, the linear
  model may predict a value of $-1000$ where the true value is
  $+10^6$. Second-order models have curvature, so their minimizer is
  usually close; once Newton's method is near the solution, it stays
  near. A linear model has no curvature, so even when $x_k$ is close to
  the solution, $v_k$ can be far away, and the next iterate may move
  away again. This is the same problem as in the cutting-plane method
  (@sec:nd-cutting-plane), whose model has more pieces but is still
  piecewise linear, and the remedy is the same: do not trust the model
  too far from the current point (@sec:nd-bundle).

  The simplest way to do this is a trust region (@sec:nm-trust-region):
  minimize the linear model only over the points of $X$ at distance at
  most $t$ from $x_k$. The natural distance here is the one of the
  $infinity$-norm, whose balls are boxes. For a box $X$ the subproblem
  stays trivial, because it only changes the bounds of each variable:
  $ v_k in argmin { nabla f(x_k)^T x :
    max(l_i, x_(k,i) - t) <= x_i <= min(u_i, x_(k,i) + t) }.
    $ <eq:pg-fw-trust>
  The radius $t$ plays a role similar to a fixed step size: each
  variable moves at most by $t$, although the actual step can be shorter
  after the line search. To check the stopping test we can still
  compute the gap @eq:pg-fw-gap with the oracle on the whole box, which
  costs only $O(n)$.#extra

  In experiments on box-constrained quadratic programs this stabilized
  version is clearly better than the original method, if $t$ is chosen
  well. Radii between $0.2$ and $0.01$ all improved the results, with the
  smaller ones working better, while with $t = 0.001$ the method became
  slower again, because all its steps were tiny. As for a fixed step
  size, the right value is not obvious and must be tuned.

  #example(title: "A trust region on the small box", extra: true)[
    On the problem of @ex:pg-frank-wolfe, stopping when
    $gamma_k <= 10^(-6)$, the stabilized method with $t = 0.25$ stops
    after $2$ iterations, with $t = 0.1$ after $6$, and with $t = 0.01$
    after $50$, because the iterates move by at most $0.01$ per
    coordinate. With $t = 0.5$ the trust region is too large to help:
    after $2000$ iterations the gap is still about $4 dot.op 10^(-4)$.
  ]

  #important-box[
    The Frank--Wolfe method replaces the projection by a linear program,
    which is cheaper on some sets, and it provides a certified bound on
    its own error. Because a linear model has no curvature, it trusts
    its model too much and converges slowly; restricting the linear
    program to a trust region around the current point makes it much
    faster.
  ]
]
