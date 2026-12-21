#import "../lib.typ": *

#let chapter-abstract = [
  This chapter starts the study of algorithms for constrained problems,
  in the setting that matters most in practice: a convex quadratic
  objective and linear constraints. With equality constraints only, the
  KKT conditions are a single linear system, and its structure can be
  exploited when there are very few or very many constraints. With
  inequality constraints, the difficulty is to know which of them are
  active at the solution. The primal active-set method guesses this set,
  solves an equality-constrained problem, and repairs the guess using
  two simple tests: a ratio test that keeps the iterates feasible, and
  the sign of the multipliers. The method stops after finitely many
  iterations with the exact solution. The chapter then specializes it
  to box constraints, where every subproblem becomes an unconstrained
  quadratic problem on the free variables, and discusses its practical
  behaviour and cost.
]

#chapter(title: "Active-Set Methods for Quadratic Programs",
  abstract: chapter-abstract, toc: true)[
  == Linear Constraints and Quadratic Objectives <sec:as-setting>

  The previous two chapters described what a solution of a constrained
  problem looks like: the KKT conditions (@sec:co-kkt) and duality
  (@sec:du-dual). We now want algorithms that find such a solution. In
  principle we could attack the general problem @eq:co-standard-form,
  with any differentiable objective $f$, inequality constraints
  $g_i (x) <= 0$ and equality constraints $h_j (x) = 0$. Differentiability
  is needed because the KKT conditions use gradients. (Subgradients
  could replace gradients, but then convexity is needed.)

  In practice we restrict the setting much more. First, we want the
  problem to be convex. A non-convex feasible set can have holes, or
  even consist of separate pieces: an algorithm that moves inside one
  piece may have no way to reach another piece, where the solution may
  be. A convex feasible set requires linear equality constraints
  (@sec:co-constraints). Second, most of this chapter uses linear
  inequality constraints too, so that the feasible set is a polyhedron
  $X = {x in RR^n : A x <= b}$ (@def:co-polyhedron), with
  $A in RR^(m times n)$ and rows $a_i^T$. Linear constraints are very
  convenient: their derivatives are free to compute, and computations
  with them are numerically stable. They are also general enough for
  many applications, and most of the ideas extend to nonlinear
  constraints. Third, the algorithms are often stated for a general
  objective, but we implement them for a quadratic objective
  $f(x) = 1/2 x^T Q x + q^T x$, with $Q$ symmetric
  (@sec:lq-nonhomogeneous). Finally, the implementations treat the
  simplest polyhedra of all, boxes, because exploiting the structure of
  a problem is part of solving it well.

  === The cone of a polyhedron

  For a polyhedron, the tangent cone, the cone of feasible directions
  and the first-order feasible direction cone of @sec:co-active are all
  the same set (@prop:co-linear-cq), and this set is very easy to
  write down. At a point $overline(x) in X$, collect the indices of the
  active constraints,
  $cal(A)(overline(x)) = {i : a_i^T overline(x) = b_i}$
  (@def:co-active). Keep only the rows of $A$ with these indices, call
  the resulting matrix $A_(cal(A))$, and throw away the right-hand side.
  Then
  $ T_X (overline(x)) = F_X (overline(x)) = D(overline(x))
    = {d in RR^n : A_(cal(A)) d <= 0}. $ <eq:as-polyhedron-cone>
  In words, $d$ is a feasible direction exactly when it does not
  increase any active constraint. The inactive constraints do not
  matter, because a short enough step never violates them. If the
  problem also has equality constraints $A' x = b'$, they are active at
  every feasible point by definition, and they contribute the condition
  $A' d = 0$. This is the condition we met in @sec:co-equality.

  #important-box[
    For linear constraints, all the cones of the previous chapters
    coincide with the simple polyhedral cone @eq:as-polyhedron-cone:
    take the rows of the active constraints, drop the right-hand side,
    and ask $A_(cal(A)) d <= 0$. Most algorithms of this chapter are
    built on this description.
  ]

  == Equality-Constrained Quadratic Programs <sec:as-equality-qp>

  The simplest constrained problem is a quadratic objective with linear
  equality constraints:
  $ min {1/2 x^T Q x + q^T x : A x = b}, $ <eq:as-eqp>
  with $Q in RR^(n times n)$ symmetric positive semidefinite,
  $A in RR^(m times n)$ and $b in RR^m$. This problem is not much harder
  than an unconstrained quadratic problem, because, like that problem,
  it amounts to solving one linear system.

  To see this, write the KKT conditions (@def:co-kkt). There are no
  inequality constraints, so there are no multipliers $lambda$ and no
  complementary slackness conditions. The equality constraints are
  $h_j (x) = a_j^T x - b_j$, with gradients $nabla h_j (x) = a_j$, and
  the gradient of the objective is $nabla f(x) = Q x + q$. So the
  gradient condition
  $nabla f(x) + sum_(j=1)^m mu_j nabla h_j (x) = 0$ becomes
  $Q x + q + A^T mu = 0$. Together with feasibility $A x = b$ we get the
  _KKT system_
  $ mat(Q, A^T; A, 0) vec(x, mu) = vec(-q, b). $ <eq:as-kkt-system>
  The first block row is the gradient condition and the second is
  feasibility. Complementary slackness is the only nonlinear part of the
  KKT conditions, even when everything else is linear; without
  inequality constraints it disappears, and what is left is linear.

  #proposition(title: "Equality-constrained QP as a linear system")[
    Let $Q$ be symmetric positive semidefinite. A point $x^*$ is optimal
    for @eq:as-eqp if and only if there is $mu^* in RR^m$ such that
    $(x^*, mu^*)$ solves the KKT system @eq:as-kkt-system.
  ] <prop:as-eqp-kkt>

  #proof[
    The constraints are linear, so every feasible point satisfies a
    constraint qualification (@prop:co-linear-cq), and the KKT
    conditions are necessary for optimality (@thm:co-kkt). Since $Q$ is
    positive semidefinite, $f$ is convex, and the KKT conditions are
    also sufficient (@thm:co-kkt-sufficient). For this problem the KKT
    conditions are exactly @eq:as-kkt-system.
  ]

  The matrix of @eq:as-kkt-system is symmetric, but it is never
  positive definite: its diagonal has an $m times m$ block of zeros, so
  it is _indefinite_. The system may also have no solution at all. This
  happens, first, when the feasible set ${x : A x = b}$ is empty.
  Second, it happens when the problem is unbounded below. Suppose that
  $Q$ has an eigenvector $v$ with eigenvalue $0$ and that $v in ker(A)$.
  Then along the line $x + t v$ the points stay feasible, because
  $A v = 0$, and the objective is linear in $t$, because the quadratic
  term vanishes. If the slope is not zero, the objective goes to
  $-oo$ in one of the two directions, and the system has no solution.
  (This is the constrained version of the unboundedness test of
  @sec:gm-not-pd.)

  === Exploiting the structure of the KKT system

  In the algorithms that follow, solving systems like
  @eq:as-kkt-system is the most expensive step, so it must be done as
  efficiently as possible. The general techniques for linear systems
  of Part I apply. Here we only show two ways to use the block
  structure of the system, which are effective in two opposite
  situations.

  The first way works when $Q$ is nonsingular (so positive definite).
  Then the first block row can be solved for $x$:
  $x = -Q^(-1) (q + A^T mu)$. Substituting this into the second block
  row $A x = b$ gives $-A Q^(-1) q - A Q^(-1) A^T mu = b$, that is,
  $ (A Q^(-1) A^T) mu = -(b + A Q^(-1) q). $ <eq:as-range-space>
  This is a system of size $m$, the number of constraints. Once $mu$ is
  known, $x$ follows from $x = -Q^(-1) (q + A^T mu)$. The method is
  attractive when there are few constraints. With a single constraint,
  $A Q^(-1) A^T$ is a number, and @eq:as-range-space is a scalar
  equation. The main work is then to factorize $Q$ once, for example by
  Cholesky (@def:cholesky), and to solve a few systems with it. (The
  matrix $A Q^(-1) A^T$ is the Hessian of the dual function, up to the
  sign, see @eq:du-qp-dual.)#extra

  The second way works when $A$ has full row rank $m$. It is the
  elimination of variables of @sec:co-equality. Reorder the variables
  so that $A = mat(B, N)$ with $B in RR^(m times m)$ invertible, and
  split $x = (x_B, x_N)$. The constraints give
  $x_B = B^(-1) (b - N x_N)$, so every feasible point can be written as
  $ x = hat(x) + Z x_N, quad hat(x) = vec(B^(-1) b, 0), quad
    Z = vec(-B^(-1) N, I) in RR^(n times (n - m)). $ <eq:as-null-space>
  The columns of $Z$ are a basis of $ker(A)$. Substituting into $f$ and
  dropping the constant term, we must minimize, without constraints,
  the quadratic function
  $1/2 x_N^T (Z^T Q Z) x_N + (Q hat(x) + q)^T Z x_N$ of the $n - m$
  remaining variables. Its minimizer solves
  $(Z^T Q Z) x_N = -Z^T (Q hat(x) + q)$. The matrix $Z^T Q Z$, the
  _reduced Hessian_, has size $(n - m) times (n - m)$ and is symmetric
  positive semidefinite, because $y^T Z^T Q Z y = (Z y)^T Q (Z y) >= 0$.
  This method is attractive when there are many constraints. With
  $m = n - 1$ the reduced Hessian is a number; even when it is larger,
  it is much smaller than $Q$, and it may have a special structure (for
  instance, be diagonal).

  Problems between these two extremes need more care, but the message
  is the same: the KKT system has structure, and a good solver uses it.

  #example(title: "The two approaches on a small problem", extra: true)[
    Take $Q = 2 I$, $q = 0$, $A = mat(1, 1)$ and $b = 2$, that is,
    minimize $x_1^2 + x_2^2$ subject to $x_1 + x_2 = 2$
    (@ex:co-linear-equality). Here $n = 2$ and $m = 1$, so both
    approaches lead to a scalar equation.

    With the first approach, $Q^(-1) = 1/2 I$ and
    $A Q^(-1) A^T = 1/2 + 1/2 = 1$, while the right-hand side of
    @eq:as-range-space is $-(2 + 0) = -2$. So $mu^* = -2$ and
    $x^* = -1/2 A^T mu^* = (1, 1)$. The multiplier has the opposite sign
    of the one in @ex:co-linear-equality, because there the condition
    was written as $nabla f = A^T mu$, here as $nabla f + A^T mu = 0$.

    With the second approach, $B = N = 1$, so $hat(x) = (2, 0)$ and
    $Z = (-1, 1)$. The reduced Hessian is $Z^T Q Z = 4$, and
    $Z^T (Q hat(x) + q) = (-1) dot.op 4 + 1 dot.op 0 = -4$. So
    $4 x_2 = 4$, $x_2 = 1$, and $x = hat(x) + Z x_2 = (1, 1)$, as
    before.
  ] <ex:as-eqp>

  == The Primal Active-Set Method <sec:as-active-set>

  We now turn to the convex quadratic program with inequality
  constraints,
  $ min {f(x) = 1/2 x^T Q x + q^T x : A x <= b}, $ <eq:as-qp>
  with $Q$ symmetric positive semidefinite (this is @eq:du-qp, without
  assuming $Q$ positive definite). The multipliers of inequality
  constraints are called $lambda$, not $mu$, and the difference is not
  only in the name: they must satisfy $lambda >= 0$. When we solved
  @eq:as-kkt-system, any value of $mu$ was acceptable. Now we must also
  check that the multipliers have the right sign, and complementary
  slackness, the nonlinear part of the KKT conditions, comes back.

  === Guessing the active set

  Suppose that someone told us which constraints are active at an
  optimal solution $x^*$. Then the problem would be easy. We would
  impose these constraints as equalities, ignore all the others, and
  solve the resulting equality-constrained problem @eq:as-eqp, which is
  a linear system. Of course, we do not know the active set at $x^*$:
  to know it we would need $x^*$, which is what we are looking for.

  We have seen this situation before, and the general recipe is always
  the same. We pretend to know the unknown object: we make a guess, do
  what we would do if the guess were right, and then check the result.
  If the check succeeds, we are done. If it fails, we need a way to see
  what is wrong and to improve the guess. For quadratic programs, both
  the check and the repair turn out to be simple.

  #definition(title: "Working set")[
    At iteration $k$ of an active-set method, the _working set_
    $W_k subset.eq {1, dots, m}$ is the current guess of the set of
    constraints that are active at the solution. The working set always
    satisfies $W_k subset.eq cal(A)(x_k)$, that is, all the constraints
    in it are active at the current iterate $x_k$.
  ] <def:as-working-set>

  The working set is usually the active set of the iterate, but it can
  be smaller: we will sometimes remove a constraint from $W_k$ while it
  is still active at $x_k$.

  For a given working set $W$ we solve the _equality-constrained
  subproblem_
  $ min {f(x) : a_i^T x = b_i "for" i in W}, $ <eq:as-subproblem>
  in which the constraints outside $W$ are simply ignored. By
  @prop:as-eqp-kkt this is a linear system. Its solution
  $overline(x)$ comes with multipliers $lambda_i$, $i in W$, such that
  $ Q overline(x) + q + sum_(i in W) lambda_i a_i = 0. $ <nonum-eq>

  We need a feasible starting point $x_0$ (for boxes this is trivial,
  see @sec:as-bcqp). Note that such a point also proves that the
  polyhedron is not empty, which in general we do not know in advance.
  We set $W_0 = cal(A)(x_0)$. At iteration $k$ we solve the subproblem
  with the working set $W_k$, obtaining $overline(x)_k$ and its
  multipliers. The point $overline(x)_k$ satisfies the constraints in
  $W_k$, but we know nothing about the others. There are two cases.

  === Case 1: the subproblem solution is feasible

  If $overline(x)_k$ satisfies all the constraints, we move there:
  $x_(k+1) = overline(x)_k$. Now we look at the multipliers.

  If $lambda_i >= 0$ for all $i in W_k$, we have found an optimal
  solution. Indeed, give the multiplier $lambda_i = 0$ to every
  constraint outside $W_k$. Then all the KKT conditions hold: the point
  is feasible; the gradient condition holds, because the new zero
  multipliers do not change the sum; all multipliers are nonnegative;
  and complementary slackness holds, because every constraint in $W_k$
  holds with equality and every other constraint has a zero multiplier.
  Since the problem is convex, the KKT conditions prove global
  optimality (@thm:co-kkt-sufficient).

  If instead some multiplier is negative, say $lambda_j < 0$, the guess
  was wrong: we insisted that constraint $j$ be active, and the
  negative sign says that this is a bad idea. We remove $j$ from the
  working set, $W_(k+1) = W_k without {j}$, and keep the point. Without
  the constraint $j$, the solution of the next subproblem may violate
  it, but this is not a problem, as Case 2 shows. If several
  multipliers are negative, we remove one of them; a common choice is
  the most negative one.#extra

  The removal is the key to the whole method, because it guarantees
  progress: the next subproblem has a strictly better solution.

  #lemma(title: "Dropping a constraint with a negative multiplier")[
    Let $overline(x)$ solve the subproblem @eq:as-subproblem for the
    working set $W$, whose rows $a_i^T$, $i in W$, are linearly
    independent, and let $lambda_j < 0$ for some $j in W$. Then there is
    a direction $d$ such that $a_i^T d = 0$ for $i in W without {j}$,
    $a_j^T d < 0$ and $nabla f(overline(x))^T d < 0$. In particular, the
    subproblem with the working set $W without {j}$ has a strictly
    smaller optimal value than $f(overline(x))$.
  ] <lem:as-drop>

  #proof(extra: true)[
    The idea is to find a direction that keeps all the other
    constraints of $W$ as equalities and moves strictly inside the
    constraint $j$. Since the rows $a_i^T$, $i in W$, are linearly
    independent, the system $a_i^T d = 0$ for $i != j$, $a_j^T d = -1$
    has a solution $d$. From the subproblem,
    $nabla f(overline(x)) = Q overline(x) + q = -sum_(i in W) lambda_i
    a_i$, so
    $ nabla f(overline(x))^T d = -sum_(i in W) lambda_i a_i^T d
      = -lambda_j a_j^T d = lambda_j < 0. $ <nonum-eq>
    So $d$ is a descent direction (@def:nm-descent-direction). The points
    $overline(x) + t d$ satisfy $a_i^T x = b_i$ for $i in W without {j}$,
    so they are feasible for the new subproblem, and for small $t > 0$
    they have $f(overline(x) + t d) < f(overline(x))$. The optimal value
    of the new subproblem is therefore smaller than $f(overline(x))$.
  ]

  In words, a negative multiplier says that the constraint $j$ is
  "pushing the wrong way": the objective wants to move to the feasible
  side of the constraint, and the constraint holds it back for no
  reason. Releasing it lets the objective decrease. If the new solution
  were equal to the old one, the method could cycle, removing and adding
  the same constraint forever; the lemma excludes this.

  === Case 2: the subproblem solution is infeasible

  If $overline(x)_k$ violates some constraint, we use it to find a
  direction of improvement. The current point $x_k$ satisfies the
  constraints in $W_k$ as equalities, so it is feasible for the
  subproblem, and $overline(x)_k$ is the best point of the subproblem.
  So $f(overline(x)_k) <= f(x_k)$. Consider the direction
  $d_k = overline(x)_k - x_k$. Since $f$ is convex, along the segment
  from $x_k$ to $overline(x)_k$ we have
  $f(x_k + alpha d_k) <= (1 - alpha) f(x_k) + alpha f(overline(x)_k)$
  for $alpha in [0, 1]$, so the objective does not increase, and it
  decreases strictly if $f(overline(x)_k) < f(x_k)$. The longer the
  step, the better. But we cannot go all the way to $overline(x)_k$,
  which is infeasible: we stop at the boundary of the polyhedron.

  #figure(diagram(length: 1.2cm, {
    import cetz.draw: *
    let xk = (1, 0)
    let xbar = (5, 0)
    let xnew = (4, 0)
    line((0, 0), (4, 0), (4, 1), (3, 2.5), (0, 2.5), close: true,
      stroke: fig-colors.muted + 0.8pt, fill: fig-fill(fig-colors.muted))
    line((4, 0), (6.3, 0), stroke: (paint: fig-colors.muted,
      dash: "dashed"))
    circle((5, 1.2), radius: (2.4, 1.2),
      stroke: fig-colors.secondary + 0.6pt)
    circle((5, 1.2), radius: (1.2, 0.6),
      stroke: fig-colors.secondary + 0.6pt)
    fig-point((5, 1.2), color: fig-colors.secondary)
    fig-vector(xk, xnew, label: $x_k + overline(alpha) d_k$,
      label-anchor: "north-east")
    line(xnew, xbar, stroke: (paint: fig-colors.primary, dash: "dotted"))
    fig-point(xk, label: $x_k$, color: fig-colors.primary,
      label-anchor: "north")
    fig-point(xbar, label: text(fill: fig-colors.secondary,
      $overline(x)_k$), color: fig-colors.secondary,
      label-anchor: "north-west")
    content((0.6, 0), text(fill: fig-colors.muted, $a_3$),
      anchor: "north")
    line((4, 1), (4.667, 0), stroke: (paint: fig-colors.muted,
      dash: "dotted"))
    content((4, 0.5), text(fill: fig-colors.muted, $a_5$),
      anchor: "east")
    content((3.5, 1.75), text(fill: fig-colors.muted, $a_7$),
      anchor: "south-west")
    content((0, 1.25), text(fill: fig-colors.muted, $a_1$),
      anchor: "east")
  }), caption: [One step of the active-set method. The point $x_k$ lies
    on the constraint $a_3$, which is the only one in the working set.
    The subproblem minimizes $f$ (level sets in red) on the dashed
    line, and its solution $overline(x)_k$ is where the lowest level set
    touches the line, outside the polyhedron. Moving from $x_k$ towards
    $overline(x)_k$, the first constraint we hit is $a_5$; the
    constraint $a_7$ would stop us later (dotted extension), and the
    constraint $a_1$ never, because we move away from it.]) <fig:as-step>

  How long can the step be? We need
  $a_i^T (x_k + alpha d_k) <= b_i$, that is,
  $alpha thin a_i^T d_k <= b_i - a_i^T x_k$, for every $i$. The
  right-hand side is nonnegative, because $x_k$ is feasible, and
  $alpha >= 0$. If $a_i^T d_k <= 0$, the condition holds for every
  $alpha >= 0$: moving along $d_k$ the constraint stays satisfied, or
  even becomes "more satisfied". Only the constraints with
  $a_i^T d_k > 0$ limit the step, each to
  $alpha <= (b_i - a_i^T x_k) \/ (a_i^T d_k)$. All of them must hold,
  so the step is the smallest of these bounds:
  $ overline(alpha)_k = min { (b_i - a_i^T x_k) / (a_i^T d_k) :
    i in.not W_k, thick a_i^T d_k > 0 }. $ <eq:as-ratio>
  This computation is called the _ratio test_. The constraints in
  $W_k$ do not appear, because $a_i^T d_k = 0$ for them: both $x_k$
  and $overline(x)_k$ satisfy them as equalities. Moreover
  $overline(alpha)_k < 1$: some constraint $i$ is violated at
  $overline(x)_k$, so $a_i^T d_k = a_i^T overline(x)_k - a_i^T x_k
  > b_i - a_i^T x_k >= 0$, and its ratio is smaller than $1$.#extra

  We set $x_(k+1) = x_k + overline(alpha)_k d_k$. The index $i_k$ that
  attains the minimum in @eq:as-ratio is a _blocking constraint_: it was
  not in the working set, and it is active at $x_(k+1)$. We add it:
  $W_(k+1) = W_k union {i_k}$. @fig:as-step shows the situation:
  among the constraints with $a_i^T d_k > 0$, the one that stops us
  first wins, even if another one alone would allow a longer step.

  #important-box[
    The ratio test @eq:as-ratio is the largest step that keeps the
    iterate feasible. Only constraints with $a_i^T d > 0$ (strictly)
    count, because only those get closer to being violated; the step is
    the minimum of their individual bounds, and the constraint that
    attains it enters the working set.
  ]

  === The algorithm

  Putting the two cases together: when the subproblem solution is
  infeasible, the iterate moves and the working set grows by one
  constraint; when it is feasible, either the method stops or the
  working set shrinks by one constraint.

  #algorithm(title: "Primal active-set method for convex QP")[
    Input: a feasible point $x_0$ of @eq:as-qp; $W_0 = cal(A)(x_0)$.
    + For $k = 0, 1, 2, dots$: solve the subproblem @eq:as-subproblem with working set $W_k$, obtaining $overline(x)_k$ and multipliers $lambda_i$, $i in W_k$.
    + If $overline(x)_k$ is feasible, set $x_(k+1) = overline(x)_k$. If $lambda_i >= 0$ for all $i in W_k$, stop: $x_(k+1)$ is optimal. Otherwise pick $j in W_k$ with $lambda_j < 0$ and set $W_(k+1) = W_k without {j}$.
    + Otherwise set $d_k = overline(x)_k - x_k$, compute $overline(alpha)_k$ by the ratio test @eq:as-ratio with minimizing index $i_k$, and set $x_(k+1) = x_k + overline(alpha)_k d_k$, $W_(k+1) = W_k union {i_k}$.
  ] <alg:as-primal>

  This method is different from all the iterative methods of the
  previous chapters. Those methods build a sequence that converges to a
  solution: they get there only in the limit, after infinitely many
  steps. The active-set method, instead, stops after a finite number of
  iterations with the exact solution (up to rounding errors). The reason
  is that the objective is quadratic: once the working set is right,
  the subproblem gives the exact optimal solution in one linear solve.
  All the work is in finding the right working set, and there are only
  finitely many candidates. The method never uses the same working set
  twice, because the objective keeps decreasing, so it must stop.

  #theorem(title: "Finite termination")[
    Let $Q$ be positive definite, and assume that the rows of every
    working set are linearly independent and that every step
    $overline(alpha)_k$ computed in Case 2 is positive. Then
    @alg:as-primal stops after finitely many iterations at the optimal
    solution of @eq:as-qp.
  ] <thm:as-finite>

  #proof(extra: true)[
    The strategy is to show that a working set for which the method
    reaches the subproblem solution can never come back. Call
    iteration $k$ a _Case 1 iteration_ if $overline(x)_k$ is feasible.
    Then $x_(k+1)$ is the minimizer of $f$ on the affine set
    ${x : a_i^T x = b_i, thick i in W_k}$, which is unique because $Q$ is
    positive definite.

    First, $f(x_k)$ never increases, by the convexity argument of
    Case 2 and because Case 1 moves to the subproblem minimizer, which
    is at least as good as $x_k$. Second, after a Case 1 iteration that
    does not stop, $f$ decreases strictly before the next Case 1
    iteration. Indeed, by @lem:as-drop the next subproblem has a value
    strictly smaller than $f(x_(k+1))$, so its solution differs from
    $x_(k+1)$. If it is feasible, the method moves to it and $f$
    decreases. If not, the step is positive by assumption, and the
    convexity inequality of Case 2 with
    $f(overline(x)) < f(x_(k+1))$ shows that $f$ decreases strictly.

    Now suppose that the working set $W$ of a Case 1 iteration $k$
    appears again at a later Case 1 iteration $l > k$. Both iterations
    move to the same point, the unique minimizer on the same affine set,
    so $f(x_(l+1)) = f(x_(k+1))$. This contradicts the strict decrease
    between them. So the working sets of Case 1 iterations are all
    different, and there are at most $2^m$ of them.

    Finally, Case 1 iterations cannot be too rare. Each Case 2
    iteration adds a constraint to the working set, and the rows of a
    working set are independent, so there are at most $n$ Case 2
    iterations in a row: with $n$ independent active rows the subproblem
    has the single feasible point $x_k$, which is feasible, and the next
    iteration is of Case 1. So the total number of iterations is finite,
    and the method can only stop in Case 1, at an optimal point.
  ]

  The hypotheses of the theorem exclude some degenerate situations,
  which practical codes handle with extra rules.#extra If more than one
  constraint attains the minimum in the ratio test, or a constraint is
  active at $x_k$ without being in $W_k$, the step $overline(alpha)_k$
  can be zero; then the objective does not decrease, and a careless
  implementation can cycle through a sequence of working sets.#extra
  When $Q$ is only positive semidefinite, a subproblem may be unbounded
  below; then it has no solution, but it gives a direction along which
  $f$ goes to $-oo$. This is good news rather than bad news: we follow
  that direction, and the objective decreases until the first
  constraint stops us, exactly as in the ratio test.

  How many iterations are needed? The number of possible working sets
  grows exponentially with $m$, and in theory the method can visit an
  exponential number of them. In practice this does not happen: the
  number of iterations is usually comparable to the number of
  constraints active at the solution, as we will see in
  @sec:as-practice. The same idea works for a non-quadratic convex
  objective, but then the subproblem @eq:as-subproblem is no longer a
  linear system: it is a general equality-constrained problem, which we
  can solve, for instance, by eliminating variables and applying the
  gradient method or Newton's method to the reduced problem.

  #important-box[
    The primal active-set method keeps the iterates feasible, guesses
    which constraints are active at the solution, and repairs the guess
    in two ways: an infeasible subproblem solution adds a blocking
    constraint (ratio test), and a negative multiplier removes a
    constraint. Because the objective decreases and the subproblem
    solution is exact, no working set is repeated and the method stops
    after finitely many iterations.
  ]

  == Box-Constrained Quadratic Programs <sec:as-bcqp>

  A general algorithm can be simplified a lot when the problem has a
  special structure, and a good implementation should always be
  tailored to the problem at hand. We now apply the active-set method
  to the _box-constrained quadratic program_ (BCQP)
  $ min {f(x) = 1/2 x^T Q x + q^T x : 0 <= x <= u}, $ <eq:as-bcqp>
  with $Q$ symmetric positive definite and $u in RR^n$, $u > 0$. A box is
  a very special polyhedron: each of its constraints, $x_i <= u_i$ or
  $-x_i <= 0$, has exactly one nonzero coefficient.

  The form @eq:as-bcqp is not restrictive. A general box
  $l <= x <= u$ with $l_i = u_i$ fixes the variable $x_i$, which can be
  removed from the problem; so we may assume $l < u$. With the change
  of variables $x = l + y$ the constraints become
  $0 <= y <= u - l$, and the objective becomes
  $1/2 y^T Q y + (q + Q l)^T y$ plus a constant. So the lower bounds can
  always be taken equal to zero.

  === Fixed and free variables

  In a box, a constraint is active in only two ways: a variable sits at
  its lower bound $0$ or at its upper bound $u_i$, and not both, since
  $0 < u_i$. So every variable is in one of three situations, and we
  split the indices into three sets: $L$, the variables at the lower
  bound; $U$, the variables at the upper bound; and $F$, the _free_
  variables, strictly between the bounds. The working set is $L union U$.

  To impose the constraints of the working set as equalities means to
  fix the variables: $x_L = 0$ and $x_U = u_U$. The constraints on the
  free variables are not in the working set, so the subproblem ignores
  them. Therefore the subproblem @eq:as-subproblem becomes an
  _unconstrained_ quadratic problem in the free variables only, which is
  smaller than the original problem. Partition $Q$ and $q$ according to
  $F$ and $U$. With $x_L = 0$ the variables in $L$ disappear, and the
  terms that contain only $x_U = u_U$ are constant, so they do not matter
  for the minimization. What remains is
  $1/2 x_F^T Q_(F F) x_F + (q_F + Q_(F U) u_U)^T x_F$, whose minimizer
  solves
  $ Q_(F F) x_F = -(q_F + Q_(F U) u_U). $ <eq:as-bcqp-sub>
  The Hessian is the submatrix of $Q$ for the free variables, which is
  positive definite, and the fixed variables only change the linear
  term. Choosing the lower bound $0$ pays off here: the variables in $L$
  do not appear at all.

  The starting point is also easy. Any point of the box will do; a
  natural choice is its center, $x_0 = u \/ 2$. All the variables are
  then strictly inside the box, the working set is empty, and the first
  subproblem is the unconstrained minimization of $f$.

  === The multipliers are in the gradient

  The method needs the multipliers of the constraints in the working
  set, but in @eq:as-bcqp-sub we have eliminated those constraints, and
  no multiplier appears. The multipliers are still there, hidden in the
  gradient $nabla f(x) = Q x + q$.

  #figure(diagram(length: 1.2cm, {
    import cetz.draw: *
    for (dx, sgn) in ((0, 1), (4.2, -1)) {
      rect((dx, 0), (dx + 2.5, 1.8), stroke: fig-colors.muted + 0.8pt,
        fill: fig-fill(fig-colors.muted))
      let p = (dx + 2.5, 0.9)
      fig-vector(p, (dx + 2.5 + sgn * 1.0, 0.9), label: $-nabla f$,
        color: if sgn == 1 { fig-colors.primary }
          else { fig-colors.secondary },
        label-anchor: if sgn == 1 { "south-west" } else { "south-east" })
      fig-point(p, label: $overline(x)$, label-anchor: "north-west")
      content((dx + 2.5, 0), $u_1$, anchor: "north")
    }
  }), caption: [A box in the plane, with $x_1$ at its upper bound $u_1$
    and $x_2$ free. The gradient is orthogonal to the side $x_1 = u_1$.
    Left: the anti-gradient points out of the box, so we would like to
    increase $x_1$ but we cannot; the point is optimal. Right: the
    anti-gradient points into the box, so keeping $x_1$ at $u_1$ is a
    mistake: the multiplier is negative, and $x_1$ must be freed.])
    <fig:as-bcqp-gradient>

  Consider @fig:as-bcqp-gradient. At the solution $overline(x)$ of the
  subproblem, the gradient is zero in the free components
  (by @eq:as-bcqp-sub), so it is orthogonal to the active side of the
  box. It can point in two opposite directions. If the anti-gradient
  points out of the box, the objective would like to increase $x_1$, but
  $x_1$ is already at its upper bound, so nothing can be gained: the
  point is optimal. If the anti-gradient points into the box, the
  objective would like to decrease $x_1$, which is allowed; it was a
  mistake to keep $x_1$ fixed at $u_1$, and we must free it.

  Formally, write the upper bounds as $x_i - u_i <= 0$, with
  multipliers $lambda_i^u$, and the lower bounds as $-x_i <= 0$, with
  multipliers $lambda_i^l$. The gradient of these constraints is $e_i$
  and $-e_i$, so the gradient condition reads
  $nabla f(x) + sum_(i in U) lambda_i^u e_i - sum_(i in L)
  lambda_i^l e_i = 0$. Looking at it component by component,
  $ lambda_i^u = -(nabla f(x))_i "for" i in U, quad
    lambda_i^l = (nabla f(x))_i "for" i in L, quad
    (nabla f(x))_i = 0 "for" i in F. $ <eq:as-bcqp-multipliers>
  So there is no need to compute multipliers: the signs of the gradient
  entries tell us everything. A variable at its upper bound is fine if
  $(nabla f(x))_i <= 0$ (the objective would like it to increase) and
  must be freed if $(nabla f(x))_i > 0$. A variable at its lower bound
  is fine if $(nabla f(x))_i >= 0$ and must be freed if
  $(nabla f(x))_i < 0$ (the objective would like it to increase). If all
  the fixed variables are fine, the point is globally optimal.

  The ratio test also becomes simpler. For a direction $d$ from a
  feasible $x$, a free variable with $d_i > 0$ moves towards its upper
  bound and allows the step $(u_i - x_i) \/ d_i$; a free variable with
  $d_i < 0$ moves towards $0$ and allows the step $x_i \/ (-d_i)$. The
  step is the minimum of all these values, and the variables that
  attain it become fixed at the bound they hit.

  #algorithm(title: "Active-set method for box-constrained QP")[
    Input: $Q$ positive definite, $q$, $u > 0$. Set $x_0 = u \/ 2$, $L = U = emptyset$, $F = {1, dots, n}$.
    + For $k = 0, 1, 2, dots$: set $overline(x)_L = 0$, $overline(x)_U = u_U$, and compute $overline(x)_F$ by solving @eq:as-bcqp-sub.
    + If $0 <= overline(x) <= u$: set $x_(k+1) = overline(x)$ and compute $nabla f(x_(k+1)) = Q x_(k+1) + q$. If some $i in L$ has $(nabla f)_i < 0$, or some $i in U$ has $(nabla f)_i > 0$, move one such $i$ to $F$. Otherwise stop: $x_(k+1)$ is optimal.
    + Otherwise set $d = overline(x) - x_k$; compute the step $overline(alpha) = min({(u_i - x_(k,i)) \/ d_i : i in F, d_i > 0} union {x_(k,i) \/ (-d_i) : i in F, d_i < 0})$; set $x_(k+1) = x_k + overline(alpha) d$, and move the blocking variables from $F$ to $U$ or $L$.
  ] <alg:as-bcqp>

  #example(title: "A run in two dimensions", extra: true)[
    Take
    $ Q = mat(2, 1; 1, 1), quad q = vec(3, 0), quad u = vec(2, 1), $
    <nonum-eq>
    so that $f(x) = x_1^2 + x_1 x_2 + 1/2 x_2^2 + 3 x_1$, and $Q$ is
    positive definite (its determinant is $1$ and its trace $3$).

    We start at the center $x_0 = (1, 0.5)$, with $f(x_0) = 4.625$ and
    all variables free. The first subproblem is unconstrained, and
    $overline(x) = -Q^(-1) q = (-3, 3)$, which is outside the box. The
    direction is $d = (-4, 2.5)$. The variable $x_1$ decreases and
    allows the step $1 \/ 4 = 0.25$; the variable $x_2$ increases and
    allows $(1 - 0.5) \/ 2.5 = 0.2$. So $overline(alpha) = 0.2$,
    $x_1 = (0.2, 1)$ with $f(x_1) = 1.34$, and $x_2$ is fixed at its
    upper bound: $U = {2}$.

    Now only $x_1$ is free. By @eq:as-bcqp-sub,
    $2 x_1 = -(3 + 1 dot.op 1)$, so $overline(x) = (-2, 1)$, again
    outside the box. The direction is $d = (-2.2, 0)$, the step is
    $0.2 \/ 2.2 = 1 \/ 11$, and $x_2 = (0, 1)$ with $f(x_2) = 0.5$; now
    $L = {1}$, $U = {2}$ and no variable is free.

    With no free variable, $overline(x) = x_2$ is feasible, and we check
    the gradient $nabla f(x_2) = Q x_2 + q = (4, 1)$. The variable $x_1$
    is at its lower bound with $(nabla f)_1 = 4 >= 0$: fine. The
    variable $x_2$ is at its upper bound with $(nabla f)_2 = 1 > 0$: the
    objective would like to decrease it, so we free it, $U = emptyset$.
    The next subproblem is $1 dot.op x_2 = -(0 + 0)$, so
    $overline(x) = (0, 0)$, which is feasible. Its gradient is
    $(3, 0)$: zero in the free component, and nonnegative for $x_1$ in
    $L$. So $x^* = x_3 = (0, 0)$ is optimal, with $f(x^*) = 0$ and
    multiplier $lambda_1^l = 3$ by @eq:as-bcqp-multipliers. This is easy
    to confirm directly: on the box both variables are nonnegative, so
    every term of $f$ is nonnegative. The values $4.625$, $1.34$, $0.5$,
    $0$ decrease at every move, as they must.
  ] <ex:as-bcqp>

  #figure(diagram(length: 1.4cm, {
    import cetz.draw: *
    rect((0, 0), (2, 1), stroke: fig-colors.muted + 0.8pt,
      fill: fig-fill(fig-colors.muted))
    fig-axes((-3.5, -0.4), (2.8, 3.5))
    line((1, 0.5), (-3, 3), stroke: (paint: fig-colors.secondary,
      dash: "dashed"))
    line((0.2, 1), (-2, 1), stroke: (paint: fig-colors.secondary,
      dash: "dashed"))
    fig-point((-3, 3), label: text(fill: fig-colors.secondary,
      $-Q^(-1) q$), color: fig-colors.secondary, label-anchor: "west")
    fig-point((-2, 1), color: fig-colors.secondary)
    fig-vector((1, 0.5), (0.2, 1))
    fig-vector((0.2, 1), (0, 1))
    fig-vector((0, 1), (0, 0))
    fig-point((1, 0.5), label: $x_0$, label-anchor: "north-west")
    fig-point((0.2, 1), label: $x_1$, label-anchor: "south-west")
    fig-point((0, 1), label: $x_2$, label-anchor: "north-east")
    fig-point((0, 0), label: $x_3 = x^*$, label-anchor: "north-west")
  }), caption: [The run of @ex:as-bcqp on the box
    $[0, 2] times [0, 1]$ (grey). The dashed red segments point to the
    subproblem solutions $-Q^(-1) q = (-3, 3)$ and $(-2, 1)$, both
    outside the box; the ratio test stops the iterate at the boundary
    (blue arrows). At $x_2$ the gradient test frees $x_2$, and the last
    move reaches the optimum $x^* = (0, 0)$.]) <fig:as-bcqp-run>

  == The Method in Practice <sec:as-practice>

  === Generating test problems

  To study how an algorithm behaves, we need test problems, and random
  generators make it easy to produce many of them. But purely random
  data are not enough: a good generator is random and, at the same
  time, controls the properties of the problem that may change the
  behaviour of the algorithm. For box-constrained quadratic programs
  these properties are whether $Q$ is positive definite or singular, how
  ill-conditioned $Q$ is (the condition number $kappa(Q)$, as for the
  gradient method in @sec:gm-convergence), and how many constraints are
  active at the solution.

  The last property cannot be set directly, but there is a reasonable
  proxy: the unconstrained minimizer $-Q^(-1) q$ of $f$. If one of its
  components is far outside the interval $[0, u_i]$, it is very likely
  that this variable is at a bound in the solution of the constrained
  problem. For instance, if the unconstrained minimizer wants
  $x_i = 10 thin 000$ and $u_i = 10$, it is hard to imagine an optimal
  solution with $x_i$ different from $10$. A generator can use this as
  follows. It chooses $Q$ and $u$ at random, and then uses $q$, which
  is still free, to place the unconstrained minimizer: for each variable
  it decides at random whether it should be at a bound, and at which
  one, and it chooses $q$ so that the corresponding component of
  $-Q^(-1) q$ lies outside the box on that side. The estimate is not
  precise, but it works reasonably well: in the experiments below,
  asking for $40%$ of active constraints gave $53%$, and asking for
  $90%$ gave $82%$.

  To check an implementation, it is good practice to solve the same
  problems with an independent, well-tested solver and to compare the
  optimal values.

  === What determines the number of iterations

  In a run with $n = 10$, about $40%$ of the variables expected at a
  bound, $Q$ positive definite but badly conditioned (largest eigenvalue
  about $10^4$, about a thousand times the smallest), the method starts
  from the center of the box with an empty working set. At almost every
  iteration the subproblem solution is infeasible, and one variable is
  fixed at its lower or upper bound. Then, at a feasible subproblem
  solution, the gradient test reveals that one variable fixed at its
  upper bound should decrease; it is freed, and the next solution is
  optimal. With $n = 100$ the picture is the same: the working set grows
  by about one variable per iteration until it contains a little more
  than fifty variables, and then the solution is optimal.

  Two observations explain the behaviour. First, the conditioning of
  $Q$ does not matter. Running the same experiment with better and
  better conditioned matrices gives essentially the same iterations.
  This is very different from the gradient method (@sec:gm-convergence):
  the active-set method does not approach the solution by an iterative
  process whose speed depends on the eigenvalues, it solves a linear
  system exactly. Second, the number of variables at a bound in the
  solution matters a lot. The method starts from an empty working set
  and adds one constraint per iteration, so the more constraints are
  active at the solution, the more iterations it needs. At the other
  extreme, if the solution is inside the box, the first unconstrained
  subproblem already gives it: one iteration, even with a condition
  number of $10^4$.

  The number of iterations also depends on the starting point. The
  center of the box is natural, but it is not obviously the best
  choice: a starting point with many variables already at the right
  bound would save many iterations.

  #important-box[
    The number of iterations of the active-set method depends on the
    number of constraints active at the solution (and on the starting
    point), not on the conditioning of $Q$. When the solution has few
    active constraints, the method is very fast; when it has many, it
    pays roughly one iteration for each of them.
  ]

  === The cost of an iteration

  Each iteration solves the system @eq:as-bcqp-sub, whose matrix
  $Q_(F F)$ is symmetric positive definite and, in typical applications,
  dense. The natural tool is the Cholesky factorization
  (@sec:ls-symmetric), which costs about $1/3 abs(F)^3$ flops. At the
  beginning $F$ contains all the variables, so an iteration costs
  $O(n^3)$; the cost decreases as variables become fixed, but it stays
  high.

  The key remark is that consecutive matrices are almost equal. From
  one iteration to the next, one variable enters or leaves $F$, so
  $Q_(F F)$ gains or loses one row and one column. Instead of computing
  a new factorization from scratch, we can _update_ the previous one
  in $O(n^2)$ operations. Then every iteration costs $O(n^2)$ instead of
  $O(n^3)$: the update plus two triangular solves
  (@prop:ls-cost-triangular). For small problems a library solver may
  still be faster, but as $n$ grows the updated factorization wins.

  For the case where a variable is added, the update is easy to
  derive.#extra If $M = R^T R$ with $R$ upper triangular, and the new
  matrix is obtained by appending a row and a column, then
  $ mat(M, c; c^T, gamma) = mat(R^T, 0; r^T, delta)
    mat(R, r; 0, delta) quad "with" quad R^T r = c, quad
    delta = sqrt(gamma - r^T r). $ <nonum-eq>
  Computing $r$ is one forward substitution, about $n^2$ flops, and
  $delta$ is real because the new matrix is positive definite. Removing
  a row and a column from the middle of the matrix destroys the
  triangular structure of $R$, which can be restored by a sequence of
  plane rotations, again in $O(n^2)$ operations.#extra
]
