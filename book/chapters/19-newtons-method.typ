#import "../lib.typ": *

#let chapter-abstract = [
  The gradient method is slow when the Hessians are ill-conditioned,
  and no choice of the step can fix this: the weak point is the
  direction. This chapter first shows that the anti-gradient is not
  special. By Zoutendijk's theorem, any descent direction whose angle
  with the anti-gradient stays away from 90 degrees gives a convergent
  method, provided the steps satisfy the Armijo and Wolfe conditions.
  The natural better direction comes from the second-order model of
  the function: Newton's method moves to the minimum of this model,
  which gives both a direction and a step. When the Hessian is
  positive definite, the Newton direction is a descent direction with
  a controlled angle, so a line search makes the method globally
  convergent. Near a minimum with positive definite Hessian, the unit
  step is accepted and the convergence is quadratic. Experiments show
  both the power and the local nature of the method.
]

#chapter(title: "Newton's Method", abstract: chapter-abstract,
  toc: true)[
  == Choosing Better Directions <sec:nm-directions>

  In the previous chapter we chose the step along the anti-gradient
  in many ways: exact and approximate line searches, Armijo--Wolfe and
  backtracking line searches, fixed steps. None of them helps much when
  the Hessian is ill-conditioned. On a quadratic function of two
  variables whose Hessian has condition number $100$, a mild value in
  practice, even the exact line search needs hundreds of iterations
  (@tab:ls-fixed-steps), and on the Rosenbrock function the gradient
  method crawls along a narrow valley
  (@sec:ls-conditioning-practice). This is not a weakness of the line
  search: the rate of the gradient method is tied to the condition
  number of the Hessian, and no step size can change that. To do
  better, we must change the other ingredient of the method, the
  direction.

  What does the anti-gradient give us? First of all, it is a direction
  along which $f$ decreases.

  #definition(title: "Descent direction")[
    Let $f: RR^n -> RR$ be differentiable at $x$ with
    $nabla f(x) != 0$. A vector $d in RR^n$ is a _descent direction_
    for $f$ at $x$ if $nabla f(x)^T d < 0$. The angle $theta$ between
    $d$ and the anti-gradient $-nabla f(x)$ is given by
    $ cos theta = (-nabla f(x)^T d) / (norm(nabla f(x)) norm(d)). $
    <eq:nm-cos>
  ] <def:nm-descent-direction>

  The derivative of the tomography $phi(alpha) = f(x + alpha d)$ at
  $0$ is $phi'(0) = nabla f(x)^T d$ (@eq:mv-directional-gradient). So
  $d$ is a descent direction exactly when $phi'(0) < 0$, that is, when
  $f$ decreases for small steps along $d$. In terms of the angle, this
  means $cos theta > 0$, or $theta < 90$ degrees: the direction forms
  an acute angle with the anti-gradient. The anti-gradient itself has
  $theta = 0$ and $phi'(0) = -norm(nabla f(x))^2$.

  Look back at the convergence proofs of the previous chapter
  (@sec:ls-armijo, @sec:ls-smooth). The
  gradient enters them only through $phi'_k (0) = -norm(g_k)^2$, and
  what matters there is that $phi'_k (0)$ is negative and large in
  absolute value when the gradient is large. In other words, the
  derivative along the direction is linked to how far we are from a
  stationary point. Any direction with this property would serve as
  well.

  To see this, consider a deliberately odd choice: turn the
  anti-gradient by 45 degrees. That is, take as $d_k$ any vector with
  $norm(d_k) = norm(g_k)$ that forms an angle of 45 degrees with
  $-g_k$; for $n >= 2$ there are infinitely many, and each can be
  obtained by multiplying $-g_k$ by a suitable rotation matrix. Then
  $phi'_k (0) = g_k^T d_k = -norm(g_k)^2 cos 45 degree$. Every
  argument of the previous chapter goes through as before, with an
  extra factor $cos 45 degree approx 0.71$ in some places: the method
  still converges, and at essentially the same speed. Nothing is
  special about 45 degrees; any fixed angle works, except 90 degrees.
  At 90 degrees the cosine is $0$, the direction is orthogonal to the
  gradient, $phi'_k (0) = 0$, and the method makes no progress. The
  following theorem makes this precise.

  #theorem(title: "Zoutendijk's theorem")[
    Let $f: RR^n -> RR$ be $L$-smooth and bounded below. Consider an
    iteration $x_(k+1) = x_k + alpha_k d_k$, where every $d_k$ is a
    descent direction at $x_k$ and every step $alpha_k$ satisfies the
    Armijo condition @eq:ls-armijo and the Wolfe condition
    @eq:ls-wolfe for the tomography
    $phi_k (alpha) = f(x_k + alpha d_k)$, for which
    $phi'_k (0) = g_k^T d_k$. Let $theta_k$ be the angle between $d_k$
    and $-g_k$. Then
    $ sum_(k=0)^infinity cos^2 theta_k norm(g_k)^2 < infinity. $
    <eq:nm-zoutendijk>
  ] <thm:nm-zoutendijk>

  #proof(extra: true)[
    The idea is to repeat the argument of @thm:ls-step-bounds for a
    general direction: the Wolfe condition gives a lower bound on the
    step, and the Armijo condition turns it into a guaranteed
    decrease. The Wolfe condition says
    $g_(k+1)^T d_k >= m_2 g_k^T d_k$, so
    $ (g_(k+1) - g_k)^T d_k >= (m_2 - 1) g_k^T d_k
      = (1 - m_2) abs(g_k^T d_k). $ <nonum-eq>
    By the Cauchy--Schwarz inequality and $L$-smoothness, the left side
    is at most $norm(g_(k+1) - g_k) norm(d_k) <= L alpha_k
    norm(d_k)^2$, because $x_(k+1) - x_k = alpha_k d_k$. Hence
    $alpha_k >= (1 - m_2) abs(g_k^T d_k) \/ (L norm(d_k)^2)$. The
    Armijo condition then gives
    $ f(x_(k+1)) <= f(x_k) - m_1 alpha_k abs(g_k^T d_k)
      <= f(x_k) - (m_1 (1 - m_2)) / L
      (g_k^T d_k)^2 / norm(d_k)^2
      = f(x_k) - (m_1 (1 - m_2)) / L cos^2 theta_k norm(g_k)^2, $
    <nonum-eq>
    where the last step uses @eq:nm-cos. Summing for
    $k = 0, dots, K - 1$, the left sides telescope:
    $m_1 (1 - m_2) \/ L sum_(k=0)^(K-1) cos^2 theta_k norm(g_k)^2
    <= f(x_0) - f(x_K) <= f(x_0) - inf f$. The right side does not
    depend on $K$, so the series converges.
  ]

  The theorem says that the terms $cos^2 theta_k norm(g_k)^2$ tend to
  zero, and even fast enough for their sum to be finite. Suppose the
  angles stay away from 90 degrees, that is, $cos theta_k >= c$ for
  some fixed $c > 0$. Then $c^2 norm(g_k)^2 <= cos^2 theta_k
  norm(g_k)^2 -> 0$, so $norm(g_k) -> 0$: the method converges, in the
  sense that the stopping test $norm(g_k) <= epsilon$ is eventually
  satisfied. The cosines may even tend to zero, provided they do so
  slowly enough that $sum_k cos^2 theta_k = infinity$ (for instance
  $cos^2 theta_k = 1 \/ (k+1)$). Then $norm(g_k)$ cannot stay above a
  fixed positive number, otherwise the series @eq:nm-zoutendijk would
  diverge; so $norm(g_k)$ comes arbitrarily close to $0$, and the
  stopping test is again eventually satisfied.

  #important-box[
    By Zoutendijk's theorem, the anti-gradient is not special. Any
    choice of descent directions whose angle with the anti-gradient
    does not approach 90 degrees, combined with Armijo--Wolfe steps,
    gives a convergent method for $L$-smooth functions that are
    bounded below. This leaves great freedom in choosing the
    direction; the real question is which direction makes the method
    faster.
  ]

  == Newton's Method <sec:nm-newton>

  The gradient method trusts the first-order model of $f$ at $x_k$:
  it moves in the direction where this model decreases fastest. But a
  first-order model is a linear function, which has no minimum, so it
  cannot say how far to go: the step is left to the line search. The
  second-order model @eq:mv-second-order-model approximates $f$ much
  better near $x_k$, and in one variable it gave Newton's method, much
  faster than the methods based on first-order information
  (@sec:ov-newton). We now do the same in $n$ variables.

  At the iterate $x_k$, write $g_k = nabla f(x_k)$ and
  $H_k = nabla^2 f(x_k)$. The second-order model is
  $ m_k (z) = f(x_k) + g_k^T (z - x_k)
    + 1 / 2 (z - x_k)^T H_k (z - x_k). $ <eq:nm-model>
  This is a quadratic function of $z$ with matrix $H_k$
  (@sec:lq-nonhomogeneous). In $n$ variables there are more ways for
  it to go wrong than in one. In one variable the second derivative is
  positive, negative or zero. Here $H_k$ may be singular, with one or
  many zero eigenvalues, or indefinite, with positive and negative
  eigenvalues; then the model is unbounded below and has no minimum.
  For now we assume the comfortable case: $H_k$ is positive definite,
  as happens for instance at every point when $f$ is strongly convex
  (@prop:ls-strong-convexity). Then $m_k$ is a strictly convex
  quadratic function with a unique minimum, and we take it as the next
  iterate.

  To find this minimum, we set the gradient of the model to zero. The
  constant $f(x_k)$ disappears, the linear term $g_k^T (z - x_k)$
  contributes $g_k$, and the quadratic term contributes
  $H_k (z - x_k)$, as for every quadratic function with symmetric
  matrix. So
  $ nabla m_k (z) = g_k + H_k (z - x_k) = 0
    quad <==> quad z = x_k - H_k^(-1) g_k. $ <nonum-eq>

  #definition(title: "Newton direction and Newton's method")[
    Let $f$ be twice differentiable at $x_k$, with
    $H_k = nabla^2 f(x_k)$ positive definite. The _Newton direction_
    at $x_k$ is
    $ d_k = -H_k^(-1) g_k, quad "that is, the solution of" quad
      H_k d_k = -g_k. $ <eq:nm-newton-direction>
    The _pure Newton method_ is the iteration
    $x_(k+1) = x_k + d_k$, that is, the step size is always
    $alpha_k = 1$.
  ] <def:nm-newton>

  The difference from the gradient method is striking. The
  anti-gradient is a direction without a length: the step size is
  left entirely to us. The second-order model has a minimum, so it
  gives both a direction and a step: go along $d_k$ with step exactly
  $1$. If the model were exact, that is, if $f$ were a quadratic
  function with positive definite matrix $Q$, then $m_k = f$ and the
  pure Newton method would reach the minimum $x^*$ in a single step,
  from any starting point, however ill-conditioned $Q$
  is.#extra @fig:nm-directions compares the two directions on such a
  function.

  #figure(diagram({
    import cetz.draw: *
    let s2 = calc.sqrt(2)
    let ell(sc) = range(0, 73).map(i => {
      let t = i * 5 * calc.pi / 180
      let a = 1.375 * sc * calc.cos(t)
      let b = 2.75 * sc * calc.sin(t)
      ((a + b) / s2, (b - a) / s2)
    })
    for sc in (0.33, 0.67, 1.0) {
      line(..ell(sc), close: true, stroke: fig-colors.muted)
    }
    fig-vector((2.0625, 0.6875), (0, 0))
    content((1.03, 0.34), text(fill: fig-colors.primary, $d_k$),
      anchor: "north", padding: 0.12)
    fig-vector((2.0625, 0.6875), (0, 1.375),
      label: $-nabla f(x_k)$, label-anchor: "south",
      color: fig-colors.secondary)
    fig-point((0, 0), label: $x^*$, label-anchor: "east")
    fig-point((2.0625, 0.6875), label: $x_k$, label-anchor: "west")
  }), caption: [Level sets of the quadratic function with
  $Q = mat(5, -3; -3, 5)$ (eigenvalues $8$ and $2$) and
  $q = [10, 5]^T$, drawn around its minimum $x^* = [-4.0625,
  -3.4375]^T$, and the two directions at the point
  $x_k = [-2, -2.75]^T$. The anti-gradient (red, scaled by $1 \/ 4$)
  is orthogonal to the level set through $x_k$ and misses the center
  by about 37 degrees. The Newton direction (blue) points straight at
  $x^*$, and the unit step along it lands exactly there.])
  <fig:nm-directions>

  In practice, $H_k^(-1)$ is never formed. The direction is computed
  by solving the linear system $H_k d_k = -g_k$, whose matrix is
  symmetric positive definite, with the Cholesky factorization
  (@def:cholesky). Each iteration therefore needs the gradient, the
  $n (n+1) \/ 2$ distinct entries of the Hessian, and about
  $n^3 \/ 3$ flops for the factorization, against $O(n)$ operations
  for the update of the gradient method.#extra The price of a better
  direction is a much more expensive iteration.

  === Another view: solving the optimality condition

  Newton's method is, at heart, a method for solving systems of
  nonlinear equations. A stationary point solves the system
  $nabla f(x) = 0$ of $n$ equations in $n$ unknowns. Replace the
  gradient by its first-order model at $x_k$. The Jacobian of the
  gradient is the Hessian (@eq:mv-jacobian), so this model is
  $nabla f(z) approx g_k + H_k (z - x_k)$. Setting it to zero gives
  again the linear system $H_k (z - x_k) = -g_k$: Newton's method
  finds where the linear approximation of the gradient vanishes and
  jumps there. This is exactly the root-finding view of the
  one-dimensional method, applied to $f'$ (@sec:ov-newton). It also
  explains why the pure method can fail: jumping to the zero of a
  linear approximation is only reliable when the approximation is
  good, that is, near the solution.

  == Globalizing Newton's Method <sec:nm-global>

  In one variable we saw that the pure Newton method is not globally
  convergent: from a poor starting point it may jump far away, or
  converge to a maximum (@ex:ov-newton). In $n$ variables, with a
  positive definite Hessian, the cure is simple, and Zoutendijk's
  theorem tells us why.

  First, the Newton direction is a descent direction. Indeed,
  $ g_k^T d_k = -g_k^T H_k^(-1) g_k < 0 $ <nonum-eq>
  whenever $g_k != 0$, because $H_k^(-1)$ is positive definite: its
  eigenvalues are the reciprocals of those of $H_k$, all positive. So
  we can do a line search along $d_k$. But Zoutendijk's theorem needs
  more than descent: the angle with the anti-gradient must not
  approach 90 degrees. In the comfortable case this holds.

  #proposition(title: "Angle of the Newton direction")[
    If the eigenvalues of $H_k$ lie in $[tau, L]$ with $tau > 0$,
    then the angle $theta_k$ between the Newton direction $d_k$ and
    $-g_k$ satisfies
    $ cos theta_k >= tau / L = 1 / kappa. $ <eq:nm-newton-angle>
  ] <prop:nm-newton-angle>

  #proof(extra: true)[
    The idea is to bound the numerator of @eq:nm-cos from below and
    the denominator from above. The eigenvalues of $H_k^(-1)$ lie in
    $[1 \/ L, 1 \/ tau]$, so by @thm:quadratic-form-bounds
    $-g_k^T d_k = g_k^T H_k^(-1) g_k >= norm(g_k)^2 \/ L$, and
    $norm(d_k) = norm(H_k^(-1) g_k) <= norm(g_k) \/ tau$ by
    @thm:spectral-norm. Dividing,
    $cos theta_k >= (norm(g_k)^2 \/ L) \/ (norm(g_k)^2 \/ tau)
    = tau \/ L$.
  ]

  #theorem(title: "Global convergence of Newton's method with line search")[
    Let $f$ be twice continuously differentiable, $L$-smooth and
    $tau$-convex with $tau > 0$. Run Newton's method with steps that
    satisfy the Armijo and Wolfe conditions:
    $x_(k+1) = x_k + alpha_k d_k$, with $d_k$ from
    @eq:nm-newton-direction. Then $norm(g_k) -> 0$, from every starting
    point $x_0$.
  ] <thm:nm-global>

  #proof[
    By @prop:ls-lipschitz-derivatives and @prop:ls-strong-convexity,
    the eigenvalues of every Hessian lie in $[tau, L]$. So every $H_k$
    is positive definite, $d_k$ is a descent direction, and
    $cos theta_k >= tau \/ L$ by @prop:nm-newton-angle. A
    $tau$-convex function is bounded below, since it has a
    minimum.#extra Zoutendijk's theorem (@thm:nm-zoutendijk) then gives
    $sum_k cos^2 theta_k norm(g_k)^2 < infinity$, and with the bound
    on the cosines, $(tau \/ L)^2 norm(g_k)^2 -> 0$.
  ]

  The angle bound $tau \/ L$ gets worse as the condition number grows,
  but it never reaches zero, and this is all the theorem needs. The
  hypotheses are strong: $f$ must be $L$-smooth and $tau$-convex
  everywhere. Convergence, however, depends only on what the function
  does near the point the iterates approach. If $f$ is $L$-smooth and
  $tau$-convex in a neighborhood of the limit point, the same
  conclusions hold for the final part of the run, even if $f$ is not
  convex elsewhere.

  == Local Quadratic Convergence <sec:nm-local>

  The one-dimensional result @thm:ov-newton-local extends to $n$
  variables almost word for word: near a minimum with positive
  definite Hessian, the pure Newton method, with no line search at
  all, converges quadratically.

  #theorem(title: [Local convergence of Newton's method in $n$ variables])[
    Let $f$ be twice continuously differentiable, and let $x^*$ satisfy
    $nabla f(x^*) = 0$ with $nabla^2 f(x^*)$ positive definite. Assume
    that near $x^*$ the Hessian is Lipschitz: there are $rho > 0$ and
    $M > 0$ with
    $norm(nabla^2 f(x) - nabla^2 f(z))_2 <= M norm(x - z)$ for all
    $x, z$ at distance at most $rho$ from $x^*$ (this holds, for
    instance, if $f in C^3$). Then there is $r > 0$ such that, for
    every $x_0$ with $norm(x_0 - x^*) <= r$, the pure Newton iterates
    are well defined, stay at distance at most $r$ from $x^*$,
    converge to $x^*$, and
    $ norm(x_(k+1) - x^*) <= C norm(x_k - x^*)^2 quad "for all" k, $
    <eq:nm-quadratic>
    with $C = M \/ lambda$, where $lambda > 0$ is the smallest
    eigenvalue of $nabla^2 f(x^*)$.
  ] <thm:nm-local>

  #proof(extra: true)[
    The idea is the same as in one variable: write the new error as
    the inverse Hessian times the error of the first-order model of the
    gradient, which is quadratic in the old error. Let
    $r = min(rho, lambda \/ (2 M))$ and suppose
    $norm(e_k) <= r$, where $e_k = x_k - x^*$.

    First, $H_k$ is positive definite, with a controlled inverse. By
    the Lipschitz condition, $norm(H_k - nabla^2 f(x^*))_2 <= M r
    <= lambda \/ 2$. So for every unit vector $v$,
    $v^T H_k v >= v^T nabla^2 f(x^*) v - lambda \/ 2 >= lambda \/ 2$,
    using @thm:quadratic-form-bounds. Hence the eigenvalues of $H_k$
    are at least $lambda \/ 2$, $H_k$ is invertible, and
    $norm(H_k^(-1))_2 <= 2 \/ lambda$.

    Next, since $nabla f(x^*) = 0$,
    $ e_(k+1) = e_k - H_k^(-1) g_k
      = H_k^(-1) (H_k e_k - (nabla f(x_k) - nabla f(x^*))). $
    <nonum-eq>
    As in the proof of @thm:ls-fixed-linear,
    $nabla f(x_k) - nabla f(x^*) = integral_0^1
    nabla^2 f(x^* + t e_k) e_k dif t$, so the bracket equals
    $integral_0^1 (H_k - nabla^2 f(x^* + t e_k)) e_k dif t$. The two
    Hessians are evaluated at $x_k$ and at $x^* + t e_k$, whose
    distance is $(1 - t) norm(e_k)$, so the norm of the integrand is
    at most $M (1 - t) norm(e_k)^2$. Since
    $integral_0^1 (1 - t) dif t = 1 \/ 2$,
    $ norm(e_(k+1)) <= 2 / lambda dot.op M / 2 norm(e_k)^2
      = M / lambda norm(e_k)^2. $ <nonum-eq>
    Finally, $(M \/ lambda) norm(e_k) <= (M \/ lambda) r <= 1 \/ 2$, so
    $norm(e_(k+1)) <= norm(e_k) \/ 2 <= r$: the next iterate is again
    in the ball, and by induction all of them are. The errors at least
    halve at every step, so $x_k -> x^*$, and the quadratic bound holds
    at every step.
  ]

  In words: once the error is small, each step roughly squares it, so
  the number of correct digits roughly doubles at every iteration
  (@sec:gm-rates). With the 16 significant digits of double precision,
  this final phase ends after a small, almost fixed number of
  iterations. As in one variable, the size $r$ of the ball depends on
  constants that are not known in practice, so the theorem tells us
  what happens near $x^*$, not when we get there.

  == Unit Steps and the Two Phases of the Method <sec:nm-phases>

  We now have two results that seem to pull in opposite directions.
  @thm:nm-global needs a line search to guarantee convergence from
  any starting point. @thm:nm-local says that near the minimum the
  best step is exactly $1$, with no line search at all, and a line
  search that chose a different step could spoil the quadratic
  convergence. We want a line search far from the minimum and none
  near it.

  Fortunately, this comes almost for free. The key fact is the
  following.

  #theorem(title: "Unit steps are eventually accepted")[
    Let $f$ be twice continuously differentiable, and suppose that
    Newton's method with an Armijo--Wolfe line search, with
    $0 < m_1 < 1 \/ 2$, generates iterates $x_k$ that converge to a
    point $x^*$ where $nabla^2 f(x^*)$ is positive definite. Then
    there is an index $K$ such that for every $k >= K$ the unit step
    $alpha = 1$ satisfies the Armijo and Wolfe conditions.
  ] <thm:nm-unit-step>

  We omit the proof. The result is plausible for the following
  reason. Near $x^*$, the function is very close to its second-order
  model, and along $d_k$ the unit step is exactly the minimizer of the
  model. On a quadratic tomography, the minimizer satisfies the Wolfe
  condition, since there the derivative is zero, and it satisfies the
  Armijo condition if and only if $m_1 <= 1 \/ 2$
  (@prop:ls-m1-half). This is where the requirement
  $m_1 < 1 \/ 2$ comes from: a larger $m_1$ would reject the minimum
  of a quadratic function. In practice $m_1$ is much smaller, for
  instance $m_1 = 10^(-3)$, so the requirement costs nothing.

  The practical consequence is simple: do an Armijo--Wolfe line search
  along the Newton direction, always starting from the trial step
  $alpha = 1$. Far from the minimum, the line search does its usual
  work. Close to the minimum, the first trial step is accepted at
  once, and the method becomes the pure Newton method, with quadratic
  convergence.

  #algorithm(title: "Newton's method with line search")[
    Input: $f$ with gradient and Hessian, a starting point $x_0$, a
    tolerance $epsilon > 0$, constants $0 < m_1 < 1 \/ 2$ and
    $m_1 < m_2 < 1$.
    + For $k = 0, 1, 2, dots$:
      + Compute $g_k = nabla f(x_k)$.
      + If $norm(g_k) <= epsilon$, stop and return $x_k$.
      + Compute $H_k = nabla^2 f(x_k)$ and solve $H_k d_k = -g_k$ by
        the Cholesky factorization.
      + Find a step $alpha_k$ along $d_k$ with the Armijo--Wolfe line
        search (@alg:ls-armijo-wolfe), with first trial step
        $alpha = 1$.
      + Set $x_(k+1) = x_k + alpha_k d_k$.
  ] <alg:nm-newton>

  So Newton's method works in two regimes. In the first, _damped_
  phase, far from the minimum, it is an ordinary descent method with a
  line search, hopefully with a very good direction. In the second,
  _pure_ phase, it takes unit steps and converges quadratically, and
  the run ends after a few more iterations. How long is the first
  phase? Under stronger assumptions --- $f$ $L$-smooth and
  $tau$-convex, with a Lipschitz Hessian --- one can prove that the
  number of damped iterations is bounded by a constant that does not
  depend on the accuracy $epsilon$. The constant depends, quite badly,
  on the constants $L$, $tau$ and the Lipschitz constant of the
  Hessian, and on how far the starting point is from the minimum.
  Since the pure phase needs a number of iterations that grows only
  like $log log (1 \/ epsilon)$, the whole method needs, in theory,
  an almost constant number of iterations.#extra

  #important-box[
    Newton's method uses the second-order model, which gives a
    direction and a natural step $1$. With a positive definite Hessian,
    the Newton direction is a descent direction whose angle with the
    anti-gradient is controlled, so an Armijo--Wolfe line search makes
    it globally convergent. Starting every line search from $alpha = 1$
    (with $m_1 < 1 \/ 2$), the method automatically switches to the
    pure Newton method near the minimum and converges quadratically.
  ]

  == Numerical Experiments <sec:nm-experiments>

  We compare Newton's method (@alg:nm-newton) with the gradient method
  with Armijo--Wolfe line search on the test functions of
  @sec:ls-conditioning-practice.

  On the six-hump camel function, which is not convex, the gradient
  method needs $52$ iterations, with about two function evaluations
  per line search. Newton's method starts with a much longer step,
  and its first line search needs more function evaluations than
  those of the gradient method. But this first step brings the
  iterate into the attraction basin of the minimum, close enough for
  @thm:nm-unit-step to apply: from then on, the unit step is accepted
  at every iteration. The gap then drops like $10^0$, $10^(-2)$,
  $10^(-3)$, $10^(-6)$, $10^(-12)$, down to the limit of double
  precision: the exponent roughly doubles at each step, the signature
  of quadratic convergence. The Hessian at the minimum is well
  conditioned, so the gradient method converges linearly at a good
  rate, but nothing like this.

  On the Rosenbrock function, the gradient method suffers: it goes
  down into the valley and then struggles along it, and even
  $10 thin 000$ iterations bring the norm of the gradient only to
  about $10^(-5)$. Newton's method makes a very long first step. In
  the narrow valley, where the gradient method zigzags between the
  walls, the second-order model points along the middle of the
  valley, and the iterates follow it, with only small zigzags. Some
  line searches need a few trial steps, many need just one. The
  observed rate is reasonable all along the way (in the worst
  iterations the gap is multiplied by about $0.9$), and once the
  iterates are close to the minimum the gap falls like $10^(-3)$,
  $10^(-4)$, $10^(-7)$, $10^(-12)$. The Hessian at the minimum has
  condition number about $2500$, which makes the gradient method
  slow; Newton's method does not care, because near the minimum its
  second-order model is extremely accurate.

  The last example shows the other side of the coin. On the function
  with many shallow local minima and a deep global minimum, the
  gradient method, from a starting point near a shallow local minimum,
  was lucky: its first line search carried it far away, into the
  basin of the global minimum, where it converged quickly. Newton's
  method, from the same point, converges very quickly as well, with
  unit steps and no extra function evaluations: the norm of the
  gradient goes like $10^0$, $10^(-2)$, $10^(-4)$, $10^(-9)$, gaining
  several orders of magnitude at each iteration. But it converges to
  the nearby shallow local minimum, which is a poor solution. Its
  quadratic convergence does not show in the gap, because the gap is
  measured from the global minimum and stays large. Newton's method
  was, so to speak, too clever: it found very efficiently the local
  minimum closest to the starting point. This is the difference
  between fast local convergence and finding a global minimum, which
  no local method can guarantee.

  #important-box[
    Newton's method is extremely powerful: once near a minimum with a
    positive definite Hessian, it converges quadratically, regardless
    of the conditioning that slows down the gradient method. But it is
    a local method, like all the methods of this part: it converges to
    a stationary point near where it starts, which need not be the
    global minimum. Its iterations are also much more expensive, and
    it needs a positive definite Hessian; these caveats are the next
    topic.
  ]
]
