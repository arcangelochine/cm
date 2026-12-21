#import "../lib.typ": *

#let chapter-abstract = [
  The gradient method is slow when the Hessians are ill-conditioned,
  and the weak point is the direction. By Zoutendijk's theorem, any
  descent direction whose angle with the anti-gradient stays away
  from 90 degrees gives a convergent method with Armijo--Wolfe steps.
  Newton's method takes the direction and the step from the minimum
  of the second-order model. With a positive definite Hessian it is
  globally convergent with a line search, and near a minimum it takes
  unit steps and converges quadratically. It can be read as the
  gradient method in a space where the level sets look round, which
  shows that other matrices can replace the Hessian. When the Hessian
  is not positive definite, a shift of its eigenvalues restores a
  descent direction, and trust region methods offer a related
  alternative. The price is high: $O(n^2)$ memory and $O(n^3)$
  operations per iteration.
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
  is. Newton's method on a quadratic function is therefore not really
  an iterative method. @fig:nm-directions compares the two directions on such a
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
  for the update of the gradient method. The price of a better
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
    it needs a positive definite Hessian; the next sections deal with
    these caveats.
  ]

  == The Hidden Costs of Newton's Method <sec:nm-cost>

  The theory of the previous sections looks very good: few iterations,
  quadratic convergence, no sensitivity to ill-conditioning. But it
  rests on assumptions that we have so far kept quiet. First, the
  Hessian must exist and we must be able to compute it. Second, it
  must be regular enough near the solution, for instance Lipschitz
  continuous, as in @thm:nm-local. Third, it must be positive
  definite, and nothing guarantees this when $f$ is not convex: the
  experiments of @sec:nm-experiments ran on non-convex functions, and
  the method did not break, but we still have to explain what to do.
  Fourth, at every iteration we must form the Hessian and solve a
  linear system with it.

  The last requirement is usually the one that makes Newton's method
  impossible in practice. The gradient has as many entries as $x$: if
  we can store the variables, we can almost surely store the
  gradient, which only doubles the memory. The Hessian is an
  $n times n$ matrix, so it needs memory proportional to $n^2$. With
  $n = 10^13$ variables, the size of a large language model, it would
  be a $10^13 times 10^13$ matrix, which cannot be stored anywhere.
  Even a moderate size is heavy: with $n = 10^5$, the $n (n+1) \/ 2$
  distinct entries of the Hessian take about $40$ gigabytes in double
  precision, and one Cholesky factorization costs about
  $n^3 \/ 3 approx 3 dot.op 10^14$ flops.#extra Moreover, the matrix
  changes at every iteration, so the factorization must be computed
  again from scratch each time. There are exceptions: in some
  applications, for instance in optimal control, the Hessian is very
  sparse and has a special structure that can be exploited. In
  general, however, the cost of the linear system is the central
  problem. For the moment we assume that $n$ is small enough for the
  Hessian to be formed and factorized; the next chapter shows how to
  avoid this.

  == Newton's Method as a Gradient Method in Disguise <sec:nm-metric>

  Why does Newton's method work so well? A useful answer is that it is
  nothing but the gradient method, run in a different space: a space
  in which the level sets of the function look round.

  Consider the quadratic function $f(x) = 1/2 x^T Q x + q^T x$ with
  $Q$ symmetric positive definite (if $Q$ is not positive definite,
  there is no minimum to look for). Write the spectral decomposition
  $Q = U Lambda U^T$, with $U$ orthogonal and $Lambda$ the diagonal
  matrix of the eigenvalues $lambda_i > 0$. The _square root_ of $Q$
  is the matrix
  $ Q^(1\/2) = U Lambda^(1\/2) U^T, quad
    Lambda^(1\/2) = diag(sqrt(lambda_1), dots, sqrt(lambda_n)). $
  <nonum-eq>
  It is symmetric positive definite, it satisfies
  $Q^(1\/2) Q^(1\/2) = U Lambda U^T = Q$, and it is non-singular, with
  inverse $Q^(-1\/2) = U Lambda^(-1\/2) U^T$.

  Now change variables, as in @sec:lq-change-variables: set
  $y = Q^(1\/2) x$, that is, $x = Q^(-1\/2) y$. The change is a
  bijection, so we can work in the space of $y$ and translate the
  results back to $x$ at the end. In the new variables,
  $ tilde(f)(y) = f(Q^(-1\/2) y)
    = 1/2 y^T y + (Q^(-1\/2) q)^T y, $ <eq:nm-transformed>
  because $x^T Q x = y^T Q^(-1\/2) Q Q^(-1\/2) y = y^T y$. The new
  function is still quadratic, but its Hessian is the identity: all
  its eigenvalues are equal to $1$, its condition number is $1$, and
  its level sets are circles. This is the easiest quadratic function
  there is. Its rate of convergence for the gradient method with exact
  line search, $(lambda_max - lambda_min) \/ (lambda_max + lambda_min)$,
  is zero: the anti-gradient points exactly at the center of the
  circles, and one exact line search lands there.

  What does this gradient step look like in the original variables?
  By the chain rule, the gradient of $tilde(f)$ is
  $nabla tilde(f)(y) = Q^(-1\/2) nabla f(x)$, since the Jacobian of
  $y |-> Q^(-1\/2) y$ is the symmetric matrix $Q^(-1\/2)$. So a
  gradient step with step size $alpha$ in the space of $y$ is
  $y_+ = y - alpha Q^(-1\/2) nabla f(x)$. Multiplying by $Q^(-1\/2)$
  to go back,
  $ x_+ = Q^(-1\/2) y_+ = x - alpha Q^(-1) nabla f(x). $ <nonum-eq>
  This is a step along the Newton direction $-Q^(-1) nabla f(x)$, and
  with $alpha = 1$ it is the Newton step. In other words, Newton's
  method in the space of $x$ is exactly the gradient method in the
  space of $y$. That Newton's method solves a quadratic problem in
  one step is the same fact, seen from two sides.
  @fig:nm-metric shows the two pictures.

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
      circle((6.5, 0), radius: 2.333 * sc, stroke: fig-colors.muted)
    }
    fig-vector((2.0625, 0.6875), (0, 0))
    content((1.03, 0.34), text(fill: fig-colors.primary, $d_k$),
      anchor: "north", padding: 0.12)
    fig-point((0, 0))
    fig-point((2.0625, 0.6875), label: $x_k$, label-anchor: "west")
    fig-vector((8.833, 0), (6.5, 0))
    content((7.67, 0), text(fill: fig-colors.primary, $-tilde(g)_k$),
      anchor: "south", padding: 0.12)
    fig-point((6.5, 0))
    fig-point((8.833, 0), label: $y_k$, label-anchor: "west")
  }), caption: [Left: level sets of the quadratic function of
  @fig:nm-directions ($Q = mat(5, -3; -3, 5)$), centered at its
  minimum, with the Newton direction $d_k$ at $x_k$. Right: the same
  function in the variables $y = Q^(1\/2) x$ (drawn at a smaller
  scale). The level sets become circles, and the anti-gradient
  $-tilde(g)_k = -nabla tilde(f)(y_k)$ at $y_k = Q^(1\/2) x_k$ points
  straight at the center. Mapped back by
  $Q^(-1\/2)$, this anti-gradient is the Newton direction.])
  <fig:nm-metric>

  For a general function $f$, the same computation with $Q$ replaced
  by a positive definite Hessian $H_k$ shows that the Newton direction
  at $x_k$ is the anti-gradient in the variables
  $y = H_k^(1\/2) x$. In these variables the second-order model has
  round level sets. The function itself is not quadratic, so its level
  sets are not exactly round, but near a minimum the Hessian changes
  little and they are very close to round. This is why a few Newton
  iterations are enough to reach the center.

  The argument also shows that the Hessian is not the only good choice.
  Take any symmetric positive definite matrix $M_k$ and the direction
  $d_k = -M_k^(-1) g_k$. By the same computation, it is the
  anti-gradient in the variables $y = M_k^(1\/2) x$, and it is a
  descent direction, because $g_k^T d_k = -g_k^T M_k^(-1) g_k < 0$
  when $g_k != 0$. If $M_k$ makes the elongated level sets of $f$ look
  rounder, the method in the space of $y$ behaves like a gradient
  method on a well-conditioned function, and it converges fast. The
  Hessian is the most natural such matrix, but many others do almost
  the same service at a much lower cost. This freedom is what we need,
  both when the Hessian is not positive definite (@sec:nm-modified)
  and when it is too expensive (next chapter).

  #important-box[
    Newton's method is the gradient method in the space where the
    second-order model has round level sets. Any direction
    $d_k = -M_k^(-1) g_k$ with $M_k$ symmetric positive definite is a
    descent direction and is the anti-gradient in a transformed space.
    The better $M_k$ rounds off the level sets near the current point,
    the faster the method; $M_k$ need not be the Hessian.
  ]

  == Modifying the Hessian <sec:nm-modified>

  When $f$ is not convex, the Hessian $H_k$ may be singular or
  indefinite. Then the second-order model has no minimum, the system
  $H_k d = -g_k$ may have no solution, and even when it has one, the
  solution may be an ascent direction. The simplest remedy is to cheat:
  if $H_k$ is not positive definite, make it positive definite.

  A simple way to do this is to add a multiple of the identity. If
  $H_k u = lambda u$, then $(H_k + epsilon I) u = (lambda + epsilon) u$:
  the matrix $H_k + epsilon I$ has the same eigenvectors as $H_k$, and
  its eigenvalues are those of $H_k$ shifted by $epsilon$. So if
  $epsilon$ is large enough to make the smallest shifted eigenvalue
  positive, $H_k + epsilon I$ is positive definite.

  #definition(title: "Modified Newton direction")[
    Let $H_k = nabla^2 f(x_k)$, let $lambda_min (H_k)$ be its smallest
    eigenvalue, and fix a threshold $delta > 0$. Set
    $ epsilon_k = max(0, delta - lambda_min (H_k)). $
    <eq:nm-shift>
    The _modified Newton direction_ is the solution $d_k$ of
    $(H_k + epsilon_k I) d_k = -g_k$.
  ] <def:nm-modified-newton>

  If $lambda_min (H_k) >= delta$, then $epsilon_k = 0$ and the
  Hessian is kept as it is. Otherwise, all eigenvalues are raised by
  the same amount, just enough to make the smallest one equal to
  $delta$. In both cases the matrix $H_k + epsilon_k I$ has all its
  eigenvalues at least $delta$, so $d_k$ is a descent direction.

  How to choose $delta$? It must be clearly positive in floating-point
  arithmetic: a value like $10^(-16)$, or $10^(-16)$ times the size of
  the most negative eigenvalue, would give a matrix that is positive
  definite on paper but numerically almost singular. More generally, a
  very small $delta$ is not a good idea. The modified matrix is then
  positive definite but close to singular, so the level sets of the
  modified model are very elongated. In the transformed space of
  @sec:nm-metric they look round, but back in the original space the
  step is very long along the eigenvectors with tiny eigenvalues,
  because $(H_k + epsilon_k I)^(-1)$ multiplies those components by a
  large number. The model is only reliable near $x_k$, so such long
  steps are not trustworthy. A very large $delta$ is not good either:
  then $H_k + epsilon_k I approx epsilon_k I$, and the direction is
  almost the scaled anti-gradient, so the benefit of second-order
  information is lost.#extra In practice $delta$ is a moderate number,
  neither too small nor too large; the experiments below use
  $delta = 10^(-6)$.

  #example(title: "An indefinite Hessian", extra: true)[
    Let $H_k = mat(1, 2; 2, 1)$ and $g_k = [1, 0]^T$. The eigenvalues
    of $H_k$ are $3$ and $-1$, so $H_k$ is indefinite. The Newton
    system $H_k d = -g_k$ still has the solution
    $d = [1\/3, -2\/3]^T$, but $g_k^T d = 1\/3 > 0$: this is an
    ascent direction, and a line search along it cannot decrease $f$.
    With $delta = 1$, @eq:nm-shift gives $epsilon_k = 1 - (-1) = 2$,
    and $H_k + 2 I = mat(3, 2; 2, 3)$ has eigenvalues $5$ and $1$.
    The modified direction solves $(H_k + 2 I) d_k = -g_k$, so
    $d_k = [-3\/5, 2\/5]^T$, and $g_k^T d_k = -3\/5 < 0$: a descent
    direction.
  ] <ex:nm-indefinite>

  The shift by a multiple of the identity looks crude, but it is the
  best possible modification in a precise sense. We want a matrix
  whose eigenvalues are all at least $delta$, and as close as possible
  to $H_k$, because $H_k$ carries the information about the curvature
  of $f$. This is itself an optimization problem over matrices, and
  its solution has a simple form.

  #proposition(title: "The shift is the closest modification")[
    Let $H$ be a symmetric matrix, $delta > 0$, and
    $epsilon = max(0, delta - lambda_min (H))$. Among all symmetric
    matrices $M$ with $lambda_min (M) >= delta$, the matrix
    $H + epsilon I$ minimizes the distance $norm(M - H)_2$.
  ] <prop:nm-shift-optimal>

  #proof(extra: true)[
    The idea is to find a lower bound on the distance that the shift
    attains. The distance of $H + epsilon I$ from $H$ is
    $norm(epsilon I)_2 = epsilon$. Now let $M$ be any symmetric matrix
    with $lambda_min (M) >= delta$, and let $u$ be a unit eigenvector
    of $H$ for $lambda_min (H)$. By the Rayleigh quotient bounds
    (@thm:quadratic-form-bounds), $u^T M u >= delta$, while
    $u^T H u = lambda_min (H)$. So
    $ norm(M - H)_2 >= u^T (M - H) u >= delta - lambda_min (H), $
    <nonum-eq>
    where the first inequality holds because $abs(u^T A u) <= norm(A)_2$
    for every unit vector $u$. Since also $norm(M - H)_2 >= 0$, we get
    $norm(M - H)_2 >= epsilon$.
  ]

  If the distance is measured in the Frobenius norm
  (@def:frobenius-norm) instead, the problem changes, and so does its
  solution, which is also easy to describe. Compute the spectral
  decomposition $H_k = U Lambda U^T$ and replace every eigenvalue
  $lambda_i$ by $max(lambda_i, delta)$: eigenvalues larger than
  $delta$ are kept, the others are raised to $delta$, one by one. The
  shift instead raises all eigenvalues by the same amount. We do not
  prove this result. In @ex:nm-indefinite, this eigenvalue clipping
  gives the matrix $mat(2, 1; 1, 2)$ (eigenvalue $-1$ replaced by
  $1$, eigenvalue $3$ kept) and the direction
  $[-2\/3, 1\/3]^T$.#extra In practice the two modifications work
  about equally well.

  The modification also restores the theory. If all Hessians satisfy
  $norm(H_k)_2 <= L$, the eigenvalues of $H_k + epsilon_k I$ lie in
  $[delta, 2 L + delta]$, since $epsilon_k <= delta + L$. The proof of
  @prop:nm-newton-angle works for any symmetric positive definite
  matrix, so $cos theta_k >= delta \/ (2 L + delta)$, and Zoutendijk's
  theorem gives $norm(g_k) -> 0$ for every $L$-smooth function bounded
  below, convex or not, with Armijo--Wolfe steps.#extra We obtain the
  properties of a descent method not because the function gives them
  to us, but because we force the matrix to behave.

  Best of all, the modification disappears by itself when it is no
  longer needed. Suppose the iterates converge to a local minimum
  $x^*$ where the Hessian is positive definite with smallest eigenvalue
  larger than $delta$. By continuity, the Hessians near $x^*$ have the
  same property, so from some iteration on $epsilon_k = 0$, and the
  method becomes the ordinary Newton method, with unit steps and
  quadratic convergence. The modification is only active far from the
  solution, or when the iterates approach a point where the Hessian is
  not positive definite, which is rare in practice.

  #algorithm(title: "Newton's method with Hessian modification")[
    Input: as in @alg:nm-newton, plus a threshold $delta > 0$.
    + For $k = 0, 1, 2, dots$:
      + Compute $g_k = nabla f(x_k)$; if $norm(g_k) <= epsilon$, stop
        and return $x_k$.
      + Compute $H_k = nabla^2 f(x_k)$ and $lambda_min (H_k)$, and set
        $epsilon_k = max(0, delta - lambda_min (H_k))$.
      + Solve $(H_k + epsilon_k I) d_k = -g_k$ by the Cholesky
        factorization.
      + Find $alpha_k$ by the Armijo--Wolfe line search
        (@alg:ls-armijo-wolfe), with first trial step $alpha = 1$.
      + Set $x_(k+1) = x_k + alpha_k d_k$.
  ] <alg:nm-modified-newton>

  The experiments of @sec:nm-experiments actually used this algorithm,
  with $delta = 10^(-6)$. On the ill-conditioned function, the Hessians
  met along the run were all positive definite, and the shift was
  never used. On the six-hump camel function, the Hessian at the
  starting point is clearly indefinite: at the first iteration a
  rather large shift was added to its diagonal, and the resulting
  direction was a descent direction. From the second iteration on,
  $epsilon_k = 0$, and the method converged quadratically. At the
  final point the Hessian is positive definite and well conditioned:
  near this minimum the function is convex, and the modification is
  not needed.

  Computing the smallest eigenvalue, or a full spectral decomposition,
  at every iteration is expensive, and practical codes avoid it. They
  use a _modified Cholesky factorization_. The Cholesky factorization
  of a positive definite matrix produces positive pivots on the
  diagonal. The modified version runs the usual factorization, and
  whenever a pivot is negative or too close to zero, it replaces it by
  a suitable positive value and continues. The result is the Cholesky
  factorization of a positive definite matrix close to $H_k$, obtained
  essentially for free while solving the system. We do not go into
  the details. In all cases the cost remains $O(n^3)$ per iteration,
  which is the problem addressed in the next chapter. Note that the
  modified method already does not use the true Hessian, only a
  matrix close to it, and it still works very well: the remark of
  @sec:nm-metric in action.

  == Trust Region Methods <sec:nm-trust-region>

  All the methods seen so far first choose a direction and then a step
  size along it: they are _line search methods_. One can also do the
  opposite: first decide how long the step may be, then choose the
  direction. This is the idea of trust region methods, which we only
  sketch.

  The motivation comes again from indefinite Hessians. The
  modification of @sec:nm-modified treats negative eigenvalues as a
  nuisance to be removed. But think of what a negative eigenvalue
  means. Along the corresponding eigenvector the second-order model is
  a downward parabola: it is a direction in which the function
  decreases a lot, which is exactly what a minimization method is
  looking for. The trouble is only that the model has no minimum, so
  "minimize the model" does not define a step. However, the model is
  local: it is a good approximation of $f$ near $x_k$ and a poor one
  far away. So it makes sense to minimize the model only where we
  trust it.

  #definition(title: "Trust region subproblem")[
    Given the model $m_k$ of @eq:nm-model and a radius $r_k > 0$, the
    _trust region_ is the ball $norm(d)_2 <= r_k$ around $x_k$, and
    the _trust region subproblem_ is
    $ min_(d in RR^n) thin g_k^T d + 1/2 d^T H_k d
      quad "subject to" quad norm(d)_2 <= r_k. $ <eq:nm-trust-region>
    The next iterate is $x_(k+1) = x_k + d_k$, where $d_k$ is the
    solution.
  ] <def:nm-trust-region>

  The ball is closed and bounded and the model is continuous, so the
  subproblem has a minimum even when $H_k$ is indefinite.#extra Can we
  compute it? The answer depends on the shape of the ball. If we used
  a ball with corners, as in the $infinity$-norm or the $1$-norm, the
  problem with an indefinite $H_k$ would be NP-hard: no efficient
  algorithm for it is known. With the round ball of the $2$-norm,
  instead, the problem can be solved efficiently. Round balls are
  easier than balls with corners. The reason is the following
  characterization, which we state without proof.

  #theorem(title: "Solution of the trust region subproblem")[
    A vector $d^*$ with $norm(d^*)_2 <= r_k$ solves
    @eq:nm-trust-region if and only if there is a number
    $lambda >= 0$ such that
    $ (H_k + lambda I) d^* = -g_k, quad
      H_k + lambda I "positive semidefinite", quad
      lambda (r_k - norm(d^*)_2) = 0. $ <eq:nm-trust-region-opt>
  ] <thm:nm-trust-region>

  The last condition says that either $lambda = 0$ or the solution
  lies on the boundary of the ball.#extra The first condition is the
  most interesting: the solution of the subproblem is a modified
  Newton direction, exactly as in @def:nm-modified-newton, with
  $lambda$ playing the role of $epsilon_k$. The two approaches, which
  look very different, end up doing similar things. The important
  difference is that in the modified Newton method the shift comes
  from a threshold $delta$ chosen beforehand, while here $lambda$ is
  computed by the subproblem itself, once the radius is fixed. When
  $H_k$ has a negative eigenvalue, the model decreases without bound
  along the corresponding eigenvector, so the solution lies on the
  boundary of the ball: the radius $r_k$ is the length of the step,
  and the point chosen on the sphere is the direction. When $r_k$ is
  large and $H_k$ is positive definite with the Newton step inside the
  ball, $lambda = 0$ and the method takes the Newton step; when $r_k$
  is small, $lambda$ is large and $d_k$ is close to a short step along
  the anti-gradient.#extra

  The catch is that the radius $r_k$ must be chosen, and nobody tells
  us the right value. It plays the role of the step size of a line
  search. Practical methods adapt it from one iteration to the next:
  they compare the actual decrease $f(x_k) - f(x_k + d_k)$ with the
  decrease predicted by the model; if the agreement is good, the step
  is accepted and the radius may be enlarged, and if it is poor, the
  step is rejected and the radius is reduced.#extra

  Line search methods and trust region methods have long been seen as
  competing schools, and in the end either can be used. A common view
  is that trust region methods are somewhat more robust: the radius
  describes the region in which the model is reliable, so when it is
  well chosen, the direction is the one recommended by a model that
  really works there. All of them, however, share the structure that
  matters for the rest of this part: they take a positive definite
  matrix that is the Hessian or close to it, and solve a linear system
  with it at every iteration.
]
