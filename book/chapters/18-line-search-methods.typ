#import "../lib.typ": *

#let chapter-abstract = [
  This chapter extends the gradient method from quadratic functions to
  general differentiable functions of $n$ variables. The direction is
  still the anti-gradient, but the step along it must be chosen by a
  line search, a problem of one variable, and it must be neither too
  long nor too short. Exact line search gives, near a minimum, the
  rate of the quadratic case, but much weaker requirements suffice: the
  Armijo condition asks for a sufficient decrease, the Wolfe condition
  forbids short steps, and cheap algorithms find steps that satisfy
  both. If the gradient is Lipschitz ($L$-smooth functions), the
  accepted steps stay bounded away from zero and the method converges;
  if the function is also strongly convex, it converges linearly, at a
  speed set by the worst-case condition number. Experiments show that
  ill-conditioned Hessians make the method slow. Finally, fixed steps
  also work: $1 \/ L$ gives a sublinear rate, and for strongly convex
  functions $2 \/ (L + tau)$ gives linear convergence, at the price of
  robustness.
]

#chapter(title: "Line Search Methods", abstract: chapter-abstract,
  toc: true)[
  == The Gradient Method for General Functions <sec:ls-general>

  We want to solve the unconstrained problem @eq:mv-problem,
  $min_(x in RR^n) f(x)$, where $f$ is differentiable. Checking that a
  point is a local minimum requires second derivatives, and often more
  (@sec:mv-optimality): we would need the Hessian and its eigenvalues.
  This is usually much more than we can afford. So our goal is more
  modest: we look for a stationary point, a point where
  $nabla f(x) = 0$, and we accept it as our answer.

  The proof of the first-order condition (@thm:mv-first-order) already
  suggests how to find one. If $nabla f(x) != 0$, then $x$ is not a
  local minimum, because there is a direction along which arbitrarily
  small steps decrease $f$. The anti-gradient $-nabla f(x)$ is such a
  direction, and it is the direction of steepest descent
  (@sec:mv-geometry). It looks like the most promising direction, but
  we already know from quadratic functions (@sec:gm-experiments) that
  it is not the best one: the iterates zigzag. For the moment we accept
  it, because it is simple and it works; better directions will come
  later.

  So we copy the gradient method of @alg:gradient-method. We write
  $ g_k = nabla f(x_k), quad d_k = -g_k, quad
    x_(k+1) = x_k + alpha_k d_k = x_k - alpha_k g_k, $
  <eq:ls-iteration>
  where the _step size_ $alpha_k > 0$ is still to be chosen. As for
  quadratic functions, the choice of $alpha_k$ is a problem in one
  variable. It is described by the tomography of $f$ at $x_k$ along
  $d_k$ (@sec:lq-many-variables):
  $ phi_k (alpha) = f(x_k + alpha d_k), quad alpha >= 0. $
  <eq:ls-tomography>
  The value at $alpha = 0$ is $phi_k (0) = f(x_k)$. By the chain rule,
  the derivative of the tomography is the directional derivative of $f$
  along $d_k$ at the point $x_k + alpha d_k$
  (@eq:mv-directional-gradient):
  $ phi'_k (alpha) = nabla f(x_k + alpha d_k)^T d_k, quad
    phi'_k (0) = g_k^T d_k = -norm(g_k)^2. $
  <eq:ls-tomography-derivative>
  Formally, $phi_k$ is the composition of $f$ with the map
  $alpha |-> x_k + alpha d_k$, whose Jacobian is the single column
  $d_k$. The chain rule for functions of several variables says that
  the Jacobian of a composition is the product of the Jacobians
  (@eq:mv-jacobian): $J_(F compose G) (t) = J_F (G(t)) J_G (t)$. Here
  it multiplies the $1 times n$ Jacobian $nabla f(x_k + alpha d_k)^T$
  of $f$ by the $n times 1$ Jacobian $d_k$, which gives the formula
  above.

  In other words, as long as $g_k != 0$ the tomography starts with a
  negative slope, equal to minus the squared norm of the gradient. A
  small enough step therefore decreases $f$. Computing $phi_k (alpha)$
  and $phi'_k (alpha)$ costs one evaluation of $f$ and of $nabla f$ at
  the trial point $x_k + alpha d_k$, plus an inner product of cost
  $O(n)$.#extra

  For a quadratic function the tomography is a known parabola, and we
  took its exact minimizer @eq:gm-step. For a general function we can
  compute $f$ and $nabla f$ at any point, but we do not know the
  function as a whole: we cannot write its tomography in closed form.
  Minimizing $phi_k$ is a problem of one variable, and
  @sec:ov-bisection and @sec:ov-models give efficient methods for it.
  But each iteration of those methods needs a new evaluation of $f$ and
  $nabla f$, which may be expensive, and we would pay this cost at every
  iteration of the gradient method. The search for a good step along
  the line ${x_k + alpha d_k : alpha >= 0}$ is called a _line search_,
  and the methods of this chapter are _line search methods_.

  #algorithm(title: "Gradient method with line search")[
    Input: oracles for $f$ and $nabla f$, with $f in C^1$; a starting
    point $x_0 in RR^n$; a tolerance $epsilon > 0$.
    + For $k = 0, 1, 2, dots$:
      + Compute $g_k = nabla f(x_k)$.
      + If $norm(g_k) <= epsilon$, stop and return $x_k$.
      + Set $d_k = -g_k$ and choose a step size $alpha_k > 0$ with a
        line search on the tomography $phi_k$.
      + Set $x_(k+1) = x_k + alpha_k d_k$.
  ] <alg:ls-gradient-method>

  The whole chapter is about one question: how accurately must the
  line search minimize $phi_k$? The answer is surprising: not
  accurately at all. A very rough step is enough, but not any step:
  the step must satisfy a few simple conditions.

  === Line search in closed form

  For some functions the exact minimizer of the tomography can be
  computed with a formula. If $f$ is a polynomial of low degree, for
  example of degree $4$, then $phi_k$ is a polynomial of degree $4$ in
  $alpha$, and its derivative is a polynomial of degree $3$. The roots
  of a polynomial of degree $3$ have a closed formula, so we can list
  the stationary points of $phi_k$ and pick the best one. Such
  functions are rare, but they do occur in applications, and when they
  do, the line search costs almost nothing.

  == The Step Size: Neither Too Long Nor Too Short <sec:ls-step-size>

  Before looking for good step sizes, we look at bad ones. There are
  two ways to fail.

  The first is a step that is too long. Along $d_k$ the function
  decreases near $alpha = 0$, but usually it increases again further
  away: think of a parabola, which goes down and then up. A long step
  may land on a point with $f(x_(k+1)) > f(x_k)$. If this keeps
  happening, the values $f(x_k)$ can grow at every iteration and even
  tend to $+infinity$, the opposite of what we want.

  The second is a step that is too short. By the definition of the
  derivative, a short enough step always decreases $f$. But a very
  short step decreases $f$ only by a very small amount. Each iteration
  is then an improvement, but the improvements can be so small that
  the method never gets anywhere.

  #example(title: "Steps that are too short")[
    Take the function of one variable $f(x) = -x$, which decreases
    without limit: $f^* = -infinity$. The derivative is $-1$
    everywhere, so the anti-gradient direction is $d = +1$: move to the
    right. Start from $x_0 = 0$ and take the step sizes
    $alpha_k = 1 \/ (k+1)^2$. Every step moves to the right, so every
    step decreases $f$. But
    $ x_k = sum_(i=1)^k 1 / i^2 -> pi^2 / 6 approx 1.645, $
    so the iterates converge to $x approx 1.645$ and $f(x_k)$ converges
    to $-1.645$, while the function goes down to $-infinity$. The
    method stalls at a point that has nothing special. (The values of
    the sum are $1.550$ after $10$ terms and $1.635$ after $100$
    terms.)#extra
  ] <ex:ls-short-steps>

  The problem in @ex:ls-short-steps is not that the step sizes tend
  to zero. The problem is that they tend to zero too fast: their sum is
  finite, so even infinitely many steps move the iterate only a
  bounded distance away from $x_0$. If instead $alpha_k = 1 \/ (k+1)$,
  the steps still tend to zero, but the harmonic series diverges:
  $ sum_(k=0)^infinity alpha_k = sum_(i=1)^infinity 1 / i = +infinity. $
  The total distance travelled is unbounded, so the iterates can reach
  any point, however far from $x_0$ it is: "very far" is still finitely
  far. With such diminishing step sizes a method can still converge to
  a minimum. This idea will be important later; whether it is also
  efficient is a separate question.

  #figure(diagram(plot.plot(..fig-plot-style, x-label: $k$,
    y-label: $x_k$, x-min: 0, x-max: 31, y-min: 0, y-max: 4.2,
    x-tick-step: 5, y-tick-step: 1, legend: none, {
      plot.add(((0, calc.pow(calc.pi, 2) / 6),
        (31, calc.pow(calc.pi, 2) / 6)),
        style: (stroke: (paint: fig-colors.muted, dash: "dashed")))
      plot.add(range(1, 31).map(k => (k,
        range(1, k + 1).map(i => 1 / (i * i)).sum())), mark: "o",
        mark-size: 0.1, style: (stroke: fig-colors.primary),
        mark-style: (fill: fig-colors.primary,
          stroke: fig-colors.primary))
      plot.add(range(1, 31).map(k => (k,
        range(1, k + 1).map(i => 1 / i).sum())), mark: "o",
        mark-size: 0.1, style: (stroke: fig-colors.secondary),
        mark-style: (fill: fig-colors.secondary,
          stroke: fig-colors.secondary))
    })), caption: [The iterates of @ex:ls-short-steps for two choices
  of step sizes that tend to zero. With $alpha_k = 1 \/ (k+1)^2$ (blue)
  the iterates stop near $pi^2 \/ 6$ (dashed line), and $f(x) = -x$
  stops decreasing in practice. With $alpha_k = 1 \/ (k+1)$ (red) the
  iterates grow without bound, slowly, like $ln k$, so $f(x_k)$ goes
  to $-infinity$ as it should.]) <fig:ls-step-series>

  #important-box[
    A good step size is neither too long nor too short. Too long steps
    may increase $f$; too short steps may stop the method far from any
    minimum. Step sizes may tend to zero, but only slowly enough that
    their sum is infinite.
  ]

  == Exact and Approximate Line Search <sec:ls-exact>

  The most natural choice is the _exact line search_: take the step
  that minimizes the tomography,
  $ alpha_k in argmin_(alpha >= 0) phi_k (alpha)
    = argmin_(alpha >= 0) f(x_k - alpha g_k). $
  <eq:ls-exact>
  This is what we did for quadratic functions, and for the conjugate
  gradient method the exact minimizer is essential. For general
  functions, the exact line search behaves in the end like the
  gradient method on a quadratic function.

  #theorem(title: "Local rate of the gradient method with exact line search")[
    Let $f in C^2$, and let $x_k$ be the iterates of the gradient
    method @eq:ls-iteration with the exact line search @eq:ls-exact.
    Assume that $x_k -> x^*$, where $nabla f(x^*) = 0$ and the Hessian
    $nabla^2 f(x^*)$ is positive definite, with condition number
    $kappa = kappa(nabla^2 f(x^*))$. Then $f(x_k)$ converges to
    $f(x^*)$ linearly, and for large $k$ the rate is the one of the
    gradient method on a quadratic function with $Q = nabla^2 f(x^*)$:
    $ limsup_(k -> infinity) (f(x_(k+1)) - f(x^*)) / (f(x_k) - f(x^*))
      <= ((kappa - 1) / (kappa + 1))^2. $
  ] <thm:ls-exact-rate>

  We omit the proof, which is technical, but the reason is simple.
  Close to $x^*$ the function is almost equal to its second-order
  model @eq:mv-second-order-model, a quadratic function with Hessian
  $nabla^2 f(x^*)$; in one variable we saw the same thing for Newton's
  method (@sec:ov-newton). When the steps become small, the algorithm
  can hardly tell $f$ from this model. So it behaves almost like the
  gradient method on that quadratic function, and it inherits its
  rate @eq:gm-kantorovich-rate.

  This is good news and bad news. If the Hessian at the minimum is well
  conditioned, the convergence is a fast linear one. If it is badly
  conditioned, the convergence is slow, exactly as in
  @sec:gm-convergence. Note also the hypothesis: the theorem assumes
  that the iterates converge to $x^*$. Proving that they converge, and
  to a local minimum, is a separate question.

  But the exact line search is in general not possible: it needs a
  formula for the minimizer, as in the polynomial case above. (Even
  then, "exact" means exact up to rounding errors.)

  === Approximate minimization along the line

  We can approximate the exact line search with the methods for one
  variable of @sec:ov-bisection and @sec:ov-models. They need the
  derivative of the tomography, and @eq:ls-tomography-derivative gives
  it from the gradient. Recall that these methods need an interval
  $[alpha_(-), alpha_(+)]$ with $phi'_k (alpha_(-)) < 0 < phi'_k
  (alpha_(+))$. Half of it comes for free. If $norm(g_k)$ is close to
  zero we stop anyway; otherwise $phi'_k (0) = -norm(g_k)^2 < 0$, so
  $alpha_(-) = 0$ is a valid left endpoint. For the right endpoint we
  use the doubling strategy of @sec:ov-models: try $alpha = 1$; if
  $phi'_k (1)$ is still negative, try $alpha = 2$, then $4$, and so
  on, until the derivative becomes positive. Then bisection or
  safeguarded quadratic interpolation (@alg:ov-interpolation) finds a
  point where $phi'_k$ is almost zero.

  #warning-box[
    The interval $[0, alpha_(+)]$ may contain several local minima of
    the tomography. Some of them are surely below $f(x_k)$, but
    nothing guarantees that all of them are. A method for one variable
    may converge to a local minimum of $phi_k$ whose value is larger
    than $phi_k (0) = f(x_k)$ (see @fig:ls-armijo-wolfe below). Then the
    gradient method does not even decrease $f$, and all its guarantees
    are lost. The good candidate is the first local minimum to the
    right of $0$: its value is surely smaller than $f(x_k)$, because
    $phi_k$ decreases from $0$ up to it. The line search algorithms of
    @sec:ls-algorithms are designed to avoid the bad minima.
  ]

  Even if we find the right local minimum, we find it only
  approximately. The inner method stops when $abs(phi'_k (alpha))$ is
  below some tolerance $epsilon'$, and a smaller $epsilon'$ costs more
  iterations. So we have two tolerances. The outer one, $epsilon$, is
  given by the user: the gradient method stops when
  $norm(g_k) <= epsilon$, for example with $epsilon = 10^(-6)$. The
  inner one, $epsilon'$, stops the line search, and we must choose it.
  How small must it be for the outer method to reach its own
  tolerance? The answer is that $epsilon'$ need not be fixed: it can
  depend on the iterate, and the right choice is
  $ epsilon'_k = epsilon norm(g_k). $ <eq:ls-inner-tolerance>

  #proposition(title: "Accuracy of an approximate line search")[
    Let $f in C^1$. Run the gradient method @eq:ls-iteration where each
    step size $alpha_k > 0$ satisfies
    $abs(phi'_k (alpha_k)) <= epsilon norm(g_k)$. If the iterates
    converge, $x_k -> overline(x)$, then
    $norm(nabla f(overline(x))) <= epsilon$.
  ] <prop:ls-inexact>

  #proof[
    The idea is to write the derivative of the tomography at the new
    point as an inner product of two consecutive gradients, and then
    to take the limit. Since $x_(k+1) = x_k + alpha_k d_k$ and
    $d_k = -g_k$, formula @eq:ls-tomography-derivative gives
    $ phi'_k (alpha_k) = nabla f(x_(k+1))^T d_k = -g_(k+1)^T g_k. $
    So the stopping rule of the line search says
    $ abs(g_(k+1)^T g_k) <= epsilon norm(g_k). $
    Now let $k -> infinity$. Both $x_k$ and $x_(k+1)$ converge to
    $overline(x)$, and $nabla f$ is continuous because $f in C^1$, so
    both $g_k$ and $g_(k+1)$ converge to $nabla f(overline(x))$. The
    left side converges to $norm(nabla f(overline(x)))^2$, the right
    side to $epsilon norm(nabla f(overline(x)))$, and the inequality is
    preserved in the limit:
    $ norm(nabla f(overline(x)))^2 <= epsilon norm(nabla f(overline(x))). $
    If $nabla f(overline(x)) = 0$ there is nothing to prove. Otherwise
    we divide both sides by $norm(nabla f(overline(x))) > 0$ and get
    $norm(nabla f(overline(x))) <= epsilon$.
  ]

  The proposition does not quite say that the method stops after
  finitely many iterations: the limit point satisfies the test only
  with "$<=$", so the gradients might approach $epsilon$ from above
  without ever reaching it. A small change fixes this. With the inner
  tolerance $(epsilon \/ 2) norm(g_k)$, the limit has
  $norm(nabla f(overline(x))) <= epsilon \/ 2 < epsilon$, and since
  $g_k -> nabla f(overline(x))$, eventually $norm(g_k) < epsilon$ and
  the method stops.#extra Proving that the iterates converge at all is
  more technical, and we do not do it here.

  The rule @eq:ls-inner-tolerance makes sense. At the beginning
  $norm(g_k)$ is large, because we are far from a stationary point, so
  the line search may stop at a large $abs(phi'_k)$: a rough search is
  enough, and it is cheap. This is natural: a large gradient means that
  the function is steep, and almost any reasonable step gives a good
  decrease. Far from the minimum it is easy to improve. Near the end,
  however, $norm(g_k)$ is close to $epsilon$, so the inner tolerance is
  about $epsilon^2$. A user who asks for $epsilon = 10^(-6)$ forces the
  line search to reach $abs(phi'_k) approx 10^(-12)$; a user who asks
  for $10^(-10)$ would force $10^(-20)$, which is far below what double
  precision can resolve. (These are absolute numbers, so the real
  effect depends on the size of the gradient, but squaring the required
  accuracy is costly.) So this approach works, but it can be
  inefficient in the last iterations. The rest of the chapter replaces
  "the derivative of the tomography is very small" by much weaker
  conditions that still guarantee convergence.

  == The Armijo Condition <sec:ls-armijo>

  A step is useful if it decreases $f$ "enough". The question is how to
  define enough, and the natural measure is the derivative. Near
  $alpha = 0$ the tomography is close to its first-order model, the
  tangent line $phi_k (0) + alpha phi'_k (0)$, whose slope
  $phi'_k (0) = -norm(g_k)^2$ is negative. This line tells how fast $f$
  could decrease. We do not ask for that much: we tilt the line to
  make it less steep, and we accept every step whose value lies below
  the tilted line.

  #definition(title: "Armijo condition")[
    Let $0 < m_1 < 1$. A step size $alpha > 0$ satisfies the _Armijo
    condition_ if
    $ phi_k (alpha) <= phi_k (0) + m_1 alpha phi'_k (0), $ <eq:ls-armijo>
    that is, $f(x_k + alpha d_k) <= f(x_k) - m_1 alpha norm(g_k)^2$.
  ] <def:armijo>

  In other words, the step must give at least the fraction $m_1$ of
  the decrease promised by the first-order model. In practice $m_1$ is
  much smaller than $1$, for example $m_1 = 10^(-3)$ or $10^(-2)$: we
  are content with a decrease much slower than the local rate, but we
  want at least that. We will see in @sec:ls-wolfe that $m_1$ must be
  smaller than $1 \/ 2$.

  The Armijo condition has one weakness. Since $m_1 < 1$, the tilted
  line lies above the tangent line for $alpha > 0$, and for very small
  steps $phi_k$ is almost equal to its tangent line. So every small
  enough step satisfies the Armijo condition, and nothing in it forces
  the steps to be reasonably long: this is exactly the danger of
  @ex:ls-short-steps. If we rule out this danger, however, the Armijo
  condition alone is enough for convergence, and the proof is very
  simple.

  #theorem(title: "Convergence with the Armijo condition")[
    Let $f$ be differentiable and bounded below, and let $epsilon > 0$.
    Run @alg:ls-gradient-method where every step size $alpha_k$
    satisfies the Armijo condition @eq:ls-armijo, and the step sizes do
    not become too small: either $alpha_k >= overline(alpha)$ for some
    fixed $overline(alpha) > 0$, or, more generally,
    $sum_(k=0)^infinity alpha_k = +infinity$. Then the algorithm stops
    after finitely many iterations at a point with
    $norm(nabla f(x_k)) <= epsilon$.
  ] <thm:ls-armijo>

  #proof[
    The idea is that, as long as the method does not stop, every
    iteration decreases $f$ by a fixed amount, so $f$ would go to
    $-infinity$. We argue by contradiction: suppose the method never
    stops, so $norm(g_k) > epsilon$ for every $k$. Then
    $-phi'_k (0) = norm(g_k)^2 > epsilon^2$. The Armijo condition gives
    $ f(x_(k+1)) <= f(x_k) + m_1 alpha_k phi'_k (0)
      <= f(x_k) - m_1 epsilon^2 alpha_k. $
    Summing these inequalities for $k = 0, dots, K - 1$ (the
    intermediate values cancel, a telescoping sum) we get
    $ f(x_K) <= f(x_0) - m_1 epsilon^2 sum_(k=0)^(K-1) alpha_k. $
    If $alpha_k >= overline(alpha)$, the sum is at least
    $K overline(alpha)$; in the general case it tends to $+infinity$
    by hypothesis. Either way, $f(x_K) -> -infinity$ as
    $K -> infinity$, which contradicts the assumption that $f$ is
    bounded below. So at some iteration $norm(g_k) <= epsilon$, and the
    algorithm stops.
  ]

  The same proof shows what happens without the assumption that $f$
  is bounded below: either the values $f(x_k)$ tend to $-infinity$, or
  the algorithm finds a point with $norm(g_k) <= epsilon$. The functions
  we minimize are bounded below, so only the second case occurs. Since
  $epsilon$ is arbitrary, the norm of the gradient gets as close to
  zero as we want.

  Notice that the step sizes may tend to zero, provided they do so
  slowly: $alpha_k = 1 \/ (k+1)$ is allowed, $alpha_k = 1 \/ (k+1)^2$
  is not, exactly as in @sec:ls-step-size. The theorem says nothing
  about the derivative at the new point. Instead, it requires that the
  steps are not too small, and the Armijo condition alone cannot
  ensure this. We need a second condition, and this time it is a
  condition on the derivative.

  == The Wolfe Conditions <sec:ls-wolfe>

  The exact line search looks for a point where the derivative of the
  tomography goes from $phi'_k (0) < 0$ to $0$. The Wolfe condition
  asks much less: the derivative at the new point must only be a bit
  less negative than at the start.

  #definition(title: "Wolfe conditions")[
    Let $0 < m_1 < m_2 < 1$, where $m_1$ is the constant of the Armijo
    condition. A step size $alpha > 0$ satisfies the _Wolfe condition_
    if
    $ phi'_k (alpha) >= m_2 phi'_k (0), $ <eq:ls-wolfe>
    and the _strong Wolfe condition_ if
    $ abs(phi'_k (alpha)) <= m_2 abs(phi'_k (0)) = -m_2 phi'_k (0). $
    <eq:ls-strong-wolfe>
    A step that satisfies both the Armijo condition @eq:ls-armijo and
    the (strong) Wolfe condition is called an _Armijo--Wolfe step_.
  ] <def:wolfe>

  The constant $m_2$ is typically close to $1$, for example $0.9$ or
  $0.99$, while $m_1$ is close to $0$: the two constants are very
  different. For example, if $phi'_k (0) = -100$ and $m_2 = 0.99$, the
  Wolfe condition only asks $phi'_k (alpha) >= -99$. An exact line
  search would ask the derivative to go from $-100$ all the way to
  $0$; the Wolfe condition asks it to go from $-100$ to $-99$, which is
  much easier.

  Geometrically, we draw a line through $(0, phi_k (0))$ with slope
  $m_2 phi'_k (0)$, less steep than the tangent, and we accept the
  points where the graph of $phi_k$ is at least as flat as this line.
  Every local minimum of $phi_k$ is accepted, because there the
  derivative is $0 > m_2 phi'_k (0)$. The key property is what the
  condition rejects: the steps close to $0$. Near $alpha = 0$ the
  derivative is close to $phi'_k (0) < m_2 phi'_k (0)$, and it needs
  some room to grow from $-100$ to $-99$. So there is a "hole" near
  zero where the Wolfe condition fails. This is exactly what the Armijo
  condition was missing: arbitrarily short steps are now excluded.

  The plain Wolfe condition also accepts points with a large positive
  derivative, well beyond the minimum, which have little to do with
  the minimum we are looking for. The strong Wolfe condition removes
  them: with $phi'_k (0) = -100$ and $m_2 = 0.99$, the derivative
  $-99$ is accepted, but $+200$ is not. The strong Wolfe condition only
  asks $abs(phi'_k)$ to become a bit smaller than at the start, instead
  of very small as in @eq:ls-inner-tolerance. It restricts the accepted
  steps to neighborhoods of points where the derivative is zero. Alone,
  it is not enough: the derivative is zero at local minima, but also at
  local maxima and at saddle points of $phi_k$.

  The two conditions work well together. The Armijo condition
  guarantees a decrease of $f$, so it excludes local minima of $phi_k$
  above $f(x_k)$, and also local maxima. The Wolfe condition
  guarantees that the derivative has grown a little, so it excludes
  steps that are too short. Together they capture a neighborhood of the
  first local minimum to the right of $0$, possibly of a later one,
  which is what an exact line search would look for.

  #example(title: "Armijo--Wolfe steps on a tomography", extra: true)[
    Consider the tomography
    $ phi(alpha) = -alpha + alpha^2 / 2 - 0.7 e^(-16 (alpha - 2.6)^2), $
    which near $0$ is practically the parabola $-alpha + alpha^2 \/ 2$:
    $phi(0) = 0$ and $phi'(0) = -1$. It has a local minimum at
    $alpha = 1$ with $phi(1) = -0.5$, a local maximum at
    $alpha approx 2.267$, and a second local minimum at
    $alpha approx 2.526$ with $phi approx 0.023 > phi(0)$: a local
    minimum of the tomography that is worse than the starting point.
    Take $m_1 = 0.1$ and $m_2 = 0.5$ (a value of $m_2$ smaller than
    usual, to make the picture readable). The Armijo condition
    $phi(alpha) <= -0.1 alpha$ holds exactly on $(0, 1.8]$. The Wolfe
    condition $phi'(alpha) >= -0.5$ holds on $[0.5, 2.324]$ and on
    $[2.493, +infinity)$, and fails on the hole $[0, 0.5)$. Both
    conditions hold on $[0.5, 1.8]$, and the Armijo condition together
    with the strong Wolfe condition holds on $[0.5, 1.5]$. Strong Wolfe alone would also accept neighborhoods of the local
    maximum $2.267$ and of the bad minimum $2.526$; the Armijo
    condition rejects both (@fig:ls-armijo-wolfe).
  ] <ex:ls-armijo-wolfe>

  #let ls-phi(a) = (-a + a * a / 2
    - 0.7 * calc.exp(-16 * calc.pow(a - 2.6, 2)))
  #figure(diagram(plot.plot(..fig-plot-style, x-label: $alpha$,
    y-label: $phi(alpha)$, x-min: 0, x-max: 3.1, y-min: -0.8,
    y-max: 1.6, x-tick-step: 0.5, y-tick-step: 0.5, legend: none, {
      plot.add(domain: (0, 3.05), samples: 200, ls-phi,
        style: (stroke: fig-colors.primary + 1pt))
      plot.add(((0, 0), (0.75, -0.75)),
        style: (stroke: (paint: fig-colors.muted, dash: "dashed")))
      plot.add(((0, 0), (3.1, -0.31)),
        style: (stroke: fig-colors.secondary + 1pt))
      plot.add(((0.5, -0.72), (1.8, -0.72)),
        style: (stroke: fig-colors.tertiary + 3pt))
      plot.add(((2.35, ls-phi(2.35)), (3, ls-phi(3))), mark: "o",
        mark-size: 0.12, style: (stroke: none),
        mark-style: (fill: fig-colors.quaternary,
          stroke: fig-colors.quaternary))
    })), caption: [The tomography of @ex:ls-armijo-wolfe (blue), its
  tangent at $0$ (dashed) and the Armijo line with slope
  $m_1 phi'(0)$ (red). The Armijo condition accepts the points of the
  blue curve below the red line. The green segment marks the
  Armijo--Wolfe steps $[0.5, 1.8]$: they lie around the first local
  minimum, while the short steps near $0$ and the second local minimum,
  above $phi(0)$, are rejected. The two dots, at $alpha = 2.35$ and
  $alpha = 3$, show the trap of @sec:ls-algorithms: on the interval
  between them the curve stays above the red line, so no Armijo--Wolfe
  step lies there.]) <fig:ls-armijo-wolfe>

  The picture also shows why $m_1$ must be small. If the Armijo line is
  almost as steep as the tangent, it asks for so much decrease that it
  may cut off the minimum we want. In fact $m_1$ should never exceed
  $1 \/ 2$, because otherwise the condition fails even for quadratic
  functions.

  #proposition(title: [Why $m_1 < 1 \/ 2$])[
    Let $phi(alpha) = phi(0) + phi'(0) alpha + c alpha^2 \/ 2$ with
    $c > 0$ and $phi'(0) < 0$, and let $alpha^*$ be its minimizer. Then
    $alpha^*$ satisfies the Armijo condition if and only if
    $m_1 <= 1 \/ 2$.
  ] <prop:ls-m1-half>

  #proof(extra: true)[
    The minimizer is $alpha^* = -phi'(0) \/ c > 0$, so
    $c alpha^* = -phi'(0)$ and
    $ phi(alpha^*) = phi(0) + phi'(0) alpha^*
      + 1/2 (c alpha^*) alpha^* = phi(0) + 1/2 phi'(0) alpha^*. $
    In other words, the minimum of a parabola lies exactly on the line
    with half the initial slope. The Armijo condition
    $phi(alpha^*) <= phi(0) + m_1 phi'(0) alpha^*$ becomes
    $1/2 phi'(0) alpha^* <= m_1 phi'(0) alpha^*$. Dividing by the
    negative number $phi'(0) alpha^*$ reverses the inequality: $1/2 >=
    m_1$.
  ]

  Since the tomography of any $C^2$ function is close to a parabola
  near a minimum, a value $m_1 > 1 \/ 2$ would typically reject the
  exact minimizer for every function. To stay far from this limit, one
  takes $m_1$ very small.

  An algorithm that asks for an Armijo--Wolfe step at every iteration
  makes sense only if such a step exists. It does, under mild
  assumptions.

  #theorem(title: "Existence of Armijo–Wolfe steps")[
    Let $f in C^1$, let $phi'_k (0) < 0$, and assume that $phi_k$ is
    bounded below on $[0, +infinity)$. Let $0 < m_1 < m_2 < 1$. Then
    there is a step size $alpha > 0$ that satisfies the Armijo
    condition @eq:ls-armijo and the strong Wolfe condition
    @eq:ls-strong-wolfe (hence also the Wolfe condition @eq:ls-wolfe).
  ] <thm:ls-existence>

  Boundedness is needed: if $f$ is linear and decreasing along $d_k$,
  the derivative never grows, and no step satisfies the Wolfe
  condition. For our functions, which are bounded below, it holds for
  free. The idea of the proof is a picture. Near $0$ the Armijo
  condition holds and the Wolfe condition fails. Moving to the right,
  consider the first point where $phi_k$ crosses the Armijo line. Before
  reaching it, the slope of $phi_k$ must have become at least as flat
  as the slope $m_1 phi'_k (0)$ of the Armijo line, and this is flatter
  than the slope $m_2 phi'_k (0)$ required by the Wolfe condition. So
  the Wolfe condition is satisfied somewhere before the Armijo
  condition stops being satisfied. The mean value theorem turns this
  picture into a proof.

  #proof(extra: true)[
    Write $phi = phi_k$ and let
    $ell(alpha) = phi(0) + m_1 alpha phi'(0)$ be the Armijo line. Since
    $phi'(0) < 0$, the line $ell$ goes to $-infinity$, while $phi$ is
    bounded below, so $phi(alpha) > ell(alpha)$ for large $alpha$. For
    small $alpha > 0$ instead $phi(alpha) < ell(alpha)$, because
    $phi(alpha) = phi(0) + alpha phi'(0) + o(alpha)$ and
    $phi'(0) < m_1 phi'(0)$. By continuity there is a first point
    $hat(alpha) > 0$ with $phi(hat(alpha)) = ell(hat(alpha))$, and the
    Armijo condition holds on all of $(0, hat(alpha)]$. By the mean
    value theorem there is $alpha in (0, hat(alpha))$ with
    $ phi'(alpha) = (phi(hat(alpha)) - phi(0)) / hat(alpha)
      = m_1 phi'(0). $
    This $alpha$ satisfies the Armijo condition, since
    $alpha < hat(alpha)$. Moreover $phi'(alpha) = m_1 phi'(0)$ is
    negative and $abs(phi'(alpha)) = m_1 abs(phi'(0)) < m_2
    abs(phi'(0))$, so it satisfies the strong Wolfe condition.
  ]

  #important-box[
    The Armijo condition asks for a sufficient decrease: at least a
    fraction $m_1$ of the decrease promised by the tangent. The Wolfe
    condition asks the slope of the tomography to grow from
    $phi'_k (0)$ to at least $m_2 phi'_k (0)$, which forbids steps that
    are too short. With $0 < m_1 < m_2 < 1$ (in practice $m_1$ tiny,
    $m_1 < 1 \/ 2$, and $m_2$ close to $1$), steps satisfying both
    always exist, and they are much easier to find than a minimizer of
    the tomography.
  ]

  == Line Search Algorithms <sec:ls-algorithms>

  How do we find an Armijo--Wolfe step? The idea is simple. Every
  local minimum of $phi_k$ satisfies the strong Wolfe condition, so we
  run a method for minimizing $phi_k$ to the right of $0$, as in
  @sec:ls-exact, but we stop as soon as the current trial step
  satisfies both the Armijo and the Wolfe condition. It is the same
  method as before, but faster: before, it stopped only when the
  derivative was almost zero; now it stops as soon as the step gives a
  reasonable decrease and the derivative is a bit less negative than at
  the start, even if it is far from zero.

  There is one catch. A plain bisection can fail, and the reason is in
  @fig:ls-armijo-wolfe. Suppose the right endpoint is $alpha_(+) = 3$,
  where $phi' > 0$, and a trial step lands at $alpha_1 = 2.35$, where
  $phi'(alpha_1) < 0$. Bisection would keep the interval
  $[alpha_1, alpha_(+)] = [2.35, 3]$, because the derivative changes
  sign there. But on this interval the function stays above the Armijo
  line: it contains a local minimum, the bad one, and no Armijo--Wolfe
  step. The search would be doomed. The existence argument of
  @thm:ls-existence speaks about points between $0$ and the first
  crossing of the Armijo line, and the search must not leave that
  region. The fix is easy: the left endpoint may move only to a point
  that satisfies the Armijo condition. A trial step with
  $phi' < 0$ that violates the Armijo condition, such as $alpha_1$,
  becomes the new right endpoint instead.

  #algorithm(title: "Armijo–Wolfe line search")[
    Input: oracles for $phi = phi_k$ and $phi'$ (from $f$ and
    $nabla f$), with $phi'(0) < 0$; constants $0 < m_1 < m_2 < 1$; a
    first trial step $alpha > 0$ (e.g. $alpha = 1$); an expansion
    factor $beta > 1$ (e.g. $beta = 2$).
    + Set $alpha_(-) = 0$. (Phase 1: find a right endpoint.)
    + Repeat:
      + Compute $phi(alpha)$ and $phi'(alpha)$.
      + If $alpha$ satisfies the Armijo and the Wolfe condition, return
        $alpha$.
      + If the Armijo condition fails, or $phi'(alpha) >= 0$, set
        $alpha_(+) = alpha$ and go to phase 2.
      + Otherwise set $alpha_(-) = alpha$ and $alpha = beta alpha$.
    + Repeat (phase 2: shrink the interval):
      + Choose a trial step $alpha$ inside $(alpha_(-), alpha_(+))$,
        e.g. by safeguarded quadratic interpolation
        (@alg:ov-interpolation).
      + Compute $phi(alpha)$ and $phi'(alpha)$.
      + If $alpha$ satisfies the Armijo and the Wolfe condition, return
        $alpha$.
      + If $alpha$ satisfies the Armijo condition, set
        $alpha_(-) = alpha$; otherwise set $alpha_(+) = alpha$.
  ] <alg:ls-armijo-wolfe>

  In phase 2, a step that satisfies the Armijo condition but is not
  returned fails the Wolfe condition, so its derivative is still
  negative: it is a valid left endpoint. Every left endpoint thus
  satisfies the Armijo condition and has a negative derivative, and
  the interval always contains Armijo--Wolfe steps. The secant formula
  of @alg:ov-interpolation needs $phi'(alpha_(+)) > 0$; when the right
  endpoint was set because the Armijo condition failed with a negative
  derivative, one can use the midpoint instead.#extra With these rules
  the search always returns an Armijo--Wolfe step, and usually after
  very few trial steps.

  A simpler line search, used very often in practice, forgets the
  Wolfe condition altogether.

  #algorithm(title: "Backtracking line search")[
    Input: oracles for $phi = phi_k$, with $phi'(0) < 0$ known; a
    constant $0 < m_1 < 1$; a first trial step $alpha > 0$ (e.g.
    $alpha = 1$); a reduction factor $beta in (0, 1)$ (e.g.
    $beta = 1 \/ 2$).
    + While $phi(alpha) > phi(0) + m_1 alpha phi'(0)$, set
      $alpha = beta alpha$.
    + Return $alpha$.
  ] <alg:ls-backtracking>

  The loop ends because the Armijo condition holds for all small
  enough steps. Backtracking also works: it never takes steps that are
  unnecessarily short, because it reduces a step only after that step
  has failed the Armijo condition, that is, after it has been found too
  long.#extra But nothing in the algorithm itself prevents the accepted
  step from being extremely short: a proof needs an assumption on $f$,
  which we give in @sec:ls-smooth. Note that backtracking evaluates only $f$ at the
  trial points, not $nabla f$.#extra

  These line searches are very rough: a line search is a search on a
  line, here the anti-gradient line, and we stop it as soon as two
  simple inequalities hold. When we measure the cost of the gradient
  method, we must therefore distinguish the number of iterations from
  the number of function evaluations. Each iteration needs at least one
  evaluation of $f$ and $nabla f$, often two or more. The evaluations
  are usually the expensive part, so they are the right measure of
  cost; with a good line search their number per iteration stays small.

  === A numerical experiment

  As a test we take the _six-hump camel function_ of two variables,
  $ f(x) = (4 - 2.1 x_1^2 + x_1^4 / 3) x_1^2 + x_1 x_2
    + (-4 + 4 x_2^2) x_2^2, $
  a standard test function for optimization.#extra As its name says,
  it has six local minima: two deep ones, the global minima at
  $plus.minus (0.0898, -0.7127)$ with $f approx -1.0316$, and four less
  deep ones on the sides, with $f approx -0.2155$ and
  $f approx 2.1043$.#extra It is clearly not convex.

  We run @alg:ls-gradient-method with @alg:ls-armijo-wolfe from
  $x_0 = (1, 1)$. The first line search takes a very long step, and
  the next few iterations need some more evaluations to recover. After
  that, almost every line search ends after two trial steps (one in
  each phase) with an Armijo--Wolfe step, occasionally after three or
  five. The relative gap decreases at every iteration, as the Armijo
  condition guarantees, and so does the norm of the gradient. The
  method reaches a global minimum, but this is luck. From
  $x_0 = (1, 0)$ or $(1, 0.1)$ it reaches the other global minimum,
  and from $(1.3, 0.4)$ it converges to one of the non-global local
  minima. This is what one should always expect from a local method
  on a non-convex function: it reaches the minimum whose attraction
  basin contains the start, and a large basin only makes the desired
  outcome more likely.

  The observed convergence is linear, and the estimated rates are
  rarely close to $1$: the worst values seen were around $0.7$, and
  many were much smaller. So this simple method can be reasonably
  fast. As @thm:ls-exact-rate suggests, the rate depends on the
  conditioning of the Hessian at the limit point.

  #important-box[
    The gradient method with an Armijo--Wolfe line search needs only a
    few function evaluations per iteration, and it decreases $f$ at
    every step. A step that is "good enough" (sufficient decrease, not
    too short) is all the theory needs; minimizing the tomography
    accurately is a waste of evaluations.
  ]

  == Lipschitz Gradients: Steps Bounded Away from Zero <sec:ls-smooth>

  The backtracking line search (@alg:ls-backtracking) starts from a
  first trial step, often $alpha = 1$, and multiplies it by
  $beta < 1$ until the Armijo condition holds. If this happens many
  times, the accepted step $beta^j alpha$ is tiny, and the step sizes
  may go to zero so fast that the method stalls, as in
  @ex:ls-short-steps. The algorithm itself contains nothing that
  prevents this. What we would like to know is that there is a fixed
  length $overline(alpha) > 0$ such that every step in
  $(0, overline(alpha)]$ satisfies the Armijo condition, at every
  iterate. Then the loop stops at the latest when the trial step falls
  below $overline(alpha)$, so the accepted step is never shorter than
  $beta overline(alpha)$ (or the first trial step, if that is
  shorter). The steps are bounded away from zero, and
  @thm:ls-armijo gives convergence.

  When can this fail? The tomography decreases at $alpha = 0$. For the
  Armijo condition to fail at very short steps, $phi_k$ would have to
  stop decreasing almost immediately and then grow steeply: the point
  where $phi'_k$ first becomes zero would be extremely close to $0$.
  For an arbitrary function nothing excludes this, since the
  derivative may change as fast as it likes. So we must ask something
  of $f$: its derivative must not change too quickly. This is
  Lipschitz continuity, not of the function, but of its derivative.

  Recall Lipschitz continuity in one variable (@def:lipschitz): the
  change of the output is at most $L$ times the change of the input.
  In several variables the definition is the same with norms in place
  of absolute values, $abs(f(x) - f(z)) <= L norm(x - z)$. Since the
  derivative measures how fast a function changes, a Lipschitz
  function is simply a function with a bounded derivative, and this
  works in both directions (@prop:ls-lipschitz-derivatives below). Now
  we want the same property for the gradient. The gradient is a
  vector, so we measure its change with a norm as well.

  #definition(title: [$L$-smooth function of several variables])[
    Let $f: RR^n -> RR$ be differentiable and $L >= 0$. The function
    $f$ is _$L$-smooth_ if its gradient is $L$-Lipschitz:
    $ norm(nabla f(x) - nabla f(z)) <= L norm(x - z) quad
      "for all" x, z in RR^n. $ <nonum-eq>
  ] <def:ls-l-smooth>

  In other words, when we move from $x$ to $z$, the gradient changes
  at most $L$ times as much as the point. For $n = 1$ this is
  @def:l-smooth. Since a bounded derivative means a Lipschitz function,
  a Lipschitz gradient means a bounded derivative of the gradient, that
  is, a bounded Hessian.

  #proposition(title: "Lipschitz constants and derivatives")[
    Let $f: RR^n -> RR$ and $L >= 0$.
    + If $f in C^1$, then $f$ is $L$-Lipschitz if and only if
      $norm(nabla f(x)) <= L$ for every $x$.
    + If $f in C^2$, then $f$ is $L$-smooth if and only if
      $norm(nabla^2 f(x))_2 <= L$ for every $x$, that is, if and only
      if every eigenvalue $lambda$ of every Hessian $nabla^2 f(x)$
      satisfies $abs(lambda) <= L$.
  ] <prop:ls-lipschitz-derivatives>

  #proof(extra: true)[
    The idea is to compare the change of $f$ (or of $nabla f$) along a
    segment with its derivative.

    Part 1. Suppose $norm(nabla f) <= L$ everywhere. Fix $x, z$ and let
    $psi(t) = f(x + t(z - x))$ for $t in [0, 1]$. By
    @eq:ls-tomography-derivative, $psi'(t) = nabla f(x + t(z-x))^T
    (z - x)$. By the mean value theorem, $f(z) - f(x) = psi(1) -
    psi(0) = psi'(theta)$ for some $theta in (0, 1)$, and by the
    Cauchy--Schwarz inequality $abs(psi'(theta)) <= L norm(z - x)$.
    Conversely, suppose $f$ is $L$-Lipschitz, and let $x$ be a point
    with $nabla f(x) != 0$. Take the unit vector
    $d = nabla f(x) \/ norm(nabla f(x))$. The directional derivative
    along $d$ is $nabla f(x)^T d = norm(nabla f(x))$
    (@eq:mv-directional-gradient). It is the limit of
    $(f(x + t d) - f(x)) \/ t$ for $t -> 0^+$, and the absolute value
    of this ratio is at most $L norm(t d) \/ t = L$. So
    $norm(nabla f(x)) <= L$.

    Part 2. We repeat the argument for the gradient. Suppose
    $norm(nabla^2 f) <= L$ everywhere. The derivative of
    $t |-> nabla f(x + t(z - x))$ is $nabla^2 f(x + t(z-x)) (z - x)$,
    by the chain rule, because the Hessian is the Jacobian of the
    gradient. Integrating each component from $0$ to $1$,
    $ nabla f(z) - nabla f(x) = integral_0^1 nabla^2 f(x + t(z-x))
      (z - x) dif t, $ <nonum-eq>
    and the norm of an integral is at most the integral of the norm,
    so $norm(nabla f(z) - nabla f(x)) <= L norm(z - x)$. Conversely,
    if $f$ is $L$-smooth, then for every $v$ and every $t > 0$ we have
    $norm(nabla f(x + t v) - nabla f(x)) \/ t <= L norm(v)$, and the
    left side tends to $norm(nabla^2 f(x) v)$ as $t -> 0^+$. So
    $norm(nabla^2 f(x))_2 <= L$. Finally, the Hessian is symmetric,
    and the spectral norm of a symmetric matrix is the largest absolute
    value of its eigenvalues (@thm:spectral-norm,
    @prop:svd-symmetric).
  ]

  So a Lipschitz function has a bounded slope, and an $L$-smooth
  function has a bounded curvature: in every direction, the curvature
  is between $-L$ and $L$. If $f$ is also convex, its Hessians are
  positive semidefinite (@thm:mv-convex-derivatives), so their
  eigenvalues lie in $[0, L]$. For a quadratic function
  $f(x) = 1/2 x^T Q x + q^T x$ we have
  $nabla f(x) - nabla f(z) = Q (x - z)$, so $f$ is $L$-smooth with
  $L = norm(Q)_2$, the largest absolute value of an eigenvalue of $Q$.

  The key consequence is that the derivative of the tomography cannot
  change too fast either.

  #lemma(title: [Tomography of an $L$-smooth function])[
    Let $f$ be $L$-smooth, let $x, d in RR^n$ and
    $phi(alpha) = f(x + alpha d)$. Then $phi'$ is Lipschitz with
    constant $L norm(d)^2$. If $d = -g$ with $g = nabla f(x)$, then for
    every $alpha >= 0$
    $ phi'(alpha) <= -(1 - L alpha) norm(g)^2, $
    <eq:ls-smooth-derivative>
    $ phi(alpha) <= phi(0) - alpha (1 - (L alpha) / 2) norm(g)^2. $
    <eq:ls-quadratic-upper>
  ] <lem:ls-smooth-tomography>

  #proof[
    The idea is to transfer the Lipschitz constant of $nabla f$ to
    $phi'$, using the formula @eq:ls-tomography-derivative. For any
    $a, b$, by the Cauchy--Schwarz inequality and then the
    $L$-smoothness of $f$,
    $ abs(phi'(a) - phi'(b))
      = abs((nabla f(x + a d) - nabla f(x + b d))^T d)
      <= L norm((a - b) d) norm(d) = L norm(d)^2 abs(a - b). $
    <nonum-eq>
    Now let $d = -g$, so that $norm(d)^2 = norm(g)^2$ and
    $phi'(0) = -norm(g)^2$. With $b = 0$, the bound gives
    $phi'(alpha) <= phi'(0) + L alpha norm(g)^2$, which is
    @eq:ls-smooth-derivative. Integrating this inequality from $0$ to
    $alpha$,
    $ phi(alpha) - phi(0) = integral_0^alpha phi'(s) dif s
      <= integral_0^alpha (-1 + L s) norm(g)^2 dif s
      = -alpha norm(g)^2 + (L alpha^2) / 2 norm(g)^2, $ <nonum-eq>
    which is @eq:ls-quadratic-upper.
  ]

  The lemma says two things, both shown in @fig:ls-quadratic-upper.
  First, by @eq:ls-smooth-derivative the slope of the tomography is
  still negative on the whole interval $[0, 1 \/ L)$: along the
  anti-gradient, $f$ keeps decreasing for a length at least $1 \/ L$.
  The larger $L$, the faster the derivative can change, and the
  shorter this guaranteed interval. Second, by @eq:ls-quadratic-upper
  the tomography lies below a parabola that touches it at $alpha = 0$.
  The parabola has its minimum at $alpha = 1 \/ L$, with value
  $phi(0) - norm(g)^2 \/ (2 L)$.

  #figure(diagram({
    import cetz.draw: *
    let g = calc.tanh(2)
    let p0 = calc.ln(calc.cosh(2))
    let sx = 1.4
    let tomo(a) = calc.ln(calc.cosh(2 - g * a))
    let ub(a) = p0 - g * g * a + g * g * a * a / 2
    fig-axes((0, 0), (4.7, 2.5), labels: ($alpha$, []))
    line((sx, 0), (sx, 2.2),
      stroke: (paint: fig-colors.muted, dash: "dashed"))
    content((sx, 0), $1 \/ L$, anchor: "north")
    line(..range(0, 61).map(i => (sx * i * 0.05, tomo(i * 0.05))),
      stroke: fig-colors.primary + 1pt)
    line(..range(0, 53).map(i => (sx * i * 0.05, ub(i * 0.05))),
      stroke: fig-colors.secondary + 1pt)
    content((sx * 3, tomo(3)), text(fill: fig-colors.primary,
      $phi(alpha)$), anchor: "south")
    content((sx * 2.6, ub(2.6)), text(fill: fig-colors.secondary,
      $u(alpha)$), anchor: "west")
    fig-point((sx, ub(1)), color: fig-colors.secondary)
    fig-point((sx, tomo(1)), color: fig-colors.primary)
    fig-point((0, p0), label: $f(x_k)$, label-anchor: "east")
  }), caption: [The tomography $phi(alpha)$ (blue) of the $1$-smooth
  function $f(x) = ln cosh x$ at $x_k = 2$ along $d = -f'(2)$, and the
  parabola $u(alpha) = phi(0) - alpha norm(g)^2 + L alpha^2 norm(g)^2
  \/ 2$ of @eq:ls-quadratic-upper (red), with $L = 1$. The parabola
  touches $phi$ at $alpha = 0$ and stays above it. At its minimum,
  $alpha = 1 \/ L$ (dashed line), it guarantees a decrease of at least
  $norm(g)^2 \/ (2 L) approx 0.46$; the true decrease there is about
  $0.86$. The minimizer of $phi$, near $alpha approx 2.07$, is farther
  away: the step $1 \/ L$ is safe but cautious.])
  <fig:ls-quadratic-upper>

  From the lemma we get a lower bound on the steps chosen by both line
  searches of @sec:ls-algorithms.

  #theorem(title: "Line search steps are not too short")[
    Let $f$ be $L$-smooth with $L > 0$, let $g_k = nabla f(x_k) != 0$,
    $d_k = -g_k$, and $0 < m_1 < m_2 < 1$.
    + Every step size that satisfies the Wolfe condition @eq:ls-wolfe
      satisfies $alpha >= (1 - m_2) \/ L$.
    + Every step size $alpha in (0, 2 (1 - m_1) \/ L]$ satisfies the
      Armijo condition @eq:ls-armijo. Hence the backtracking line
      search with first trial step $alpha_0$ returns a step
      $alpha >= min(alpha_0, 2 beta (1 - m_1) \/ L)$.
  ] <thm:ls-step-bounds>

  #proof[
    The idea of part 1 is that the slope of the tomography must travel
    from $phi'_k (0)$ to $m_2 phi'_k (0)$, a change of
    $(1 - m_2) abs(phi'_k (0))$, and a Lipschitz slope needs a minimum
    distance to change that much. In formulas: the Wolfe condition asks
    $phi'_k (alpha) >= m_2 phi'_k (0) = -m_2 norm(g_k)^2$, while
    @eq:ls-smooth-derivative gives
    $phi'_k (alpha) <= -(1 - L alpha) norm(g_k)^2$. Both hold only if
    $-m_2 norm(g_k)^2 <= -(1 - L alpha) norm(g_k)^2$. Dividing by the
    negative number $-norm(g_k)^2$ gives $m_2 >= 1 - L alpha$, that is,
    $alpha >= (1 - m_2) \/ L$.

    For part 2, @eq:ls-quadratic-upper gives
    $phi_k (alpha) <= phi_k (0) - alpha (1 - L alpha \/ 2)
    norm(g_k)^2$. If $alpha <= 2 (1 - m_1) \/ L$, then
    $1 - L alpha \/ 2 >= m_1$, so
    $phi_k (alpha) <= phi_k (0) - m_1 alpha norm(g_k)^2$, which is the
    Armijo condition. Backtracking returns $alpha_0$ if $alpha_0$ is
    accepted. Otherwise the last rejected trial step was longer than
    $2 (1 - m_1) \/ L$, and the accepted step is $beta$ times that
    step.#extra
  ]

  The bounds do not depend on $k$: $L$ is a property of $f$, the same
  at every iterate, and $m_1$, $m_2$, $beta$ are fixed by us. So the
  steps are bounded away from zero for the whole run, which is exactly
  what @thm:ls-armijo needs.

  #corollary(title: [Convergence for $L$-smooth functions])[
    Let $f$ be $L$-smooth and bounded below, and let $epsilon > 0$.
    The gradient method (@alg:ls-gradient-method) with the
    Armijo--Wolfe line search (@alg:ls-armijo-wolfe) or with the
    backtracking line search (@alg:ls-backtracking) stops after
    finitely many iterations at a point with
    $norm(nabla f(x_k)) <= epsilon$.
  ] <cor:ls-smooth-convergence>

  #proof[
    All accepted steps satisfy the Armijo condition, and by
    @thm:ls-step-bounds they satisfy $alpha_k >= overline(alpha)$, with
    $overline(alpha) = (1 - m_2) \/ L$ for the Armijo--Wolfe line search
    and $overline(alpha) = min(alpha_0, 2 beta (1 - m_1) \/ L)$ for
    backtracking. Now apply @thm:ls-armijo.
  ]

  #important-box[
    $L$-smoothness (a Lipschitz gradient, or equivalently Hessians with
    eigenvalues in $[-L, L]$) is the assumption that makes line
    searches work. Along the anti-gradient the function keeps
    decreasing for a length at least $1 \/ L$, so the accepted steps
    can never become arbitrarily short, and the gradient method
    converges.
  ]

  == Rate of Convergence and Strong Convexity <sec:ls-strong-convexity>

  We now know that the gradient method with an Armijo--Wolfe line
  search converges. How fast? With the exact line search,
  @thm:ls-exact-rate gives a linear rate determined by the largest and
  smallest eigenvalues of the Hessian at the limit point. We may hope
  that the Armijo--Wolfe line search is roughly as fast, and in
  practice this is what happens. There is a catch, however. The rate
  $((kappa - 1) \/ (kappa + 1))^2$ makes sense only if the smallest
  eigenvalue is positive. If it is zero, then $kappa = infinity$ and
  the factor is $1$: the error at the next iteration may be as large as
  the error now, which is no rate at all.

  We met exactly this situation for quadratic functions. When $Q$ is
  positive definite, the gradient method converges linearly, with a
  rate dictated by the smallest eigenvalue (@sec:gm-convergence); when
  $Q$ is singular, it converges only sublinearly (@thm:gm-sublinear).
  For a quadratic function the Hessian is the constant matrix $Q$. For
  a general function the Hessian changes from point to point, so we
  need a lower bound on its smallest eigenvalue that holds everywhere.
  Convexity gives one, since all Hessians are positive semidefinite
  (@thm:mv-convex-derivatives), but the bound is $0$, the only bound
  that does not help. We need a bound strictly larger than zero, and
  so a property strictly stronger than convexity.

  #definition(title: "Strongly convex function")[
    Let $tau > 0$. A function $f: RR^n -> RR$ is _strongly convex_ with
    modulus $tau$, or _$tau$-convex_ for short, if the function
    $ f(x) - tau / 2 norm(x)^2 $ <nonum-eq>
    is convex.
  ] <def:strongly-convex>

  The function $tau \/ 2 norm(x)^2$ is a round paraboloid: its Hessian
  is $tau I$, so its curvature is $tau$ in every direction.
  Subtracting it means adding the concave function
  $-tau \/ 2 norm(x)^2$. The sum of a convex and a concave function is
  usually neither convex nor concave. So $f$ is $tau$-convex when it is
  so convex that it can lose a curvature $tau$ in every direction and
  still remain convex. A $tau$-convex function is in particular convex,
  because it is the sum of the convex functions
  $f(x) - tau \/ 2 norm(x)^2$ and $tau \/ 2 norm(x)^2$.

  #proposition(title: "Characterizations of strong convexity")[
    Let $f: RR^n -> RR$ and $tau > 0$.
    + $f$ is $tau$-convex if and only if, for all $x, z in RR^n$ and
      $theta in [0, 1]$,
      $ f(theta x + (1 - theta) z) <= theta f(x) + (1 - theta) f(z)
        - tau / 2 theta (1 - theta) norm(x - z)^2. $
      <eq:ls-strong-chord>
    + If $f in C^2$, then $f$ is $tau$-convex if and only if
      $lambda_min (nabla^2 f(x)) >= tau$ for every $x$, that is,
      $nabla^2 f(x) - tau I succ.eq 0$ for every $x$.
  ] <prop:ls-strong-convexity>

  #proof[
    Let $h(x) = f(x) - tau \/ 2 norm(x)^2$. For part 2, the Hessian of
    $tau \/ 2 norm(x)^2$ is $tau I$, so
    $nabla^2 h(x) = nabla^2 f(x) - tau I$. This matrix has the same
    eigenvectors as $nabla^2 f(x)$, and its eigenvalues are those of
    $nabla^2 f(x)$ minus $tau$. By @thm:mv-convex-derivatives, $h$ is
    convex if and only if $nabla^2 h(x) succ.eq 0$ for every $x$, that
    is, if and only if all eigenvalues of $nabla^2 f(x)$ are at least
    $tau$.

    For part 1, expanding the squared norms shows that, for
    $theta in [0, 1]$,
    $ theta norm(x)^2 + (1 - theta) norm(z)^2
      - norm(theta x + (1 - theta) z)^2
      = theta (1 - theta) norm(x - z)^2. $ <nonum-eq>
    The chord inequality of @def:convex for $h$ reads
    $h(theta x + (1 - theta) z) <= theta h(x) + (1 - theta) h(z)$.
    Writing $h$ in terms of $f$ and moving the norms to the right, we
    get exactly @eq:ls-strong-chord.#extra
  ]

  Part 1 says that the chord between two points lies above the graph
  not just somewhere, but by a margin that grows like the square of
  the distance between the points. Part 2 is the version we use: the
  curvature of $f$ is at least $tau$ everywhere and in every
  direction. For a quadratic function $1/2 x^T Q x + q^T x$ with
  $Q succ 0$, this means $tau = lambda_min (Q)$, and we already know
  that $L = lambda_max (Q)$ (for $Q succ.eq 0$). The positive definite
  case of @sec:gm-convergence and the singular case of @sec:gm-not-pd
  are exactly the strongly convex and the merely convex case.

  #example(title: "Smooth, strongly convex, or neither", extra: true)[
    In one variable, $f$ is $tau$-convex if $f'' >= tau$ and $L$-smooth
    if $abs(f'') <= L$. The function $f(x) = x^4$ is convex, but
    $f''(0) = 0$, so it is not strongly convex; and
    $f''(x) = 12 x^2$ is unbounded, so it is not $L$-smooth for any
    $L$. The function $f(x) = ln cosh x$ has $f'(x) = tanh x$ and
    $f''(x) = 1 \/ cosh^2 x in (0, 1]$: it is $1$-smooth and convex,
    but not strongly convex, because $f'' -> 0$ as $abs(x) -> infinity$
    (far from $0$ the function is almost linear, with slope $plus.minus
    1$). Finally, $f(x) = x^2 + ln cosh x$ has
    $f''(x) = 2 + 1 \/ cosh^2 x in (2, 3]$: it is $2$-convex and
    $3$-smooth.
  ] <ex:ls-strong-convexity>

  If $f in C^2$ is both $L$-smooth and $tau$-convex, then by
  @prop:ls-lipschitz-derivatives and @prop:ls-strong-convexity
  $ tau <= lambda_min (nabla^2 f(x)) <= lambda_max (nabla^2 f(x)) <= L
    quad "for every" x. $ <nonum-eq>
  The eigenvalues of all Hessians are bounded on both sides, and the
  ratio $kappa = L \/ tau >= 1$ bounds the condition number of every
  Hessian: it is a worst-case condition number of $f$. With both
  properties we can finally prove what we expect.

  #theorem(title: "Linear convergence with the Armijo–Wolfe line search")[
    Let $f$ be $L$-smooth and $tau$-convex, with $f^* = inf f$, and
    let $kappa = L \/ tau$. Run the gradient method with step sizes
    that satisfy the Armijo and the Wolfe conditions, with constants
    $0 < m_1 < m_2 < 1$. Then $f(x_k)$ converges to $f^*$ linearly:
    $ f(x_(k+1)) - f^* <= r (f(x_k) - f^*) $ <nonum-eq>
    with a constant $r < 1$ that depends only on $kappa$, $m_1$ and
    $m_2$. The rate $r$ gets worse (closer to $1$) when $kappa$ grows, when
    $m_1$ gets smaller and when $m_2$ gets larger.
  ] <thm:ls-linear>

  #proof(extra: true)[
    The idea is to combine two facts: each step decreases $f$ by a
    multiple of $norm(g_k)^2$, and $norm(g_k)^2$ is large when the gap
    $f(x_k) - f^*$ is large.

    First, by @thm:ls-step-bounds the step satisfies
    $alpha_k >= (1 - m_2) \/ L$, so the Armijo condition gives
    $ f(x_(k+1)) <= f(x_k) - m_1 alpha_k norm(g_k)^2
      <= f(x_k) - (m_1 (1 - m_2)) / L norm(g_k)^2. $ <nonum-eq>

    Second, let $h(x) = f(x) - tau \/ 2 norm(x)^2$, which is convex,
    with $nabla h(x) = nabla f(x) - tau x$. The first-order
    characterization @eq:mv-convex-first-order for $h$,
    $h(z) >= h(x) + nabla h(x)^T (z - x)$, becomes after expanding the
    norms
    $ f(z) >= f(x) + nabla f(x)^T (z - x) + tau / 2 norm(z - x)^2. $
    <nonum-eq>
    The right side is a quadratic function of $z$, minimized at
    $z = x - nabla f(x) \/ tau$, where its value is
    $f(x) - norm(nabla f(x))^2 \/ (2 tau)$. So
    $f(z) >= f(x) - norm(nabla f(x))^2 \/ (2 tau)$ for every $z$, and
    taking the infimum over $z$,
    $ norm(nabla f(x))^2 >= 2 tau (f(x) - f^*). $ <eq:ls-pl>
    In particular $f$ is bounded below.

    Combining the two facts with $x = x_k$,
    $ f(x_(k+1)) - f^* <= f(x_k) - f^*
      - (2 m_1 (1 - m_2) tau) / L (f(x_k) - f^*)
      = r (f(x_k) - f^*), $ <nonum-eq>
    with $r = 1 - 2 m_1 (1 - m_2) \/ kappa$. Since $m_1 < 1$,
    $m_2 > 0$ and $kappa >= 1$, we have $0 < r < 1$, and $r$ grows with
    $kappa$, decreases with $m_1$ and grows with $m_2$.
  ]

  The constant $r$ found in the proof is very pessimistic: with
  $m_1 = 10^(-3)$ and $m_2 = 0.9$ it is $1 - 2 dot.op 10^(-4) \/ kappa$,
  far worse than what is observed. What matters is the structure of
  the result.#extra The rate depends on the worst-case condition number
  $kappa = L \/ tau$, as in the quadratic case. It also depends on
  $m_1$ and $m_2$, and this reflects a real trade-off. A small $m_1$
  and an $m_2$ close to $1$ make the Armijo--Wolfe conditions easy to
  satisfy: we ask for little decrease and for a derivative only a
  little less steep. So the line search ends after few trial steps.
  But each iteration then makes less progress than the exact line
  search, which gives the largest possible decrease along the
  direction, and more iterations may be needed. What counts in the end
  is the total number of function evaluations, and in practice small
  $m_1$ and large $m_2$ work well.

  Asking that $f$ is $L$-smooth and $tau$-convex everywhere is a very
  strong requirement. $L$-smoothness is fairly common: for example,
  the loss functions of neural networks are typically $L$-smooth. But
  they are not convex, so they cannot be $tau$-convex. Fortunately the
  rate of convergence is a local property: it describes the tail of
  the sequence, when the iterates are already close to their limit
  $x^*$. The behavior of $f$ far from $x^*$ does not matter there. So
  if $f$ looks $L$-smooth and $tau$-convex in a neighborhood of $x^*$
  (for instance, if $f in C^2$ and $nabla^2 f(x^*)$ is positive
  definite, so that by continuity the Hessians near $x^*$ have
  eigenvalues between two positive constants), we can expect linear
  convergence in the tail, at a speed governed by the conditioning of
  the Hessians near $x^*$. This agrees with @thm:ls-exact-rate.

  #important-box[
    Two properties govern the gradient method on general functions.
    $L$-smoothness, an upper bound $L$ on the curvature, makes the line
    search work and gives convergence. $tau$-convexity, a lower bound
    $tau > 0$ on the curvature, gives linear convergence, with a rate
    that degrades as $kappa = L \/ tau$ grows. Both are needed only
    near the limit point to describe the speed in the tail.
  ]

  == Conditioning in Practice <sec:ls-conditioning-practice>

  We go back to the numerical experiment of @sec:ls-algorithms and
  look at it in the light of this theory. On the six-hump camel
  function from $x_0 = (1, 1)$, the convergence plot of the gap is not
  a straight line. It is irregular at the beginning, its slope changes
  around iteration 12, and after that the convergence is clearly
  linear. Plotting the iterates shows why: after about 12 iterations
  they no longer move visibly, because they are already inside a small
  ball around the limit point, the region where the local theory
  applies. The theory says nothing about the rest of the trajectory.

  At the global minimum $(0.0898, -0.7127)$ the gradient is almost
  zero and the Hessian has eigenvalues $approx 7.68$ and
  $approx 16.50$: both positive, the largest about twice the smallest.
  The function is not convex, since it has several local minima, but
  near this point it is strongly convex and very well conditioned,
  with $kappa approx 2.15$. Accordingly, the observed rate is about
  $0.1$; for comparison, the exact line search bound of
  @thm:ls-exact-rate gives $((kappa - 1) \/ (kappa + 1))^2 approx
  0.13$.#extra Only the very last iteration deviates, because the gap
  is then about $10^(-13)$, close to the accuracy of double precision.

  A second test function is far from convex: it has a large number of
  shallow local minima and a very deep global minimum. Starting near
  a shallow local minimum, the anti-gradient happens to point towards
  the global minimum, and the tomography along it has several local
  minima. The line search with first trial step $alpha = 1$ lands
  near the deep minimum, which is pure luck, and the method then
  converges quickly. With first trial step $alpha = 0.1$ instead, the
  method converges to a non-global local minimum, again quickly. From
  another start it moves back and forth for a while and then
  converges; near the limit the level sets are almost circles, and the
  Hessian has eigenvalues about $48$ and $52$, so $kappa approx 1.08$.
  The norm of the gradient drops by several orders of magnitude at
  each iteration.

  The bad example is the _Rosenbrock function_
  $ f(x) = (1 - x_1)^2 + 100 (x_2 - x_1^2)^2, $ <nonum-eq>
  with minimum $x^* = (1, 1)$ and $f^* = 0$.#extra Its level sets form
  a narrow curved valley, shaped like a banana, and the method must
  follow it to reach the minimum. Here the gradient method is
  extremely slow: after $1000$ iterations it is still far from $x^*$.
  The line search is not the problem, since it needs only a few trial
  steps per iteration; in one run, a very poor first trial step was
  repaired by a single interpolation step. The problem is the
  direction. Across the valley the function grows very fast, along it
  the function is almost flat, as in a quadratic function with one
  steep and one flat direction (@fig:gm-path). Any step with a
  component across the valley soon makes $f$ grow, so only short
  steps are accepted, and the progress along the valley is tiny. At an
  iterate after 49 iterations, the Hessian has eigenvalues four orders
  of magnitude apart. Even at $x^*$ the Hessian is
  $mat(802, -400; -400, 200)$, with eigenvalues $approx 0.40$ and
  $approx 1001.6$, so $kappa approx 2508$.#extra

  Strictly speaking, the theory applies only near the limit point,
  and the Rosenbrock iterates are not near it. Yet it gives the right
  picture: where the Hessians are ill-conditioned, the gradient method
  suffers, and where they are well-conditioned it works well,
  especially towards the end.

  #important-box[
    The Armijo--Wolfe line search is cheap and reliable, and we will
    keep it. The weak point of the gradient method is the direction:
    the anti-gradient is good when the Hessians are well-conditioned
    and very poor when they are ill-conditioned. Better directions are
    the subject of what follows.
  ]

  == Fixed Step Sizes <sec:ls-fixed-step>

  A line search is not always the best way to choose the step. In
  machine learning, for instance, practical training algorithms almost
  never use line searches, for several reasons. One is that function
  evaluations are what really costs. A large language model may have
  about $10^13$ parameters, and one evaluation of the loss and its
  gradient is spread over thousands of machines in a data center: it
  takes a long time and a lot of energy. Saving even one evaluation
  matters. An Armijo--Wolfe line search usually needs only one to
  three trial steps, but if each of them costs thousands of hours of
  computing time, even this is too much.

  Nor do we need a precise minimum along the line. That minimum is
  usually far from the minimum of $f$, so there is little to gain by
  approximating it closely. The Armijo and Wolfe conditions express
  exactly this: all we need is a reasonable step, neither too short
  nor too long. So why not compute such a step once and for all, and
  then simply use it?

  Seen in this light, a line search wastes information. At every trial
  point $x_k + alpha d_k$ it computes the function and the whole
  gradient, an expensive vector that says a lot about $f$ near that
  point. But it uses the gradient only through the directional
  derivative $phi'_k (alpha) = nabla f(x_k + alpha d_k)^T d_k$: one
  number out of $n$. Ideally, we would try a single point per
  iteration and use every new gradient in a cleverer way.

  Why do we use line searches at all? Because we insist that the
  method is monotone: $f$ must decrease at every iteration. This seems
  natural, since we want to minimize. But suppose that $f$ increases a
  little at one iteration and decreases much more at the next. Overall
  this may be more efficient than insisting on a decrease at every
  single step. Methods that allow this are called non-monotone, and in
  some cases they are the right choice.

  The opposite extreme of a line search is a _fixed step size_: we
  choose a value $alpha$ once and use $alpha_k = alpha$ at every
  iteration, without ever tuning it. The important point is that each
  iteration tries a single step; the step could also change from one
  iteration to the next, one value per iteration, and we will see such
  rules later.

  Can a fixed step size work at all? If the iterates converge, the
  distance between consecutive iterates must tend to zero. This
  distance is $norm(x_(k+1) - x_k) = alpha_k norm(d_k)$, so either the
  step size tends to zero, or the norm of the direction does. With the
  anti-gradient $d_k = -nabla f(x_k)$, not normalized, the direction
  itself tends to zero when the iterates approach a stationary point.
  So a fixed step size is conceivable. With a normalized direction,
  $norm(d_k) = 1$, it is not: the step sizes must then tend to zero.
  The argument relies on the gradient becoming small near a minimum.
  This is true for differentiable functions, but it fails for
  non-differentiable ones, where the gradient may stay large up to the
  minimum (think of $abs(x)$ near $0$); we return to this point in
  @sec:nd-harder.

  We also need a single step length that decreases $f$ from every
  point. This is impossible if the derivative of $f$ can change
  arbitrarily faster in some places than in others: there the
  tomography could stop decreasing after an arbitrarily short
  distance. So we need, once again, a bound on how fast the derivative
  changes: $L$-smoothness. Then @lem:ls-smooth-tomography tells us
  that the step $1 \/ L$ always decreases $f$.

  #theorem(title: "Gradient method with fixed step size")[
    Let $f$ be $L$-smooth with $L > 0$ and bounded below, with
    $f^* = inf f$. Consider the iteration
    $x_(k+1) = x_k - (1 \/ L) nabla f(x_k)$. Then for every $k$
    $ f(x_(k+1)) <= f(x_k) - 1 / (2 L) norm(nabla f(x_k))^2, $
    <eq:ls-fixed-decrease>
    and $norm(nabla f(x_k)) -> 0$.
  ] <thm:ls-fixed-step>

  #proof[
    The inequality @eq:ls-fixed-decrease is @eq:ls-quadratic-upper with
    $alpha = 1 \/ L$, $x = x_k$, $g = g_k$: then
    $alpha (1 - L alpha \/ 2) = 1 \/ (2 L)$. Summing it for
    $k = 0, dots, K - 1$ (a telescoping sum) gives
    $ 1 / (2 L) sum_(k=0)^(K-1) norm(g_k)^2 <= f(x_0) - f(x_K)
      <= f(x_0) - f^*. $ <nonum-eq>
    If $norm(g_k)$ did not tend to zero, infinitely many terms of the
    sum would be larger than some fixed positive number, and the sum
    would tend to $+infinity$, while the right side is finite. So
    $norm(g_k) -> 0$.
  ]

  The same bound shows that after $K$ iterations the smallest gradient
  norm seen so far is at most $sqrt(2 L (f(x_0) - f^*) \/ K)$, and that
  every fixed step $alpha in (0, 2 \/ L)$ works, with a guaranteed
  decrease $alpha (1 - L alpha \/ 2) norm(g_k)^2$, which is largest
  for $alpha = 1 \/ L$.#extra

  The decrease @eq:ls-fixed-decrease is an amount subtracted from the
  error, not a fixed fraction of it, and the amount shrinks with the
  gradient. So we cannot expect linear convergence in general. For
  convex functions the error goes to zero like $1 \/ k$.

  #theorem(title: "Sublinear rate with fixed step size")[
    Let $f$ be $L$-smooth with $L > 0$ and convex, with a minimum
    $x^*$, and run the iteration $x_(k+1) = x_k - (1 \/ L)
    nabla f(x_k)$. Then for every $k >= 1$
    $ f(x_k) - f^* <= (L norm(x_0 - x^*)^2) / (2 k). $
    <eq:ls-fixed-sublinear>
    So an $epsilon$-optimal solution is found after at most
    $L norm(x_0 - x^*)^2 \/ (2 epsilon)$ iterations.
  ] <thm:ls-fixed-sublinear>

  #proof(extra: true)[
    The idea is to show that every step brings the iterate closer to
    $x^*$, by an amount related to the gap. Let $x$ be an iterate,
    $g = nabla f(x)$ and $x^+ = x - g \/ L$. By convexity and
    @eq:mv-convex-first-order with $z = x^*$, we have
    $f^* >= f(x) + g^T (x^* - x)$, that is,
    $f(x) <= f^* + g^T (x - x^*)$. Together with
    @eq:ls-fixed-decrease,
    $ f(x^+) - f^* <= g^T (x - x^*) - 1 / (2 L) norm(g)^2
      = L / 2 (norm(x - x^*)^2 - norm(x - x^* - g \/ L)^2), $
    <nonum-eq>
    where the equality is checked by expanding the last squared norm.
    Since $x - x^* - g \/ L = x^+ - x^*$, we get
    $f(x^+) - f^* <= L \/ 2 (norm(x - x^*)^2 - norm(x^+ - x^*)^2)$.
    Writing this for $x = x_0, dots, x_(k-1)$ and summing, the
    right-hand sides telescope:
    $ sum_(i=1)^k (f(x_i) - f^*) <= L / 2 (norm(x_0 - x^*)^2
      - norm(x_k - x^*)^2) <= L / 2 norm(x_0 - x^*)^2. $ <nonum-eq>
    By @eq:ls-fixed-decrease the values $f(x_i)$ do not increase, so
    the last term $f(x_k) - f^*$ is the smallest of the $k$ terms, and
    $k (f(x_k) - f^*) <= L \/ 2 norm(x_0 - x^*)^2$.
  ]

  In other words, the cost of an $epsilon$-optimal solution grows like
  $L$ times the squared distance from the start to the optimum,
  divided by $epsilon$: a sublinear rate of the type $C \/ k$
  (@sec:gm-rates). The larger the Lipschitz constant, the worse the
  bound. This is the same form as the bound of @thm:gm-sublinear for
  the gradient method on quadratic functions with a singular
  $Q succ.eq 0$, where $L = lambda_max$. That result is an instance of
  this more general one.

  The rate $1 \/ k$ is not the best possible. There are methods for
  $L$-smooth functions whose error decreases like $1 \/ k^2$, so that
  the number of iterations grows like $1 \/ sqrt(epsilon)$ instead of
  $1 \/ epsilon$. For $epsilon = 10^(-6)$, this is about $10^3$
  instead of $10^6$, up to constants.#extra We will meet such methods
  in @sec:dg-accelerated. And $1 \/ sqrt(epsilon)$ cannot be improved: there is a lower
  bound which says that, for any algorithm, one can construct an
  $L$-smooth function on which that algorithm needs a number of
  iterations growing like $1 \/ sqrt(epsilon)$ to find an
  $epsilon$-optimal solution. The precise statement concerns convex
  functions, algorithms that only use values and gradients of $f$, and
  a dimension $n$ large compared with the number of
  iterations.#extra So $1 \/ epsilon$ (the gradient method with fixed
  step $1 \/ L$) and $1 \/ sqrt(epsilon)$ (the best possible) are the
  two important sublinear complexities for $L$-smooth functions.

  This does not contradict @thm:ls-linear, which gives linear
  convergence, much faster than any sublinear rate. The lower bound
  concerns all $L$-smooth functions, including those with flat
  directions, where the smallest eigenvalue of the Hessian is zero.
  Linear convergence requires a better-behaved function: one that is
  $tau$-convex, at least near the limit point. For such functions,
  methods with a fixed step size also converge linearly, as we show
  now.

  === Linear convergence for strongly convex functions

  For a quadratic function with a positive definite matrix, the
  gradient method converges linearly (@thm:gm-linear). The analogue
  of "all eigenvalues positive" for a general function is
  $tau$-convexity: the eigenvalues of every Hessian are at least
  $tau > 0$ (@prop:ls-strong-convexity). If $f$ is also $L$-smooth,
  they are at most $L$ (@prop:ls-lipschitz-derivatives). With both
  bounds, a fixed step gives linear convergence, and the proof even
  tells us which fixed step is best. It is not $1 \/ L$.

  #theorem(title: "Linear convergence with fixed step size")[
    Let $f: RR^n -> RR$ be twice continuously differentiable,
    $L$-smooth and $tau$-convex, with $0 < tau <= L$, and let $x^*$ be
    its minimum. Run the gradient method with a fixed step
    $alpha in (0, 2 \/ L)$:
    $x_(k+1) = x_k - alpha nabla f(x_k)$. Then for every $k$
    $ norm(x_(k+1) - x^*) <= r(alpha) norm(x_k - x^*), quad
      r(alpha) = max(abs(1 - alpha tau), abs(1 - alpha L)) < 1. $
    <eq:ls-fixed-linear>
    The factor $r(alpha)$ is smallest for $alpha = 2 \/ (L + tau)$,
    where
    $ r = (L - tau) / (L + tau) = (kappa - 1) / (kappa + 1), quad
      kappa = L / tau. $ <eq:ls-fixed-optimal-rate>
  ] <thm:ls-fixed-linear>

  #proof[
    The idea is to write the new distance from $x^*$ as a matrix times
    the old one, and then to bound the norm of that matrix. Let
    $e_k = x_k - x^*$. Since $nabla f(x^*) = 0$
    (@thm:mv-first-order), we may subtract it without changing
    anything:
    $ e_(k+1) = e_k - alpha (nabla f(x_k) - nabla f(x^*)). $
    <nonum-eq>

    Now we need the difference of two gradients. In one variable, the
    _mean value theorem_ says that if $h$ is differentiable on
    $[a, b]$, then $h(b) - h(a) = h'(z) (b - a)$ for some $z$ between
    $a$ and $b$: somewhere the tangent is parallel to the secant. Applied to
    $h = f'$, it would give $f'(x_k) - f'(x^*) = f''(z) (x_k - x^*)$.
    For the gradient, a vector, there is in general no single point
    $z$ that works for all $n$ components at once, but an average of
    Hessians along the segment does the job. Let
    $psi(t) = nabla f(x^* + t e_k)$ for $t in [0, 1]$. By the chain
    rule, $psi'(t) = nabla^2 f(x^* + t e_k) e_k$. Integrating each
    component from $0$ to $1$,
    $ nabla f(x_k) - nabla f(x^*) = psi(1) - psi(0)
      = H_k e_k, quad
      H_k = integral_0^1 nabla^2 f(x^* + t e_k) dif t, $ <nonum-eq>
    where the integral of a matrix is taken entry by entry. The matrix
    $H_k$ is symmetric. For every unit vector $v$,
    $v^T H_k v = integral_0^1 v^T nabla^2 f(x^* + t e_k) v dif t$
    lies in $[tau, L]$, because the integrand does
    (@thm:quadratic-form-bounds). Taking for $v$ a unit eigenvector of
    $H_k$, we see that every eigenvalue of $H_k$ lies in $[tau, L]$.

    So $e_(k+1) = (I - alpha H_k) e_k$, and
    $norm(e_(k+1)) <= norm(I - alpha H_k)_2 norm(e_k)$. The matrix
    $I - alpha H_k$ is symmetric with eigenvalues $1 - alpha lambda$,
    where $lambda$ runs over the eigenvalues of $H_k$, and the 2-norm
    of a symmetric matrix is its largest eigenvalue in absolute value
    (@thm:spectral-norm). As a function of $lambda$, the quantity
    $abs(1 - alpha lambda)$ has the shape of a V, so on $[tau, L]$ its
    maximum is reached at an endpoint. Hence
    $norm(I - alpha H_k)_2 <= r(alpha)$. Finally, $r(alpha) < 1$:
    since $alpha > 0$, both $1 - alpha tau$ and $1 - alpha L$ are
    smaller than $1$; since $alpha < 2 \/ L$, we have
    $1 - alpha tau >= 1 - alpha L > -1$.

    To find the best step, note that for $alpha <= 1 \/ L$ both
    quantities are non-negative and $r(alpha) = 1 - alpha tau$
    decreases with $alpha$. For larger $alpha$,
    $r(alpha) = max(1 - alpha tau, alpha L - 1)$ is the maximum of a
    decreasing and an increasing function, so it is smallest where the
    two are equal: $1 - alpha tau = alpha L - 1$, that is,
    $alpha = 2 \/ (L + tau)$. There
    $r = 1 - 2 tau \/ (L + tau) = (L - tau) \/ (L + tau)$, and dividing
    numerator and denominator by $tau$ gives
    @eq:ls-fixed-optimal-rate.#extra
  ]

  Three remarks help to read this result. First, the error is now
  measured in the input space, as the distance $norm(x_k - x^*)$, not
  as the gap $f(x_k) - f^*$. The two are related: $f$ is continuous,
  so the gap tends to zero when the distance does. More precisely,
  the second-order bounds give
  $f(x_k) - f^* <= L \/ 2 norm(x_k - x^*)^2$, so the gap decreases at
  least by the factor $r^2 = ((kappa - 1) \/ (kappa + 1))^2$ per
  iteration, up to a constant: the same factor as the bound
  @eq:gm-kantorovich-rate for the exact line search on quadratic
  functions.#extra Second, the best step $2 \/ (L + tau)$ lies between
  $1 \/ L$ and $2 \/ L$: it can be almost twice as long as the
  cautious step $1 \/ L$. The step $1 \/ L$ is short enough that $f$
  surely decreases along the whole step; the step $2 \/ (L + tau)$
  may overshoot the minimum along the line in some iterations, but it
  makes faster progress overall. Third, the rate
  $(kappa - 1) \/ (kappa + 1)$ is close to the best we can hope for
  with the anti-gradient, but using the step requires knowing $L$ and
  $tau$, which in practice are rarely known.

  @fig:ls-fixed-factor shows the factor $r(alpha)$ for the matrix with
  eigenvalues $4$ and $8$ used below.

  #figure(diagram(plot.plot(..fig-plot-style, x-label: $alpha$,
    y-label: [factor], x-min: 0, x-max: 0.3, y-min: 0, y-max: 1.45,
    x-tick-step: 0.05, y-tick-step: 0.5, legend: "inner-north", {
      plot.add(((0, 1), (0.3, 1)),
        style: (stroke: (paint: fig-colors.muted, dash: "dashed")))
      plot.add(domain: (0, 0.3), samples: 121, a => calc.abs(1 - 4 * a),
        style: (stroke: (paint: fig-colors.secondary, dash: "dashed")),
        label: $abs(1 - 4 alpha)$)
      plot.add(domain: (0, 0.3), samples: 121, a => calc.abs(1 - 8 * a),
        style: (stroke: (paint: fig-colors.tertiary, dash: "dashed")),
        label: $abs(1 - 8 alpha)$)
      plot.add(domain: (0, 0.3), samples: 121,
        a => calc.max(calc.abs(1 - 4 * a), calc.abs(1 - 8 * a)),
        style: (stroke: fig-colors.primary + 1pt), label: $r(alpha)$)
      plot.add(((0.125, 0.5), (1 / 6, 1 / 3)), mark: "o",
        mark-size: 0.12, style: (stroke: none),
        mark-style: (fill: fig-colors.primary,
          stroke: fig-colors.primary))
    })), caption: [The contraction factor $r(alpha)$ of
  @eq:ls-fixed-linear (solid) for $tau = 4$ and $L = 8$: it is the
  larger of the two dashed lines $abs(1 - tau alpha)$ and
  $abs(1 - L alpha)$. It is below the gray level $1$ exactly for
  $0 < alpha < 2 \/ L = 0.25$. The dots mark the cautious step
  $1 \/ L = 0.125$, with $r = 0.5$, and the best step
  $2 \/ (L + tau) = 1 \/ 6$, with $r = 1 \/ 3$, where the two lines
  cross.]) <fig:ls-fixed-factor>

  === Fixed steps in practice

  The experiment uses quadratic functions, where all the constants are
  known: $L = lambda_max$ and $tau = lambda_min$. Of course, for a
  quadratic function a fixed step is a poor choice, since the exact
  line search is free; the point is to see the trade-off. We take the
  function of @ex:gm-ellipses, $Q = mat(6, -2; -2, 6)$ with eigenvalues
  $4$ and $8$, $q = [10, 5]^T$, $x_0 = 0$ and the tolerance
  $epsilon = 10^(-7)$ on $norm(nabla f(x_k))$, and a second matrix
  $Q = mat(101, -99; -99, 101)$, with eigenvalues $2$ and $200$, so
  $kappa = 100$, with the same $q$ and $x_0$. @tab:ls-fixed-steps
  collects the results.

  #figure(table(columns: 4, align: (left, left, center, center),
    table.header([Eigenvalues], [Step $alpha$], [$r(alpha)$],
      [Iterations]),
    [$4, 8$], [exact line search], [---], [$12$],
    [$4, 8$], [$1 \/ L = 0.125$], [$0.5$], [$27$],
    [$4, 8$], [$2 \/ (L + tau) approx 0.167$], [$0.333$], [$17$],
    [$2, 200$], [exact line search], [---], [$346$],
    [$2, 200$], [$1 \/ L = 0.005$], [$0.99$], [$1839$],
    [$2, 200$], [$2 \/ (L + tau) approx 0.0099$], [$0.980$], [$927$],
    [$2, 200$], [$2 \/ L = 0.01$], [$1$], [never stops],
    [$2, 200$], [$0.0101$], [$1.02$], [diverges],
  ), caption: [The gradient method on two quadratic functions with
  exact line search and with fixed steps; $r(alpha)$ is the factor of
  @eq:ls-fixed-linear for the distance to $x^*$, and the iterations
  are those needed to reach $norm(nabla f(x_k)) <= 10^(-7)$.])
  <tab:ls-fixed-steps>

  On the first function, the exact line search alternates between two
  step sizes, about $0.227$ and $0.132$ (@ex:gm-ellipses). The fixed
  step $1 \/ L = 0.125$ is smaller than both, close to one of them and
  almost half of the other: it is cautious. The method still
  converges linearly, but the gap now decreases by about
  $r^2 = 0.25$ per iteration instead of about $0.04$, and the number
  of iterations more than doubles. The step $2 \/ (L + tau) = 1 \/ 6$
  lies between the two exact steps: in some iterations it is longer
  than the exact step, in others shorter. It is noticeably better
  than $1 \/ L$, though still worse than the exact line search.

  On the second function, with $kappa = 100$, even the exact line
  search needs hundreds of iterations. The step $1 \/ L$ does not reach
  the tolerance within $1000$ iterations, while
  $2 \/ (L + tau)$, almost twice as long, needs about half as many as
  $1 \/ L$. But look at the last two rows. With $alpha = 2 \/ L$, twice
  the cautious step, the component of the error along the eigenvector
  of $lambda_max = 200$ is multiplied by $1 - 200 alpha = -1$ at every
  iteration: it never shrinks, and the function stops improving. With
  a slightly larger step the method diverges.

  #important-box[
    A fixed step size saves all the function evaluations of a line
    search, at the price of robustness. It needs good estimates of $L$
    (and, for linear convergence, of $tau$): a step a bit too small
    makes the method slow, and a step only a small factor larger than
    the safe value makes it diverge. A line search, in any form, adapts
    to the function and converges under the assumptions of
    @cor:ls-smooth-convergence. In general, the more effort a method spends on
    the line search, the fewer iterations it needs, but each iteration
    costs more function evaluations.
  ]

  #important-box[
    With the anti-gradient, a fixed step size can work, because the
    direction itself shrinks as the method converges. For an $L$-smooth
    function the step $1 \/ L$ decreases $f$ by at least
    $norm(nabla f(x_k))^2 \/ (2 L)$ at every iteration. For convex
    functions this gives the sublinear rate
    $L norm(x_0 - x^*)^2 \/ (2 k)$; the best possible rate for
    $L$-smooth functions is of order $1 \/ k^2$. Linear convergence
    needs strong convexity: then the fixed step $2 \/ (L + tau)$
    shrinks the distance to $x^*$ by the factor
    $(kappa - 1) \/ (kappa + 1)$ at every iteration.
  ]
]
