#import "../lib.typ": *

#let chapter-abstract = [
  This chapter extends the gradient method from quadratic functions to
  general differentiable functions of $n$ variables. The direction is
  still the anti-gradient, but the best step along it can no longer be
  computed with a formula: choosing it is a problem of one variable,
  the line search. We first show that the step must be neither too
  long nor too short, and that a step size may tend to zero only
  slowly. With exact line search the method converges near a minimum
  like the gradient method on the quadratic defined by the Hessian. An
  approximate line search also works, if its accuracy is tied to the
  norm of the gradient. Much weaker requirements are enough: the
  Armijo condition asks for a sufficient decrease, the Wolfe condition
  forbids steps that are too short. We prove that steps satisfying
  both always exist, and we describe line search algorithms that find
  them with very few function evaluations.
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
    factor $tau > 1$ (e.g. $tau = 2$).
    + Set $alpha_(-) = 0$. (Phase 1: find a right endpoint.)
    + Repeat:
      + Compute $phi(alpha)$ and $phi'(alpha)$.
      + If $alpha$ satisfies the Armijo and the Wolfe condition, return
        $alpha$.
      + If the Armijo condition fails, or $phi'(alpha) >= 0$, set
        $alpha_(+) = alpha$ and go to phase 2.
      + Otherwise set $alpha_(-) = alpha$ and $alpha = tau alpha$.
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
    $alpha = 1$); a reduction factor $tau in (0, 1)$ (e.g.
    $tau = 1 \/ 2$).
    + While $phi(alpha) > phi(0) + m_1 alpha phi'(0)$, set
      $alpha = tau alpha$.
    + Return $alpha$.
  ] <alg:ls-backtracking>

  The loop ends because the Armijo condition holds for all small
  enough steps. Backtracking also works: it never takes steps that are
  unnecessarily short, because it reduces a step only after that step
  has failed the Armijo condition, that is, after it has been found too
  long.#extra A rigorous proof needs an extra assumption on $f$ and is
  not given here. Note that backtracking evaluates only $f$ at the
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
]
