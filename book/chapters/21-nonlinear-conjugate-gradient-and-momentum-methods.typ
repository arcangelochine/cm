#import "../lib.typ": *

#let chapter-abstract = [
  Quasi-Newton methods need a matrix, and for problems with very many
  variables even the few vectors stored by L-BFGS may be too many.
  This chapter studies methods that only add to the anti-gradient a
  multiple of the previous direction or step, at a cost of $O(n)$
  memory and time per iteration. The nonlinear conjugate gradient
  method extends linear CG with a line search; four classical
  formulas for its coefficient coincide on quadratic functions but
  behave very differently in general, and restarts make them
  reliable. The heavy ball method adds momentum to the gradient
  method with a fixed step: with the right parameters its linear rate
  depends on $sqrt(kappa)$ instead of $kappa$, but the parameters are
  hard to find. Accelerated gradient methods reach the optimal
  complexity $O(1 \/ sqrt(epsilon))$ for $L$-smooth convex
  functions. None of these momentum methods needs to decrease $f$ at
  every step.
]

#chapter(title: "Nonlinear Conjugate Gradient and Momentum Methods",
  abstract: chapter-abstract, toc: true)[
  == Deflecting the Gradient <sec:dg-deflection>

  Let us look back at the methods of the previous chapters. The
  gradient method with a line search always converges, and it
  converges reasonably fast when the Hessian at the limit point is well
  conditioned; when it is badly conditioned, the method crawls
  (@sec:ls-conditioning-practice). Newton's method transforms the
  space so that the Hessian becomes the identity, and with a line
  search it converges very fast, but it must form the Hessian and
  solve a linear system with it at every iteration
  (@sec:nm-cost). Quasi-Newton methods such as BFGS build an
  approximation of the Hessian from the gradients they compute, at
  $O(n^2)$ cost per iteration, and L-BFGS reduces this to $O(k n)$ by
  keeping only the last $k$ pairs $(s_i, y_i)$ (@sec:qn-lbfgs).

  All these methods compute the direction as a matrix times the
  anti-gradient, $d_k = -M_k g_k$, where $g_k = nabla f(x_k)$. The
  matrix twists the anti-gradient into a better direction. But a
  matrix costs $O(n^2)$ in memory and time, or $O(k n)$ if it is kept
  in the compact form of L-BFGS. We can make $k$ smaller and smaller,
  but at some point the matrix stops being useful, and unfortunately
  this happens exactly when $n$ is huge, which is the case we care
  about most. We need a different approach.

  If we do not use a matrix, the simplest way to change the
  anti-gradient is to add a vector to it. A vector costs $O(n)$ memory
  and $O(n)$ operations, as the gradient itself, so this is the cheap
  option: if we cannot afford a matrix, we can at least afford one or
  two vectors. Which vector? It must contain information that the
  current gradient does not have, so it must come from the previous
  iterations, as the matrix $H_k$ of a quasi-Newton method does. One
  piece of information we surely have is the direction that brought
  us to $x_k$: the previous direction $d_(k-1)$. This gives the
  _deflected gradient_ direction
  $ d_k = -g_k + beta_k d_(k-1), $ <eq:dg-deflected>
  where $beta_k$ is a scalar to be chosen, and $d_0 = -g_0$. In other
  words, the previous direction bends, or deflects, the anti-gradient.
  This is exactly how the conjugate gradient method for linear systems
  builds its directions (@alg:cg), so the idea is not new to us.

  Why is this a sensible idea? Unrolling the recursion shows that the
  direction is a compressed history of all the gradients seen so far.
  The first direction is $-g_0$. The second is $-g_1 + beta_1 d_0$, a
  linear combination of $g_1$ and $g_0$. The third is $-g_2$ plus a
  multiple of $d_1$, so a linear combination of $g_2$, $g_1$ and
  $g_0$, and so on. A quasi-Newton matrix also stores information
  about all past gradients, but in a full matrix; here the information
  is squeezed into a single vector. So we must expect a weaker effect
  on the speed of convergence, but at a much lower cost, and for very
  large problems this may be the only option left.

  === Descent is no longer automatic

  For Newton-type directions $d_k = -M_k g_k$, a positive definite
  $M_k$ guarantees a descent direction (@def:nm-descent-direction),
  since $g_k^T d_k = -g_k^T M_k g_k < 0$. For a deflected direction
  there is no such guarantee:
  $ g_k^T d_k = -norm(g_k)^2 + beta_k g_k^T d_(k-1). $ <nonum-eq>
  If the term $beta_k d_(k-1)$ is large compared with $g_k$, it can
  swamp the anti-gradient, and the result may have a non-negative
  inner product with $g_k$. We could make $beta_k$ very small: then
  $d_k$ is almost $-g_k$, which is a descent direction. But then the
  method is almost the gradient method, and there is no reason to
  expect it to be any better. So $beta_k$ must be large enough to
  change the direction in a useful way, and not so large that the
  direction stops being a descent direction. In the first part of
  this chapter we insist on descent directions, as in all the methods
  seen so far; in the second part we shall drop this requirement.

  There is one case in which the problem disappears. If $alpha_(k-1)$
  is an exact line search step along $d_(k-1)$, then the derivative of
  $f$ along the line is zero at the new point, that is,
  $g_k^T d_(k-1) = 0$, and $g_k^T d_k = -norm(g_k)^2 < 0$ for every
  $beta_k$. With an inexact line search, $g_k^T d_(k-1)$ is only small,
  and the sign of $g_k^T d_k$ depends on $beta_k$.#extra

  #important-box[
    A deflected direction $-g_k + beta_k d_(k-1)$ costs only $O(n)$
    and carries a compressed memory of all past gradients. Its weak
    point is the choice of $beta_k$: too small, and the method is the
    gradient method; too large, and the direction may not be a
    descent direction.
  ]

  == The Nonlinear Conjugate Gradient Method <sec:dg-ncg>

  For a quadratic function, we already know a formula for $beta_k$
  that works perfectly: the one of the conjugate gradient method
  (@alg:cg). There, $A$ is symmetric positive definite,
  $f(x) = 1/2 x^T A x - b^T x$, and the residual $r_j = A x_j - b$ is
  exactly the gradient $g_j$. With this notation, the coefficient of
  @alg:cg reads $beta_k = norm(g_k)^2 \/ norm(g_(k-1))^2$, and the step
  is the exact line search step. The _nonlinear conjugate gradient
  method_ (NCG) uses the same direction update @eq:dg-deflected for a
  general function $f$, with a formula for $beta_k$ that uses only
  gradients. The complication is that there is not one such formula,
  but several, which all give the same $beta_k$ when $f$ is quadratic
  and the line search is exact. The four classical ones are the
  following.

  #definition(title: "Nonlinear conjugate gradient formulas")[
    Let $g_k = nabla f(x_k)$, let $d_(k-1)$ be the previous direction
    and let $y_(k-1) = g_k - g_(k-1)$. The _Fletcher--Reeves_ (FR),
    _Polak--Ribière_ (PR), _Hestenes--Stiefel_ (HS) and _Dai--Yuan_
    (DY) formulas are
    $ beta_k^"FR" = norm(g_k)^2 / norm(g_(k-1))^2, quad
      beta_k^"PR" = (g_k^T y_(k-1)) / norm(g_(k-1))^2, $ <nonum-eq>
    $ beta_k^"HS" = (g_k^T y_(k-1)) / (d_(k-1)^T y_(k-1)), quad
      beta_k^"DY" = norm(g_k)^2 / (d_(k-1)^T y_(k-1)). $ <nonum-eq>
  ] <def:dg-ncg-formulas>

  There is a pattern. The numerator is either $norm(g_k)^2$ or
  $g_k^T (g_k - g_(k-1))$, and the denominator is either
  $norm(g_(k-1))^2$ or $d_(k-1)^T (g_k - g_(k-1))$; the four formulas
  are the four combinations. Fletcher--Reeves, the first formula to be
  proposed, only needs the number $norm(g_(k-1))^2$ from the previous
  iteration. The other three use the difference of gradients, so they
  must also store the previous gradient: one vector more.

  #proposition(title: "The formulas agree on quadratic functions")[
    Let $f(x) = 1/2 x^T A x - b^T x$ with $A$ symmetric positive
    definite. Start from $x_0$ with $d_0 = -g_0$, and at every
    iteration use the exact line search step along $d_k$ and one of
    the four formulas of @def:dg-ncg-formulas for $beta_k$. Then,
    whatever formula is used (and even if the formula changes from one
    iteration to the next), the iterates are those of the conjugate
    gradient method (@alg:cg) started from $x_0$, as long as
    $g_k != 0$.
  ] <prop:dg-ncg-quadratic>

  #proof(extra: true)[
    The idea is to show, by induction on $k$, that all four formulas
    give the CG coefficient $norm(g_k)^2 \/ norm(g_(k-1))^2$. Suppose
    that the iterates and directions up to $x_k$ and $d_(k-1)$
    coincide with those of CG. Then the orthogonality relations of
    @prop:cg-orthogonality hold for them: $g_k^T g_(k-1) = 0$ and
    $g_k^T d_(k-1) = 0$. Moreover
    $g_(k-1)^T d_(k-1) = -norm(g_(k-1))^2$, because
    $d_(k-1) = -g_(k-1) + beta_(k-1) d_(k-2)$ and
    $g_(k-1)^T d_(k-2) = 0$ (for $k = 1$ simply because
    $d_0 = -g_0$). Now compute the two possible numerators and
    denominators:
    $ g_k^T (g_k - g_(k-1)) = norm(g_k)^2 - g_k^T g_(k-1)
      = norm(g_k)^2, $ <nonum-eq>
    $ d_(k-1)^T (g_k - g_(k-1)) = d_(k-1)^T g_k - d_(k-1)^T g_(k-1)
      = 0 + norm(g_(k-1))^2. $ <nonum-eq>
    So each numerator equals $norm(g_k)^2$ and each denominator
    equals $norm(g_(k-1))^2$: all four formulas give the CG value, the
    new direction is the CG direction, and the exact line search step
    is the CG step $alpha_(k+1)$ of @alg:cg. This completes the
    induction.
  ]

  For a quadratic function, NCG with any of the four formulas is
  therefore the conjugate gradient method, and it finds the minimum in
  at most $n$ iterations (@cor:cg-finite-termination). For other
  functions the four values of $beta_k$ differ, and there is no way to
  know in advance which one is best for a given function.

  The proposition also requires the exact line search. For a
  quadratic function this costs $O(n)$ (@prop:cg-line-search), but in
  general it is not available, so NCG uses the usual Armijo--Wolfe
  line search (@alg:ls-armijo-wolfe), or backtracking. The whole
  method is short.

  #algorithm(title: "Nonlinear conjugate gradient (NCG)")[
    Input: $f$ and its gradient, a starting point $x_0$, a choice of
    formula for $beta_k$, a restart period $R$ (or none), a tolerance
    $epsilon$.
    + Compute $g_0 = nabla f(x_0)$ and set $d_0 = -g_0$.
    + For $k = 0, 1, 2, dots$:
      + If $norm(g_k) <= epsilon$, stop and return $x_k$.
      + Find $alpha_k$ by an Armijo--Wolfe line search along $d_k$.
      + Set $x_(k+1) = x_k + alpha_k d_k$ and compute
        $g_(k+1) = nabla f(x_(k+1))$.
      + Compute $beta_(k+1)$ with the chosen formula; set
        $beta_(k+1) = max(beta_(k+1), 0)$.
      + If a restart is due ($k + 1$ is a multiple of $R$), set
        $beta_(k+1) = 0$.
      + Set $d_(k+1) = -g_(k+1) + beta_(k+1) d_k$.
  ] <alg:dg-ncg>

  Everything except the formula for $beta_k$ is the same in all
  variants. The cost per iteration is that of the gradient method plus
  a few inner products and vector sums, $O(n)$, and the memory is one
  or two vectors more than for the gradient method: the previous
  direction and, for PR, HS and DY, the previous gradient. The two
  lines of @alg:dg-ncg that may set $beta_(k+1) = 0$ are explained
  next.

  === Restarts

  When $beta_(k+1) = 0$, the new direction is the anti-gradient: the
  method forgets the past and makes one gradient step. This is called
  a _restart_, because the method behaves as if it started again from
  scratch, with $x_(k+1)$ as the starting point. Restarts are used in
  two ways.

  The first is the _dynamic restart_: the theory of the PR and HS
  methods shows that negative values of $beta_k$ should not be
  accepted, so whenever the formula gives $beta_k < 0$ the method uses
  $beta_k = 0$ instead. A negative $beta_k$ means that the method
  turns back against the direction it was following, and the theory
  advises against it. (With this safeguard, the PR method is often
  called PR+.)#extra In practice, $beta_k$ varies a lot from one
  iteration to the next, but it is usually positive.

  The second is the _periodic restart_: every $R$ iterations, the
  method sets $beta_k = 0$ whatever the formula says. This helps in
  particular the Fletcher--Reeves method, which has a typical weakness.
  To see it, suppose for simplicity that the line search is exact, so
  that $g_k^T d_(k-1) = 0$. Then $g_k^T d_k = -norm(g_k)^2$, and the
  cosine of the angle between $d_k$ and the anti-gradient
  (@eq:nm-cos) is
  $ cos theta_k = (-g_k^T d_k) / (norm(g_k) norm(d_k))
    = norm(g_k) / norm(d_k), quad
    norm(d_k)^2 = norm(g_k)^2 + beta_k^2 norm(d_(k-1))^2. $ <nonum-eq>
  Suppose the method has made a bad step: $d_(k-1)$ was almost
  orthogonal to $g_(k-1)$, so the step was short. Then $x_k$ is close
  to $x_(k-1)$, the gradient has barely changed, and
  $beta_k^"FR" = norm(g_k)^2 \/ norm(g_(k-1))^2$ is close to $1$. So
  $norm(d_k) >= beta_k norm(d_(k-1))$ is about as large as
  $norm(d_(k-1))$, which was much larger than the gradient; the cosine
  is close to zero again, and the next step is short again. One bad
  step tends to cause another. A restart breaks the chain. The PR
  formula has a built-in defense: when $g_k approx g_(k-1)$, its
  numerator $g_k^T (g_k - g_(k-1))$ is close to zero, so
  $beta_k^"PR" approx 0$ and the method restarts by itself.#extra

  Restarts also give the simplest convergence proof. If the method
  restarts every $R$ iterations, then every $R$-th iteration is a
  gradient step with an Armijo--Wolfe line search, while the other
  iterations do not increase $f$, as long as their directions are
  descent directions. Looking only at the restart iterations, we see a
  gradient method, and its convergence theory (in particular
  @thm:nm-zoutendijk with $cos theta = 1$) applies. Without restarts,
  there are functions on which some of these methods do not converge.
  In practice an implementation also restarts whenever $d_k$ is not
  a descent direction, so that the line search is always
  possible.#extra

  === Convergence

  The analysis of NCG is difficult. There is a deep theory that
  connects these methods with quasi-Newton methods, which we do not
  present. One result is easy to relate to what we know. In the tail
  of the convergence, under suitable assumptions, NCG has _$n$-step
  quadratic convergence_: there is a constant $C$ such that
  $ norm(x_(k+n) - x^*) <= C norm(x_k - x^*)^2. $ <eq:dg-n-step>
  In other words, the error after $n$ more iterations is bounded by
  the square of the current error, as Newton's method does in a single
  iteration (@thm:nm-local). This is plausible. Near the minimum, $f$
  is very close to its second-order model, a quadratic function. If we
  froze the Hessian at $x_k$ and ran $n$ iterations of linear CG on
  that model, we would minimize it exactly
  (@cor:cg-finite-termination), which is one Newton step. NCG does
  something similar, except that the Hessian is not frozen; but near
  the minimum the iterates move little, so the Hessian changes little.

  This is not a strong result, however, because it is not
  dimension-independent. Quadratic convergence is wonderful: six
  iterations would reach any precision. Here, though, each
  "iteration" is $n$ steps, so six of them are $6 n$ steps, and with
  $10^8$ variables this is useless. In the same way, the theory
  suggests restarting every $n$ iterations, which is impossible when
  $n$ is huge. These results tell us that NCG has a solid theoretical
  basis, but not exactly when and how well it works.

  == Numerical Experiments <sec:dg-ncg-experiments>

  We first run NCG, with the Armijo--Wolfe line search of
  @alg:ls-armijo-wolfe, on the quadratic function in two variables
  whose Hessian has eigenvalues $2$ and $200$ (as in
  @tab:ls-fixed-steps). The first iteration is a gradient step, and
  the second lands on the minimum: the method converges in two
  iterations, as linear CG does for $n = 2$, and all four formulas
  give indistinguishable runs. This shows something interesting about
  the line search. The theory of CG assumes the exact line search, and
  here we did not compute it with the formula, which requires the
  matrix. But the Armijo--Wolfe line search uses quadratic
  interpolation, and a quadratic interpolant of a quadratic function
  is the function itself, so the line search finds the exact step
  without knowing the matrix.

  On the six-hump camel function of @sec:ls-algorithms, a
  well-conditioned problem, the four formulas behave very differently.
  The Fletcher--Reeves method moves along a spiral: the gradient
  points toward the minimum, but the previous direction keeps pushing
  the iterates in the direction they were moving before. It converges,
  but more slowly than the gradient method. The Polak--Ribière method
  converges much faster, and the Hestenes--Stiefel method does about as
  well or even better. The Dai--Yuan method first behaves like
  Hestenes--Stiefel and then like Fletcher--Reeves. The same algorithm
  with a slightly different formula has completely different
  behavior. Fletcher--Reeves is respected as the first formula, but it
  is usually not considered the best one today. With a periodic
  restart every three iterations, Fletcher--Reeves improves a lot.

  On the badly conditioned Rosenbrock function of
  @sec:ls-conditioning-practice, NCG shows its value. The
  Fletcher--Reeves method makes a good second step, then the direction
  points the wrong way and the method needs some time to recover; it
  runs in circles for a while. It is much less efficient than BFGS or
  Newton's method, but in about $500$ iterations it reaches an error
  of $10^(-14)$, while the gradient method is still far from the
  minimum after $10 thin 000$ iterations. Periodic restarts every five
  iterations help Fletcher--Reeves here too. The other formulas behave
  differently again: sometimes they overshoot and come back, because
  the previous direction points one way and the gradient the other.
  One of them shows in its last iterations the gap sequence
  $10^(-4)$, $10^(-8)$, $10^(-11)$, $10^(-16)$, which looks like
  quadratic convergence. With $n = 2$, $n$-step quadratic convergence
  means that two iterations do what one Newton iteration does, which
  is very good.

  The line search remains cheap: usually one or two function
  evaluations per iteration, sometimes up to about ten, never many
  tens.

  #important-box[
    NCG costs only slightly more than the gradient method, in time and
    in memory (one or two extra vectors), and with a minimum of tuning
    it is typically much faster. It has two non-obvious parameters:
    which formula for $beta_k$ to use, and when to restart, that is,
    to forget the past and make a gradient step. All formulas coincide
    on quadratic functions and differ elsewhere.
  ]

  == The Heavy Ball Method <sec:dg-heavy-ball>

  The method used most often to train neural networks is not NCG but a
  close relative. It uses the same ingredients, the new gradient and
  the previous step, but in a different way. The _heavy ball method_
  computes
  $ x_(k+1) = x_k - alpha nabla f(x_k) + beta (x_k - x_(k-1)), $
  <eq:dg-heavy-ball>
  with $x_(-1) = x_0$, so that the first step is a gradient step. The
  difference from NCG is that $beta$ multiplies the previous
  displacement $x_k - x_(k-1)$ directly, not a direction along which a
  line search is then made. The two coefficients are chosen separately:
  $alpha$ plays the role of a step size and $beta$ the role of the
  weight of the past. The term $beta (x_k - x_(k-1))$ is called the
  _momentum_ term. If $beta = 0$, the method is the gradient method
  with fixed step $alpha$.

  The name comes from a physical picture. Think of the iterate not as a
  point without mass but as a heavy ball of lead, rolling on a surface
  without friction. If the ball went from $x_(k-1)$ to $x_k$, and no
  force acted on it, it would keep going in the same direction:
  inertia. But a force does act on it, the anti-gradient, which pushes
  it toward lower values of $f$, as gravity pushes a ball down the
  graph of $f$. A point without mass, as in the gradient method, would
  turn sharply and follow the force at once. A heavy ball moves in a
  combination of the direction it had and the direction of the force,
  and the coefficients $beta$ and $alpha$ set the weights of the two.

  The heavy ball method is not a descent method: the step
  @eq:dg-heavy-ball need not decrease $f$, and $-nabla f(x_k)$ plus
  the momentum term need not be a descent direction. So a line search
  along it may fail, and the method does not use one. It should be
  seen as an evolution of the gradient method with a fixed step size
  (@sec:ls-fixed-step), not of the gradient method with a line search:
  $alpha$ and $beta$ are fixed values, $alpha$ of the order of the
  fixed steps $1 \/ L$ or $2 \/ (L + tau)$ of @thm:ls-fixed-linear,
  and $beta$ in $[0, 1)$.

  The effect of momentum is best seen in a narrow valley, as in
  @fig:dg-heavy-ball. The gradient method bounces from one side of the
  valley to the other: it makes a short step, the gradient on the
  other side points almost backward, and the iterates zigzag while
  advancing slowly along the valley. The heavy ball does not reverse
  at once, because it remembers the previous step, and it makes longer
  steps along the bottom of the valley.

  #figure(diagram({
    import cetz.draw: *
    // f(x) = (x_1^2 + 25 x_2^2) / 2: L = 25, tau = 1, kappa = 25.
    let sc = 0.75
    let lam = (1.0, 25.0)
    let stp = 2.0 / 26.0
    let aa = 4.0 / 36.0
    let bb = 4.0 / 9.0
    let start = (-4.0, 0.4)
    let gm = (start,)
    let cur = start
    for k in array.range(12) {
      cur = (cur.at(0) * (1 - stp * lam.at(0)),
        cur.at(1) * (1 - stp * lam.at(1)))
      gm.push(cur)
    }
    let hb = (start,)
    let prev = start
    cur = start
    for k in array.range(12) {
      let nxt = (
        cur.at(0) - aa * lam.at(0) * cur.at(0)
          + bb * (cur.at(0) - prev.at(0)),
        cur.at(1) - aa * lam.at(1) * cur.at(1)
          + bb * (cur.at(1) - prev.at(1)),
      )
      prev = cur
      cur = nxt
      hb.push(cur)
    }
    let sp(p) = (sc * p.at(0), sc * p.at(1))
    for c in (20.0, 5.0, 1.25) {
      circle((0, 0), radius: (sc * calc.sqrt(c), sc * calc.sqrt(c) / 5),
        stroke: fig-colors.muted + 0.5pt)
    }
    fig-axes((-3.6, -1.0), (3.6, 1.0))
    line(..gm.map(sp), stroke: fig-colors.secondary + 0.8pt)
    for p in gm { fig-point(sp(p), color: fig-colors.secondary) }
    line(..hb.map(sp), stroke: fig-colors.primary + 0.8pt)
    for p in hb { fig-point(sp(p), color: fig-colors.primary) }
    fig-point(sp(start), label: $x_0$, label-anchor: "south-east")
    fig-point((0, 0), label: $x^*$, label-anchor: "north-west")
    content(sp(gm.at(12)), text(fill: fig-colors.secondary,
      $x_(12)^"GM"$), anchor: "south-west")
  }), caption: [Twelve iterations of the gradient method with the best
  fixed step $2 \/ (L + tau)$ (path ending at $x_(12)^"GM"$) and of the
  heavy ball method with the parameters of @thm:dg-heavy-ball (path
  reaching $x^*$), on $f(x) = (x_1^2 + 25 x_2^2) \/ 2$, so $kappa = 25$,
  with some level sets. The gradient method zigzags across the valley
  and advances slowly along it. The heavy ball overshoots more across
  the valley, so that $f$ even increases in the first two iterations,
  but its momentum carries it quickly along the valley.])
  <fig:dg-heavy-ball>

  === Convergence on strongly convex quadratic functions

  For $L$-smooth and $tau$-convex functions, suitable values of
  $alpha$ and $beta$ give (almost) linear convergence with the rate
  $(sqrt(kappa) - 1) \/ (sqrt(kappa) + 1)$, where $kappa = L \/ tau$,
  instead of the rate $(kappa - 1) \/ (kappa + 1)$ of the gradient
  method with the best fixed step (@eq:ls-fixed-optimal-rate). We
  state and prove this for quadratic functions, where the argument is
  complete; the general case is discussed after the proof.

  #theorem(title: "Heavy ball on strongly convex quadratic functions")[
    Let $f(x) = 1/2 x^T Q x + q^T x$, where $Q$ is symmetric with all
    eigenvalues in $[tau, L]$, $0 < tau < L$, and let $x^*$ be its
    minimum. Run the heavy ball method @eq:dg-heavy-ball with
    $ alpha = 4 / (sqrt(L) + sqrt(tau))^2, quad
      beta = ((sqrt(L) - sqrt(tau)) / (sqrt(L) + sqrt(tau)))^2. $
    <eq:dg-heavy-ball-parameters>
    Let $rho = sqrt(beta) = (sqrt(kappa) - 1) \/ (sqrt(kappa) + 1)$
    with $kappa = L \/ tau$. Then for every $epsilon > 0$ there is a
    $k_0$ such that
    $ norm(x_k - x^*) <= sqrt(2) (rho + epsilon)^k norm(x_0 - x^*)
      quad "for all" k >= k_0. $ <eq:dg-heavy-ball-rate>
  ] <thm:dg-heavy-ball>

  #proof[
    The idea is the one used for the gradient method with a fixed step
    (@thm:ls-fixed-linear): write the new error as a matrix times the
    old one. The new feature is that the error depends on the two
    previous iterates, so the matrix acts on pairs of vectors. Let
    $e_k = x_k - x^*$. Since $nabla f(x^*) = 0$, we have
    $nabla f(x_k) = nabla f(x_k) - nabla f(x^*) = Q e_k$. Subtracting
    $x^*$ from both sides of @eq:dg-heavy-ball, and writing
    $x_k - x_(k-1) = e_k - e_(k-1)$, we get
    $ e_(k+1) = e_k - alpha Q e_k + beta (e_k - e_(k-1))
      = ((1 + beta) I - alpha Q) e_k - beta e_(k-1). $ <nonum-eq>
    This is a two-term recurrence. To turn it into a one-term
    recurrence, stack two consecutive errors into one vector of
    $RR^(2 n)$:
    $ vec(e_(k+1), e_k) = T vec(e_k, e_(k-1)), quad
      T = mat((1 + beta) I - alpha Q, -beta I; I, 0). $ <nonum-eq>
    By induction,
    $vec(e_k, e_(k-1)) = T^k vec(e_0, e_(-1))$, and $e_(-1) = e_0$.

    _Reduction to $2 times 2$ blocks._ Let $Q = U Lambda U^T$ be the
    spectral decomposition of $Q$ (@thm:spectral), with eigenvalues
    $lambda_1, dots, lambda_n$. In the variables $U^T e_k$, every block
    of $T$ becomes diagonal, so the recurrence splits into $n$
    independent recurrences, one for each eigenvalue $lambda$, each
    governed by the $2 times 2$ matrix
    $ T_lambda = mat(1 + beta - alpha lambda, -beta; 1, 0). $ <nonum-eq>
    Up to an orthogonal change of variables and a reordering of the
    components, $T$ is block diagonal with the blocks $T_lambda$, so
    its eigenvalues are those of the blocks.

    _The eigenvalues of the blocks._ The eigenvalues $mu$ of
    $T_lambda$ are the roots of
    $mu^2 - (1 + beta - alpha lambda) mu + beta = 0$. If the
    discriminant is not positive,
    $(1 + beta - alpha lambda)^2 <= 4 beta$, the two roots are complex
    conjugate (or a double real root), and since their product is
    $beta$, both have modulus $sqrt(beta)$. The condition on the
    discriminant reads $abs(1 + beta - alpha lambda) <= 2 sqrt(beta)$,
    that is,
    $ (1 - sqrt(beta))^2 <= alpha lambda <= (1 + sqrt(beta))^2. $
    <nonum-eq>
    With the choice @eq:dg-heavy-ball-parameters,
    $1 - sqrt(beta) = 2 sqrt(tau) \/ (sqrt(L) + sqrt(tau))$ and
    $1 + sqrt(beta) = 2 sqrt(L) \/ (sqrt(L) + sqrt(tau))$, so the two
    bounds are exactly $alpha tau$ and $alpha L$. Hence the condition
    holds for every eigenvalue $lambda in [tau, L]$, and every
    eigenvalue of $T$ has modulus $sqrt(beta) = rho$.#extra

    _From eigenvalues to norms._ The largest modulus of the
    eigenvalues of a square matrix is its _spectral radius_ $rho(T)$;
    we have shown $rho(T) = rho < 1$. For a symmetric matrix the
    spectral radius is the 2-norm (@thm:spectral-norm), and we would be
    done. But $T$ is not symmetric, and its norm can be larger than
    $1$: then the error can grow at some iterations. What saves us is
    _Gelfand's formula_,
    $ rho(T) = lim_(k -> oo) norm(T^k)^(1 \/ k), $ <nonum-eq>
    valid for every square matrix and every matrix norm (we do not
    prove it). By the definition of limit, for every $epsilon > 0$
    there is $k_0$ such that $norm(T^k) <= (rho + epsilon)^k$ for
    $k >= k_0$. Then
    $ norm(e_k) <= norm(vec(e_k, e_(k-1))) <= norm(T^k)
      norm(vec(e_0, e_0)) <= (rho + epsilon)^k sqrt(2) norm(e_0). $
    <nonum-eq>
  ]

  In other words, in the first iterations the distance from the
  minimum may grow, but as the iterations go on, the method converges
  linearly with a rate closer and closer to $rho$. This is why the
  convergence is only "almost" linear: the rate $rho$ itself is
  approached but not guaranteed from the first iteration. (Here the
  blocks $T_tau$ and $T_L$ have a double eigenvalue and are not
  diagonalizable, so $norm(T^k)$ behaves like $k rho^k$, and the extra
  factor $k$ is what $epsilon$ absorbs.)#extra Many proofs of this
  result skip the step from the spectral radius to the norm, and
  conclude linear convergence directly from $rho(T) < 1$; this step is
  exactly where care is needed.

  The rate $(sqrt(kappa) - 1) \/ (sqrt(kappa) + 1)$ is the same as in
  the bound for linear CG (@thm:cg-kappa-bound): with $kappa$ replaced
  by $sqrt(kappa)$, it is much better than the rate of the gradient
  method. Even when the two numbers look close, the difference is
  large.

  #example(title: "Gradient versus heavy ball rates")[
    Let $kappa = 1000$. The gradient method with the best fixed step
    reduces the distance from $x^*$ at least by the factor
    $(kappa - 1) \/ (kappa + 1) approx 0.998$ per iteration (for the
    gap $f(x_k) - f^*$ the factor is its square, about $0.996$). The
    heavy ball method reduces it asymptotically by
    $(sqrt(kappa) - 1) \/ (sqrt(kappa) + 1) approx 0.939$. After $100$
    iterations, $0.998^(100) approx 0.82$: the gradient method has cut
    the error by less than a fifth. But $0.939^(100) approx 1.8 dot
    10^(-3)$: the heavy ball method has cut it by almost three orders
    of magnitude.
  ] <ex:dg-rates>

  For a general function that is $L$-smooth and $tau$-convex, the
  same argument can be attempted with the averaged Hessian $H_k$ of
  the proof of @thm:ls-fixed-linear in place of $Q$. But then the
  matrix $T_k$ changes at every iteration, and a product of different
  matrices, each with spectral radius less than $1$, need not tend to
  zero. In fact, for the parameters @eq:dg-heavy-ball-parameters
  there are $L$-smooth, $tau$-convex functions, not quadratic, on
  which the heavy ball method does not converge. The result does hold
  locally: near a minimum where $f$ is twice continuously
  differentiable and the Hessian is positive definite, $f$ is almost
  quadratic and the rate of @thm:dg-heavy-ball is recovered, with $tau$
  and $L$ the extreme eigenvalues of $nabla^2 f(x^*)$.#extra When $f$
  is convex and $L$-smooth but not $tau$-convex, the worst-case bound
  of the heavy ball method is the same sublinear one as for the
  gradient method (@thm:ls-fixed-sublinear), although in practice it
  is typically faster.

  === Choosing the parameters in practice

  On the quadratic function with Hessian eigenvalues $2$ and $200$,
  the parameters @eq:dg-heavy-ball-parameters are $alpha approx 0.0165$
  and $beta approx 0.669$, and the heavy ball method reaches an error
  of $10^(-15)$ in about $100$ iterations. The gradient method with
  exact line search needs several times as many, and the fair
  comparison, with the gradient method with fixed steps $1 \/ L$ or
  $2 \/ (L + tau)$, is even more favorable to the heavy ball.

  But these are magic values: they require $L$ and $tau$, which are
  rarely known. In practice, $alpha$ and $beta$ are found by grid
  search, and then new phenomena appear. A common choice is
  $beta = 0.9$. With it, on the same quadratic function, the method
  still converges about as fast as the gradient method, but it is
  _non-monotone_: the error sometimes grows for a while and then
  decreases again (@fig:dg-heavy-ball shows a mild version of this).
  We have not met this behavior before, because all our methods so
  far were descent methods. With $beta = 0.7$, close to the optimal
  value, the convergence is fast, and still non-monotone. Many values
  of $beta$ give good behavior, so $beta$ is not too hard to choose.

  The step $alpha$ is a different matter. With $beta$ at its optimal
  value, an $alpha$ twice as large as the optimal one makes the method
  diverge. The reason is a vicious circle: $alpha$ multiplies the
  gradient, so a bad step leads to a point with a larger gradient,
  which gives an even larger step to a point with an even larger
  gradient, and the iterates explode.

  On the Rosenbrock function, with $beta = 0.9$, the steps
  $alpha = 0.1$ and $alpha = 0.01$ both fail. The step
  $alpha = 0.001$ works, but slowly: after $1000$ iterations the error
  is about $10^(-5)$. Slightly larger steps work much better, and the
  best value found reaches $10^(-12)$ in about $900$ iterations; a
  little more, and the method no longer converges, also when $beta$
  is changed. This is far from Newton's method, BFGS or probably NCG.
  But the gradient method is still at about $10^(-7)$ after
  $10 thin 000$ iterations, and the heavy ball method is extremely
  cheap: no line search, only one extra vector, the previous step.

  #important-box[
    The heavy ball method adds momentum $beta (x_k - x_(k-1))$ to the
    gradient method with a fixed step. On $tau$-convex quadratic
    functions, with the right $alpha$ and $beta$, its rate depends on
    $sqrt(kappa)$ instead of $kappa$, which is a huge gain for
    ill-conditioned problems. It is not a descent method, so it uses
    no line search. Its weak point is the choice of the parameters:
    $beta$ is forgiving, but a slightly wrong $alpha$ makes the method
    much slower or makes it diverge.
  ]

  == Accelerated Gradient Methods <sec:dg-accelerated>

  A close relative of the heavy ball method changes the order of the
  operations. From $x_k$, it first moves along the previous step
  without computing anything, to the point
  $y_k = x_k + beta_k (x_k - x_(k-1))$. Only there does it compute the
  gradient, and it makes a fixed gradient step from $y_k$, not from
  $x_k$. The heavy ball method, instead, computes the gradient at
  $x_k$, before moving. This is the _accelerated gradient method_,
  also called Nesterov's method.

  #algorithm(title: "Accelerated gradient method")[
    Input: an $L$-smooth function $f$, the constant $L$, a starting
    point $x_0$.
    + Set $x_(-1) = x_0$.
    + For $k = 0, 1, 2, dots$:
      + Set $beta_k = 0$ if $k = 0$, and
        $beta_k = (k - 1) \/ (k + 2)$ otherwise.
      + Set $y_k = x_k + beta_k (x_k - x_(k-1))$.
      + Set $x_(k+1) = y_k - (1 \/ L) nabla f(y_k)$.
  ] <alg:dg-accelerated>

  The method is parameter-free in theory, apart from $L$: the momentum
  coefficient is not a fixed value but a precise sequence, which
  tends to $1$. The sequence looks like black magic, and many
  different formulas for it exist, some simpler and some more
  complicated; the one in @alg:dg-accelerated is a common simple
  choice.#extra It is not magic, of course. Behind it is a theory in
  which, at every iteration, the method builds a quadratic function
  that lies above $f$, as in @eq:ls-quadratic-upper, and the steps are
  those that are guaranteed to make the best progress on these upper
  models.

  #theorem(title: "Convergence of the accelerated gradient method")[
    Let $f: RR^n -> RR$ be convex and $L$-smooth, with a minimum
    $x^*$, and let $f^* = f(x^*)$. Then the iterates of
    @alg:dg-accelerated satisfy, for every $k >= 1$,
    $ f(x_k) - f^* <= (2 L norm(x_0 - x^*)^2) / (k + 1)^2. $
    <eq:dg-accelerated-rate>
    So an $epsilon$-optimal solution is reached in
    $O(sqrt(L \/ epsilon) norm(x_0 - x^*))$ iterations.
  ] <thm:dg-accelerated>

  We omit the proof, which is a careful bookkeeping of the upper
  models. The constant $2$ is the one of this particular choice of
  $beta_k$.#extra The important point is the dependence on $k$: the
  error decreases like $1 \/ k^2$, not like $1 \/ k$ as for the
  gradient method with fixed step $1 \/ L$ (@thm:ls-fixed-sublinear)
  and, in the worst case, for the heavy ball method. In terms of
  accuracy, $O(1 \/ sqrt(epsilon))$ iterations instead of
  $O(1 \/ epsilon)$. By the lower bound of @sec:ls-fixed-step, no
  method that uses only values and gradients can do better in the
  worst case for this class of functions. So the accelerated gradient
  method is _optimal_: it reaches the best possible worst-case
  complexity.

  For $tau$-convex functions, the accelerated gradient method is not
  faster than the heavy ball method, at least in theory: both converge
  linearly with essentially the same rate, governed by
  $sqrt(kappa)$. The variant for $tau$-convex functions uses the
  constant $beta = (sqrt(kappa) - 1) \/ (sqrt(kappa) + 1)$, so it
  also needs $tau$, and it reduces the gap at least by a factor
  $1 - 1 \/ sqrt(kappa)$ per iteration; unlike the heavy ball method,
  this guarantee holds for all $L$-smooth, $tau$-convex functions, not
  only near the minimum.#extra

  In practice, experience with the accelerated gradient method is
  mixed. Many works use it successfully; in other experiments it is
  hard to make it perform well. One explanation is in its design: its
  formulas are built to guarantee the best worst-case behavior, to
  resist as much as possible the things that can go wrong. Such a
  cautious method typically achieves exactly its worst-case rate, and
  on easier functions, where it could go faster, it does not speed up
  much. Methods with parameters, such as the heavy ball method, can be
  tuned to go much faster on a given problem, if the right parameters
  are found; the accelerated gradient method has essentially no
  parameters, so it is robust, and it gives what it gives.

  == Methods That Do Not Descend <sec:dg-non-descent>

  Until the nonlinear conjugate gradient method, every method in this
  book chose a descent direction at every iteration and made $f$
  decrease. The heavy ball and accelerated gradient methods do not.
  They may zigzag, and $f$ may increase at some iterations, but they
  converge, and they can converge fast. This is more than a curiosity.
  In these methods a descent direction is always available, the
  anti-gradient, and we deliberately move along other directions
  because the anti-gradient is not a good one. In the next chapters we
  meet problems in which there is no gradient, because $f$ is not
  differentiable, and a descent direction may not be available at
  all. The methods of this chapter show that convergence does not
  require descent at every step.

  #important-box[
    Momentum methods move along directions that need not be descent
    directions, and they still converge, often faster than the
    gradient method. Giving up monotone decrease is what makes them
    fast and cheap, and it prepares the ground for methods for
    non-differentiable functions, where descent cannot be guaranteed.
  ]
]
