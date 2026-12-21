#import "../lib.typ": *

#let chapter-abstract = [
  All the methods of the previous chapters assume a reliable gradient.
  This chapter studies what happens without one, for convex functions.
  Gradients may be too expensive, as in machine learning, where the
  objective is a sum over billions of data and mini-batch gradients
  replace the true one; or they may not exist, as with the 1-norm used
  to obtain sparse models. On non-differentiable functions, smooth
  methods reach the minimum without recognizing it. The replacement of
  the gradient is the subgradient, a global linear lower bound; the
  subdifferential characterizes optimality. Lower complexity bounds,
  the lack of descent and stopping tests, and the failure of fixed
  steps show why these problems are harder. The chapter then presents
  the algorithms: the subgradient method with diminishing or Polyak
  step sizes, slow but optimal; smoothing, which exploits a known
  structure; and cutting-plane and bundle methods, which store
  subgradients in a piecewise-linear model and obtain a certified
  stopping test.
]

#chapter(title: "Non-Differentiable Convex Optimization",
  abstract: chapter-abstract, toc: true)[
  == When the Gradient Is Not Available <sec:nd-motivation>

  All the methods for unconstrained optimization that we have seen so
  far, from the gradient method to BFGS and the momentum methods, use
  the gradient of $f$ at every iteration, and they rely on it: the
  anti-gradient gives a descent direction, its norm tells us when to
  stop, and its continuity makes line searches and fixed step sizes
  work. In this chapter we study what happens when such reliable
  gradient information is not available.

  There are two different reasons for this. The first is that the
  gradient does not exist, because $f$ is not differentiable at some
  points. The second is that the gradient exists, but it is too
  expensive to compute exactly. The second case is in fact very
  important, because it is the normal situation in machine learning,
  and we discuss it first. We will then see that even when the gradient
  can be computed, machine learning often produces functions that are
  not differentiable.

  To keep things manageable we give up generality in another
  direction: in this chapter $f: RR^n -> RR$ is always _convex_
  (@def:convex). Most of the ideas extend to non-convex functions, but
  the replacement of the gradient that we introduce, the subgradient,
  becomes much more complicated there, and we will not study it.

  == Stochastic and Mini-Batch Gradients <sec:nd-stochastic>

  In machine learning we have a very large number $m$ of input--output
  pairs, often billions or more. A predictor, for instance a neural
  network, has a vector of weights $w in RR^n$ and computes from each
  input a predicted output. A _loss function_ measures how far the
  prediction for the pair $i$ is from the true output; call $f_i (w)$
  this loss. We want all predictions to be good, so we minimize the
  average loss
  $ f(w) = 1 / m sum_(i=1)^m f_i (w). $ <eq:nd-sum>
  (Minimizing the sum or the average is the same problem, since a
  positive factor does not move the minimizers.) The gradient of a sum
  is the sum of the gradients, so
  $nabla f(w) = 1 / m sum_(i=1)^m nabla f_i (w)$.

  In the simplest case, a linear predictor with a squared loss, $f$ is
  a linear least squares function (@sec:mo-linear-estimation): each
  $f_i$ is the square of a linear function of $w$, and each
  $nabla f_i (w)$ is a very simple linear expression in $w$. Each term
  is cheap. The difficulty is only that there are too many terms: a
  single gradient step would require going through the whole data set.

  The way out is the following. If the data are a reasonable sample,
  the inputs behave like independent random draws from the same
  distribution. Then many of the terms $nabla f_i (w)$ partly cancel
  each other in the sum, and a small random subset of them should
  already give a reliable approximation of the gradient. So we pick a
  small set of indices, compute only those gradients, and pretend that
  their average is the gradient of $f$.

  #definition(title: "Mini-batch gradient, epoch")[
    Let $f$ be as in @eq:nd-sum. A _mini-batch_ is a set
    $B subset.eq {1, dots, m}$ of $b$ indices, where $1 <= b <= m$ is
    the _batch size_. The _mini-batch gradient_ at $w$ is
    $ tilde(g)(w) = 1 / b sum_(i in B) nabla f_i (w). $
    <eq:nd-minibatch>
    A _mini-batch method_ uses $tilde(g)(w_k)$, with a new mini-batch
    at each iteration, in place of $nabla f(w_k)$. For $b = m$ it is
    the ordinary _batch_ method; for $b = 1$ it is called the
    _stochastic gradient_ method. An _epoch_ is a sequence of
    iterations whose mini-batches together cover all the $m$ data
    once.
  ] <def:nd-minibatch>

  If the $b$ indices are drawn uniformly at random, the expected value
  of $tilde(g)(w)$ is exactly $nabla f(w)$: the mini-batch gradient is
  an unbiased estimate of the gradient, which is correct on average
  but noisy.#extra

  The mini-batches must be chosen at random, and this matters for two
  reasons. First, every input must be used sooner or later: we never
  know which data contain the thing we want to learn, so we cannot
  leave any of them out. Second, since we aggregate gradients, we do
  not want to aggregate always the same groups of terms, otherwise
  some effects could cancel out every time. The usual scheme is
  therefore the following.

  #algorithm(title: "Mini-batch gradient method")[
    Input: starting point $w_0$, batch size $b$ (a divisor of $m$),
    step sizes $alpha_k > 0$.
    + Set $k = 0$.
    + At the start of each epoch, shuffle the indices $1, dots, m$ at random and split them into $m \/ b$ mini-batches.
    + For each mini-batch $B$ of the epoch, compute $tilde(g)(w_k)$ by @eq:nd-minibatch.
    + Set $w_(k+1) = w_k - alpha_k tilde(g)(w_k)$ and $k = k + 1$.
    + Repeat from step 2 until the number of epochs or the time budget is exhausted.
  ] <alg:nd-minibatch>

  For example, with $m = 10 thin 000$ data and mini-batches of
  $b = 100$, an epoch consists of $100$ iterations, and each iteration
  costs one hundredth of a full gradient. Machine learning reports
  usually count epochs; iterations and epochs coincide only for the
  batch method. In this book we count iterations, as for all other
  methods.

  An extreme form of this scheme is _online_ learning. Think of a
  sensor that receives inputs at a high rate and has no memory to
  store them: each input is used for one step, $b = 1$, and then
  discarded forever. This setting is important, but we only mention it.

  === Convergence in expectation

  The good news is that these methods converge if they are run
  properly. Convergence, however, has a different meaning here. The
  choice of the mini-batches is random, so we cannot claim that the
  method always converges; we can only prove that something happens on
  average, or with high probability. Moreover, the iterates no longer
  move from a point to a better point: each step moves to another
  point, in a direction that is partly random.

  A physical picture helps. A cloud of particles in a gas moves in a
  random way, because the particles keep hitting each other (Brownian
  motion). The path of a single particle is impossible to predict, but
  the average behavior of the cloud follows simple laws, and if a force
  acts on the cloud, the cloud as a whole drifts in its direction. The
  iterates of a mini-batch method behave in the same way: the
  "force" is the true gradient, and the randomness of the mini-batches
  is the noise. For this reason one does not look at the last iterate,
  which keeps moving randomly, but at the average of all the iterates,
  $ overline(w)_k = 1 / k sum_(i=1)^k w_i , $
  the _Cesàro average_. If the iterates drift towards a minimizer
  $w^*$, an infinitely long tail of them stays close to $w^*$, so their
  average converges to $w^*$ too: averaging smooths out the random
  movement and keeps only the drift. The typical theorem says that the
  expected error $EE[f(overline(w)_k)] - f^*$ becomes as small as we
  want when $k$ is large enough. The proofs need probability theory, and
  we do not give them.

  This convergence is much slower, in terms of iterations, than that of
  the full gradient method. For an $L$-smooth and $tau$-convex
  function the gradient method converges linearly
  (@thm:ls-fixed-linear), while the stochastic gradient method with
  $b = 1$ converges only sublinearly, and badly so (typically the error
  decreases like $1 \/ k$, with diminishing step sizes).#extra The
  convergence improves with larger mini-batches, which is natural:
  the smaller the batch, the coarser the approximation of the gradient,
  and the less information the method has. But a larger batch makes
  each iteration more expensive. As everywhere, there is a trade-off:
  few expensive iterations or many cheap ones. The best batch size
  depends on the problem, and it is typically at neither extreme.

  #important-box[
    A method can work with much less than the true gradient, for
    instance with the gradient of a small random part of the objective,
    and still converge. It converges more slowly and only in a
    probabilistic sense, but each iteration costs a tiny fraction of a
    full gradient.
  ]

  == Non-Differentiable Functions in Machine Learning <sec:nd-ml>

  Suppose that the data set is small enough for the full gradient to be
  affordable. Non-differentiability typically comes in from two other
  places. The first is the activation function of neural networks:
  the most common one, the ReLU $max(0, t)$, has a kink at $t = 0$
  (@sec:mv-differentiability). The second is regularization, and we
  look at it more closely.

  To avoid overfitting, that is, learning the training data too well
  and generalizing badly, one wants a model that fits the data but is
  also simple. A crude but very effective way to keep a model simple is
  to keep its weights small, so one minimizes the loss plus a
  _regularization term_ (@sec:lsq-regularization):
  $ min_(w in RR^n) f(w) + lambda r(w), quad lambda > 0. $
  <eq:nd-regularized>
  The choice $r(w) = norm(w)_2^2$ gives a smooth quadratic term, the
  nicest possible function. But often we want something more: we want
  many weights to be exactly zero, that is, a _sparse_ vector of
  weights.

  The reason is a curious fact about neural networks. One trains a
  model with an enormous number of parameters, and afterwards one can
  typically remove the vast majority of them, sometimes around $98%$,
  while the model works almost as well as before, sometimes even
  better. The smaller model is much faster to use. Why not train the
  small model directly? Because nobody knows how to do it: starting
  with far fewer parameters typically gives worse results. These models
  are heavily _over-parameterized_, with an enormous number of weight
  vectors that give about the same quality, and the many parameters
  seem necessary to find a good one. So we first need the large model
  and then we must simplify it.

  The natural measure of the complexity of a model is the number of its
  non-zero weights, often written
  $norm(w)_0 = abs({i : w_i != 0})$ and called the "zero norm" (it is
  not a norm, since $norm(2 w)_0 = norm(w)_0$).#extra This function is
  very nasty: it takes only integer values and it is not even
  continuous. The quadratic $norm(w)_2^2$ is as nice as possible but
  does not produce zeros. The 1-norm $norm(w)_1 = sum_i abs(w_i)$ lies
  in between: it is convex, and it is the best convex approximation of
  the zero norm. Precisely, on the box $norm(w)_oo <= 1$, the 1-norm is
  the largest convex function that is below $norm(w)_0$.#extra With
  $r = norm(dot.op)_1$, problem @eq:nd-regularized is called _Lasso_
  regularization.

  #figure(diagram(plot.plot(..fig-plot-style, x-label: $w$,
    y-label: [penalty], x-min: -1.2, x-max: 1.2, y-min: 0, y-max: 1.2,
    x-tick-step: 0.5, y-tick-step: 0.5, legend: "inner-north", {
      plot.add(domain: (-1.2, 1.2), samples: 3, x => calc.abs(x),
        style: (stroke: fig-colors.primary + 1pt), label: $abs(w)$)
      plot.add(domain: (-1.2, 1.2), samples: 100, x => x * x,
        style: (stroke: fig-colors.secondary + 1pt), label: $w^2$)
      plot.add(((0.2, 0.2), (0.2, 0.04)), mark: "o", mark-size: 0.12,
        style: (stroke: (paint: fig-colors.muted, dash: "dashed")),
        mark-style: (fill: fig-colors.muted, stroke: fig-colors.muted))
    })), caption: [The two penalties for a single weight $w$, with
  $lambda = 1$. Moving $w$ from $0$ to $epsilon = 0.2$ costs $0.2$
  with the 1-norm penalty (blue) but only $0.04$ with the quadratic
  penalty (red). Near zero the 1-norm penalizes small weights much
  more, so the optimal weight is more often exactly zero.]) <fig:nd-penalties>

  Why does the 1-norm produce zeros? Look at a single weight $w$ near
  $0$ (@fig:nd-penalties). With the quadratic penalty, moving $w$ from
  $0$ to $epsilon$ costs $epsilon^2$, which is much smaller than
  $epsilon$ when $epsilon$ is small: the weight can move away from zero
  almost for free. With the penalty $lambda abs(w)$, the same move
  costs $lambda epsilon$, so small moves are penalized much more. A
  weight leaves zero only if the improvement of the loss pays for this
  cost, so in the optimal solution many weights are exactly zero, and
  the steeper the penalty (the larger $lambda$), the more of them.
  @ex:nd-soft-threshold below makes this precise for one variable.

  The 1-norm is convex, so for a convex loss @eq:nd-regularized is a
  convex problem. (For neural networks the loss is not convex anyway.)
  But the 1-norm is a sum of absolute values, and it is not
  differentiable wherever some $w_i = 0$, which is exactly where we hope
  the solution lies.

  Why not penalize the zero norm directly? Because the resulting problem
  is heavily non-convex: deciding which weights are zero is a
  combinatorial choice, and an exact solution requires mixed-integer
  optimization, where variables are forced to take integer values.
  Solving mixed-integer problems with $10 thin 000$ integer variables is
  already a very good result, so networks with billions of weights are
  far out of reach. Combinatorial optimization is a field of its own,
  and this book does not treat it. In practice, a common heuristic is
  to train the network with a 1-norm penalty, so that many weights
  become very small; then to prune the weights below a threshold, which
  must be chosen; and finally to train the smaller network again. There
  is a further subtlety. Removing isolated weights gives a sparser
  network, but on a GPU it does not run faster. What helps is
  _structured pruning_: removing all the weights that enter a node, so
  that the whole node disappears. This makes the problem even more
  complicated.

  == Smooth Methods on a Non-Differentiable Function <sec:nd-failure>

  Is non-differentiability really a problem? Let us try. Take a linear
  predictor with two weights $w = (w_1, w_2)$, a squared loss, and the
  Lasso term: the objective has the form
  $ f(w) = 1/2 w^T Q w + q^T w + mu (abs(w_1) + abs(w_2)), $
  a convex quadratic function plus $mu norm(w)_1$, $mu > 0$. Near the
  coordinate axes the level sets of $f$ are not smooth curves: they have
  corners, exactly on the lines $w_1 = 0$ and $w_2 = 0$, where an
  absolute value is not differentiable.

  What should an algorithm use as the gradient? The quadratic part is
  differentiable everywhere, with gradient $Q w + q$. The term
  $abs(w_i)$ has derivative $+1$ for $w_i > 0$ and $-1$ for $w_i < 0$;
  only at $w_i = 0$ is it undefined. "Only one point" sounds harmless,
  but in two dimensions it is a whole line: everywhere on the axis
  $w_1 = 0$ the first component is undefined, and on the axis
  $w_2 = 0$ the second. At the origin both are. A natural idea is to
  pick one of the values $-1$, $0$, $+1$ there. Then at such a point we
  get not one vector but one of a bunch of possible vectors. If we pick
  well, minus this vector points inside the level set, that is, it is a
  descent direction, and a line search works. If we pick badly, it
  points outside the level set: since $f$ is convex, the region where
  $f$ is smaller lies inside, so no step along this direction decreases
  $f$, and the line search must fail. We will see a picture of this in
  @fig:nd-diamond.

  A typical implementation computes the "gradient" of $f$ as
  $Q w + q + mu sign(w)$, with $sign$ applied componentwise and
  $sign(0) = 0$. Here is what happens with the methods of the previous
  chapters on such a function, from several starting points.

  The gradient method with a line search makes good progress for two or
  three iterations. Then the line search starts to need about a hundred
  trial steps to accept one, the accepted steps become tiny, and the
  method stops, at the iteration limit, reasonably far from the
  minimum. A method designed for differentiable functions breaks on a
  non-differentiable one.

  The nonlinear conjugate gradient method (@sec:dg-ncg) does no better:
  depending on the formula for $beta_k$, it stalls at various points.
  One variant is more interesting: it gets within $10^(-10)$ of the
  optimal value, but the norm of its "gradient" there is about $16$,
  where we would expect something like $10^(-5)$. It arrived close to
  the minimum, but it could not recognize it.

  BFGS (@sec:qn-bfgs-method) assumes a function with three continuous
  derivatives, and this one does not even have one; we run it anyway.
  BFGS goes almost straight to the minimum, mostly with unit steps, and
  after about $200$ function evaluations the gap is about
  $6 dot.op 10^(-15)$: it is at the minimum. Yet the norm of the
  "gradient" there is about $3$, not $10^(-7)$ or less. The minimizer
  has one zero component, so it lies on one of the axes, where $f$ is
  not differentiable. What the code computes there is not a gradient,
  which does not exist, but a strange relative of it. And it is far from
  zero.

  What BFGS does near the minimum is a ping-pong. It arrives at the
  minimizer; the "gradient" says "go away", and it moves away; at the
  new point the "gradient" says "come back", and it returns to the same
  place, where it is told again to go away. The method expects a
  gradient equal to zero at the minimum, which would tell it to stop.
  It never gets one, so it keeps bouncing around the optimum forever,
  without being able to stop. The ping-pong also shows in the numbers of
  the method. The quantity $rho_k = 1 \/ (y_k^T s_k)$ of
  @sec:qn-bfgs-method becomes huge: the curvature $y_k^T s_k$ is still
  positive, as it must be, but it is of the order of $10^(-23)$, which
  is zero for all practical purposes. The run finally ends because of
  this numerical breakdown, not because the method recognizes the
  minimum. BFGS is in fact surprisingly efficient
  on non-differentiable functions: it finds the minimum. It just does
  not know that it has found it.

  The reason the zero vector never appears is numerical. The code gives
  $sign(w_i) = 0$ only if $w_i$ is exactly zero. The iterates have
  components like $10^(-17)$ or $-10^(-18)$, never exactly $0$, and the
  sign function turns them into $+1$ or $-1$. For a differentiable
  function, the gradient near the minimum is not zero but small, and a
  test $norm(g) <= epsilon$ stops the method. Here we can be arbitrarily
  close to the minimizer while a component of the "gradient" is
  $plus.minus mu$: not only not zero, but not small. And even exactly at
  the minimizer, an algorithm has in general no guarantee of receiving
  the vector that reveals optimality.

  == Subgradients <sec:nd-subgradients>

  What is going on at a kink of a convex function? The problem is not
  that there is no first-order information there. The problem is that
  there is too much of it. To make this precise, recall what the
  gradient does for a convex differentiable function: by
  @eq:mv-convex-first-order, the first-order model
  $f(x) + nabla f(x)^T (z - x)$ is a linear function that lies below
  $f$ everywhere, not only near $x$. This global property is typical of
  convexity: for general functions, the first-order model says
  something only close to $x$. We now call subgradient any vector that
  does the same job.

  #definition(title: "Subgradient and subdifferential")[
    Let $f: RR^n -> RR$ be convex and $x in RR^n$. A vector
    $g in RR^n$ is a _subgradient_ of $f$ at $x$ if
    $ f(z) >= f(x) + g^T (z - x) quad "for all" z in RR^n. $
    <eq:nd-subgradient>
    The set of all subgradients of $f$ at $x$ is the
    _subdifferential_ of $f$ at $x$, denoted $partial f(x)$.
  ] <def:subgradient>

  In words: the linear function $z |-> f(x) + g^T (z - x)$ touches the
  graph of $f$ at $x$ and lies below it everywhere. The constant part is
  forced to be $f(x)$, because the linear function must be exact at
  $x$; only the slope $g$ is free. At a kink there are infinitely many
  slopes that work (@fig:nd-subgradients), and all of them are
  subgradients.

  #example(title: "Subgradients of the absolute value", extra: true)[
    Let $f(x) = abs(x)$ on $RR$. For $x > 0$ the only subgradient is the
    derivative $1$, and for $x < 0$ it is $-1$. At $x = 0$,
    @eq:nd-subgradient reads $abs(z) >= g z$ for all $z$. This holds
    for every $g in [-1, 1]$, since $g z <= abs(g) abs(z) <= abs(z)$,
    and fails for $abs(g) > 1$ (take $z = sign(g)$). So
    $partial f(0) = [-1, 1]$. The three values $-1$, $0$, $+1$ that a
    program might choose at $0$ are three elements of this interval.
    In the same way, for the 1-norm on $RR^n$, a vector $g$ is a
    subgradient at $x$ exactly when $g_i = sign(x_i)$ for every
    $x_i != 0$ and $g_i in [-1, 1]$ for every $x_i = 0$.
  ] <ex:nd-abs>

  #figure(diagram(plot.plot(..fig-plot-style, x-label: $x$,
    y-label: $y$, x-min: -2, x-max: 2, y-min: -1, y-max: 2,
    x-tick-step: 1, y-tick-step: 1, legend: none, {
      plot.add(domain: (-2, 2), samples: 3, x => calc.abs(x),
        style: (stroke: fig-colors.primary + 1pt))
      plot.add(domain: (-2, 2), samples: 2, x => 0.5 * x,
        style: (stroke: (paint: fig-colors.secondary, dash: "dashed")))
      plot.add(domain: (-2, 2), samples: 2, x => -0.25 * x,
        style: (stroke: (paint: fig-colors.secondary, dash: "dashed")))
      plot.add(domain: (-2, 2), samples: 2, x => 0,
        style: (stroke: (paint: fig-colors.tertiary, dash: "dashed")))
      plot.add(domain: (-0.67, 1.33), samples: 2, x => 1.5 * x,
        style: (stroke: (paint: fig-colors.quaternary, dash: "dotted")))
    })), caption: [The function $abs(x)$ (blue) and some lines through
  the kink at $x = 0$. The lines with slopes $1 \/ 2$ and $-1 \/ 4$
  (dashed red) and the flat line (dashed green) stay below the graph
  everywhere, so $1 \/ 2$, $-1 \/ 4$ and $0$ are subgradients at $0$.
  The flat line shows that $0$ is the minimum. The line with slope
  $3 \/ 2$ (dotted) goes above the graph for $x > 0$, so $3 \/ 2$ is
  not a subgradient.]) <fig:nd-subgradients>

  The subdifferential keeps the main properties of the gradient.

  #proposition(title: "Properties of the subdifferential")[
    Let $f: RR^n -> RR$ be convex and $x in RR^n$.
    + $partial f(x)$ is a convex set. It is also non-empty, closed and bounded.#extra
    + If $f$ is differentiable at $x$, then $partial f(x) = {nabla f(x)}$: the gradient is the only subgradient.
  ] <prop:nd-subdifferential>

  #proof[
    For the convexity of the set:#extra if $g_1$ and $g_2$ satisfy
    @eq:nd-subgradient, multiply the two inequalities by $theta$ and
    $1 - theta$, with $theta in [0, 1]$, and add them; this gives
    @eq:nd-subgradient for $theta g_1 + (1 - theta) g_2$. Closedness
    holds because @eq:nd-subgradient is preserved under limits. The
    other claims need more convex analysis, and we omit their proofs.
    That the gradient is a subgradient is
    @eq:mv-convex-first-order; that it is the only one is plausible,
    because near $x$ the graph is approximated by the tangent
    hyperplane, and any other linear function through $(x, f(x))$
    crosses it and goes above the graph on one side.
  ]

  So where $f$ is smooth there is only one way to choose a
  subgradient, the gradient. The really important property, however, is
  that the subdifferential characterizes the minima exactly as the
  gradient does for convex differentiable functions
  (@cor:mv-convex-stationary).

  #theorem(title: "Optimality condition")[
    Let $f: RR^n -> RR$ be convex. A point $x^*$ is a global minimum of
    $f$ if and only if $0 in partial f(x^*)$.
  ] <thm:nd-optimality>

  #proof[
    By @eq:nd-subgradient with $g = 0$, the statement
    $0 in partial f(x^*)$ means $f(z) >= f(x^*)$ for every $z$, which is
    the definition of a global minimum. In the picture: the flat linear
    function at $x^*$ lies below the graph, so the whole graph lies
    above the value $f(x^*)$.
  ]

  This is what happened to BFGS in @sec:nd-failure. At the minimizer,
  $0$ is a subgradient, but it is only one among infinitely many, and
  the program that computes "the gradient" returned other ones.

  #example(title: "Why the 1-norm gives zeros", extra: true)[
    Let $a in RR$ and $lambda > 0$, and minimize over $w in RR$ the
    function $h(w) = 1/2 (w - a)^2 + lambda abs(w)$. At $w = 0$ the
    quadratic part has derivative $-a$, so (by @prop:nd-sum-rule below)
    $partial h(0) = {-a + lambda s : s in [-1, 1]} = [-a - lambda, -a + lambda]$.
    This interval contains $0$ exactly when $abs(a) <= lambda$, so by
    @thm:nd-optimality the minimizer is $w^* = 0$ for all these
    values of $a$. If $a > lambda$, the minimizer is positive, where $h$
    is differentiable, and $h'(w) = w - a + lambda = 0$ gives
    $w^* = a - lambda$ (symmetrically $w^* = a + lambda$ if
    $a < -lambda$). With the quadratic penalty instead,
    $1/2 (w - a)^2 + lambda w^2$ has derivative
    $w - a + 2 lambda w$, so $w^* = a \/ (1 + 2 lambda)$, which is zero
    only if $a = 0$. For $lambda = 1$ and $a = 0.6$, the 1-norm gives
    $w^* = 0$ while the quadratic penalty gives $w^* = 0.2$; for $a = 3$
    they give $2$ and $1$. The 1-norm sets small weights exactly to zero
    and shifts large ones by $lambda$; the quadratic penalty only shrinks
    every weight.
  ] <ex:nd-soft-threshold>

  === Directional derivatives and descent directions

  For a differentiable function, the directional derivative along $d$
  is the scalar product $nabla f(x)^T d$ (@sec:mv-differentiability).
  For a convex function we use the one-sided version
  $ f'(x; d) = lim_(t -> 0^+) (f(x + t d) - f(x)) / t , $
  which exists for every $x$ and $d$ when $f$ is convex, even at a
  kink.#extra For $f = abs(dot.op)$ at $0$, for instance,
  $f'(0; d) = abs(d)$. Now there is not one vector but a whole set of
  them, so there are many scalar products, and the directional
  derivative is the largest of them.

  #theorem(title: "Directional derivative of a convex function")[
    Let $f: RR^n -> RR$ be convex, $x in RR^n$ and $d in RR^n$. Then
    $f'(x; d) >= g^T d$ for every $g in partial f(x)$, and in fact
    $ f'(x; d) = max_(g in partial f(x)) g^T d. $
    <eq:nd-directional-max>
  ] <thm:nd-directional>

  #proof[
    The inequality follows from the definition.#extra For
    $g in partial f(x)$ and $t > 0$, @eq:nd-subgradient with
    $z = x + t d$ gives $f(x + t d) - f(x) >= t g^T d$; dividing by $t$
    and letting $t -> 0^+$ gives $f'(x; d) >= g^T d$. The fact that the
    maximum is attained, with equality, requires a separation argument
    from convex analysis, and we omit it.
  ]

  Now recall that $d$ is a descent direction at $x$ if
  $f(x + t d) < f(x)$ for all small enough $t > 0$. This is the case
  when $f'(x; d) < 0$, and it is not the case when $f'(x; d) > 0$. By
  @eq:nd-directional-max, $f'(x; d) < 0$ means that $g^T d < 0$ for
  every subgradient $g$, not just for one of them. This is the
  unfortunate part. An algorithm receives one subgradient $g$, chooses
  $d = -g$, and sees that $g^T d = -norm(g)^2 < 0$; but this says
  nothing about the scalar products of $d$ with all the other
  subgradients, which we do not know. Look again at $abs(x)$ at $0$:
  if we receive the subgradient $1$, we go left, $d = -1$, but $d$ has a
  positive scalar product with the subgradient $-1$, so
  $f'(0; -1) = 1 > 0$. Symmetrically for going right. There is no
  descent direction at all, as must be at a minimum; but looking at the
  subgradients one at a time we cannot see it, unless we happen to
  receive exactly $0$.

  #important-box[
    For a convex non-differentiable function, $-g$ is a descent
    direction only if $g^T d < 0$ holds for every subgradient, not just
    for the one we computed. Minus a single subgradient may point in a
    direction along which $f$ increases for every step size.
  ]

  If we knew the whole subdifferential, we could build an exact
  version of the steepest descent method. Among the directions with
  $norm(d) <= 1$, the steepest one minimizes $f'(x; d)$, and it is
  given by the subgradient of minimum norm.

  #proposition(title: "Steepest descent direction")[
    Let $f: RR^n -> RR$ be convex, $x in RR^n$, and let $g^*$ be the
    element of minimum norm of $partial f(x)$. If $g^* != 0$, then
    $d^* = -g^* \/ norm(g^*)$ minimizes $f'(x; d)$ over all $d$ with
    $norm(d) <= 1$, and $f'(x; d^*) = -norm(g^*)$. If $g^* = 0$, then
    $x$ is a global minimum.
  ] <prop:nd-steepest>

  #proof(extra: true)[
    The last claim is @thm:nd-optimality. For the first, the idea is to
    show that $-norm(g^*)$ is both a lower bound and attained. Lower
    bound: for every $d$ with $norm(d) <= 1$, @thm:nd-directional and
    the Cauchy--Schwarz inequality give
    $f'(x; d) >= (g^*)^T d >= -norm(g^*)$. Attained: we first show that
    $g^T g^* >= norm(g^*)^2$ for every $g in partial f(x)$. The set is
    convex, so $g^* + theta (g - g^*) in partial f(x)$ for
    $theta in (0, 1]$, and by minimality of $g^*$
    $ norm(g^* + theta (g - g^*))^2 - norm(g^*)^2
      = 2 theta (g^*)^T (g - g^*) + theta^2 norm(g - g^*)^2 >= 0. $
    <nonum-eq>
    We divide by $theta > 0$ and let $theta -> 0$: this gives
    $(g^*)^T (g - g^*) >= 0$, which is the claim. Then
    $g^T d^* = -g^T g^* \/ norm(g^*) <= -norm(g^*)$ for every
    subgradient $g$, and by @eq:nd-directional-max
    $f'(x; d^*) <= -norm(g^*)$.
  ]

  With the minimum-norm subgradient, the stopping test would also come
  back: $x$ is optimal if and only if $g^* = 0$. But computing $g^*$
  requires the whole subdifferential, which in general contains far too
  many vectors to be known. Of course, if $f$ is differentiable at the
  minimizer, the only subgradient there is the gradient, which is zero,
  and there is no difficulty. Unfortunately, non-differentiable
  functions have a nasty tendency to have their minima exactly at the
  points where they are not differentiable. This is not guaranteed, but
  it is what typically happens, and the Lasso is designed to make it
  happen.

  === Subdifferential calculus

  Computing a whole subdifferential is not hopeless in all cases. As
  there are rules for computing derivatives, there is a
  _subdifferential calculus_: when a convex function is built from
  other convex functions by an operation that preserves convexity, there
  are formulas for its subdifferential. The simplest one concerns
  weighted sums. It uses the _Minkowski sum_ of two sets,
  $A + B = {a + b : a in A, b in B}$, all possible sums of an element
  of $A$ and an element of $B$, and the set
  $alpha A = {alpha a : a in A}$.

  #proposition(title: "Subdifferential of a weighted sum")[
    Let $f_1, f_2: RR^n -> RR$ be convex and $alpha, beta > 0$. Then
    for every $x in RR^n$
    $ partial (alpha f_1 + beta f_2)(x)
      = alpha thin partial f_1 (x) + beta thin partial f_2 (x). $
  ] <prop:nd-sum-rule>

  #proof[
    One inclusion is immediate.#extra If $g_1 in partial f_1 (x)$ and
    $g_2 in partial f_2 (x)$, multiply their inequalities
    @eq:nd-subgradient by $alpha$ and $beta$ and add them: this shows
    that $alpha g_1 + beta g_2$ is a subgradient of
    $alpha f_1 + beta f_2$. The opposite inclusion needs more convex
    analysis, and we omit it.
  ]

  For the Lasso function of @sec:nd-failure, the rule gives
  $partial f(w) = {Q w + q + mu v : v in partial norm(w)_1}$, with
  $partial norm(w)_1$ described in @ex:nd-abs.#extra Even this simple
  rule shows that subdifferentials quickly become complicated objects.
  So the methods that we will study do not compute them. They do what
  the program of @sec:nd-failure does: they compute one subgradient,
  for instance one choice among $-1$, $0$, $+1$ for each absolute value
  at zero, and hope that it is a good one. In general it will not be,
  and the methods must work anyway.

  == The Geometry of Subgradients <sec:nd-geometry>

  For a differentiable function, the gradient at $x$ is orthogonal to
  the level set through $x$, and the line (in higher dimension, the
  hyperplane) orthogonal to the gradient is tangent to it
  (@sec:mv-geometry). If $f$ is also convex, the anti-gradient points
  "towards" the minimizers, in the sense that
  $-nabla f(x)^T (x^* - x) > 0$ whenever $x$ is not optimal: it forms
  an acute angle with the direction from $x$ to a minimizer $x^*$. It
  does not point exactly at $x^*$, except in the lucky case of
  circular level sets, but it points roughly the right way, and it is a
  descent direction, so a line search makes progress.

  At a point where $f$ is not differentiable we lose the second
  property: as we saw, many of the vectors $-g$ point outside the
  level set, and along them $f$ increases. A method that treats $g$ as
  a gradient, with a line search or with a fixed step size, expects a
  decrease that never comes. But the first property survives, for every
  subgradient.

  #proposition(title: "Subgradients point away from the minimizers")[
    Let $f: RR^n -> RR$ be convex with a minimizer $x^*$, and let
    $f^* = f(x^*)$. For every $x in RR^n$ and every
    $g in partial f(x)$:
    + $g^T (x - x^*) >= f(x) - f^* >= 0$;
    + if $f(x) > f^*$, then for every step size $t$ with $0 < t < 2 (f(x) - f^*) \/ norm(g)^2$, the point $x - t g$ is strictly closer to $x^*$ than $x$: $ norm(x - t g - x^*) < norm(x - x^*). $ <eq:nd-distance>
  ] <prop:nd-distance>

  #proof[
    For the first claim, apply the definition @eq:nd-subgradient with
    $z = x^*$: $f^* >= f(x) + g^T (x^* - x)$. Moving terms gives
    $g^T (x - x^*) >= f(x) - f^*$, which is non-negative because $f^*$
    is the minimum value. For the second claim,#extra note first that
    $g != 0$, since otherwise $x$ would be optimal by
    @thm:nd-optimality. We expand the square and use the first claim:
    $ norm(x - t g - x^*)^2
      &= norm(x - x^*)^2 - 2 t thin g^T (x - x^*) + t^2 norm(g)^2 \
      &<= norm(x - x^*)^2 - t (2 (f(x) - f^*) - t norm(g)^2). $
    <nonum-eq>
    The term in parentheses is positive exactly when
    $t < 2 (f(x) - f^*) \/ norm(g)^2$.
  ]

  In words: minus any subgradient forms an acute angle with the
  direction from $x$ to the minimizer. We do not know this direction,
  which only an oracle that already knows $x^*$ could give us, but every
  subgradient agrees with it. So a short enough step along $-g$ brings
  us closer to $x^*$, as the triangle in @fig:nd-diamond shows, even
  when it increases $f$. A step that is too long overshoots and does
  not.

  #example(title: "A subgradient step that increases f", extra: true)[
    Let $f(x) = abs(x_1) + 2 abs(x_2)$, with minimizer $x^* = 0$, and
    take $overline(x) = (1, 0)$, on the axis where the second absolute
    value has a kink. By @prop:nd-sum-rule and @ex:nd-abs,
    $partial f(overline(x)) = {(1, s) : s in [-2, 2]}$. Take the
    subgradient $g = (1, 2)$. Along $-g$, for $0 <= t <= 1$,
    $ f(overline(x) - t g) = abs(1 - t) + 2 abs(-2 t) = 1 + 3 t, $
    <nonum-eq>
    so $f$ increases for every step: $-g$ is not a descent direction,
    in agreement with $f'(overline(x); -g) = max_s (-1 - 2 s) = 3$. But
    the distance to the minimizer satisfies
    $norm(overline(x) - t g)^2 = (1 - t)^2 + 4 t^2 = 1 - 2 t + 5 t^2$,
    which is smaller than $1$ for $0 < t < 2 \/ 5$, exactly the bound
    $2 (f(overline(x)) - f^*) \/ norm(g)^2 = 2 \/ 5$ of
    @prop:nd-distance. The minimum-norm subgradient is $g^* = (1, 0)$,
    and $-g^*$ points straight at $x^*$; along it $f$ decreases with
    slope $-1 = -norm(g^*)$, as @prop:nd-steepest predicts.
  ] <ex:nd-diamond>

  #figure(diagram(length: 2.4cm, {
    import cetz.draw: *
    fig-axes((-1.3, -1.1), (1.5, 1.1))
    circle((0, 0), radius: 1,
      stroke: (paint: fig-colors.muted, dash: "dashed", thickness: 0.6pt))
    line((1, 0), (0, 0.5), (-1, 0), (0, -0.5), close: true,
      stroke: fig-colors.primary + 1pt, fill: fig-fill(fig-colors.primary))
    fig-vector((1, 0), (0.8, -0.4), label: $-t g$,
      color: fig-colors.secondary, label-anchor: "north-east")
    fig-vector((1, 0), (0.55, 0), label: $-t g^*$,
      color: fig-colors.tertiary, label-anchor: "south-east")
    fig-point((1, 0), label: $overline(x)$, label-anchor: "south-west")
    fig-point((0, 0), label: $x^*$, label-anchor: "north-east")
  }), caption: [@ex:nd-diamond. The shaded diamond is the sublevel set
  $f(x) <= 1$ of $f(x) = abs(x_1) + 2 abs(x_2)$, with a corner at
  $overline(x) = (1, 0)$. The step along minus the subgradient
  $g = (1, 2)$ (red, $t = 0.2$) leaves the diamond, so $f$ increases,
  but it ends inside the dashed circle of radius
  $norm(overline(x) - x^*) = 1$, so it gets closer to the minimizer
  $x^*$. Minus the minimum-norm subgradient $g^* = (1, 0)$ (green) is a
  descent direction.]) <fig:nd-diamond>

  This is the key to methods for non-differentiable functions. They
  cannot be descent methods in terms of the value of $f$, but they can
  be convergent in terms of the distance from the minimizer. We met
  this idea with the heavy ball method (@sec:dg-non-descent), which does
  not decrease $f$ at every step but converges; the same will happen
  here.

  #important-box[
    A step along minus a subgradient may increase $f$, but if it is
    short enough it always decreases the distance to every minimizer
    (@prop:nd-distance). Methods for non-differentiable convex functions
    measure progress by this distance, not by the value of $f$.
  ]

  == Why Non-Differentiable Optimization Is Harder <sec:nd-harder>

  === Lower bounds on the complexity

  Even in the convex case, minimizing a non-differentiable function is
  provably much harder than minimizing a differentiable one. Recall the
  differentiable case. If $f$ is $L$-smooth (@def:ls-l-smooth) and
  $tau$-convex (@def:strongly-convex), even the gradient method
  converges linearly (@thm:ls-fixed-linear): the number of iterations
  to find an $epsilon$-optimal solution grows like $log(1 \/ epsilon)$,
  so even $epsilon = 10^(-12)$ is affordable if $L$ and $tau$ are
  reasonable. Without $tau$-convexity, linear convergence is lost, but
  accelerated gradient methods need a number of iterations growing like
  $1 \/ sqrt(epsilon)$ (@thm:dg-accelerated).

  A non-differentiable function cannot be $L$-smooth: a Lipschitz
  continuous gradient is in particular continuous, so it must exist.
  The best we can ask is that $f$ itself be $L$-Lipschitz
  (@def:lipschitz). The following results hold for algorithms that
  access $f$ only through a black box (an oracle) that returns, at any
  point, the value of $f$ and one subgradient. For each class of
  functions, they say that no such algorithm, however clever, can do
  better than a certain number of iterations on every function of the
  class: there are functions, constructed against each algorithm, on
  which it needs at least that many. The proofs are beyond this book.

  #figure(table(
    columns: 3,
    align: (left, left, left),
    stroke: none,
    table.hline(),
    table.header([Class of $f$ (convex)], [Iterations for $epsilon$-optimality], [Convergence]),
    table.hline(stroke: 0.5pt),
    [$L$-smooth, $tau$-convex], [$log(1 \/ epsilon)$], [linear],
    [$L$-smooth], [$1 \/ sqrt(epsilon)$], [sublinear],
    [$L$-Lipschitz, $tau$-convex], [$1 \/ epsilon$], [sublinear],
    [$L$-Lipschitz], [$1 \/ epsilon^2$], [sublinear],
    table.hline(),
  ), caption: [Order of growth of the number of iterations needed, in
  the worst case, by the best algorithms that use only function values
  and (sub)gradients, as the accuracy $epsilon$ goes to $0$. The first
  two rows are differentiable functions, the last two may be
  non-differentiable. Constants depending on $L$, $tau$ and the
  distance from the starting point to a minimizer are omitted.]) <tab:nd-lower-bounds>

  The precise forms of the last two bounds are of order
  $L^2 \/ (tau epsilon)$ and $(L R \/ epsilon)^2$, where $R$ is the
  distance from the starting point to a minimizer; for a $tau$-convex
  function the Lipschitz condition can only hold on a bounded set, such
  as a ball containing the iterates. They hold when the dimension $n$ is
  large compared with the number of iterations.#extra

  Compare the rows of @tab:nd-lower-bounds. The function $1 \/ epsilon$
  grows exponentially faster than $log(1 \/ epsilon)$. And
  $1 \/ epsilon^2 = (1 \/ sqrt(epsilon))^4$: if a method with the
  $1 \/ sqrt(epsilon)$ behavior reaches the accuracy we want in $100$
  iterations, a method with the $1 \/ epsilon^2$ behavior needs of the
  order of $100^4 = 10^8$ iterations. These are worst-case bounds: the
  functions that attain them are adversarial and nasty, and practical
  functions are usually not. If more is known about $f$ than what the
  black box tells, for instance its formula, the structure can be
  exploited to do better. But the message holds: minimizing
  non-differentiable functions is typically much harder than
  minimizing differentiable ones.

  === Fixed step sizes do not work

  For differentiable functions a fixed step size can work, because the
  gradient becomes small near a minimizer, and so do the steps
  (@sec:ls-fixed-step). For non-differentiable functions this is
  hopeless, and one example proves it. Take $f(x) = abs(x)$, whose
  subgradient is $-1$ for $x < 0$ and $+1$ for $x > 0$, and the
  subgradient method with fixed step $alpha = 1$,
  $x_(k+1) = x_k - g_k$. Start at $x_0 = -1 \/ 2$, at exactly the
  wrong distance from the minimum. The subgradient is $-1$, so
  $x_1 = 1 \/ 2$; there it is $+1$, so $x_2 = -1 \/ 2 = x_0$, and the
  method cycles forever between $-1 \/ 2$ and $1 \/ 2$. This is
  close to the ping-pong of BFGS in @sec:nd-failure, although BFGS
  uses a line search.

  #proposition(title: "Fixed steps on the absolute value", extra: true)[
    Let $f(x) = abs(x)$, $alpha > 0$, $x_0 > 0$, and
    $x_(k+1) = x_k - alpha sign(x_k)$. If $x_0 \/ alpha$ is not an
    integer, the iterates never reach $0$: after at most
    $ceil(x_0 \/ alpha)$ steps they alternate forever between two
    points $c$ and $c - alpha$, with $0 < c < alpha$, so
    $f(x_k) >= min(c, alpha - c) > 0$ for every $k$.
  ] <prop:nd-fixed-step>

  #proof(extra: true)[
    While $x_k > 0$ the iterates decrease by $alpha$, so after
    $j = ceil(x_0 \/ alpha) - 1$ steps we reach
    $c = x_0 - j alpha in (0, alpha)$; $c != alpha$ because
    $x_0 \/ alpha$ is not an integer. Then $x_(j+1) = c - alpha < 0$,
    and the next step adds $alpha$ and returns to $c$. Both points have
    absolute value at least $min(c, alpha - c)$.
  ]

  The picture is general. Far from the minimizer, a subgradient method
  with a fixed step size does make progress towards it. Then it reaches
  a neighborhood of the minimizer whose size is controlled by the step
  size, and from there it typically cannot improve: it keeps zigzagging
  around the minimizer without reaching it. The smaller the step, the
  smaller the neighborhood. So to converge arbitrarily close to the
  minimizer, the step sizes must tend to zero.

  === What we have lost

  Let us summarize. For differentiable functions we had three
  properties, and we used them all to build algorithms.

  First, the gradient is unique, and a small enough step along the
  anti-gradient surely decreases $f$. For a non-differentiable function
  we receive one subgradient, the only one we have; along minus this
  subgradient there may be no step at all that decreases $f$.

  Second, the norm of the gradient is a two-sided measure of the
  error: it is small if and only if we are close to the minimum (with
  the usual care about what "small" and "close" mean). So
  $norm(g_k) <= epsilon$ is an effective stopping test. For a
  non-differentiable function it is only one-sided: if we receive the
  subgradient $0$, we are at a minimum (@thm:nd-optimality), but near
  the minimizer, or even at it, the subgradient we receive need not be
  small. The test is kept, in case we are lucky, but it is ineffective.
  It would be effective with the minimum-norm subgradient
  (@prop:nd-steepest), but that requires an oracle that returns this
  particular subgradient, and we do not have one.

  Third, because the gradient tends to zero, a fixed step size is
  possible for differentiable functions. For non-differentiable ones it
  only brings us into a neighborhood of the minimizer, whose size
  depends on the step size, and then we circle around forever.

  #important-box[
    On non-differentiable convex functions, three pillars of smooth
    optimization break down: minus a subgradient need not be a descent
    direction, a small subgradient norm is not a usable stopping test,
    and fixed step sizes do not converge. Methods for these functions
    must give up monotone decrease, use other stopping rules, and let
    the step sizes go to zero.
  ]

  Algorithms that work despite all this exist, although they are not
  very efficient, as the lower bounds predict. They are the subject of
  what follows.

  == The Subgradient Method <sec:nd-subgradient-method>

  The simplest algorithm takes the gradient method and replaces the
  gradient with the one subgradient the oracle gives. We have seen that
  this cannot work with a fixed step size, and that minus a subgradient
  need not be a descent direction. So the method needs two changes:
  the step sizes must go to zero, and since $f$ may increase from one
  iteration to the next, we must remember the best point found so far.

  #algorithm(title: "Subgradient method")[
    Given a starting point $x_0$ and step sizes $alpha_0, alpha_1, dots
    > 0$:
    + For $k = 0, 1, 2, dots$: compute $f(x_k)$ and a subgradient $g_k in partial f(x_k)$.
    + If $g_k = 0$, stop: $x_k$ is optimal (@thm:nd-optimality).
    + Update the record value $f_k^"best" = min(f(x_0), dots, f(x_k))$ and the point $x_k^"best"$ where it is attained.
    + Set $x_(k+1) = x_k - alpha_k g_k$.
    + Stop after a given number of iterations and return $x_k^"best"$.
  ] <alg:nd-subgradient>

  There is no line search: $alpha_k$ is decided in advance, or by a
  formula, because along $-g_k$ there may be no decrease to search for.
  Two choices of step size lead to a convergent method.

  The first one uses step sizes that are _diminishing and square
  summable_:
  $ alpha_k > 0, quad sum_(k=0)^oo alpha_k = oo, quad
    sum_(k=0)^oo alpha_k^2 < oo, $ <eq:nd-diminishing>
  for instance $alpha_k = a \/ (k + 1)$ with a constant $a > 0$. The
  first condition says that the steps are not too short: their total
  length is infinite, so the method can travel any distance to reach a
  minimizer. The second condition says that they become short quickly
  enough, so that the zigzag around the minimizer of
  @prop:nd-fixed-step dies out. This rule has very few parameters to
  tune, often just one, such as $a$.

  The second one is the _Polyak step size_
  $ alpha_k = (f(x_k) - f^*) / norm(g_k)^2 , $ <eq:nd-polyak>
  which is the middle of the interval of step sizes that bring us
  closer to $x^*$ in @prop:nd-distance. It needs the optimal value
  $f^*$, which is rarely known. In practice $f^*$ is replaced by a
  target value, for instance $f_k^"best" - delta_k$, and the margin
  $delta_k > 0$ is decreased when the method stops making
  progress.#extra This version has a few more parameters to tune, but it
  usually works better.

  #theorem(title: "Convergence of the subgradient method", extra: true)[
    Let $f: RR^n -> RR$ be convex with a minimizer $x^*$, let
    $f^* = f(x^*)$ and $R = norm(x_0 - x^*)$, and assume that every
    subgradient computed by @alg:nd-subgradient has norm at most $L$
    (this holds if $f$ is $L$-Lipschitz). Then for every $k$
    $ f_k^"best" - f^* <= (R^2 + L^2 sum_(i=0)^k alpha_i^2)
      / (2 sum_(i=0)^k alpha_i) . $ <eq:nd-subgradient-bound>
    Consequently:
    + with step sizes satisfying @eq:nd-diminishing, $f_k^"best" -> f^*$;
    + with a fixed step size $alpha$, $f_k^"best" - f^*$ is eventually at most about $L^2 alpha \/ 2$, and need not go to zero;
    + with the Polyak step size @eq:nd-polyak, $f_k^"best" - f^* <= L R \/ sqrt(k + 1)$.
  ] <thm:nd-subgradient>

  #proof(extra: true)[
    The idea is to follow the distance from $x^*$, as in
    @prop:nd-distance. Expanding the square and using
    $g_i^T (x_i - x^*) >= f(x_i) - f^*$ (@prop:nd-distance) and
    $norm(g_i) <= L$ gives, for every $i$,
    $ norm(x_(i+1) - x^*)^2 <= norm(x_i - x^*)^2
      - 2 alpha_i (f(x_i) - f^*) + alpha_i^2 L^2 . $ <nonum-eq>
    We add these inequalities for $i = 0, dots, k$. The distances
    telescope, and the left-hand side is non-negative, so
    $ 2 sum_(i=0)^k alpha_i (f(x_i) - f^*) <= R^2
      + L^2 sum_(i=0)^k alpha_i^2 . $ <nonum-eq>
    Each $f(x_i) - f^*$ is at least $f_k^"best" - f^*$, so the left-hand
    side is at least $2 (f_k^"best" - f^*) sum_(i=0)^k alpha_i$, and
    dividing gives @eq:nd-subgradient-bound. With @eq:nd-diminishing,
    the numerator stays bounded and the denominator goes to infinity,
    which proves the first claim. With $alpha_i = alpha$, the right-hand
    side is $R^2 \/ (2 (k+1) alpha) + L^2 alpha \/ 2$, which tends to
    $L^2 alpha \/ 2$. For the Polyak step, we use the first inequality
    with the exact value of $alpha_i$ instead of the bound $L$: the last
    two terms combine into $-(f(x_i) - f^*)^2 \/ norm(g_i)^2 <=
    -(f(x_i) - f^*)^2 \/ L^2$. Adding as before gives
    $sum_(i=0)^k (f(x_i) - f^*)^2 <= L^2 R^2$. Each term is at least
    $(f_k^"best" - f^*)^2$, so
    $(k + 1) (f_k^"best" - f^*)^2 <= L^2 R^2$.
  ]

  In other words, the subgradient method converges, but slowly. With the
  Polyak step size, an $epsilon$-optimal record value is guaranteed
  after about $(L R \/ epsilon)^2$ iterations, which is exactly the lower
  bound of @tab:nd-lower-bounds: for general Lipschitz functions, no
  method that uses one subgradient per iteration can do better in the
  worst case. With $alpha_k = a \/ (k + 1)$, the sum of the $alpha_k$
  grows only like $log k$, and so does the denominator of
  @eq:nd-subgradient-bound: the guarantee is much weaker, although the
  method often behaves better in practice.#extra

  #example(title: "Diminishing steps on the absolute value", extra: true)[
    Take $f(x) = abs(x)$, $x_0 = 0.7$ and $alpha_k = 1 \/ (k + 1)$. The
    subgradient is the sign of $x_k$, so the iterates are
    $ 0.7, quad -0.3, quad 0.2, quad -0.133, quad 0.117, quad -0.083,
      quad 0.083, quad -0.060, quad 0.065 . $ <nonum-eq>
    The method crosses the minimizer at every step, as with a fixed step
    size (@prop:nd-fixed-step), but now the amplitude of the zigzag
    shrinks, because the steps shrink. The values $f(x_k) = abs(x_k)$
    are not monotone: the last step goes from $0.060$ to $0.065$. This
    is why the method keeps the record value. With the Polyak step
    size, which knows $f^* = 0$, the first step is
    $alpha_0 = 0.7$ and reaches $x_1 = 0$ at once.
  ] <ex:nd-diminishing>

  Slow convergence is not always a problem. In machine learning, a
  low accuracy is usually enough, and the subgradient method (in its
  stochastic version, @sec:nd-stochastic) is widely used there. When we
  need accurate solutions, we must do better.

  === Deflected subgradients

  As for the gradient method (@sec:dg-deflection), a first improvement
  is to look not only at the current subgradient, but also at the
  previous direction. The _deflected subgradient method_ (also called
  conjugate subgradient method) uses
  $ d_k = gamma_k g_k + (1 - gamma_k) d_(k-1), quad
    x_(k+1) = x_k - alpha_k d_k, $ <eq:nd-deflected>
  with $d_0 = g_0$ and a deflection parameter $gamma_k in (0, 1]$. It is
  important that $d_k$ is a convex combination of $g_k$ and $d_(k-1)$,
  and so, going back, of all the subgradients $g_0, dots, g_k$
  collected so far. Such a combination is not a subgradient at $x_k$ in
  general, but it behaves like an approximate one, because the earlier
  subgradients were computed at nearby points. Now there are two
  quantities to choose: the step size $alpha_k$, and how much to
  deflect, $gamma_k$, which plays the role of the momentum parameter
  of the heavy ball method (@sec:dg-heavy-ball). With good choices, the
  deflected method is faster in practice than the plain one, but it
  does no miracles.

  == Smoothing <sec:nd-smoothing>

  The lower bounds of @tab:nd-lower-bounds are a property of the class
  of functions: if all we know is that $f$ is $L$-Lipschitz and we see
  it only through a black box, no algorithm can need fewer than about
  $1 \/ epsilon^2$ iterations. But often we know more. We know why $f$
  is non-differentiable, and exactly how. This section shows how this
  knowledge can be used to replace $f$ with a smooth approximation.

  === Functions defined by a maximum

  Consider the absolute value. It can be written in a strange way, as
  the optimal value of an optimization problem:
  $ abs(x) = max_(-1 <= z <= 1) x z . $ <nonum-eq>
  Let us check it. If $x > 0$, the product $x z$ is largest for $z = 1$,
  and the maximum is $x$. If $x < 0$, the best choice is $z = -1$, and
  the maximum is $-x$. In both cases we get $abs(x)$. If $x = 0$, every
  $z$ gives $0$.

  The absolute value is not the only function of this kind. We consider
  functions of the form
  $ f(x) = max_(z in Z) z^T A x , $ <eq:nd-max-form>
  where $A in RR^(m times n)$ and $Z subset RR^m$ is a non-empty,
  convex and compact set. The function inside the maximum is bilinear:
  linear in $x$ for fixed $z$, and linear in $z$ for fixed $x$. For
  the absolute value, $m = n = 1$, $A = 1$ and $Z = [-1, 1]$. Another
  example is the 1-norm: $norm(x)_1 = max_(norm(z)_oo <= 1) z^T x$,
  with $A = I$, since the best choice is $z_i = sign(x_i)$.#extra Every
  function of the form @eq:nd-max-form is convex, because it is the
  maximum of a family of linear functions of $x$. We assume that the
  inner problem, maximizing over $z$ for a given $x$, can be solved
  efficiently, as it can for the absolute value.

  The solution of the inner problem gives us a subgradient for free.

  #proposition(title: "Subgradients of a maximum (Danskin)")[
    Let $f$ be as in @eq:nd-max-form, and let $z(x)$ be a maximizer of
    the inner problem at $x$. Then $A^T z(x) in partial f(x)$.
    Moreover, every subgradient of $f$ at $x$ is obtained in this way,
    so $f$ is differentiable at $x$ if the inner problem has a unique
    maximizer.
  ] <prop:nd-danskin>

  #proof(extra: true)[
    For the first claim, we check the subgradient inequality
    @eq:nd-subgradient. For any $y in RR^n$, the point $z(x)$ is
    feasible for the inner problem at $y$, so
    $ f(y) >= z(x)^T A y = z(x)^T A x + z(x)^T A (y - x)
      = f(x) + (A^T z(x))^T (y - x) . $ <nonum-eq>
    The second claim, that these vectors exhaust $partial f(x)$, is
    a classical theorem whose proof is omitted. If the maximizer is
    unique, the subdifferential has one element only, and a convex
    function with a single subgradient at $x$ is differentiable there.
  ]

  For the absolute value, $A = 1$ and the maximizer is $z(x) = 1$ for
  $x > 0$ and $z(x) = -1$ for $x < 0$: exactly the derivative. At
  $x = 0$, every $z in [-1, 1]$ is a maximizer, and the proposition
  gives the whole subdifferential $[-1, 1]$, as we know
  (@ex:nd-abs). So the points where $f$ is non-differentiable are
  exactly the points where the inner problem has several solutions.
  These points are few. One can prove that a convex function is
  differentiable everywhere except on a set of measure zero (the proof
  is beyond this book): the absolute value fails only at $0$. The
  trouble is that minimizers tend to lie precisely there.

  === Smoothing the maximum

  Since the trouble comes from multiple solutions of the inner problem,
  let us change the inner problem so that its solution is always
  unique. The simplest way is to add a strictly concave term to the
  function we maximize. For a parameter $mu > 0$ we define the
  _smoothed function_
  $ f_mu (x) = max_(z in Z) { z^T A x - mu / 2 norm(z)^2 } .
  $ <eq:nd-smoothed>
  This change has three effects. First, for $mu = 0$ we get $f$ back,
  and for small $mu$ we expect $f_mu$ to be close to $f$. Second, the
  function inside the maximum is now strictly concave in $z$, so the
  maximizer $z_mu (x)$ is unique for every $x$, and $f_mu$ is
  differentiable everywhere. Third, $f_mu$ is not only differentiable,
  but $L$-smooth, with a constant that depends on $mu$. The following
  theorem makes these three effects precise.

  #theorem(title: "Smoothing")[
    Let $f$ be as in @eq:nd-max-form, $mu > 0$, and
    $D = max_(z in Z) norm(z)^2 \/ 2$. Then $f_mu$ in
    @eq:nd-smoothed is convex and differentiable, with
    $nabla f_mu (x) = A^T z_mu (x)$, and its gradient is Lipschitz
    continuous with constant $L_mu = norm(A)_2^2 \/ mu$. Moreover, for
    every $x$,
    $ f_mu (x) <= f(x) <= f_mu (x) + mu D . $ <eq:nd-smoothing-bounds>
  ] <thm:nd-smoothing>

  #proof[
    We prove the bounds @eq:nd-smoothing-bounds. The first is clear:
    $f_mu$ maximizes the same bilinear function as $f$ minus a
    non-negative term, so its maximum cannot be larger. For the second,
    let $z(x)$ be a maximizer for $f$. It is feasible for the problem in
    @eq:nd-smoothed, so
    $f_mu (x) >= z(x)^T A x - mu / 2 norm(z(x))^2 >= f(x) - mu D$.#extra
    The formula for the gradient follows from @prop:nd-danskin, applied
    with a unique maximizer; the value of the Lipschitz constant needs a
    longer argument, which is omitted.
  ]

  In other words, $f_mu$ is a smooth function that stays below $f$, and
  never more than $mu D$ below it. The constant $D$ depends on $Z$; it
  can be hard to estimate in general, but for the absolute value it is
  $1 \/ 2$. The following example shows what the smoothing does.

  #example(title: "Smoothing the absolute value")[
    For $f(x) = abs(x)$ we must maximize $x z - mu z^2 \/ 2$ over
    $z in [-1, 1]$. Without the constraint, the maximizer would be
    $z = x \/ mu$, where the derivative $x - mu z$ vanishes. If
    $abs(x) <= mu$, this point lies in $[-1, 1]$; otherwise the best
    feasible point is the nearest endpoint, $z = sign(x)$. Substituting,
    $ f_mu (x) = cases(
      x^2 \/ (2 mu) & "if" abs(x) <= mu ",",
      abs(x) - mu \/ 2 & "if" abs(x) > mu "." ) $ <eq:nd-huber>
    Far from $0$, $f_mu$ is the absolute value shifted down by $mu \/ 2$;
    near $0$, the kink is replaced by a small parabola
    (@fig:nd-smoothing). The derivative is $x \/ mu$ in $[-mu, mu]$ and
    $sign(x)$ outside, so it is continuous. It goes from $-1$ to $1$
    while $x$ goes from $-mu$ to $mu$: the slope of the derivative, and
    so the Lipschitz constant of $f'_mu$, is $1 \/ mu$. This function is
    known in statistics as the Huber function.#extra
  ] <ex:nd-huber>

  #let hub(x, m) = if calc.abs(x) <= m { x * x / (2 * m) } else {
    calc.abs(x) - m / 2 }
  #figure(diagram(plot.plot(..fig-plot-style, x-label: $x$,
    y-label: $f$, x-min: -1.5, x-max: 1.5, y-min: 0, y-max: 1.5,
    x-tick-step: 0.5, y-tick-step: 0.5, legend: "inner-north", {
      plot.add(domain: (-1.5, 1.5), samples: 3, x => calc.abs(x),
        style: (stroke: fig-colors.primary + 1pt), label: $abs(x)$)
      plot.add(domain: (-1.5, 1.5), samples: 121, x => hub(x, 0.5),
        style: (stroke: fig-colors.secondary + 1pt),
        label: [$f_mu$, $mu = 0.5$])
      plot.add(domain: (-1.5, 1.5), samples: 121, x => hub(x, 0.2),
        style: (stroke: fig-colors.tertiary + 1pt),
        label: [$f_mu$, $mu = 0.2$])
    })), caption: [The absolute value and its smoothed versions
  @eq:nd-huber. Outside $[-mu, mu]$ each smoothed function is
  $abs(x) - mu \/ 2$; inside, the kink becomes a parabola. A smaller
  $mu$ gives a closer approximation, but a sharper bend, that is, a
  derivative that changes faster.]) <fig:nd-smoothing>

  === The price of smoothing

  Now we can minimize $f_mu$ with a method for smooth functions, for
  instance the accelerated gradient method (@sec:dg-accelerated), which
  needs a number of iterations of the order of $1 \/ sqrt(epsilon)$
  instead of $1 \/ epsilon^2$. But there is a catch: $f_mu$ is not the
  function we want to minimize. Two requirements pull $mu$ in opposite
  directions.

  On one side, $mu$ must be small. By @eq:nd-smoothing-bounds, the
  minimizer of $f_mu$ is a good approximate minimizer of $f$ only up to
  the error $mu D$. If $f_mu$ differs from $f$ by $10$ and we want an
  error of $10^(-5)$, minimizing $f_mu$ is useless, however accurately
  we do it. So $mu$ must be of the same order as the accuracy
  $epsilon$ we want. On the other side, the Lipschitz constant of the
  gradient is $L_mu = norm(A)_2^2 \/ mu$, which grows as $mu$ shrinks.
  Choosing $mu = 10^(-20)$, to be safe, gives a constant of the order of
  $10^(20)$, and the methods for $L$-smooth functions become hopeless,
  because their number of iterations grows with $L$.

  Putting the two together: with $mu$ of the order of $epsilon$, the
  constant $L_mu$ is of the order of $1 \/ epsilon$. The accelerated
  gradient method needs about $sqrt(L_mu R^2 \/ epsilon)$ iterations,
  and this is of the order of $sqrt(1 \/ epsilon^2) = 1 \/ epsilon$.
  More precisely, take $mu = epsilon \/ (2 D)$ and minimize $f_mu$ to
  accuracy $epsilon \/ 2$. Since $f_mu <= f$, the minimum value of
  $f_mu$ is at most $f^*$, so by @eq:nd-smoothing-bounds
  $f(x) - f^* <= f_mu (x) - min f_mu + mu D <= epsilon$. By the bound of
  @thm:dg-accelerated, this takes at most about
  $2 sqrt(2 D) norm(A)_2 R \/ epsilon$ iterations, where $R$ is the
  distance from $x_0$ to a minimizer of $f_mu$.#extra

  #important-box[
    Smoothing trades accuracy against smoothness: the smoothing
    parameter $mu$ must be of the order of the desired accuracy
    $epsilon$, which makes the Lipschitz constant of the gradient of the
    order of $1 \/ epsilon$. The result is a method that needs about
    $1 \/ epsilon$ iterations: worse than the $1 \/ sqrt(epsilon)$ of
    truly smooth functions, but much better than the $1 \/ epsilon^2$ of
    the black-box lower bound, which smoothing escapes because it uses
    the structure @eq:nd-max-form of $f$.
  ]

  For $epsilon = 10^(-4)$, these are $10^4$ iterations instead of
  $10^8$. Experiments confirm this behavior. The smoothed method
  reaches a relative gap of $10^(-4)$ in about $10^4$ iterations, and
  $10^(-6)$ in about $10^6$ iterations, which is the $1 \/ epsilon$
  behavior. A well tuned subgradient method is typically just as fast
  to reach $10^(-4)$, but it is rarely able to go much beyond it; the
  smoothed method gets to $10^(-6)$ if we can afford a million
  iterations.

  == Cutting-Plane Methods <sec:nd-cutting-plane>

  As long as we use the subgradients one at a time, fast convergence is
  impossible. A subgradient carries even less information than a
  gradient, and with gradients, convergence is already slow unless $f$
  is $L$-smooth and $tau$-convex. The gradient method uses each
  gradient once and throws it away. Better methods have memory: the
  conjugate gradient method keeps the previous direction, which
  combines the previous gradients, and BFGS keeps a matrix built from
  all of them. Memory helps. But we cannot build a Hessian
  approximation for a function that is not even differentiable once.
  What can we store instead?

  === The cutting-plane model

  The key fact holds only for convex functions. By the definition
  @eq:nd-subgradient, a subgradient $g$ at $x_i$ gives a linear
  function $f(x_i) + g^T (z - x_i)$ that lies below $f$ everywhere, not
  only near $x_i$. Such a function is called a _cut_. If we have two
  cuts, $f$ lies above both of them, so it lies above their maximum;
  the same holds for three cuts, or for a thousand. So we store all the
  cuts.

  #definition(title: "Cutting-plane model")[
    Let $f: RR^n -> RR$ be convex, and let the _bundle_
    $cal(B) = {(x_i, f(x_i), g_i) : i = 1, dots, k}$ collect points,
    their function values and one subgradient $g_i in partial f(x_i)$
    for each. The _cutting-plane model_ of $f$ is
    $ f_cal(B) (x) = max_(i = 1, dots, k) { f(x_i) + g_i^T (x - x_i) } .
    $ <eq:nd-cutting-plane-model>
  ] <def:nd-cutting-plane-model>

  The model is a piecewise-linear convex function with
  $f_cal(B) (x) <= f(x)$ for every $x$, and $f_cal(B) (x_i) = f(x_i)$ at
  the points of the bundle (@fig:nd-cutting-plane). It is a much
  cruder model than the quadratic ones of Newton's method, but it is a
  model, and as with Newton's method (@sec:nm-newton) we can minimize
  it to find the next point. Minimizing the model gives something more:
  since $f_cal(B) <= f$, its minimum value is a _lower bound_ on the
  optimal value $f^*$.

  The model is itself non-differentiable, so its minimization seems to
  bring back the original difficulty. It does not, because it can be
  written as a _linear program_, an optimization problem with a linear
  objective and a finite number of linear constraints:
  $ min_(x in RR^n, v in RR) v quad "subject to" quad
    v >= f(x_i) + g_i^T (x - x_i), quad i = 1, dots, k .
  $ <eq:nd-cutting-plane-lp>
  At a solution, $v$ is as small as the constraints allow, that is,
  $v = f_cal(B) (x)$. Linear programs are constrained problems, which
  we have not studied yet. With a few cuts, or even with thousands, they
  can be solved reliably by existing software, at a cost that is not
  negligible but is affordable. The model can be unbounded below, for
  instance when there is a single cut with $g_1 != 0$; in practice the
  minimization is restricted to a box known to contain a minimizer, or
  started with enough cuts.#extra

  #algorithm(title: "Cutting-plane method")[
    Given a tolerance $epsilon > 0$ and an initial bundle $cal(B)$ whose model is bounded below:
    + Solve @eq:nd-cutting-plane-lp: let $x_(k+1)$ be a minimizer of $f_cal(B)$ and $l_k = f_cal(B) (x_(k+1))$ the lower bound.
    + Compute $f(x_(k+1))$ and a subgradient $g_(k+1)$, and update the record value $f_k^"best"$.
    + If $f_k^"best" - l_k <= epsilon$, stop and return the point of the record value.
    + Add the cut $(x_(k+1), f(x_(k+1)), g_(k+1))$ to $cal(B)$ and repeat.
  ] <alg:nd-cutting-plane>

  #proposition(title: "Bounds in the cutting-plane method")[
    In @alg:nd-cutting-plane, $l_k <= f^* <= f_k^"best"$ for every $k$;
    the lower bounds $l_k$ do not decrease and the record values
    $f_k^"best"$ do not increase.
  ] <prop:nd-cutting-plane-bounds>

  #proof[
    The lower bound $l_k = min f_cal(B)$ is at most $f^*$ because
    $f_cal(B) <= f$, and $f^* <= f_k^"best"$ because $f_k^"best"$ is a
    value of $f$. Adding a cut can only increase the maximum in
    @eq:nd-cutting-plane-model, so the model becomes tighter at each
    iteration and its minimum cannot decrease. The record value is a
    minimum over a growing set of values, so it cannot increase.
  ]

  So the method produces two monotone sequences that enclose the
  optimal value, and one can prove that both converge to $f^*$ (the
  proof is omitted). This gives us something we never had before: a
  stopping test that certifies the accuracy. When the gap
  $f_k^"best" - l_k$ is at most $epsilon$, the record point is
  $epsilon$-optimal, because $f^*$ lies between the two bounds. The
  values $f(x_k)$ alone, by contrast, need not decrease: only the record
  value does.

  #important-box[
    For a convex function, every subgradient gives a linear lower bound
    valid everywhere. Collecting them gives a piecewise-linear model whose
    minimum is a lower bound on $f^*$; together with the best value
    found, it encloses $f^*$ and gives a certified stopping test. This
    is possible only because of convexity.
  ]

  #example(title: "Cutting planes in one dimension", extra: true)[
    Let $f(x) = x^2 \/ 2 + abs(x - 1)$. It is non-differentiable at
    $x = 1$, and its subdifferential there is $[0, 2]$, which contains
    $0$: so $x^* = 1$ and $f^* = 1 \/ 2$. Start with the cuts at
    $x = -1$, where $f = 2.5$ and $g = -2$, and at $x = 2.5$, where
    $f = 4.625$ and $g = 3.5$. The model is the maximum of
    $0.5 - 2 x$ and $3.5 x - 4.125$, whose minimum is where they cross:
    $x = 37 \/ 44 approx 0.841$, with lower bound
    $l approx -1.182$ (@fig:nd-cutting-plane). The next iterations
    give:

    #align(center, table(
      columns: 4,
      align: right,
      stroke: none,
      table.hline(),
      table.header([iteration], [new point], [lower bound $l_k$],
        [record value]),
      table.hline(stroke: 0.5pt),
      [1], [$0.8409$], [$-1.1818$], [$0.5127$],
      [2], [$1.3040$], [$0.4390$], [$0.5127$],
      [3], [$1.0136$], [$0.4852$], [$0.5127$],
      [4], [$0.9942$], [$0.4883$], [$0.5000$],
      table.hline(),
    ))

    The lower bounds increase and the record values decrease, and after
    four iterations the gap is about $0.012$. At iteration 2 the new
    point is worse than the previous one ($f approx 1.154$), but the
    new cut improves the model a lot.
  ] <ex:nd-cutting-plane>

  #figure(diagram(plot.plot(..fig-plot-style, x-label: $x$,
    y-label: $f$, x-min: -1.5, x-max: 3, y-min: -2, y-max: 6,
    x-tick-step: 1, y-tick-step: 2, legend: "inner-north", {
      plot.add(domain: (-1.5, 3), samples: 181,
        x => x * x / 2 + calc.abs(x - 1),
        style: (stroke: fig-colors.primary + 1pt), label: $f$)
      plot.add(((-1.5, 3.5), (37 / 44, -13 / 11), (10.125 / 3.5, 6)),
        style: (stroke: fig-colors.secondary + 1pt),
        label: $f_cal(B)$)
      plot.add(((-1, 2.5), (2.5, 4.625)), mark: "o", mark-size: 0.12,
        style: (stroke: none),
        mark-style: (fill: fig-colors.primary, stroke: fig-colors.primary))
      plot.add(((37 / 44, -13 / 11), (37 / 44, 0.5127)), mark: "o",
        mark-size: 0.12,
        style: (stroke: (paint: fig-colors.muted, dash: "dashed")),
        mark-style: (fill: fig-colors.muted, stroke: fig-colors.muted))
    })), caption: [The cutting-plane model of
  @ex:nd-cutting-plane after two cuts. The function $f$ (blue) is
  known only at the two dots; the cuts there form the piecewise-linear
  model (red), which lies below $f$ everywhere. The minimum of the
  model gives the next point and a lower bound on $f^*$ (lower grey
  dot); the value of $f$ there (upper grey dot) gives a new cut.])
  <fig:nd-cutting-plane>

  === Why the cutting-plane method is slow

  The method converges, but there are two problems. First, each
  iteration solves a linear program, which becomes larger as cuts
  accumulate. Second, and worse, the convergence can be extremely slow:
  there are examples where the number of iterations grows like a power
  of $1 \/ epsilon$ whose exponent grows with the dimension $n$. This is
  as bad as global optimization, and impractical except in very small
  dimension.

  The reason is that the method trusts its model blindly, and the model
  can be arbitrarily bad far from the points where cuts were computed.
  A smooth convex function curves gently, and the Hessian describes
  this curvature well. The cutting-plane model approximates it with an
  axe: each cut chops off a chunk, and many chunks are needed to carve
  a round shape. Suppose we are already close to the minimizer, but the
  model, made of a few flat pieces, says that its minimum is very far
  away. The method goes there, where $f$ may be enormous; the new cut
  corrects the model, but the iterate has jumped away from the good
  region. There is a good side too: once enough cuts have been
  collected near the minimizer, the model is accurate there and the
  method converges fast, in a way that resembles Newton's method. Far
  from the minimizer, it is a disaster.

  == Bundle Methods <sec:nd-bundle>

  The cure is to _stabilize_ the cutting-plane method: we keep a point
  $overline(x)$, the _stability center_, where we trust the model, and
  we do not let the next point go too far from it. There are a few ways
  to do this. One is to restrict the minimization of the model to a
  ball around $overline(x)$, as in trust-region methods
  (@sec:nm-trust-region).#extra The most common is to add a penalty on
  the distance from $overline(x)$, with a parameter $mu > 0$:
  $ x_(k+1) = argmin_(x in RR^n) { f_cal(B) (x)
    + mu / 2 norm(x - overline(x))^2 } . $ <eq:nd-proximal-bundle>
  Written as in @eq:nd-cutting-plane-lp, with the extra quadratic term
  in the objective, this is a _quadratic program_: a quadratic objective
  with linear constraints. The resulting method is the _proximal bundle
  method_. The parameter $mu$ is a new difficulty, and there is even
  less theory to guide its choice than for the step sizes of the
  subgradient method. But with a good $mu$, the minimizer of
  @eq:nd-proximal-bundle approximates the true minimizer much better
  than the minimizer of the bare model, and the method converges much
  faster in practice.

  A feature of bundle methods is that they do not move at every
  iteration. Suppose the trial point $x_(k+1)$ turns out to be much
  worse than $overline(x)$. The subgradient method would have to move
  there anyway, since it has nothing else to do. A bundle method stays
  at $overline(x)$; this is a _null step_. It still adds the new cut to
  the bundle, so the model improves where it was wrong, and the next
  trial point is different. When the trial point is good enough, the
  center moves there; this is a _serious step_. The usual test compares
  the decrease obtained with the decrease predicted by the model.#extra

  #algorithm(title: "Proximal bundle method", extra: true)[
    Given $overline(x)$, a bundle $cal(B)$ containing a cut at $overline(x)$, $mu > 0$, $m in (0, 1)$ and $epsilon > 0$:
    + Compute $x_(k+1)$ by solving @eq:nd-proximal-bundle, and the predicted decrease $v_k = f(overline(x)) - f_cal(B) (x_(k+1))$.
    + If $v_k <= epsilon$, stop and return $overline(x)$.
    + Compute $f(x_(k+1))$ and $g_(k+1) in partial f(x_(k+1))$, and add the cut to $cal(B)$.
    + If $f(overline(x)) - f(x_(k+1)) >= m v_k$, serious step: set $overline(x) = x_(k+1)$. Otherwise, null step: keep $overline(x)$.
    + Repeat.
  ] <alg:nd-proximal-bundle>

  Bundle methods also have a working stopping test. The single
  subgradients they receive need not be small, but the method combines
  them. The optimality conditions of @eq:nd-proximal-bundle give
  $x_(k+1) = overline(x) - hat(g) \/ mu$, where the _aggregated
  subgradient_ $hat(g)$ is a convex combination of the subgradients in
  the bundle.#extra Near a minimizer, such a combination can have a norm
  close to zero even when every single subgradient is large, just as
  $0 = (-1 + 1) \/ 2$ is a convex combination of the two derivatives of
  the absolute value. A small aggregated subgradient, together with a
  small predicted decrease, proves that $overline(x)$ is nearly
  optimal.#extra

  In an experiment on a non-differentiable test problem, a proximal
  bundle method shows exactly this behavior. At first it makes many
  null steps: each trial point is worse than the center, but each adds
  information, and the model slowly learns the shape of the function.
  Then it starts to find better points, alternating serious and null
  steps. It reaches a gap of $10^(-9)$, an accuracy that subgradient-type
  methods never reach in practice, then $10^(-10)$, and then it stops by
  itself, because the norm of the aggregated subgradient has fallen to
  about $10^(-10)$.

  #important-box[
    Accurate solutions of non-differentiable convex problems are
    possible, but they cost a lot of effort: bundle methods store many
    subgradients, combine them into a model, and solve a linear or
    quadratic program at every iteration. In exchange they converge much
    faster in practice than subgradient methods, and they have a
    reliable stopping test. They need, as a building block, methods for
    constrained optimization problems.
  ]
]
