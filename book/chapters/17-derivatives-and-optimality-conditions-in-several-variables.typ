#import "../lib.typ": *

#let chapter-abstract = [
  This chapter moves from functions of one variable to functions of
  $n$ variables. Global minimization now costs a number of evaluations
  that grows exponentially with $n$, so we turn to local methods, whose
  speed usually does not depend on $n$ explicitly. Their tools are
  derivatives. We define limits and continuity in $RR^n$, directional
  and partial derivatives, the gradient, and differentiability through
  the first-order model, and we see how these notions can fail. The
  gradient is orthogonal to the level sets and points in the direction
  of fastest increase. Second derivatives form the Hessian, a symmetric
  matrix that defines the second-order model, a quadratic function. We
  prove that a local minimum is a stationary point, give the
  second-order conditions, and show that for convex functions every
  stationary point is a global minimum.
]

#chapter(
  title: "Derivatives and Optimality Conditions in Several Variables",
  abstract: chapter-abstract,
  toc: true,
)[
  == From One to Many Variables <sec:mv-intro>

  We now reach the problem that really interests us, at least in its
  unconstrained form:
  $ min_(x in RR^n) f(x), $ <eq:mv-problem>
  where $f: RR^n -> RR$ is a general function of $n$ variables. We
  have already met functions of $n$ variables, but only linear and
  quadratic ones (@sec:lq-many-variables). The good news is that most
  of what we learned for one variable, from @sec:ov-general on,
  carries over to $n$ variables. We
  take the basic objects of the one-dimensional theory (derivatives,
  models, stationary points, convexity) and extend them to $n$
  dimensions. Most of the new things we need rely on ideas we have
  already seen, in particular on the shape of quadratic functions.

  === Global optimization is out of reach

  As in one dimension, we cannot minimize a function without some
  assumption, and the natural one is again Lipschitz continuity: there
  is a constant $L$ such that
  $abs(f(x) - f(y)) <= L norm(x - y)$ for all $x, y$, which is
  @eq:ov-lipschitz with the absolute value of $x - y$ replaced by the
  Euclidean norm (see @sec:ls-smooth for its link with the gradient).
  With this assumption, the argument of
  @thm:ov-grid works in the same way. Suppose that we look for the
  minimum in a box (a hyperrectangle) whose sides have length at most
  $D$. We cover the box with a grid, evaluate $f$ at every grid point
  and keep the best one. This finds an $epsilon$-optimal solution, but
  the number of evaluations grows like
  $ (L D / epsilon)^n. $ <eq:mv-grid-cost>
  For $n = 1$ this was already bad; with $n$ in the exponent it is
  hopeless as soon as $n$ is more than a handful. For example, with
  $L D \/ epsilon = 100$ and only $n = 7$ variables, we need about
  $10^14$ evaluations.#extra As in one dimension, one can prove that
  for adversarial functions no algorithm can do much better.

  This approach is still used when $n$ is very small. A typical case
  in machine learning is the choice of the _hyperparameters_ of a
  model, such as the regularization parameter $lambda$ of
  @eq:mo-scalarization: there are only a few of them, and there is no
  good theory to tell how to set them. So one cuts the search space
  into small pieces, evaluates the function once in each piece, and
  keeps the best value. The simplest version is _grid search_: each
  side of the box is divided into a few values, and all combinations
  are tried. Cleverer sampling schemes work better, but the effort
  always grows very quickly with the number of variables. In short,
  global optimization with a reasonable accuracy is possible only when
  the number of variables is small. So, as in one dimension, we change
  the problem and look for local minima.

  === Local optimization is dimension-independent

  For local optimization the news is good. The results are very similar
  to the ones we found for quadratic functions in @sec:gm-convergence.
  In particular, they are typically _dimension-independent_: the
  convergence rates do not depend explicitly on the number $n$ of
  variables. This is exactly what we need when $n$ can be in the
  billions or trillions, as in the training of large neural networks.

  The reason is the same one we met in one dimension
  (@sec:ov-models). A local method does not really work with the
  function: at each iteration it works with a _model_ of the function,
  which is linear or quadratic. Locally, if we do not move too far from
  the point where we built it, any smooth function looks very much like
  a quadratic function. So whatever we can do efficiently for quadratic
  functions, we can do efficiently for general functions, at least
  near a minimum.

  #important-box[
    Local methods for general functions inherit the behavior of the
    methods for quadratic functions, because near a point every smooth
    function is close to a quadratic model. This is why their
    convergence rates are usually independent of the number of
    variables, while the cost of global optimization grows exponentially
    with it.
  ]

  This does not make local optimization free. Even for quadratic
  functions the gradient method can be slow: its rate can be linear
  with a factor such as $r = 0.9996$, or even sublinear
  (@sec:gm-rates). Moreover, the number of iterations is only half of
  the story; the other half is the cost of one iteration. With $n$
  variables this cost is at least of order $n$, since we must at least
  look at every variable. A cost of order $n$ (a fixed amount of work
  per variable) is acceptable even for huge $n$. A cost of order $n^2$
  is a different matter, and a cost of order $n^3$ is unthinkable for
  large problems. We will often be happy to reach $n^2$, and often we
  will not be able to afford even that. Much of what follows is about
  this trade-off between fast convergence and cheap iterations. There
  is also a subtler danger, which we will not study: a method may have
  a linear rate whose factor $r$ gets worse as $n$ grows.

  Finally, the efficient one-dimensional methods were efficient because
  they used derivatives. The same holds in $n$ dimensions. Methods
  without derivatives exist, but they are more complicated and more
  costly, so we will almost always assume that derivatives are
  available. The rest of this chapter recalls what derivatives are for
  functions of several variables. They are almost as simple as in one
  variable, but not quite.

  == Limits and Continuity <sec:mv-continuity>

  Derivatives are limits, so we start with limits in $RR^n$. We use the
  Euclidean norm $norm(x)$ and the _ball_ of center $x$ and radius
  $r > 0$, the set of points $z$ with $norm(z - x) <= r$.

  A sequence of vectors $x_k in RR^n$ _converges_ to $x in RR^n$ if
  $norm(x_k - x) -> 0$ as $k -> infinity$. In words: the points get
  closer and closer to $x$, and whatever small ball around $x$ we
  choose, from some index on the sequence enters that ball and never
  leaves it. A function $f: RR^n -> RR$ is _continuous_ at $x$ if
  $f(x_k) -> f(x)$ for every sequence $x_k -> x$. It is continuous if
  it is continuous at every point, and as in one variable
  (@sec:ov-derivatives) we write $f in C^0$.

  The definition is word for word the one for one variable, but the
  requirement is much stronger. On the real line there are few ways to
  approach a point: from the left, from the right, or jumping between
  the two sides. In $RR^2$ a sequence can approach a point along
  infinitely many different paths: straight lines from every
  direction, spirals, parabolas. Continuity asks that the limit is the
  same along all of them. This is the first example of a general rule:
  one dimension is very special, and the intuition built in one
  dimension can be misleading in several dimensions.

  #example(title: "A limit that depends on the path")[
    Consider the function of two variables
    $ f(x_1, x_2) = (x_1^4 x_2^2) / (x_1^4 + x_2^2)^2, $ <eq:mv-path>
    defined for $(x_1, x_2) != (0, 0)$; at the origin the formula gives
    $0 \/ 0$. Let us approach the origin along a straight line. On the
    line $x_2 = m x_1$ with $m != 0$,
    $ f(x_1, m x_1) = (m^2 x_1^6) / (x_1^4 (x_1^2 + m^2)^2)
      = (m^2 x_1^2) / (x_1^2 + m^2)^2 -> 0 quad "as" x_1 -> 0, $
      <nonum-eq>
    and on the two axes $f$ is identically $0$. So along every straight
    line through the origin the limit is $0$, and we might conclude
    that setting $f(0, 0) = 0$ makes $f$ continuous. This is wrong.
    Take the points $x_k = (1 \/ k, 1 \/ k^2)$, which approach the
    origin along the parabola $x_2 = x_1^2$. There
    $ f(x_k) = (k^(-4) dot.op k^(-4)) / (2 k^(-4))^2 = 1 / 4
      quad "for every" k, $ <nonum-eq>
    so the limit along the parabola is $1 \/ 4$, not $0$. No value of
    $f(0, 0)$ makes $f$ continuous at the origin.
  ] <ex:mv-path>

  #figure(diagram(plot.plot(..fig-plot-style, x-label: $t$,
    y-label: $f$, x-min: -3, x-max: 3, y-min: -0.02, y-max: 0.32,
    x-tick-step: 1, y-tick-step: 0.1, legend: none, {
      plot.add(domain: (-3, 3), samples: 121,
        t => t * t / calc.pow(t * t + 1, 2),
        style: (stroke: fig-colors.primary + 1pt))
      plot.add(((-3, 0.25), (-0.04, 0.25)),
        style: (stroke: fig-colors.secondary + 1pt))
      plot.add(((0.04, 0.25), (3, 0.25)),
        style: (stroke: fig-colors.secondary + 1pt))
      plot.add(((0, 0.25),), mark: "o", mark-size: 0.15,
        style: (stroke: none), mark-style: (fill: white,
          stroke: fig-colors.secondary))
      plot.add(((0, 0),), mark: "o", mark-size: 0.15,
        style: (stroke: none), mark-style: (fill: fig-colors.primary,
          stroke: fig-colors.primary))
    })), caption: [The function $f$ of @ex:mv-path seen along two paths
  to the origin. Along the line $x = (t, t)$ (blue) its values
  $t^2 \/ (t^2 + 1)^2$ go to $0$ as $t -> 0$. Along the parabola
  $x = (t, t^2)$ (red) its value is always $1 \/ 4$. The two limits
  differ, so $f$ cannot be continuous at the origin.]) <fig:mv-path>

  The difference between the two paths is visible in @fig:mv-path. A
  straight line reaches the origin with both coordinates going to zero
  at the same speed. The parabola reaches it with $x_1$ going to zero
  like $1 \/ k$ and $x_2$ like $1 \/ k^2$, a combination that no
  straight line can reproduce. This matters for us because, as we see
  next, the convenient way to define derivatives looks at the function
  only along straight lines.

  == Directional and Partial Derivatives <sec:mv-partial>

  The simplest way to differentiate a function of $n$ variables is to
  turn it into a function of one variable. We already know how: the
  tomography of @eq:lq-tomography. We fix a point $x$ and a direction
  $d in RR^n$, $d != 0$, and we look at the function of one variable
  $phi_(x, d) (alpha) = f(x + alpha d)$. Its derivative at $alpha = 0$
  is a derivative in the sense of @def:derivative.

  #definition(title: "Directional derivative")[
    The _directional derivative_ of $f: RR^n -> RR$ at $x$ along the
    direction $d in RR^n$ is
    $ (partial f) / (partial d) (x)
      = lim_(alpha -> 0) (f(x + alpha d) - f(x)) / alpha
      = phi'_(x, d) (0), $ <eq:mv-directional>
    when the limit exists and is finite.
  ] <def:mv-directional>

  So at a point we do not have one derivative, but infinitely many: one
  for each direction. This is not convenient, but the meaning of each
  one is clear. Suppose that someone has chosen a direction $d$ for us,
  which will happen in our algorithms, and we want to know whether to
  move forward or backward along it to decrease $f$. The directional
  derivative answers, exactly as the derivative does in one variable.
  If $(partial f) \/ (partial d) (x) < 0$, the function decreases when
  we move a little from $x$ along $d$; if it is positive, the function
  increases along $d$, so we should move along $-d$.

  Nobody chooses the direction for us in general, so we choose
  directions ourselves. One direction is too little, and infinitely
  many are too many. It turns out that $n$ well-chosen directions are
  enough, and the simplest choice is the standard basis
  $e_1, dots, e_n$ of $RR^n$.

  #definition(title: "Partial derivatives and gradient")[
    The _partial derivative_ of $f$ with respect to $x_i$ at $x$ is the
    directional derivative along $e_i$:
    $ (partial f) / (partial x_i) (x)
      = lim_(alpha -> 0) (f(x + alpha e_i) - f(x)) / alpha. $
      <nonum-eq>
    When all $n$ partial derivatives exist, the vector that collects
    them is the _gradient_ of $f$ at $x$:
    $ nabla f(x) = vec((partial f) / (partial x_1) (x), dots.v,
      (partial f) / (partial x_n) (x)) in RR^n. $ <eq:mv-gradient>
  ] <def:mv-gradient>

  Moving along $e_i$ changes only the $i$-th variable. So the partial
  derivative with respect to $x_i$ is the ordinary derivative of $f$
  as a function of $x_i$ alone, while all the other variables are kept
  fixed, as if they were constants. This makes partial derivatives easy
  to compute: we apply the rules of @sec:ov-derivatives and treat the
  other variables like any constant. Programs for symbolic computation
  do exactly this. In Octave, with the `symbolic` package:

  ```octave
  pkg load symbolic
  syms x y
  f = exp(x - y^2) * sqrt(x*y);
  diff(f, x)   % partial derivative with respect to x
  diff(f, y)   % partial derivative with respect to y
  ```

  The two calls give two different expressions, because each call
  treats the other symbol as a constant.

  So the derivative of a function of $n$ variables is not a number but
  a vector, the gradient. For the two classes of functions we know
  well, it is the vector we already used. For a linear function
  $f(x) = b^T x = sum_i b_i x_i$, the partial derivative with respect
  to $x_i$ is $b_i$, so $nabla f(x) = b$ at every point. For the
  quadratic function $f(x) = 1/2 x^T Q x + q^T x$ with $Q$ symmetric,
  the gradient is $nabla f(x) = Q x + q$ (@prop:cg-quadratic), the
  vector $g(x)$ of @def:gm-gradient. Here the factor $1 \/ 2$ cancels
  the factor $2$ that comes from differentiating a square, which is why
  we put it in the definition.

  #example(title: "Partial derivatives and gradient", extra: true)[
    Let $f(x_1, x_2) = x_1^4 + x_1 x_2 + x_2^2$. Treating $x_2$ as a
    constant gives $(partial f) \/ (partial x_1) = 4 x_1^3 + x_2$, and
    treating $x_1$ as a constant gives
    $(partial f) \/ (partial x_2) = x_1 + 2 x_2$. So
    $ nabla f(x) = vec(4 x_1^3 + x_2, x_1 + 2 x_2), quad
      nabla f(1, 1) = vec(5, 3). $ <nonum-eq>
  ] <ex:mv-gradient>

  == Differentiability <sec:mv-differentiability>

  When should we say that a function of several variables has a good
  derivative? A natural guess is "when the gradient exists and is
  continuous". This guess is close to the truth, but it is not the
  definition. The right definition expresses the idea behind the
  derivative directly: near the point, the function is well
  approximated by a linear function.

  #definition(title: "Differentiable function")[
    A function $f: RR^n -> RR$ is _differentiable_ at $x$ if there is
    a vector $b in RR^n$ (which depends on $x$) such that
    $ lim_(h -> 0) abs(f(x + h) - f(x) - b^T h) / norm(h) = 0.
      $ <eq:mv-differentiable>
    It is differentiable if it is differentiable at every point.
  ] <def:mv-differentiable>

  Let us read this definition slowly. The function $f(x) + b^T h$ of
  the displacement $h$ is a linear function plus a constant. The
  numerator is the error we make when we replace $f(x + h)$ by it. The
  denominator $norm(h)$ goes to zero linearly with the length of the
  displacement. For the ratio to go to zero, the error must go to zero
  _faster than linearly_ in $norm(h)$. In other words, the linear part
  $b^T h$ captures all the first-order behavior of $f$ near $x$, and
  what is left is of higher order. The constant term must be $f(x)$:
  at $h = 0$ the approximation must be exact. The vector $b$ is also
  forced, as the next result shows.

  #proposition(title: "The gradient gives all directional derivatives")[
    Let $f$ be differentiable at $x$, with a vector $b$ as in
    @eq:mv-differentiable. Then all partial derivatives of $f$ at $x$
    exist and $b = nabla f(x)$. Moreover, for every direction $d$,
    $ (partial f) / (partial d) (x) = nabla f(x)^T d. $
      <eq:mv-directional-gradient>
  ] <prop:mv-directional>

  #proof(extra: true)[
    The idea is to use @eq:mv-differentiable only for displacements
    along a line. Let $d != 0$ and $h = alpha d$ with $alpha != 0$.
    Write $R(h) = f(x + h) - f(x) - b^T h$ for the error of the linear
    approximation. Then
    $ (f(x + alpha d) - f(x)) / alpha = b^T d + R(alpha d) / alpha.
      $ <nonum-eq>
    The last term goes to zero, because
    $abs(R(alpha d) \/ alpha) = norm(d) dot.op
    abs(R(alpha d)) \/ norm(alpha d)$, and the second factor goes to
    zero by @eq:mv-differentiable as $alpha -> 0$. So the directional
    derivative along $d$ exists and equals $b^T d$. Taking $d = e_i$
    gives $(partial f) \/ (partial x_i) (x) = b_i$ for every $i$, so
    $b = nabla f(x)$, and then $b^T d = nabla f(x)^T d$.
  ]

  #important-box[
    Once the gradient is known, every directional derivative costs
    only one scalar product: $(partial f) \/ (partial d) (x) =
    nabla f(x)^T d$. The $n$ partial derivatives contain the
    information of the infinitely many directional derivatives. This
    holds for differentiable functions; for other functions it can
    fail.
  ]

  So we can write the definition with the gradient in place of $b$.
  This gives a function of $z in RR^n$, the _first-order model_ of $f$
  at $x$:
  $ m^1_x (z) = f(x) + nabla f(x)^T (z - x). $ <eq:mv-first-order-model>
  The superscript $1$ is the order of the model, not a power. In one
  variable the first-order model was $f(x) + f'(x)(z - x)$, the tangent
  line used by bisection and by Newton's method (@sec:ov-newton). In
  $n$ variables the product $f'(x)(z - x)$ becomes the scalar product
  of the gradient with the displacement $z - x$. Differentiability
  says that the error $f(z) - m^1_x (z)$ vanishes faster than
  $norm(z - x)$ as $z -> x$. There are two equivalent ways to present
  the theory. We can define the gradient first, through partial
  derivatives, and call $f$ differentiable when its first-order model
  approximates it well. Or we can ask that some linear model
  approximates $f$ well, and then prove, as in @prop:mv-directional,
  that the only possible model is the one built with the gradient.

  #example(title: "The error of the first-order model", extra: true)[
    For the function of @ex:mv-gradient at $x = (1, 1)$ we have
    $f(1, 1) = 3$ and $nabla f(1, 1) = (5, 3)$, so
    $m^1_x (z) = 3 + 5 (z_1 - 1) + 3 (z_2 - 1)$. Move along $e_1$ by
    $h = (t, 0)$. Since $f(1 + t, 1) = (1 + t)^4 + 2 + t$, the error is
    $ f(x + h) - m^1_x (x + h) = 6 t^2 + 4 t^3 + t^4. $ <nonum-eq>
    For $t = 0.1$ the error is $0.0641$, and for $t = 0.01$ it is
    $0.000604$. When the step becomes ten times smaller, the error
    becomes about a hundred times smaller, so the error divided by
    $norm(h) = t$ goes to zero, as @eq:mv-differentiable requires.
  ] <ex:mv-first-order-model>

  Differentiability implies continuity, as in one variable: if $f$ is
  differentiable at $x$, then $f(x + h) - f(x) = nabla f(x)^T h + R(h)$,
  where $R(h)$ is the error of the first-order model, and both terms
  go to zero as $h -> 0$, the first because
  $abs(nabla f(x)^T h) <= norm(nabla f(x)) norm(h)$.#extra
  By @prop:mv-directional, differentiability also implies that all
  partial derivatives exist. The converse is false: the partial
  derivatives, and even all directional derivatives, can exist at a
  point where $f$ is not differentiable. We will see examples below.

  How can we check that a function is differentiable without going
  through the limit @eq:mv-differentiable? Asking that the partial
  derivatives exist is not enough. Asking that they are continuous at
  the point $x$ is not enough either. The correct condition asks a bit
  more.

  #theorem(title: "A sufficient condition for differentiability")[
    If all partial derivatives of $f$ exist and are continuous in a ball
    around $x$, then $f$ is differentiable at $x$. In particular, if
    the partial derivatives exist and are continuous everywhere, then
    $f$ is differentiable everywhere.
  ] <thm:mv-c1>

  We omit the proof, which uses the mean value theorem one variable at
  a time; it is plausible because continuous partial derivatives
  change little near $x$, so moving along the coordinate directions one
  after the other produces the change $nabla f(x)^T h$ up to a small
  error. As in one variable, a function whose partial derivatives exist
  and are continuous everywhere is called _continuously
  differentiable_, and we write $f in C^1$. By @thm:mv-c1, for a
  function in $C^1$ the gradient does everything we expect from it. The
  converse of @thm:mv-c1 is false: there are differentiable functions
  whose partial derivatives are not continuous. Such functions have to
  be built in very artificial ways, and they will not appear in this
  book, so we will simply work with functions in $C^1$.

  === When derivatives do not exist

  Since continuity in $RR^n$ can fail in more ways than in one
  dimension, so can differentiability. We will have to deal with
  non-differentiable functions later, so it is useful to see some of
  the things that can go wrong. @prop:mv-directional gives a practical
  test: if $f$ is differentiable at $x$, then the directional
  derivative is a _linear_ function of the direction,
  $d |-> nabla f(x)^T d$. So if we find directions for which the
  directional derivatives cannot be written as $c^T d$ for a single
  vector $c$, then $f$ is not differentiable at $x$.

  The best known non-differentiable function is the 1-norm
  $f(x) = norm(x)_1 = sum_i abs(x_i)$. Its graph has a sharp corner at
  the origin, and creases along the coordinate axes. At the origin,
  $f(alpha d) \/ alpha = norm(d)_1$ for $alpha > 0$ but
  $-norm(d)_1$ for $alpha < 0$, so not even the directional
  derivatives exist there, and the partial derivatives are not
  continuous.

  A subtler case is a function that looks undefined at a point but is
  in fact continuous there, while its derivatives misbehave. Take
  $ f(x_1, x_2) = (x_1^2 x_2) / (x_1^2 + x_2^2) quad "for" x != 0,
    quad f(0, 0) = 0. $ <eq:mv-continuous-nondiff>
  Since $x_1^2 <= x_1^2 + x_2^2$, we have $abs(f(x)) <= abs(x_2)$, so
  $f(x) -> 0$ along every path to the origin, however curved, and $f$
  is continuous. The directional derivatives at the origin exist:
  $f(alpha d) \/ alpha = d_1^2 d_2 \/ (d_1^2 + d_2^2)$ for every
  $alpha != 0$. But this is not a linear function of $d$. For $d = e_1$
  and $d = e_2$ it gives $0$, so a gradient would have to be
  $nabla f(0) = 0$, while for $d = (1, 1)$ it gives $1 \/ 2 != 0$. So
  $f$ is not differentiable at the origin.

  The converse test fails, and @ex:mv-path shows why. At the origin,
  with $f(0, 0) = 0$, the function @eq:mv-path has all directional
  derivatives equal to zero: they have the form $c^T d$ with $c = 0$,
  so it looks as if the gradient were $0$. But the function is not even
  continuous at the origin, so it cannot be differentiable there.
  Directional derivatives only look at the function along straight
  lines, and along every straight line this function is perfectly
  regular; the trouble is only visible along curves.

  #warning-box[
    Directional derivatives that are linear in the direction do not
    imply differentiability. Differentiability is a property of the
    function in a whole ball around the point, not only along straight
    lines through it.
  ]

  == The Geometry of the Gradient <sec:mv-geometry>

  In one variable, $f'(x)$ is the slope of the tangent line, the graph
  of the first-order model. In $n$ variables the graph of $f$ lives in
  $RR^(n+1)$, and the graph of the first-order model
  @eq:mv-first-order-model is a hyperplane: the _tangent hyperplane_
  to the graph of $f$ at the point $(x, f(x))$. The gradient is the
  vector of coefficients that defines this hyperplane, as $b$ defines
  the graph of a linear function (@sec:lq-linear-n). The vector
  $(nabla f(x), -1) in RR^(n+1)$ is orthogonal to it.#extra

  More useful for algorithms is the picture in the input space $RR^n$,
  the space of the contour plots of @sec:lq-many-variables. Two facts
  matter.

  The first fact is that the gradient gives the direction of fastest
  change. Among all unit directions $d$, the directional derivative
  $nabla f(x)^T d = norm(nabla f(x)) norm(d) cos theta$ (by
  @eq:lq-cosine) is largest when $cos theta = 1$ and smallest when
  $cos theta = -1$. So if $nabla f(x) != 0$, the direction of fastest
  decrease is the _anti-gradient_
  $d = -nabla f(x) \/ norm(nabla f(x))$, and the directional
  derivative along it is $-norm(nabla f(x)) < 0$. This extends
  @prop:lq-steepest-linear from linear functions to every
  differentiable function, because locally every differentiable
  function behaves like its first-order model.

  The second fact is that the gradient is _orthogonal to the level
  sets_. Take any point $x$ with $nabla f(x) != 0$ and the level set
  $L(f, f(x))$ through it (@def:level-set). Near $x$ the level set is
  a smooth curve (a surface if $n > 2$), and the line (hyperplane)
  through $x$ orthogonal to $nabla f(x)$ is its tangent. This holds
  for every level and for every point of the level set. A reason is
  the following: if a curve $c(t)$ stays in the level set with
  $c(0) = x$, then $f(c(t))$ is constant, and differentiating with the
  chain rule gives $nabla f(x)^T c'(0) = 0$, so every tangent
  direction of the level set is orthogonal to the gradient.#extra
  @fig:mv-gradient-level shows this for a quadratic function. We have
  already seen it for linear functions, whose level sets are
  hyperplanes orthogonal to $b$ (@prop:lq-linear-levels).

  #figure(diagram({
    import cetz.draw: *
    fig-axes((-2.6, -1.5), (2.9, 2.5))
    circle((0, 0), radius: (2, 1), stroke: fig-colors.primary + 0.8pt)
    circle((0, 0), radius: (1, 0.5), stroke: fig-colors.primary + 0.8pt)
    line((0.5198, 1.1543), (2.3086, 0.2599),
      stroke: (paint: fig-colors.muted, dash: "dashed"))
    fig-vector((1.4142, 0.7071), (2.1213, 2.1213), label: $nabla f(x)$,
      color: fig-colors.secondary, label-anchor: "west")
    fig-vector((-0.7071, -0.3536), (-1.0607, -1.0607),
      color: fig-colors.secondary)
    fig-point((1.4142, 0.7071), label: $x$, label-anchor: "north-east")
  }), caption: [Level sets of $f(x) = x_1^2 + 4 x_2^2$ for the values
  $1$ and $4$ (blue ellipses), and the gradient
  $nabla f(x) = (2 x_1, 8 x_2)$ at two of their points (red, drawn at a
  quarter of its length). At $x = (sqrt(2), 1 \/ sqrt(2))$ the dashed
  tangent line of the level set is orthogonal to the gradient. The
  gradient points towards higher levels; the anti-gradient points
  inside, towards lower values.]) <fig:mv-gradient-level>

  The level sets also show where a function is differentiable.
  Differentiable functions are also called _smooth_: their graph has no
  corners or creases. Where $f$ is differentiable with a non-zero
  gradient, the level sets are smooth curves; where the level sets have
  corners, $f$ is not differentiable. For the 1-norm, the level sets
  are diamonds, with corners on the axes, exactly where the function
  has creases. For the function @eq:mv-continuous-nondiff, the level
  sets far from the origin are smooth curves, but they look less and
  less smooth as the level gets closer to $0$, and the level set of
  value $0$ is the union of the two axes, $x_1 = 0$ or $x_2 = 0$, a
  cross with a corner at the origin.

  Non-differentiable functions are harder to minimize, so we will work
  with differentiable functions as long as we can. But some of the most
  popular tools of machine learning, such as the 1-norm used as a
  regularizer and the ReLU activation function $max(0, t)$ of neural
  networks, are not differentiable everywhere, so sooner or later we
  will have to deal with functions that have corners.

  == Second Derivatives <sec:mv-second>

  The gradient of $f: RR^n -> RR$ is a function with $n$ inputs, like
  $f$, but with $n$ outputs instead of one. What is its derivative? To
  answer, we first look at functions with several outputs.

  === Vector-valued functions and the Jacobian

  A _vector-valued function_ $F: RR^n -> RR^m$ is simply a vector of
  $m$ functions, $F(x) = (F_1 (x), dots, F_m (x))$, one per output. An
  objective function must have one output (@sec:mo-multi-objective),
  but vector-valued functions appear naturally when a problem has many
  constraints, $g_i (x) <= 0$ for $i = 1, dots, m$. Their partial
  derivatives are the partial derivatives of the components, and they
  form the $m times n$ _Jacobian_ matrix, already met in
  @sec:cs-conditioning:
  $ J_F (x) = mat((partial F_1) / (partial x_1) (x), dots.c,
    (partial F_1) / (partial x_n) (x);
    dots.v, dots.down, dots.v;
    (partial F_m) / (partial x_1) (x), dots.c,
    (partial F_m) / (partial x_n) (x)). $ <eq:mv-jacobian>
  It has one row per function and one column per variable: row $i$ is
  $nabla F_i (x)^T$.

  === The Hessian

  The gradient $nabla f: RR^n -> RR^n$ is a vector-valued function, so
  it has a Jacobian. This Jacobian contains the derivatives of the
  first derivatives: the second derivatives of $f$.

  #definition(title: "Hessian")[
    Let $f: RR^n -> RR$ have partial derivatives that have partial
    derivatives in turn. The _Hessian_ of $f$ at $x$ is the
    $n times n$ matrix of second-order partial derivatives
    $ nabla^2 f(x) = mat(
      (partial^2 f) / (partial x_1^2) (x), dots.c,
      (partial^2 f) / (partial x_1 partial x_n) (x);
      dots.v, dots.down, dots.v;
      (partial^2 f) / (partial x_n partial x_1) (x), dots.c,
      (partial^2 f) / (partial x_n^2) (x)), $ <eq:mv-hessian>
    where $(partial^2 f) \/ (partial x_i partial x_j)$ means that we
    differentiate $f$ first with respect to $x_j$ and then the result
    with respect to $x_i$. It is the Jacobian of the gradient.
  ] <def:mv-hessian>

  On the diagonal we find the second derivatives with respect to one
  variable, $(partial^2 f) \/ (partial x_i^2)$; off the diagonal the
  _mixed_ derivatives, with respect to one variable and then another.
  Each derivative multiplies the number of outputs by $n$: $f$ has one
  output, the gradient $n$, the Hessian $n^2$.

  The two simple classes are again easy. A linear function has Hessian
  $0$ everywhere, and the functions with zero Hessian everywhere are
  the linear ones (plus a constant). The quadratic function
  $1/2 x^T Q x + q^T x$ has Hessian $Q$ everywhere
  (@prop:cg-quadratic): quadratic functions are the functions whose
  Hessian is the same at every point.

  For the function of @ex:mv-gradient, differentiating the two
  components of the gradient once more gives
  $ nabla^2 f(x) = mat(12 x_1^2, 1; 1, 2). $ <nonum-eq>
  The two mixed derivatives are equal. This is no accident. If the
  second partial derivatives exist and are continuous in a ball around
  $x$, then the order of differentiation does not matter:
  $(partial^2 f) \/ (partial x_i partial x_j) =
  (partial^2 f) \/ (partial x_j partial x_i)$, so the Hessian is
  _symmetric_. This result is known as Schwarz's theorem.#extra
  Functions with a non-symmetric Hessian can be built, but only with
  great effort, and no reasonable function has one. Symmetry has two
  pleasant consequences. The Hessian has only about $n^2 \/ 2$
  distinct entries, and by the spectral theorem (@thm:spectral) its
  eigenvalues are real and it has an orthonormal basis of
  eigenvectors. So everything we learned about symmetric matrices and
  quadratic forms in @sec:lq-quadratic-shape applies to it.

  The functions we will usually work with are those whose second
  partial derivatives are continuous everywhere; we write $f in C^2$.
  As in one variable, continuity of the higher derivatives implies that
  of the lower ones: a function in $C^2$ is in $C^1$, hence
  differentiable, hence continuous. For $f in C^2$ the Hessian is
  symmetric at every point.

  === The second-order model

  In one variable, the second-order model
  @eq:ov-second-order-model adds to the first-order model a quadratic
  term with the second derivative. In $n$ variables we do the same,
  with the Hessian in place of the second derivative:
  $ m^2_x (z) = f(x) + nabla f(x)^T (z - x)
    + 1/2 (z - x)^T nabla^2 f(x) (z - x). $ <eq:mv-second-order-model>
  This is a quadratic function of $z$, of the form studied in
  @sec:lq-nonhomogeneous, with matrix $nabla^2 f(x)$. Its gradient at
  $z = x$ is $nabla f(x)$, the same as the gradient of $f$ and of the
  first-order model. We say that $f$ is _twice differentiable_ at $x$
  if this model approximates $f$ well in the following sense: the
  error $R_2 (h) = f(x + h) - m^2_x (x + h)$ satisfies
  $ lim_(h -> 0) R_2 (h) / norm(h)^2 = 0. $ <eq:mv-twice-differentiable>
  Compare this with @eq:mv-differentiable: there the error was divided
  by $norm(h)$, here by $norm(h)^2$, which goes to zero much faster. So
  the error of the second-order model goes to zero faster than
  quadratically. Roughly speaking, the error of the first-order model
  behaves like $norm(h)^2$ and that of the second-order model like
  $norm(h)^3$. Every function in $C^2$ is twice differentiable at every
  point; we omit the proof, which follows from Taylor's formula
  (@lem:ov-taylor) applied to the tomographies of $f$.

  For the function of @ex:mv-first-order-model, adding the term
  $1/2 h^T nabla^2 f(1, 1) h = 6 t^2$ to the first-order model leaves
  the error $4 t^3 + t^4$: $0.0041$ for $t = 0.1$ and about
  $4 dot.op 10^(-6)$ for $t = 0.01$, a thousand times smaller.#extra

  #important-box[
    The second-order model of any function in $C^2$ is a quadratic
    function whose matrix is the Hessian. This is the main reason for
    the long study of quadratic functions in @sec:lq-quadratic-forms
    and @sec:lq-nonhomogeneous: the properties of the Hessian
    (definiteness, eigenvalues, condition number) decide, near a
    point, much of the behavior of a general function and of the
    algorithms that minimize it.
  ]

  The Hessian is not harder to compute than the gradient: it only
  takes more derivatives. The problem is its size. A function of
  $100 thin 000$ variables has a gradient with $10^5$ entries, which is
  fine, but a Hessian with $10^10$ entries. For the training of a large
  neural network with $n$ in the trillions, there is often barely
  enough memory for the gradient, and storing the Hessian is out of the
  question. The Hessian grows quadratically with the number of
  variables, and this is the trade-off between cost per iteration and
  speed of convergence that we announced in @sec:mv-intro.

  === Automatic differentiation

  Derivatives are easy to compute not only when $f$ is given by a
  formula, but also when $f$ is computed by a program, with loops and
  conditional statements, provided the program is not pathological
  (for instance, with very complicated recursion). A whole field of
  mathematics and computer science, _automatic differentiation_, studies
  how to do this. An automatic differentiation tool reads the code that
  computes $f(x)$ and produces code that computes, at any given point,
  also the gradient and, if requested, the Hessian, knowing nothing
  about $f$ except its code. Dozens of such tools exist for practically
  every programming language, open-source and commercial, more or less
  efficient. Computing derivatives in a simple way is easy; computing
  them efficiently for a very large number of variables, especially
  second derivatives, is difficult and still a topic of research. For
  us the message is that derivatives, even second derivatives, are
  available: we can assume that the gradient and the Hessian can be
  computed whenever the function can.

  == Optimality Conditions <sec:mv-optimality>

  As in one variable, derivatives tell us where minima can be. The
  ideas are the same as in @sec:ov-stationary, but the derivatives are
  now vectors and matrices, so the statements need some care.

  === First-order condition

  A point $x$ with $nabla f(x) = 0$, that is, with all $n$ partial
  derivatives equal to zero, is called a _stationary point_ of $f$.

  #theorem(title: "First-order necessary condition")[
    Let $f: RR^n -> RR$ be differentiable at $overline(x)$. If
    $overline(x)$ is a local minimum of $f$, then
    $nabla f(overline(x)) = 0$.
  ] <thm:mv-first-order>

  #proof[
    We argue by contradiction. Suppose that $overline(x)$ is a local
    minimum but $g = nabla f(overline(x)) != 0$. Being a local minimum
    means (@def:local-minimum) that there is a ball around
    $overline(x)$ in which no point has a lower value. So, to reach a
    contradiction, we must show the opposite: in every ball around
    $overline(x)$, however small its radius $epsilon$, there is a point
    with a lower value. The idea is to look for all these points along
    a single direction, one along which $f$ decreases. A direction is a
    descent direction when its directional derivative is negative, and
    the most negative one is the anti-gradient (@sec:mv-geometry): its
    directional derivative is $-norm(g)^2 < 0$ for the direction $-g$,
    and it is negative because $g != 0$.

    Consider the points $overline(x) - alpha g$ with $alpha > 0$. By the
    definition of differentiability with $h = -alpha g$,
    $ f(overline(x) - alpha g) = f(overline(x)) - alpha norm(g)^2
      + R(-alpha g), $ <nonum-eq>
    where the error $R$ of the first-order model satisfies
    $abs(R(h)) \/ norm(h) -> 0$. Here $norm(h) = alpha norm(g)$, so
    $abs(R(-alpha g)) \/ alpha -> 0$ as $alpha -> 0$. In words, the
    error goes to zero faster than linearly in $alpha$, while the
    negative term $-alpha norm(g)^2$ goes to zero only linearly. So
    there is $overline(alpha) > 0$ such that
    $abs(R(-alpha g)) <= alpha norm(g)^2 \/ 2$ for all
    $0 < alpha <= overline(alpha)$, and for these steps
    $ f(overline(x) - alpha g) <= f(overline(x)) - alpha / 2 norm(g)^2
      < f(overline(x)). $ <nonum-eq>
    Now take any radius $epsilon > 0$ and choose
    $alpha = min(overline(alpha), epsilon \/ norm(g))$. The point
    $overline(x) - alpha g$ is in the ball of radius $epsilon$ and has a
    lower value than $overline(x)$. This contradicts the assumption that
    $overline(x)$ is a local minimum.
  ]

  The proof says more than the theorem. If we are at a point where the
  gradient is not zero, it tells us how to find a better point: move
  along the anti-gradient with a small enough step. This is the
  gradient method of @sec:gm-method, now for any differentiable
  function. The hard part, which we will study later, is to choose the
  step: "small enough" is not a recipe.

  #important-box[
    The proof of @thm:mv-first-order is also an algorithm. At a point
    with $nabla f(x) != 0$, a step along $-nabla f(x)$ that is short
    enough always decreases $f$, because the decrease of the
    first-order model is linear in the step while its error is of
    higher order.
  ]

  As in one variable, the converse of @thm:mv-first-order is false:
  the gradient is zero also at local maxima and at saddle points. To
  check whether a point with zero gradient is a minimum, we always have
  $n$ numbers to test instead of one, and we need more information.

  === Second-order conditions

  At a stationary point the first-order model is flat: it says that the
  function does not change to first order, but not whether it goes up
  or down. In one variable the second derivative decides
  (@thm:ov-second-order). In $n$ variables we look at the curvature,
  which is given by the Hessian, through the second-order model
  @eq:mv-second-order-model.

  The quadratic case tells us what to expect. If $f$ is the quadratic
  function $1/2 x^T Q x + q^T x$, a stationary point is a minimum, and
  then even a global minimum, if and only if its Hessian $Q$ is
  positive semidefinite (@thm:lq-quadratic-optimality). For a general
  function this is almost true, but only one direction holds exactly.

  #theorem(title: "Second-order necessary condition")[
    Let $f$ be twice differentiable at $overline(x)$. If $overline(x)$
    is a local minimum of $f$, then $nabla f(overline(x)) = 0$ and
    $nabla^2 f(overline(x))$ is positive semidefinite.
  ] <thm:mv-second-order-necessary>

  #proof[
    The gradient is zero by @thm:mv-first-order. Suppose, by
    contradiction, that $H = nabla^2 f(overline(x))$ is not positive
    semidefinite. Then it has an eigenvalue $lambda < 0$; let $u$ be a
    corresponding eigenvector with $norm(u) = 1$. Then
    $u^T H u = lambda < 0$, so $u$ is a _direction of negative
    curvature_: along it, the second-order model is a parabola that
    opens downward, with its maximum at $overline(x)$. Formally, since
    $nabla f(overline(x)) = 0$, for $h = t u$ the second-order model
    gives
    $ f(overline(x) + t u) = f(overline(x)) + lambda / 2 t^2
      + R_2 (t u). $ <nonum-eq>
    By @eq:mv-twice-differentiable, $R_2 (t u) \/ t^2 -> 0$, so for
    all small enough $t != 0$ we have
    $abs(R_2 (t u)) <= abs(lambda) t^2 \/ 4$ and then
    $f(overline(x) + t u) <= f(overline(x)) + lambda t^2 \/ 4
    < f(overline(x))$. So arbitrarily close to $overline(x)$ there are
    points with a lower value, and $overline(x)$ is not a local minimum.
  ]

  In words: along a direction of negative curvature the tomography of
  $f$ has a local maximum at $overline(x)$, so moving a little along it
  decreases $f$. The converse of @thm:mv-second-order-necessary is
  false, for the same reason as in one variable: along directions of
  zero curvature the second-order model is flat, and it cannot tell
  what $f$ does there. If we exclude such directions, the condition
  becomes sufficient.

  #theorem(title: "Second-order sufficient condition")[
    Let $f$ be twice differentiable at $overline(x)$. If
    $nabla f(overline(x)) = 0$ and $nabla^2 f(overline(x))$ is positive
    definite, then $overline(x)$ is a local minimum of $f$; more
    precisely, $f(x) > f(overline(x))$ for every $x != overline(x)$ in
    a ball around $overline(x)$.
  ] <thm:mv-second-order-sufficient>

  #proof(extra: true)[
    The idea is that the quadratic term of the model is positive in
    every direction, and near $overline(x)$ it dominates the error. Let
    $mu > 0$ be the smallest eigenvalue of $H = nabla^2 f(overline(x))$.
    By @prop:lq-rayleigh, $h^T H h >= mu norm(h)^2$ for every $h$.
    Since the gradient is zero,
    $ f(overline(x) + h) = f(overline(x)) + 1/2 h^T H h + R_2 (h)
      >= f(overline(x)) + mu / 2 norm(h)^2 - abs(R_2 (h)). $ <nonum-eq>
    By @eq:mv-twice-differentiable there is a radius $rho > 0$ such
    that $abs(R_2 (h)) <= mu norm(h)^2 \/ 4$ whenever
    $norm(h) <= rho$. For $0 < norm(h) <= rho$ we get
    $f(overline(x) + h) >= f(overline(x)) + mu norm(h)^2 \/ 4
    > f(overline(x))$.
  ]

  So the picture is the same as in one variable, with positive
  definiteness in place of $f'' > 0$. A stationary point with a
  positive definite Hessian is a local minimum. A point with a Hessian
  that has a negative eigenvalue is not a local minimum, but a local
  maximum or a saddle point. When the Hessian is positive semidefinite
  but singular, the second-order conditions do not decide.

  In practice our algorithms will look for stationary points and will
  not check the second-order conditions: checking them requires the
  Hessian and its eigenvalues, which is exactly what we cannot afford
  for large $n$. We find a point where the gradient is (nearly) zero and
  hope that it is a minimum, as we did in one variable.

  #example(title: "Classifying stationary points", extra: true)[
    Consider again $f(x_1, x_2) = x_1^4 + x_1 x_2 + x_2^2$, with
    $ nabla f(x) = vec(4 x_1^3 + x_2, x_1 + 2 x_2), quad
      nabla^2 f(x) = mat(12 x_1^2, 1; 1, 2). $ <nonum-eq>
    The second component of the gradient is zero when $x_1 = -2 x_2$.
    Substituting into the first gives $-32 x_2^3 + x_2 = 0$, so
    $x_2 = 0$ or $x_2^2 = 1 \/ 32$. There are three stationary points:
    the origin and $plus.minus (-sqrt(2) \/ 4, sqrt(2) \/ 8) approx
    plus.minus (-0.354, 0.177)$.

    At the origin the Hessian is $mat(0, 1; 1, 2)$, with eigenvalues
    $1 plus.minus sqrt(2)$, one positive and one negative. It is
    indefinite, so by @thm:mv-second-order-necessary the origin is not a
    local minimum. Along the axis $x_2 = 0$ the function is $x_1^4$,
    which has a minimum at the origin, while along the eigenvector
    $(1, 1 - sqrt(2))$ of the negative eigenvalue it decreases, so the
    origin is a saddle point.

    At the other two points $x_1^2 = 1 \/ 8$, so the Hessian is
    $mat(1.5, 1; 1, 2)$, with eigenvalues about $0.72$ and $2.78$. It
    is positive definite, so by @thm:mv-second-order-sufficient both
    points are local minima. In both, $f = -1 \/ 64$. Since $f$ grows
    like $x_1^4 + x_2^2$ far from the origin, these are the two global
    minima. This function has two global minima and a saddle point
    between them, so it cannot be convex.
  ] <ex:mv-stationary>

  == Convex Functions <sec:mv-convexity>

  The conditions of @sec:mv-optimality give local minima. Do they give
  global minima? Not in general, but they do when $f$ is convex, as in
  one variable (@sec:ov-convexity): for a convex function every local
  minimum is a global minimum (@prop:mo-convex-local-global).

  In one variable we called convex a function with $f'' >= 0$. The
  tempting extension is "$f$ is convex if its Hessian is positive
  semidefinite everywhere". This is not a good definition, because a
  convex function need not be differentiable, not even once, and then
  it has no Hessian. The general definition is @def:convex, which uses
  no derivatives at all: take any two points of the graph and the
  segment (the chord) that joins them; the function is convex if every
  such chord lies above the graph. For instance, $abs(x)$ is convex
  although it is not differentiable at $0$.

  #important-box[
    Convexity is defined by the chords of the graph (@def:convex), not
    by the Hessian. The Hessian condition is a test that works only for
    functions in $C^2$; many important convex functions, such as
    $abs(x)$ and the 1-norm, have no Hessian at some points.
  ]

  To minimize a function globally we would like it to be convex; to
  maximize it globally we would like it to be _concave_, which means
  that $-f$ is convex. A function that we can both minimize and
  maximize efficiently should be both convex and concave, and the only
  such functions are the linear functions $b^T x$ plus a constant: in
  @def:convex the inequality must then hold in both directions, so the
  graph coincides with all its chords.

  When $f$ has derivatives, convexity can be tested with them.

  #theorem(title: "Convexity and derivatives")[
    Let $f: RR^n -> RR$.
    + If $f in C^1$, then $f$ is convex if and only if, at every point
      $x$, the first-order model lies below the function everywhere:
      $ f(z) >= f(x) + nabla f(x)^T (z - x) quad
        "for all" x, z in RR^n. $ <eq:mv-convex-first-order>
    + If $f in C^2$, then $f$ is convex if and only if
      $nabla^2 f(x)$ is positive semidefinite for every $x$.
  ] <thm:mv-convex-derivatives>

  We prove only the part we need most.#extra If $f in C^1$ is convex,
  then for $theta in (0, 1]$ the definition gives
  $f(x + theta (z - x)) <= f(x) + theta (f(z) - f(x))$. We subtract
  $f(x)$, divide by $theta > 0$, and let $theta -> 0$; the left side
  tends to the directional derivative along $z - x$, which equals
  $nabla f(x)^T (z - x)$ by @prop:mv-directional. This gives
  @eq:mv-convex-first-order. The second part is plausible from one
  variable: the definition of convexity only involves points on a
  segment, so $f$ is convex if and only if all its tomographies
  $phi_(x, d)$ are convex, and by the chain rule
  $phi''_(x, d) (alpha) = d^T nabla^2 f(x + alpha d) d$, which is
  non-negative for all $x$ and $d$ exactly when the Hessian is positive
  semidefinite everywhere.#extra There is also a characterization with
  the gradient alone, which generalizes "$f'$ is non-decreasing": the
  gradient of a convex function in $C^1$ is _monotone_, that is,
  $(nabla f(x) - nabla f(z))^T (x - z) >= 0$ for all $x$ and $z$.#extra

  The first characterization is the more interesting one. It says that
  every tangent hyperplane of a convex function lies below its graph
  (@fig:mv-convex). Look at what it says at a stationary point.

  #corollary(title: "Stationary points of convex functions")[
    Let $f in C^1$ be convex. If $nabla f(overline(x)) = 0$, then
    $overline(x)$ is a global minimum of $f$.
  ] <cor:mv-convex-stationary>

  #proof[
    With $x = overline(x)$ and $nabla f(overline(x)) = 0$,
    @eq:mv-convex-first-order gives $f(z) >= f(overline(x))$ for every
    $z in RR^n$. In the picture: the first-order model at
    $overline(x)$ is flat, and the whole graph lies above it.
  ]

  #figure(diagram(plot.plot(..fig-plot-style, x-label: $x$,
    y-label: $y$, x-min: -2, x-max: 2.5, y-min: -1, y-max: 3.2,
    x-tick-step: 1, y-tick-step: 1, legend: none, {
      plot.add(domain: (-2, 2.5), samples: 100, x => x * x / 2,
        style: (stroke: fig-colors.primary + 1pt))
      plot.add(((-1.5, 1.125), (2, 2)),
        style: (stroke: fig-colors.tertiary + 1pt))
      plot.add(domain: (0.2, 2.5), samples: 2, x => 1.5 * x - 1.125,
        style: (stroke: (paint: fig-colors.secondary, dash: "dashed")))
      plot.add(((-2, 0), (2.5, 0)),
        style: (stroke: (paint: fig-colors.secondary, dash: "dashed")))
      plot.add(((1.5, 1.125), (0, 0)), mark: "o", mark-size: 0.15,
        style: (stroke: none), mark-style: (fill: fig-colors.secondary,
          stroke: fig-colors.secondary))
    })), caption: [The convex function $f(x) = x^2 \/ 2$ (blue). A chord
  (green) lies above the graph, which is the definition of convexity.
  The first-order models (dashed red) lie below the graph, which is
  @eq:mv-convex-first-order: here at $x = 1.5$ and at the stationary
  point $x = 0$. At the stationary point the model is flat, so the whole
  graph lies above the value $f(0)$, and $0$ is the global
  minimum.]) <fig:mv-convex>

  Convex functions are interesting because they are not rare: there is
  a whole calculus of convex functions. Some basic functions are
  convex. Linear functions are both convex and concave. Quadratic
  functions $1/2 x^T Q x + q^T x$ are convex when $Q$ is positive
  semidefinite, since their Hessian is $Q$. Some exponentials and
  logarithms are convex (for instance $e^x$, and $-ln x$ for $x > 0$).
  Some less obvious functions are convex too: for a symmetric matrix,
  the sum of its $m$ largest eigenvalues is a convex function of the
  entries of the matrix. For functions with a simple formula one can
  often check convexity through the second derivatives.

  Then some operations preserve convexity: applied to convex functions,
  they produce a function that is guaranteed to be convex.
  Multiplying a convex function by a positive number gives a convex
  function: the graph becomes steeper or flatter, but it keeps its
  upward curvature (a negative number would turn it upside down). The
  sum of two convex functions is convex. The pointwise maximum of
  convex functions, $f(x) = max_i f_i (x)$, is convex, even for
  infinitely many functions $f_i$. To see why, take the definition for
  each $f_i$:
  $f_i (theta x + (1 - theta) y) <= theta f_i (x) + (1 - theta) f_i (y)
  <= theta f(x) + (1 - theta) f(y)$; taking the maximum over $i$ on the
  left gives the definition for $f$.#extra For instance,
  $abs(x) = max(x, -x)$ is convex as the maximum of two linear
  functions, and the 1-norm is convex as a sum of such functions.#extra
  There are several other operations of this kind, such as the
  perspective, partial minimization and the value function of a convex
  problem, which we will not study. The result is that a large family of
  functions are known to be convex, and for all of them local
  minimization is global minimization.

  #important-box[
    For a general function in $C^1$, we look for stationary points.
    Where the gradient is not zero, it tells us in which direction to
    find a better point, and done properly this search can be fast. If
    the function is convex, the stationary point we find is a global
    minimum; if not, we accept a local minimum, or more precisely a
    stationary point that we hope is a minimum.
  ]
]
