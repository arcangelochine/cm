#import "../lib.typ": *

#let chapter-abstract = [
  This chapter studies the minimization of a general function of one
  real variable, a building block of the methods for many variables. A
  general function cannot be minimized at all, so we assume Lipschitz
  continuity. Then grid search finds an $epsilon$-optimal solution, but
  its cost grows like $L D \/ epsilon$, and no algorithm can do much
  better. The way out is to look for local minima, which are
  stationary points. Bisection finds one at a cost that grows only like
  $log(1 \/ epsilon)$. Building a quadratic model of the function gives
  faster methods: safeguarded interpolation, superlinear near the
  minimum, and Newton's method, quadratic near the minimum but unsafe
  far from it. Convex functions, with $f'' >= 0$, have no local minima
  other than global ones, and convex models below a non-convex
  function give lower bounds, the key idea of global optimization.
]

#chapter(
  title: "Minimizing Functions of One Variable",
  abstract: chapter-abstract,
  toc: true,
)[
  == From Quadratic to General Functions <sec:ov-general>

  So far we have minimized only very simple functions. For a quadratic
  function, minimization is the same as solving a linear system
  (@thm:lq-quadratic-optimality), and the gradient method of
  @sec:gm-method does it iteratively, with a speed that depends on the
  matrix. We now move to general functions, and we follow the same
  route as before: first functions of one variable, then functions of
  many variables.

  There are two reasons to start with one variable. First, many
  concepts are easier to understand, to write down and to implement in
  one dimension, and many facts can be seen in a picture. Second,
  minimizing a function along one direction is a step of most methods
  for many variables. We have already met this in the gradient method:
  once the direction $-g_k$ is fixed, the tomography
  $alpha |-> f(x_k - alpha g_k)$ is a function of one variable, and we
  chose the step by minimizing it (@eq:gm-step). For a quadratic $f$
  this function is a parabola, and its minimum has a formula. For a
  general $f$ it is a general function of one variable, so everything
  in this chapter will come back later.

  In this chapter the problem is
  $ min_(x in X) f(x), quad X = RR quad "or" quad X = [x_(-), x_(+)], $
  <eq:ov-problem>
  with a bounded interval $[x_(-), x_(+)]$. The constraints are
  therefore very simple, while the objective $f: RR -> RR$ may now be
  any function. Algorithms will play the following game: they compute
  $f$ at some point, decide whether this point is good enough, and if
  not they compute $f$ somewhere else. This requires one standing
  assumption, which we make once and for all: _the value $f(x)$ can be
  computed_, in a reasonable time. "Reasonable" may mean milliseconds,
  but it may also mean hours. The value of $f$ may require a
  multivariate integral, computed by numerical integration or by Monte
  Carlo sampling. In _simulation-based optimization_ we choose the
  design of a system, and computing $f$ means simulating the whole
  system. In all cases we need $f(x)$ many times, so computing it must
  be possible.

  == Lipschitz Continuity <sec:ov-lipschitz>

  In @sec:mo-approximate we saw that a general function cannot be
  minimized: an adversarial function can hide its minimum in a narrow
  spike between any two points that an algorithm queries. When we get
  close to the minimum, such a function can still pretend to be far
  from the minimum value, because it can change as fast as it likes.
  If we want to minimize a function, the function must obey a _speed
  limit_: the distance travelled by the output $f(x)$ must be bounded
  by a constant times the distance travelled by the input $x$.

  #definition(title: "Lipschitz continuity")[
    A function $f: RR -> RR$ is _Lipschitz continuous_ on a set
    $X subset.eq RR$ if there is a constant $L >= 0$ such that
    $ abs(f(x) - f(z)) <= L abs(x - z) quad "for all" x, z in X. $
    <eq:ov-lipschitz>
    Such an $L$ is a _Lipschitz constant_ of $f$ on $X$. We say that
    $f$ is _$L$-Lipschitz_ on $X$.
  ] <def:lipschitz>

  In other words, when we move from $x$ to $z$, the value of the
  function moves from $f(x)$ to $f(z)$, and the second trip is at most
  $L$ times as long as the first. Graphically, every chord of the graph
  over $X$ has a slope between $-L$ and $L$. The letter $L$ comes from
  Rudolf Lipschitz, after whom the property is named.

  The constant depends on the set. A larger set contains more pairs of
  points, so it asks for more, and its Lipschitz constant may be
  larger. To keep the text light, we follow a simple convention: when
  we say that a function is Lipschitz continuous without naming a set,
  we mean on its whole domain, here all of $RR$. We will use the same
  convention for continuous and differentiable functions. Being
  Lipschitz continuous on all of $RR$ is a strong request, and many
  common functions do not satisfy it.

  A weaker request looks at one point only. The function $f$ is
  _locally Lipschitz continuous_ at $x$ if there is an interval
  $[x - r, x + r]$, with $r > 0$, on which $f$ is Lipschitz continuous.
  The interval may be as short as we like, and its constant may depend
  on $x$. This distinction is important in mathematics, but we will not
  insist on it.

  #example(title: "Lipschitz and non-Lipschitz functions", extra: true)[
    The function $f(x) = abs(x)$ is $1$-Lipschitz on $RR$, because
    $abs(abs(x) - abs(z)) <= abs(x - z)$. The function $f(x) = x^2$ is
    locally Lipschitz continuous at every point, because
    $abs(x^2 - z^2) = abs(x + z) abs(x - z) <= 2 r abs(x - z)$ for
    $x, z in [-r, r]$. It is not Lipschitz continuous on $RR$: the ratio
    $abs(x^2 - z^2) \/ abs(x - z) = abs(x + z)$ is unbounded. So local
    and global Lipschitz continuity are not the same. Finally,
    $f(x) = sqrt(x)$ is continuous on $[0, 1]$ but not Lipschitz
    continuous there, even though the interval is bounded: the ratio
    $(sqrt(x) - sqrt(0)) \/ (x - 0) = 1 \/ sqrt(x)$ grows without bound
    as $x -> 0$, because the graph becomes vertical at $0$.
  ] <ex:ov-lipschitz>

  === Continuity

  Lipschitz continuity is "continuity plus something". Recall what
  continuity means. A function is _continuous_ at $x$ if it does not
  play tricks near $x$: whenever a sequence $x_k$ converges to $x$, the
  values $f(x_k)$ converge to $f(x)$. Formally, for every
  $epsilon > 0$ there is a $delta > 0$ such that $abs(z - x) < delta$
  implies $abs(f(z) - f(x)) < epsilon$. A function that equals $1$
  everywhere except at one point, where it equals $0$, is not
  continuous there: the values near the point all say $1$, and they
  tell us nothing about the value at the point.

  #proposition(title: "Lipschitz implies continuous")[
    If $f$ is Lipschitz continuous on $X$, then $f$ is continuous at
    every point of $X$.
  ] <prop:ov-lipschitz-continuous>

  #proof(extra: true)[
    Let $L > 0$ be a Lipschitz constant (if $L = 0$, $f$ is constant).
    Given $epsilon > 0$, choose $delta = epsilon \/ L$. If
    $abs(z - x) < delta$, then @eq:ov-lipschitz gives
    $abs(f(z) - f(x)) <= L abs(z - x) < L delta = epsilon$.
  ]

  The converse is false, as $sqrt(x)$ shows in @ex:ov-lipschitz.
  Almost all functions we meet are continuous, unless they were built
  on purpose not to be, and combining continuous functions in almost
  any reasonable way (sums, products, compositions) gives continuous
  functions. So we will take continuity for granted. What we really
  need to minimize a function is the stronger property, Lipschitz
  continuity.

  == Global Minimization on an Interval <sec:ov-global>

  Lipschitz continuity is enough to minimize a function, with two
  caveats. First, we accept approximate solutions: we look for an
  $epsilon$-optimal solution (@def:epsilon-optimal). This is no real
  loss, since our computers have only about 16 digits anyway. Second,
  we must work on a bounded interval. The set $RR$ is too large: with
  finitely many samples, there are always huge parts of $RR$ that we
  have not seen. If we look at $10^12$, the minimum may be at
  $10^36$. On a bounded interval, instead, we can sample more and more
  densely: if we halve the interval, then halve the halves, and so on,
  the gaps that we have not seen become as small as we like.

  So let $f$ be $L$-Lipschitz on $[x_(-), x_(+)]$, with length
  $D = x_(+) - x_(-)$, and let $epsilon > 0$ be the required accuracy.
  We assume that we know $L$, which in practice is often difficult.
  The simplest algorithm samples the interval uniformly. We split
  $[x_(-), x_(+)]$ into $k$ subintervals of equal length $h = D \/ k$,
  compute $f$ at all the endpoints
  $ x_i = x_(-) + i h, quad i = 0, 1, dots, k, $ <nonum-eq>
  and return the point with the smallest value. The only question is
  how small $h$ must be.

  #theorem(title: "Grid search for Lipschitz functions")[
    Let $f$ be $L$-Lipschitz on $[x_(-), x_(+)]$, with $L > 0$ and
    $D = x_(+) - x_(-)$, and let $epsilon > 0$. If the grid spacing
    satisfies $h <= 2 epsilon \/ L$, the best grid point is an
    $epsilon$-optimal solution:
    $ min_(i = 0, dots, k) f(x_i) <= f^* + epsilon. $ <nonum-eq>
    The number of subintervals needed is
    $ k = ceil((L D) / (2 epsilon)), $ <eq:ov-grid-cost>
    so the cost is $k + 1$ evaluations of $f$.
  ] <thm:ov-grid>

  #proof[
    The idea is that between two grid points the function cannot go
    much lower than its values at the two points, because its speed is
    limited. A continuous function on a closed bounded interval attains
    its minimum (Weierstrass theorem), so there is a minimizer $x^*$
    with $f(x^*) = f^*$.#extra The point $x^*$ lies in some subinterval
    $[x_i, x_(i+1)]$. For every $x$ in this subinterval, Lipschitz
    continuity gives two lower bounds:
    $ f(x) >= f(x_i) - L (x - x_i), quad
      f(x) >= f(x_(i+1)) - L (x_(i+1) - x). $ <nonum-eq>
    The first says that the graph lies above the line through
    $(x_i, f(x_i))$ with slope $-L$, the second that it lies above the
    line through $(x_(i+1), f(x_(i+1)))$ with slope $L$
    (@fig:ov-grid). Now $x^*$ is at distance at most $h \/ 2$ from the
    nearer of the two endpoints; call it $x_j$. The bound written for
    $x_j$, at $x = x^*$, gives
    $ f^* = f(x^*) >= f(x_j) - L abs(x^* - x_j) >= f(x_j) - L h / 2. $
    <nonum-eq>
    So $f(x_j) <= f^* + L h \/ 2 <= f^* + epsilon$ when
    $h <= 2 epsilon \/ L$, and the best grid value is at most
    $f(x_j)$. The worst case is $f(x_i) = f(x_(i+1))$ with $x^*$ exactly
    in the middle of the subinterval: then the function can go down by
    $L h \/ 2$ before both lines stop it. Finally, $h = D \/ k <=
    2 epsilon \/ L$ holds exactly when $k >= L D \/ (2 epsilon)$.
  ]

  #figure(diagram(plot.plot(..fig-plot-style, x-label: $x$,
    y-label: $f(x)$, x-min: -0.2, x-max: 2.2, y-min: 0.6, y-max: 2.3,
    x-tick-step: none, y-tick-step: none,
    legend: "inner-south-east", {
      plot.add(domain: (0, 2), samples: 60,
        x => 2 - 0.6 * calc.sin(calc.pi * x / 2),
        style: (stroke: fig-colors.primary + 1pt), label: $f$)
      plot.add(((0, 2), (1, 1), (2, 2)),
        style: (stroke: (paint: fig-colors.secondary, dash: "dashed")),
        label: [slopes $minus.plus L$])
      plot.add(((0, 2), (2, 2)), mark: "o", mark-size: 0.12,
        style: (stroke: none), mark-style: (fill: fig-colors.primary,
          stroke: fig-colors.primary), label: [$x_i$, $x_(i+1)$])
      plot.add(((1, 1),), mark: "o", mark-size: 0.12,
        style: (stroke: none), mark-style: (fill: fig-colors.secondary,
          stroke: fig-colors.secondary), label: $f(x_i) - L h \/ 2$)
    })), caption: [Between two grid points $x_i$ and $x_(i+1)$ with
    equal values, an $L$-Lipschitz function must stay above the two
    dashed lines of slopes $-L$ and $L$. The lowest it can go is the
    point where the lines meet, in the middle, at height
    $f(x_i) - L h \/ 2$. Choosing $h = 2 epsilon \/ L$ makes this gap
    equal to $epsilon$.]) <fig:ov-grid>

  @eq:ov-grid-cost is reasonable in every respect. The cost grows with
  $D$, because there is more space to search; with $L$, because a
  steeper function can evade us more easily; and with $1 \/ epsilon$,
  because we ask for more accuracy. But the dependence on $epsilon$ is
  bad. It is the behavior of a sublinearly convergent method
  (@sec:gm-rates): if $100$ evaluations give accuracy $10^(-3)$, then
  $1000$ are needed for $10^(-4)$ and $10 thin 000$ for $10^(-5)$. Every
  additional correct digit multiplies the cost by ten. On top of this,
  the cost grows with the size of the interval and with the Lipschitz
  constant.

  Grid search is a brute-force method: it does not know where the
  minimum is, so it looks everywhere. One would hope that a cleverer
  algorithm does much better. For general Lipschitz functions this
  hope is false.

  #theorem(title: "Lower bound for Lipschitz functions")[
    For every algorithm that uses only values of $f$, there is an
    $L$-Lipschitz function on an interval of length $D$ for which the
    algorithm needs a number of evaluations of the order of
    $L D \/ epsilon$ to find an $epsilon$-optimal solution.
  ] <thm:ov-lower-bound>

  The proof is omitted. The idea is again the adversarial function of
  @sec:mo-approximate, now with a speed limit. If an algorithm makes
  fewer than about $L D \/ (2 epsilon)$ queries, some gap between
  queried points is wider than $2 epsilon \/ L$, and a function that is
  constant at all queried points can hide in that gap a V-shaped dip
  of slope $L$ and depth more than $epsilon$.#extra So grid search is
  optimal for this class of functions: the complexity of minimizing a
  Lipschitz function on an interval, up to accuracy $epsilon$, is of
  the order of $L D \/ epsilon$.

  The adversarial function in @thm:ov-lower-bound is built for one
  particular algorithm, so one may hope that the algorithm works well
  on all other functions. The _no-free-lunch theorems_, of which there
  are many versions, say that this hope is also false: if an algorithm
  is very good on some functions, there are many other functions on
  which it is bad. No algorithm is good on all functions. In practice
  this matters less than it seems, because we want to minimize one
  given function, not all of them, and clever algorithms are often much
  faster than the bound on the functions that occur in applications.
  Still, a completely general algorithm cannot be fast.

  #important-box[
    Finding the global minimum of a Lipschitz function is hard even in
    one variable: the cost grows like $L D \/ epsilon$, and no algorithm
    can do better in general. With many variables the situation is much
    worse.
  ]

  == Local Minima <sec:ov-local>

  So general functions, even with a speed limit, cannot be minimized
  quickly. Since we cannot solve the problem, we change it: we change
  what we accept as a solution. Instead of a point that is the best
  everywhere, we ask for a point that is the best among the points
  near it. This is a _local minimum_ (@def:local-minimum): in a small
  interval around it there is no better point, while far from it
  anything can happen. To avoid confusion, from now on the true
  minimum, the best point overall, is called the _global minimum_.

  A global minimum is also a local minimum, since no point at all is
  better. The converse is false, as @fig:mo-local-global shows. But the
  contrapositive gives hope: a point that is not even a local minimum
  cannot be the global minimum, because there is a better point close
  to it. So a local minimum is a reasonable substitute for the global
  one. We find a local minimum and hope that it is also global; if it
  is not, we live with it. This is what we will do for the rest of the
  book.

  The substitution makes sense only because finding local minima is
  much easier than finding global ones, as the rest of this chapter
  shows. Training neural networks is the most famous example. Their
  loss functions have many local minima that are not global, and all
  methods used in practice to train them are local methods, which
  return a local minimum. For reasons that are understood only in part,
  these local minima are often excellent. There is also a field called
  _global optimization_, which looks for global minima with methods of
  a different kind; it is important, but apart from a sketch of its
  main idea in @sec:ov-convexity it is not the subject of this book.

  Why are local minima easy to find? Because near a local minimum the
  shape of the function is simple. If $overline(x)$ is a local minimum,
  then moving a little to the left the function can only go up, and
  moving a little to the right it can only go up as well.

  #definition(title: "Unimodal function")[
    A function $f$ is _unimodal_ on an interval $[a, b]$ if there is a
    point $overline(x) in [a, b]$ such that $f$ is decreasing on
    $[a, overline(x)]$ and increasing on $[overline(x), b]$.
  ] <def:unimodal>

  A function with several local minima is not unimodal on a large
  interval: starting from the global minimum and moving right, it goes
  up, then down, then up again. But on a reasonably small interval
  around a local minimum, which need not be infinitely small, it is
  unimodal. The largest such interval is called the _attraction basin_
  of the local minimum: an algorithm that starts anywhere in it, and is
  designed reasonably, will probably converge to that local minimum.
  In @fig:ov-stationary, the function has a local minimum at $x = -1$
  and the global minimum at $x = 2$, each with its own basin.

  This is also the weak point of local methods. Every local minimum has
  its basin, and inside the basin of a non-global local minimum the
  function looks exactly as it does near the global one. An algorithm
  started there will find the local minimum, and at that point we have
  no way of knowing whether it is also the global minimum.

  == Derivatives <sec:ov-derivatives>

  How can we find a local minimum efficiently? Think of a game of
  battleship on an interval. We evaluate the function at some point.
  If the point is not the minimum, we would like at least to be told
  on which side the minimum is: to the right if the function is
  decreasing there, to the left if it is increasing. With this
  information we can build an algorithm: we move the left or the right
  endpoint of the interval to the evaluated point, so the interval
  shrinks, and if it shrinks fast enough it soon pins down a solution.

  There are methods that get this information from function values
  alone, called _zeroth-order methods_: they evaluate $f$ at two
  points inside the interval and compare the values to decide which
  part of the interval can be discarded. Their best version is the
  _golden ratio search_. We take a shorter route and use more
  information: the derivative.

  For a linear function $f(x) = b x$, increasing and decreasing are
  decided by the sign of the slope $b$ (@sec:lq-linear). A general
  function is not linear, but near a point $x$ it is well approximated
  by a linear function: the line tangent to its graph at $x$. This
  line is the _first-order model_ of $f$ at $x$, and its slope is the
  derivative.

  #definition(title: "Derivative")[
    The _derivative_ of $f$ at $x$ is the limit
    $ f'(x) = lim_(t -> 0) (f(x + t) - f(x)) / t, $ <eq:ov-derivative>
    if it exists and is finite. The quotient is the _incremental
    ratio_. The limits for $t -> 0^-$ and $t -> 0^+$ are the _left_ and
    _right derivatives_. The function $f$ is _differentiable_ at $x$ if
    its left and right derivatives are finite and equal; then
    $f'(x)$ is their common value.
  ] <def:derivative>

  The incremental ratio is the slope of the secant line through
  $(x, f(x))$ and $(x + t, f(x + t))$: the vertical distance
  $f(x + t) - f(x)$ divided by the horizontal distance $t$. As $t$
  shrinks, the secant turns into the tangent, and its slope into
  $f'(x)$. So if $f'(x) < 0$, the function is decreasing near $x$; if
  $f'(x) > 0$, it is increasing; if $f'(x) = 0$, it is doing neither,
  and $x$ deserves a closer look (@sec:ov-stationary).

  === Computing derivatives

  A basic tenet of this book is that _derivatives are easy to
  compute_: in practice, some software computes them for us. For
  functions given by a formula, the derivative is another formula,
  obtained by a few known derivatives and a few rules. The derivative
  of $e^x$ is $e^x$ itself, which is why the exponential is written
  with the base $e approx 2.718$. The derivative of $ln x$ is $1 \/ x$;
  the derivative of $x^n$ is $n x^(n-1)$, so the derivative of a
  polynomial of degree $n$ is a polynomial of degree $n - 1$; the
  derivatives of $sin x$ and $cos x$ are $cos x$ and $-sin x$. The
  derivative of a sum is the sum of the derivatives, and constant
  factors carry over: $(alpha f + g)' = alpha f' + g'$. The product
  rule is $(f g)' = f' g + f g'$.#extra The most important rule, which
  will come back several times, is the _chain rule_ for a composite
  function:
  $ (g(h(x)))' = g'(h(x)) thin h'(x). $ <eq:ov-chain-rule>
  In words: the derivative of the outer function, computed at the
  inner function, times the derivative of the inner function.

  A computer algebra system applies these rules automatically. In
  Octave, with the `symbolic` package (the same code runs in MATLAB
  with the Symbolic Math Toolbox):

  ```octave
  pkg load symbolic
  syms w
  f = exp(w^3) - w * log(1 / w);
  diff(f, w)      % 3 w^2 exp(w^3) - log(1/w) + 1
  ```

  For functions that are not given as one formula but as a program,
  there are tools that read the code computing $f$ and produce code
  computing $f'$ (_automatic differentiation_). For neural networks,
  the _backpropagation_ algorithm computes derivatives very
  efficiently; we will not study it. There are cases in which
  derivatives are not available, and minimization without derivatives
  is much harder. In this book we assume that derivatives are
  available whenever we need them.

  === When derivatives do not exist

  As always, there are exceptions. The limit @eq:ov-derivative may be
  infinite, when the tangent to the graph is vertical. Or the limit may
  not exist, because the left and right derivatives are different. For
  $f(x) = abs(x)$ at $x = 0$ the left derivative is $-1$ and the right
  one is $1$: the graph has a corner, or _kink_. For
  $f(x) = sqrt(abs(x))$ at $x = 0$ the left derivative is $-infinity$
  and the right one is $+infinity$. Both functions are drawn in
  @fig:ov-nondiff.

  #figure(diagram(plot.plot(..fig-plot-style, x-label: $x$,
    y-label: $f(x)$, x-min: -1.1, x-max: 1.1, y-min: -0.05,
    y-max: 1.15, legend: "inner-south-east", {
      plot.add(domain: (-1, 1), samples: 3, x => calc.abs(x),
        style: (stroke: fig-colors.primary + 1pt), label: $abs(x)$)
      plot.add(domain: (-1, 1), samples: 201,
        x => calc.sqrt(calc.abs(x)),
        style: (stroke: fig-colors.secondary + 1pt),
        label: $sqrt(abs(x))$)
    })), caption: [Two functions that are not differentiable at
    $x = 0$. The graph of $abs(x)$ has a corner: its slope jumps from
    $-1$ to $1$. The graph of $sqrt(abs(x))$ becomes vertical: the
    slopes tend to $-infinity$ from the left and to $+infinity$ from
    the right.]) <fig:ov-nondiff>

  Non-differentiable functions will appear later in the book, because
  machine learning uses them a lot, and non-differentiability breaks
  many of the tools that we are about to build. For now we ignore them
  and work with differentiable functions. Differentiability at a point
  implies continuity at that point, so we lose nothing that we needed.

  The derivative $f'$ is itself a function of $x$. We will usually ask
  that it exists everywhere and is continuous: then $f$ is
  _continuously differentiable_, and we write $f in C^1$. A continuous
  function is said to be of class $C^0$. A differentiable function can
  have a discontinuous derivative, for instance $x^2 sin(1 \/ x)$
  (with value $0$ at $x = 0$), but such functions are rare in
  practice.#extra Since $f'$ is a function, we can differentiate it
  again: its derivative is the _second derivative_ $f''$ of $f$, and
  if $f''$ exists and is continuous we write $f in C^2$. So
  $f in C^2$ means $f' in C^1$, and
  $ C^2 subset C^1 subset C^0: $ <nonum-eq>
  the more continuous derivatives a function has, the smoother it is.
  We could continue with third derivatives, but we will never need
  more than the second.

  Some operations break derivatives. The most common one is the
  maximum: $abs(x) = max(x, -x)$ is the maximum of two linear
  functions, and its derivative jumps at $0$. In the same way, there
  are functions in $C^1$ that are not in $C^2$.

  == Stationary Points <sec:ov-stationary>

  For minimization we only need first derivatives, because of the
  following property, which tells us both where to go and when to
  stop.

  #theorem(title: "First-order necessary condition")[
    If $f$ is differentiable at $overline(x)$ and $overline(x)$ is a
    local minimum of $f$ on $RR$ (or an interior point of the interval
    $X$), then $f'(overline(x)) = 0$.
  ] <thm:ov-first-order>

  #proof[
    We show that if $f'(overline(x)) != 0$, the point is not a local
    minimum. Suppose $f'(overline(x)) < 0$. By @eq:ov-derivative, the
    incremental ratio $(f(overline(x) + t) - f(overline(x))) \/ t$ is
    negative for all small enough $t > 0$, so
    $f(overline(x) + t) < f(overline(x))$: just to the right of
    $overline(x)$ the function is lower. If $f'(overline(x)) > 0$, the
    same argument with $t < 0$ shows that the function is lower just to
    the left. In both cases there are better points arbitrarily close
    to $overline(x)$.
  ]

  A point with $f'(x) = 0$ is called a _stationary point_. By
  @thm:ov-first-order every local minimum is a stationary point, but
  the converse is false. The derivative is also zero at a local
  maximum, and at a _saddle point_, where the function stops
  increasing for a moment and then goes on increasing (or stops
  decreasing and goes on decreasing). The simplest example is
  $f(x) = x^3$ at $x = 0$.#extra So the condition $f'(x) = 0$ is
  necessary for a local minimum, but not sufficient.

  We change the rules of the game once more: from now on we look for
  stationary points, and we hope that they are local minima. In theory
  the second derivative can tell the cases apart. We recall how,
  because second derivatives will be important for us in many
  dimensions, where things are more complicated; but our algorithms
  will usually not check this condition.

  #theorem(title: "Second-order test")[
    Let $f in C^2$ and $f'(overline(x)) = 0$.
    + If $f''(overline(x)) > 0$, then $overline(x)$ is a local minimum.
    + If $f''(overline(x)) < 0$, then $overline(x)$ is a local maximum.
    + If $f''(overline(x)) = 0$, the test gives no answer.
  ] <thm:ov-second-order>

  #proof[
    Suppose $f''(overline(x)) > 0$. Since $f''$ is continuous, it is
    positive on an interval around $overline(x)$, so $f'$ is increasing
    on that interval. As $f'(overline(x)) = 0$, the derivative is
    negative to the left of $overline(x)$ and positive to its right.
    So $f$ is decreasing up to $overline(x)$ and increasing after it
    (a function with negative derivative on an interval is decreasing
    there, by the mean value theorem#extra), and $overline(x)$ is a
    local minimum. The case $f''(overline(x)) < 0$ is the same with all
    signs reversed. For the last case, $x^3$, $x^4$ and $-x^4$ all have
    $f'(0) = f''(0) = 0$, and $0$ is a saddle point, a minimum and a
    maximum, respectively.#extra
  ]

  In other words, the sign of $f''$ says whether $f'$ is increasing or
  decreasing. At a minimum, $f$ goes from decreasing to increasing, so
  $f'$ goes from negative to positive and is increasing. At a maximum
  it is the other way round. At a saddle point both $f'$ and $f''$ are
  zero, and deciding would require higher derivatives, which we will
  never use.

  #example(title: "Stationary points of a polynomial", extra: true)[
    Let
    $ f(x) = x^6 / 6 - (2 x^5) / 5 - x^4 / 4 + (2 x^3) / 3, quad
      f'(x) = x^2 (x + 1)(x - 1)(x - 2). $ <eq:ov-poly>
    The stationary points are $x = -1, 0, 1, 2$, and the second
    derivative $f''(x) = 5 x^4 - 8 x^3 - 3 x^2 + 4 x$ classifies them:
    $f''(-1) = 6 > 0$, a local minimum with $f(-1) = -0.35$;
    $f''(0) = 0$, and since $f'$ is positive on both sides of $0$, a
    saddle point; $f''(1) = -2 < 0$, a local maximum; $f''(2) = 12 > 0$,
    a local minimum with $f(2) = -0.8$, which is the global minimum
    (@fig:ov-stationary).
  ] <ex:ov-poly>

  #figure(grid(columns: 2, column-gutter: 1em,
    diagram(length: 0.75cm, plot.plot(..fig-plot-style, x-label: $x$,
      y-label: $f(x)$, x-min: -1.3, x-max: 2.3, y-min: -0.9,
      y-max: 0.35, x-tick-step: 1, y-tick-step: 0.3, legend: none, {
        plot.add(domain: (-1.3, 2.3), samples: 120,
          x => calc.pow(x, 6) / 6 - 2 * calc.pow(x, 5) / 5
            - calc.pow(x, 4) / 4 + 2 * calc.pow(x, 3) / 3,
          style: (stroke: fig-colors.primary + 1pt))
        plot.add(((-1, -0.35), (2, -0.8)), mark: "o", mark-size: 0.15,
          style: (stroke: none), mark-style: (fill: fig-colors.secondary,
            stroke: fig-colors.secondary))
        plot.add(((1, 11 / 60),), mark: "o", mark-size: 0.15,
          style: (stroke: none), mark-style: (fill: fig-colors.tertiary,
            stroke: fig-colors.tertiary))
        plot.add(((0, 0),), mark: "o", mark-size: 0.15,
          style: (stroke: none), mark-style: (fill: fig-colors.quaternary,
            stroke: fig-colors.quaternary))
      })),
    diagram(length: 0.75cm, plot.plot(..fig-plot-style, x-label: $x$,
      y-label: $f'(x)$, x-min: -1.3, x-max: 2.3, y-min: -4.5,
      y-max: 7.5, x-tick-step: 1, y-tick-step: 3, legend: none, {
        plot.add(domain: (-1.3, 2.3), samples: 120,
          x => x * x * (x + 1) * (x - 1) * (x - 2),
          style: (stroke: fig-colors.primary + 1pt))
        plot.add(((-1.3, 0), (2.3, 0)),
          style: (stroke: (paint: fig-colors.muted, dash: "dashed")))
        plot.add(((-1, 0), (2, 0)), mark: "o", mark-size: 0.15,
          style: (stroke: none), mark-style: (fill: fig-colors.secondary,
            stroke: fig-colors.secondary))
        plot.add(((1, 0),), mark: "o", mark-size: 0.15,
          style: (stroke: none), mark-style: (fill: fig-colors.tertiary,
            stroke: fig-colors.tertiary))
        plot.add(((0, 0),), mark: "o", mark-size: 0.15,
          style: (stroke: none), mark-style: (fill: fig-colors.quaternary,
            stroke: fig-colors.quaternary))
      })),
  ), caption: [The polynomial of @ex:ov-poly (left) and its derivative
  (right). The stationary points are the roots of $f'$: two local
  minima (where $f'$ crosses zero going up), a local maximum (where $f'$
  crosses zero going down) and a saddle point at $0$ (where $f'$
  touches zero without changing sign). The local minimum at $-1$ is
  not global: the global minimum is at $2$.]) <fig:ov-stationary>

  So, to find a local minimum, we look for a root of $f'$, and if we
  really want, we check the sign of $f''$ there. Finding a root of $f'$
  means solving the nonlinear equation $f'(x) = 0$, and this is hard
  to do by formulas. For polynomials of degree two there is the
  familiar formula; for degree three and four there are complicated
  formulas with cube roots; for degree five or more there is no
  general formula at all (Abel--Ruffini theorem#extra). For equations
  that involve exponentials or other functions, formulas are hopeless.
  So we need an algorithm that computes a root of $f'$.

  == Finding a Stationary Point by Bisection <sec:ov-bisection>

  The algorithm is based on a theorem from calculus.

  #theorem(title: "Intermediate value theorem")[
    Let $phi$ be continuous on $[a, b]$ with $phi(a) < 0 < phi(b)$.
    Then there is at least one point $z in (a, b)$ with $phi(z) = 0$.
  ] <thm:ov-intermediate-value>

  We omit the proof, which belongs to a calculus course. The statement
  is very plausible: the graph of a continuous function is an unbroken
  line, and a line that starts below the horizontal axis and ends
  above it must cross it somewhere. There may be many crossings, but
  there is at least one.

  We apply the theorem to $phi = f'$. If $f in C^1$, then $f'$ is
  continuous, so if $f'(x_(-)) < 0 < f'(x_(+))$ there is a stationary
  point between $x_(-)$ and $x_(+)$. In fact there is even a local
  minimum: $f$ attains its minimum on $[x_(-), x_(+)]$, and this
  minimum is not at $x_(-)$, where $f$ is decreasing, nor at $x_(+)$,
  where $f$ is increasing, so it is an interior point and therefore a
  local minimum of $f$.#extra The opposite signs,
  $f'(x_(-)) > 0 > f'(x_(+))$, would also guarantee a stationary
  point, but it could be just a local maximum, with no local minimum
  inside the interval at all. Since we want to minimize, we ask for
  the first sign pattern.

  The method uses an oracle that, given $x$, returns $f'(x)$ (usually
  also $f(x)$, which bisection does not need). It also needs two
  tolerances. There is no exact zero on a computer, so a tolerance
  $epsilon > 0$ says when $f'(x)$ counts as zero: we stop when
  $abs(f'(x)) <= epsilon$, and we call the result an approximate
  stationary point. A second tolerance $delta > 0$ stops the method
  when the interval is shorter than $delta$: when $x_(-)$ and $x_(+)$
  agree in about 16 significant digits they are the same number for
  the computer, and nothing more can be done. The two tolerances are
  related, as @thm:ov-bisection will show.

  At each step, we compute $f'$ at a point $x$ strictly inside the
  interval. If $abs(f'(x)) <= epsilon$, we stop. If $f'(x) < 0$, the
  pair $x, x_(+)$ has the same sign pattern as before, so the interval
  $[x, x_(+)]$ surely contains a local minimum, while
  $[x_(-), x]$ may contain none: we move the left endpoint to $x$. If
  $f'(x) > 0$, we move the right endpoint to $x$. In both cases the
  _invariant_ $f'(x_(-)) < 0 < f'(x_(+))$ holds again, and the interval
  is shorter. The obvious choice of $x$ is the midpoint, which halves
  the interval at every step.

  #algorithm(title: "Bisection for a stationary point")[
    Input: an oracle for $f'$, with $f in C^1$; an interval
    $[x_(-), x_(+)]$ with $f'(x_(-)) < 0 < f'(x_(+))$; tolerances
    $epsilon > 0$ and $delta > 0$.
    + While $x_(+) - x_(-) > delta$:
      + Set $x = (x_(-) + x_(+)) \/ 2$ and compute $f'(x)$.
      + If $abs(f'(x)) <= epsilon$, stop and return $x$.
      + If $f'(x) < 0$, set $x_(-) = x$; otherwise set $x_(+) = x$.
    + Return $(x_(-) + x_(+)) \/ 2$.
  ] <alg:ov-bisection>

  This method is also called _dichotomic search_. Each iteration costs
  one evaluation of $f'$ and a few flops, and it needs only a few
  numbers in memory. The interval length is $D = x_(+) - x_(-)$ at the
  start, $D \/ 2$ after one iteration and $D \/ 2^k$ after $k$
  iterations: it goes to zero exponentially fast. This is linear
  convergence with rate $1 \/ 2$ (@def:convergence-rate), a fast one,
  since half of the interval is discarded at every step. The interval
  becomes shorter than $delta$ after
  $ k = ceil(log_2 (D / delta)) approx 3.32 log_(10) (D / delta) $
  <eq:ov-bisection-length>
  iterations, because $log_2 10 approx 3.32$. The number of iterations
  grows as $delta$ shrinks, but only logarithmically: each additional
  correct digit of the interval costs about $3.3$ iterations.

  To bound the number of iterations needed to reach
  $abs(f'(x)) <= epsilon$, we need a speed limit on $f'$, not on $f$.
  This property is so important that it has its own name.

  #definition(title: [$L$-smooth function])[
    A differentiable function $f$ is _$L$-smooth_ on a set $X$ if its
    derivative $f'$ is $L$-Lipschitz on $X$:
    $abs(f'(x) - f'(z)) <= L abs(x - z)$ for all $x, z in X$.
  ] <def:l-smooth>

  #theorem(title: "Complexity of bisection")[
    Let $f$ be $L$-smooth on $[x_(-), x_(+)]$, with $L > 0$,
    $D = x_(+) - x_(-)$ and $f'(x_(-)) < 0 < f'(x_(+))$. Then the
    midpoint $x_k$ computed in iteration $k = 0, 1, 2, dots$ of
    @alg:ov-bisection satisfies
    $ abs(f'(x_k)) <= (L D) / 2^(k+1). $ <nonum-eq>
    So, if $delta$ is small enough not to stop the method first, it
    stops with $abs(f'(x_k)) <= epsilon$ after at most
    $ k = ceil(log_2 ((L D) / (2 epsilon))) $ <eq:ov-bisection-cost>
    iterations.
  ] <thm:ov-bisection>

  #proof(extra: true)[
    The idea is that a root of $f'$ is always close to the midpoint.
    Iteration $k$ works on an interval of length $D \/ 2^k$ that
    satisfies the invariant, so by @thm:ov-intermediate-value it
    contains a point $z$ with $f'(z) = 0$. The midpoint $x_k$ is at
    distance at most $D \/ 2^(k+1)$ from every point of the interval,
    in particular from $z$. By $L$-smoothness,
    $ abs(f'(x_k)) = abs(f'(x_k) - f'(z)) <= L abs(x_k - z)
      <= (L D) / 2^(k+1). $ <nonum-eq>
    The right-hand side is at most $epsilon$ as soon as
    $2^(k+1) >= L D \/ epsilon$, that is $k >= log_2 (L D \/
    (2 epsilon))$.
  ]

  Compare @eq:ov-bisection-cost with the grid search of
  @thm:ov-grid. To find a global minimum with accuracy $epsilon$ we need
  about $L D \/ epsilon$ evaluations, a number that grows linearly with
  $1 \/ epsilon$: sublinear convergence. To find a stationary point
  with accuracy $epsilon$ we need about $log_2 (L D \/ epsilon)$
  evaluations: linear convergence, exponentially faster. Of course the
  two methods find different things: grid search finds the global
  minimum, bisection finds some stationary point and we hope that it is
  a good local minimum. And the two $epsilon$ are different quantities:
  in @thm:ov-grid, $epsilon$ bounds the gap $f(x) - f^*$, while in
  @thm:ov-bisection it bounds the size $abs(f'(x))$ of the derivative.
  A small derivative does not by itself mean a small gap; we will come
  back to the relation between the two.

  #important-box[
    Bisection is the simplest local method, and it comes directly from
    the intermediate value theorem. Its cost grows like
    $log(1 \/ epsilon)$, while finding a global minimum costs like
    $1 \/ epsilon$. This exponential difference is the reason why we
    look for local minima. Keep in mind that the two $epsilon$ measure
    different things: a size of the derivative and a gap in the
    objective.
  ]

  #example(title: "Bisection on a polynomial", extra: true)[
    Take the polynomial of @ex:ov-poly on $[x_(-), x_(+)] = [1.5, 3]$,
    so $D = 1.5$. Here $f'(1.5) approx -1.406 < 0$ and
    $f'(3) = 72 > 0$, so the interval contains a local minimum (it is
    $x = 2$). The first iterations of @alg:ov-bisection are in
    @tab:ov-bisection. The signs of $f'$ alternate irregularly, and
    $abs(f'(x_k))$ decreases on the whole but not at every step. On
    this interval $abs(f'') <= 174$, so $f$ is $174$-smooth there, and
    @thm:ov-bisection guarantees $abs(f'(x_k)) <= 10^(-6)$ within
    $ceil(log_2 (174 dot 1.5 \/ (2 dot 10^(-6)))) = 27$ iterations. In
    fact the method stops at $k = 22$, with $x_22 approx 2.00000006$ and
    $f(x_22) - f^* approx 2 dot 10^(-14)$. For comparison, $f$ is
    $72$-Lipschitz on the same interval, so grid search with
    $epsilon = 10^(-6)$ would need about
    $72 dot 1.5 \/ (2 dot 10^(-6)) approx 5.4 dot 10^7$ evaluations by
    @eq:ov-grid-cost.
  ] <ex:ov-bisection>

  #figure(table(columns: 5, align: right, stroke: none,
    table.hline(),
    table.header([$k$], [$x_(-)$], [$x_(+)$], [$x_k$],
      [$f'(x_k)$]),
    table.hline(stroke: 0.5pt),
    [$0$], [$1.5$], [$3$], [$2.25$], [$5.142$],
    [$1$], [$1.5$], [$2.25$], [$1.875$], [$-1.106$],
    [$2$], [$1.875$], [$2.25$], [$2.0625$], [$0.8651$],
    [$3$], [$1.875$], [$2.0625$], [$1.96875$], [$-0.3484$],
    [$4$], [$1.96875$], [$2.0625$], [$2.015625$], [$0.1944$],
    [$5$], [$1.96875$], [$2.015625$], [$1.9921875$], [$-0.09205$],
    table.hline(),
  ), caption: [The first iterations of bisection on the polynomial of
  @ex:ov-poly, starting from $[1.5, 3]$. Each row shows the interval
  at the start of iteration $k$, its midpoint and the derivative
  there. The interval halves at each step, and the midpoints approach
  the local minimum $x = 2$.]) <tab:ov-bisection>

  Numerical experiments show the same behavior. On a function whose
  minimum is at $x = 0$, bisection reaches $abs(f'(x)) <= 10^(-6)$ in
  $26$ iterations, while $abs(f'(x_k))$ goes down roughly, though not
  monotonically, through $10^(-1), 10^(-2), dots, 10^(-6)$; the final
  interval has endpoints of the order of $10^(-7)$. In that experiment
  the stationary point found is also the global minimum. This was
  luck, but such luck is common. Bisection always converges, because a
  shrinking interval around a root of the continuous function $f'$
  forces $f'(x_k)$ toward zero. It is not the best possible method,
  though: faster methods reach the same accuracy in far fewer
  iterations, and they are the next step.

  == Faster Local Methods: Models of the Function <sec:ov-models>

  Bisection wastes information. At every iteration it computes
  $f'(x)$, usually with about 16 significant digits, and then it uses
  only the sign. If we chose the next point more cleverly, we could
  stop earlier: in the best case we would pick a point where $f'$ is
  already almost zero and stop at once. Of course we do not know where
  that point is, otherwise we would not need an algorithm. But the
  values of $f'$ that we have already computed say something about the
  shape of $f$, and we can use them to make a better guess than the
  midpoint.

  The guess is based on an idea that will come back again and again:
  build a _model_ of the function. We do not know $f$ well, so we
  pretend that it is a simple function that agrees with what we know
  about $f$. We minimize this simple function, and we use its minimizer
  as the next point. The model is probably wrong, but it may be close
  to $f$, at least near the points where we evaluated $f$. The model
  must be easy to build and easy to minimize. A linear model is of no
  use, because a linear function has no minimum (@sec:lq-linear). The
  next simplest choice is a quadratic function, which we know how to
  minimize (@sec:lq-quadratic).

  === Quadratic interpolation

  At each iteration we know an interval $[x_(-), x_(+)]$ with
  $f'(x_(-)) < 0 < f'(x_(+))$. We may also know $f(x_(-))$ and
  $f(x_(+))$, because computing $f$ is usually not more expensive than
  computing $f'$. We look for a model
  $ m(x) = a x^2 + b x + c $ <eq:ov-quadratic-model>
  that agrees with $f$ at the two endpoints. This gives four
  conditions on the three unknowns $a$, $b$, $c$:
  $ a x_(-)^2 + b x_(-) + c = f(x_(-)), quad
    a x_(+)^2 + b x_(+) + c = f(x_(+)), \
    2 a x_(-) + b = f'(x_(-)), quad 2 a x_(+) + b = f'(x_(+)). $
  <nonum-eq>
  With four equations and three unknowns there is in general no
  solution, so we must drop at least one condition. Which ones? The
  constant $c$ moves the graph up and down, but it does not change
  where the minimum is (@sec:mo-optimization-problems). So we drop both
  conditions on the values and keep the two conditions on the
  derivatives. They form a linear system of two equations in the two
  unknowns $a$ and $b$. Subtracting the first from the second gives
  $2 a (x_(+) - x_(-)) = f'(x_(+)) - f'(x_(-))$, so
  $ a = (f'(x_(+)) - f'(x_(-))) / (2 (x_(+) - x_(-))), quad
    b = f'(x_(-)) - 2 a x_(-). $ <nonum-eq>
  The numerator is positive because $f'(x_(-)) < 0 < f'(x_(+))$, and
  the denominator is positive because $x_(+) > x_(-)$. So $a > 0$: the
  parabola opens upward, as a model of a function near a minimum
  should. Its minimizer is $-b \/ (2 a)$ (@sec:lq-quadratic), and
  substituting $a$ and $b$ gives the new point
  $ x = x_(-) - f'(x_(-)) (x_(+) - x_(-)) / (f'(x_(+)) - f'(x_(-)))
    = (x_(-) f'(x_(+)) - x_(+) f'(x_(-))) / (f'(x_(+)) - f'(x_(-))).
  $ <eq:ov-secant>

  There are two ways to read this formula. First, the second form is a
  weighted average of $x_(-)$ and $x_(+)$ with the positive weights
  $f'(x_(+)) \/ (f'(x_(+)) - f'(x_(-)))$ and
  $-f'(x_(-)) \/ (f'(x_(+)) - f'(x_(-)))$, which add up to $1$. So $x$
  always lies strictly inside the interval, and the invariant of
  bisection can be kept: we compute $f'(x)$ and replace the endpoint
  that has the same sign. The weights also show where $x$ goes: it is
  closer to the endpoint where $abs(f')$ is smaller. Second, @eq:ov-secant
  is the point where the straight line through
  $(x_(-), f'(x_(-)))$ and $(x_(+), f'(x_(+)))$ crosses zero. In other
  words, we replace $f'$ by the line that joins two of its values, a
  _secant_ line, and take the root of the line as a guess for the root
  of $f'$. For this reason @eq:ov-secant is called the _secant
  formula_, and the method that uses it while keeping an interval with
  the invariant is called the _method of false position_.

  The new point costs nothing extra: it uses only values of $f'$ that
  we have already computed. Other choices of the dropped conditions
  (for instance, keeping one condition on the values) give other
  models and other points. None of them is better than the others in
  all cases.

  === Finding a starting interval

  Bisection and the method of false position both need a starting
  interval with $f'(x_(-)) < 0 < f'(x_(+))$. In general, finding one is
  not trivial, and such an interval may not even exist: if $f$ is
  linear with a negative slope, then $f'$ is negative everywhere and
  $f$ has no minimum. Usually, however, we have a point with negative
  derivative (we will see why when these methods are used inside
  methods for many variables), say $x_(-) = 0$ with $f'(0) < 0$, and we
  need a point to its right with positive derivative. The standard
  approach is to try $x = 1$; if $f'(1)$ is still negative, try $2$,
  then $4$, $8$, $16$, and so on. The trial points move to the right
  exponentially fast, so even a far away point is reached in a few
  steps. Each trial point with negative derivative can become the new
  $x_(-)$. If we start from a point with positive derivative, we do
  the same to the left.

  This procedure works very often, for example for most _coercive_
  functions.

  #definition(title: "Coercive function")[
    A function $f: RR -> RR$ is _coercive_ if $f(x) -> +infinity$ both
    as $x -> +infinity$ and as $x -> -infinity$.
  ] <def:coercive>

  Seen from very far, the graph of a coercive function looks like a
  parabola that opens upward. Since $f$ eventually becomes larger than
  $f(x_(-))$ to the right of $x_(-)$, by the mean value theorem there
  are points with $f' > 0$ to the right of $x_(-)$.#extra However, the
  doubling procedure tests only some points, and it is easy to build
  functions for which it fails. So there is no general guarantee, but
  in practice the procedure works, and we will use it when we need it.

  === Trusting the model too much

  The method of false position looks clever, but it can be slower than
  bisection. The reason is visible already in the first step of the
  following example.

  #example(title: "One step of quadratic interpolation", extra: true)[
    Take the polynomial of @ex:ov-poly on $[x_(-), x_(+)] = [1.5, 3]$,
    as in @ex:ov-bisection, with $f'(1.5) = -1.40625$ and
    $f'(3) = 72$. The model has
    $a = (72 + 1.40625) \/ 3 = 24.46875$ and
    $b = -1.40625 - 2 dot 24.46875 dot 1.5 = -74.8125$, and
    @eq:ov-secant gives
    $ x = 1.5 + 1.40625 dot 1.5 / 73.40625 approx 1.5287. $ <nonum-eq>
    The local minimum is at $2$, but the new point is very close to the
    left endpoint, because the derivative is small there and large at
    the right endpoint (@fig:ov-interpolation). The derivative at the
    new point is again negative, so the left endpoint moves only a
    little, and the right endpoint stays at $3$. The same happens at
    every following step: the right endpoint never moves, and the
    method needs $93$ iterations to reach $abs(f'(x)) <= 10^(-6)$,
    against $22$ for bisection.
  ] <ex:ov-interpolation>

  #let ov-poly(x) = (calc.pow(x, 6) / 6 - 2 * calc.pow(x, 5) / 5
    - calc.pow(x, 4) / 4 + 2 * calc.pow(x, 3) / 3)
  #figure(grid(columns: 2, column-gutter: 1em,
    diagram(length: 0.75cm, plot.plot(..fig-plot-style, x-label: $x$,
      y-label: $y$, x-min: 1.45, x-max: 3.05, y-min: -1, y-max: 1.2,
      x-tick-step: 0.5, y-tick-step: 0.5, legend: none, {
        plot.add(domain: (1.5, 2.42), samples: 100, ov-poly,
          style: (stroke: fig-colors.primary + 1pt))
        plot.add(domain: (1.5, 1.765), samples: 60,
          x => 24.46875 * x * x - 74.8125 * x + 57.009375,
          style: (stroke: fig-colors.secondary + 1pt))
        plot.add(((2, -0.8),), mark: "o", mark-size: 0.15,
          style: (stroke: none), mark-style: (fill: fig-colors.primary,
            stroke: fig-colors.primary))
        plot.add(((1.5287, -0.1749),), mark: "o", mark-size: 0.15,
          style: (stroke: none), mark-style: (fill: fig-colors.secondary,
            stroke: fig-colors.secondary))
      })),
    diagram(length: 0.75cm, plot.plot(..fig-plot-style, x-label: $x$,
      y-label: $f'(x)$, x-min: 1.45, x-max: 3.05, y-min: -10,
      y-max: 75, x-tick-step: 0.5, y-tick-step: 20, legend: none, {
        plot.add(domain: (1.5, 3), samples: 100,
          x => x * x * (x + 1) * (x - 1) * (x - 2),
          style: (stroke: fig-colors.primary + 1pt))
        plot.add(((1.5, -1.40625), (3, 72)),
          style: (stroke: fig-colors.secondary + 1pt))
        plot.add(((1.45, 0), (3.05, 0)),
          style: (stroke: (paint: fig-colors.muted, dash: "dashed")))
        plot.add(((2, 0),), mark: "o", mark-size: 0.15,
          style: (stroke: none), mark-style: (fill: fig-colors.primary,
            stroke: fig-colors.primary))
        plot.add(((1.5287, 0),), mark: "o", mark-size: 0.15,
          style: (stroke: none), mark-style: (fill: fig-colors.secondary,
            stroke: fig-colors.secondary))
      })),
  ), caption: [One step of quadratic interpolation on $[1.5, 3]$ for
  the polynomial of @ex:ov-poly. Left: the function (blue) and the
  quadratic model (red), which has the same slope as $f$ at both
  endpoints (the curves leave the picture before $x = 3$). Right: the
  same step seen on the derivative: the model's minimizer is the root
  of the secant line through the two values of $f'$. The derivative is
  small on the left and large on the right, so the new point (red dot)
  lands near the left endpoint, far from the local minimum $x = 2$
  (blue dot).]) <fig:ov-interpolation>

  Experiments on other functions show the same pattern. On a typical
  test function, the method of false position needed $27$ iterations
  where bisection needed $26$. For a long time the gap $f(x) - f^*$
  hardly decreased, because the interval shrank very slowly: one
  endpoint was almost fixed. Then, in the last few iterations, the
  method became extremely fast. In the very last one, the gap went from
  about $10^(-10)$ to $10^(-18)$ and $abs(f'(x))$ from $10^(-5)$ to
  $10^(-9)$, because on the small final interval the model and the
  function were almost indistinguishable, so the minimizer of the model
  was almost the minimizer of $f$. What the method gained at the end,
  it lost at the beginning.

  The cause is always the same. When the slopes at the two endpoints
  are very different, the minimizer of the model is pushed toward the
  endpoint with the smaller slope, and the interval does not shrink.
  Very different slopes are also a sign that $f$ is far from a
  parabola on this interval, so the model deserves little trust. We
  trusted it too much: we pretended that a function that may go up and
  down in complicated ways is a nice parabola, and we moved to the
  minimizer of that parabola with no protection. The remedy is to be
  more conservative and to add _safeguards_, which prevent the method
  from following the model when the model suggests something
  unreasonable. This principle, build a model but do not trust it
  completely, will come back many times, and it is also a basic tenet
  of machine learning.

  === Safeguards

  The danger is that the new point gets too close to one endpoint, so
  that the interval shrinks too slowly. So we choose a parameter
  $sigma$ with $0 < sigma < 1 \/ 2$ and require the new point to be at
  distance at least $sigma D$ from both endpoints, where
  $D = x_(+) - x_(-)$. In other words, we minimize the quadratic model
  @eq:ov-quadratic-model not on $[x_(-), x_(+)]$ but on the smaller
  interval $[x_(-) + sigma D, x_(+) - sigma D]$. This is a quadratic
  function of one variable with $a > 0$ on a box, a problem we solved
  in @prop:lq-quadratic-box: if the minimizer @eq:ov-secant of the
  model lies in the smaller interval we take it, otherwise we take the
  endpoint of the smaller interval that is closest to it.

  #algorithm(title: "Safeguarded quadratic interpolation")[
    Input: an oracle for $f'$, with $f in C^1$; an interval
    $[x_(-), x_(+)]$ with $f'(x_(-)) < 0 < f'(x_(+))$; a safeguard
    parameter $sigma in (0, 1 \/ 2)$; tolerances $epsilon > 0$ and
    $delta > 0$.
    + While $D = x_(+) - x_(-) > delta$:
      + Compute $x$ with the secant formula @eq:ov-secant.
      + If $x < x_(-) + sigma D$, set $x = x_(-) + sigma D$; if
        $x > x_(+) - sigma D$, set $x = x_(+) - sigma D$.
      + Compute $f'(x)$. If $abs(f'(x)) <= epsilon$, stop and return
        $x$.
      + If $f'(x) < 0$, set $x_(-) = x$; otherwise set $x_(+) = x$.
    + Return $(x_(-) + x_(+)) \/ 2$.
  ] <alg:ov-interpolation>

  The safeguard gives a guarantee. The new point is at distance at
  least $sigma D$ from both endpoints, and the new interval loses the
  part on one side of it, so its length is at most $(1 - sigma) D$.
  After $k$ iterations the length is at most $(1 - sigma)^k D$: in the
  worst case the method converges linearly with rate $1 - sigma$, like
  bisection but with a worse rate. With $sigma = 1 \/ 2$ the smaller
  interval is a single point, the midpoint, and the method is exactly
  bisection. If $sigma$ is close to $1 \/ 2$, the safeguard almost
  never lets the model decide, and we lose its advantage; if $sigma$ is
  very small, the safeguard almost never acts, and we keep the problem
  of @ex:ov-interpolation. There is no rule that gives the best
  $sigma$: it is chosen by experiment. On the test function mentioned
  above, the method stopped after $18$ iterations with $sigma = 0.01$,
  $17$ with $sigma = 0.2$ and $15$ with $sigma = 0.4$, all better than
  bisection ($26$) and than the method without safeguard ($27$). A
  value of $sigma$ in the middle works better than both extremes,
  the method that does not use the model at all and the method that
  trusts it completely. @tab:ov-sigma shows the same on the example
  of @ex:ov-interpolation.#extra

  #figure(table(columns: 7, align: right, stroke: none,
    table.hline(),
    table.header([$sigma$], [$0$], [$0.01$], [$0.1$], [$0.2$],
      [$0.4$], [$0.5$]),
    table.hline(stroke: 0.5pt),
    [stops at $k$], [$93$], [$27$], [$8$], [$9$], [$17$], [$22$],
    table.hline(),
  ), caption: [Iteration at which @alg:ov-interpolation stops with
  $abs(f'(x)) <= 10^(-6)$ on the polynomial of @ex:ov-poly, starting
  from $[1.5, 3]$, for several values of $sigma$. The column
  $sigma = 0$ is the method of false position without safeguard, and
  $sigma = 0.5$ is bisection (@ex:ov-bisection). Intermediate values
  are much faster than both.]) <tab:ov-sigma>

  The safeguard has a cost too. Sometimes the minimizer of the model
  is already very close to the minimizer of $f$, and the safeguard
  forbids the jump that would have saved a few iterations. This is the
  usual trade-off between protection and speed.

  === Fast local convergence

  The convergence plot of @alg:ov-interpolation (the gap against the
  iteration count, on a logarithmic scale) is irregular, because the
  method is not monotone: a new point need not be better than the
  previous one. Still, it typically shows two phases. In the first
  phase the convergence is linear with a rate that depends on $sigma$.
  In the second phase, close to the minimum, the model becomes a good
  model and the convergence becomes superlinear. Bisection, instead,
  gives an exactly linear plot, because the interval is halved at every
  step and nothing changes near the minimum. The second phase is not
  an accident of the experiments: it is a theorem. We state it for the
  _secant method_, which applies @eq:ov-secant to the two most recent
  points instead of the two endpoints:
  $ x_(k+1) = x_k - f'(x_k) (x_k - x_(k-1)) / (f'(x_k) - f'(x_(k-1))).
  $ <eq:ov-secant-method>

  #theorem(title: "Local convergence of the secant method")[
    Let $f in C^3$ near a point $overline(x)$ with
    $f'(overline(x)) = 0$ and $f''(overline(x)) > 0$. Then there is an
    interval $I$ around $overline(x)$ such that, if $x_0 != x_1$ are in
    $I$, the iterates @eq:ov-secant-method converge to $overline(x)$
    superlinearly, with order (@def:convergence-rate)
    $ p = (1 + sqrt(5)) / 2 approx 1.618, $ <nonum-eq>
    the golden ratio.
  ] <thm:ov-secant-local>

  We do not prove this theorem. Note that the method only uses $f'$,
  but the theorem needs $f$ to have three continuous derivatives. The
  number $p$ can be explained as follows. One can show that the error
  $e_k = abs(x_k - overline(x))$ behaves like
  $e_(k+1) approx C e_k e_(k-1)$, since the secant line is a good
  model of $f'$ when both points are close to $overline(x)$. If
  $e_(k+1) approx e_k^p$ for all $k$, this gives $p^2 = p + 1$, whose
  positive root is the golden ratio.#extra

  The theorem is a _local_ result: it holds only when the method is
  already close enough to $overline(x)$, and it says nothing about the
  first phase, whose speed depends on $sigma$. In the method of false
  position the two points are the endpoints of the interval, which are
  not always the two most recent points. When one endpoint stays fixed,
  as in @ex:ov-interpolation, the method may remain linear, and this is
  one more reason for the safeguard.#extra

  We could go even faster. The four conditions at the endpoints, two on
  the values and two on the derivatives, determine a polynomial with
  four coefficients, a _cubic_ model. A cubic polynomial can also be
  minimized exactly: its derivative is a quadratic polynomial with (in
  our situation) two real roots, a local minimum and a local maximum of
  the model, and the sign of the second derivative tells which is
  which. The resulting formula is a little complicated, but not much.
  Close to a minimum $overline(x)$ as in @thm:ov-secant-local, _cubic
  interpolation_ converges quadratically ($p = 2$). Again, this
  holds only close to the minimum.

  == Newton's Method <sec:ov-newton>

  Quadratic interpolation needs two points because it uses only first
  derivatives: one derivative value fixes the slope of the parabola at
  one point, and a parabola needs two such conditions. With one point
  we can also use the second derivative, which measures the curvature
  of $f$, and build a quadratic model from a single point. Recall the
  first-order model of @sec:ov-derivatives, the tangent line
  $f(x_k) + f'(x_k) (z - x_k)$. Adding a term with the curvature gives
  the _second-order model_ of $f$ at $x_k$:
  $ m_k (z) = f(x_k) + f'(x_k) (z - x_k)
    + 1 / 2 f''(x_k) (z - x_k)^2. $ <eq:ov-second-order-model>
  It has the same value, the same slope and the same curvature as $f$
  at $x_k$. If $f''(x_k) > 0$, it is a parabola that opens upward, and
  its minimizer is where its derivative
  $m'_k (z) = f'(x_k) + f''(x_k) (z - x_k)$ is zero. _Newton's method_
  simply moves there:
  $ x_(k+1) = x_k - f'(x_k) / f''(x_k). $ <eq:ov-newton>
  There is no interval and no invariant: we start from one point
  $x_0$ and repeat this step until $f'$ is small enough.

  #algorithm(title: "Newton's method in one variable")[
    Input: oracles for $f'$ and $f''$, with $f in C^2$; a starting
    point $x_0$; a tolerance $epsilon > 0$.
    + For $k = 0, 1, 2, dots$:
      + Compute $f'(x_k)$. If $abs(f'(x_k)) <= epsilon$, stop and
        return $x_k$.
      + Compute $f''(x_k)$ and set
        $x_(k+1) = x_k - f'(x_k) \/ f''(x_k)$.
  ] <alg:ov-newton>

  Each iteration costs one evaluation of $f'$ and one of $f''$, and a
  few flops. The formula should immediately raise a warning: what
  happens if $f''(x_k) = 0$, or if it is very small? We come back to
  this below.

  #figure(diagram(plot.plot(..fig-plot-style, x-label: $z$,
    y-label: $y$, x-min: 1.6, x-max: 2.7, y-min: -1, y-max: 3,
    x-tick-step: 0.2, y-tick-step: 1, legend: none, {
      plot.add(domain: (1.6, 2.54), samples: 100, ov-poly,
        style: (stroke: fig-colors.primary + 1pt))
      plot.add(domain: (1.926, 2.54), samples: 60,
        z => 2.2786458 + 16.40625 * (z - 2.5)
          + 30.78125 * (z - 2.5) * (z - 2.5),
        style: (stroke: fig-colors.secondary + 1pt))
      plot.add(((2.3, -1), (2.54, 2.935)),
        style: (stroke: (paint: fig-colors.tertiary, dash: "dashed")))
      plot.add(((2.5, 2.2786),), mark: "o", mark-size: 0.15,
        style: (stroke: none), mark-style: (fill: fig-colors.primary,
          stroke: fig-colors.primary))
      plot.add(((2.2335, 0.0925),), mark: "o", mark-size: 0.15,
        style: (stroke: none), mark-style: (fill: fig-colors.secondary,
          stroke: fig-colors.secondary))
    })), caption: [One Newton step for the polynomial of @ex:ov-poly
  from $x_k = 2.5$ (blue dot on the graph of $f$, blue). The
  second-order model (red) has the same value, slope and curvature as
  $f$ at $x_k$, and it follows $f$ much better than the first-order
  model, the tangent line (dashed green). The next iterate is the
  minimizer of the model, $x_(k+1) approx 2.2335$ (red dot), already
  closer to the local minimum $x = 2$.]) <fig:ov-newton>

  @fig:ov-newton shows one step. Near $x_k$ the second-order model is
  much closer to $f$ than the tangent line, so its minimizer is a good
  guess for the minimizer of $f$, at least when $x_k$ is close to it.

  === Another view: solving an equation

  Newton did not think of his method as a way to minimize a function.
  He used it to solve a nonlinear equation $phi(x) = 0$: replace $phi$
  by its first-order model $phi(x_k) + phi'(x_k) (z - x_k)$ and take
  the root of this line, $z = x_k - phi(x_k) \/ phi'(x_k)$. With
  $phi = f'$ this is exactly @eq:ov-newton. So the same algorithm can
  be seen in two ways: it minimizes the second-order model of $f$, or
  it finds the root of the first-order model of $f'$. The first view
  is more natural for optimization, and it explains why Newton's method
  is the ancestor of all _second-order methods_, the methods that use
  second derivatives through a second-order model. The second view
  explains an important limitation: the method looks for a point with
  $f' = 0$, and it does not know that we want to minimize. It is just
  as happy to converge to a local maximum.

  === Behavior in practice

  When Newton's method works, it is extremely fast.

  #example(title: "Newton's method on a polynomial", extra: true)[
    Take the polynomial of @ex:ov-poly with $x_0 = 2.5$. The distances
    $abs(x_k - 2)$ from the local minimum are
    $ 0.5, quad 0.23, quad 0.075, quad 0.011, quad 2.6 dot 10^(-4),
      quad 1.5 dot 10^(-7), quad 5.4 dot 10^(-14), $ <nonum-eq>
    so $abs(f'(x_k)) <= 10^(-6)$ first holds at $k = 6$. From $k = 3$ on,
    the number of correct digits roughly doubles at every iteration.
    Other starting points show the risks. From $x_0 = 1.5$, where
    $f''(1.5) = -2.4375 < 0$, the model is a parabola that opens
    downward, and the method converges just as fast to the local
    maximum $x = 1$. From $x_0 = 0.65$, where $f''(0.65) approx 0.028$
    is tiny, the first step jumps to $x_1 approx -11.1$, far from every
    stationary point, where $f'(x_1) approx -2 dot 10^5$. From
    $x_0 = 0.2$ the method moves toward the saddle point $0$, where
    $f'' = 0$, and only halves the distance at each step: linear
    convergence.
  ] <ex:ov-newton>

  The same behavior appears in experiments on other functions. On a
  test function, starting close to the global minimum, the gap went
  through about $10^(-1)$, $10^(-4)$, $10^(-7)$, $10^(-13)$: the
  exponent roughly doubles at each iteration, which is quadratic
  convergence (@def:convergence-rate). Started a little farther away,
  the method converged just as quickly, but to a local minimum that was
  not global. Started near a saddle point, where $f''$ is close to
  zero, the values of $f''(x_k)$ became smaller and smaller until the
  division by $f''(x_k)$ threw the iterate to about $x = -200$, where
  $f$ is about $10^(21)$. Started at another point, it found in four
  iterations a point with $abs(f') approx 10^(-10)$, which turned out
  to be a local maximum.

  So Newton's method is not safe. Bisection, with or without
  interpolation, always converges, because its interval shrinks. Newton's
  method can work wonderfully, or slowly, or it can diverge. It has
  excellent _local_ convergence, as the next theorem shows, but it is
  not _globally convergent_. A practical version must be _globalized_:
  safeguards, in the same spirit as for interpolation, prevent it from
  taking absurd steps until it is close enough to a minimum, where the
  fast local behavior takes over. We do not discuss globalization in
  one variable. When Newton's method is used for functions of many
  variables, we will obtain the globalization almost for free.

  === Local quadratic convergence

  The analysis uses Taylor's formula in a form that bounds the error of
  the first-order model.

  #lemma(title: "Taylor's formula with remainder")[
    Let $g in C^2$ on an interval that contains $x$ and $z$. Then there
    is a point $xi$ between $x$ and $z$ such that
    $ g(z) = g(x) + g'(x) (z - x) + 1 / 2 g''(xi) (z - x)^2. $
    <eq:ov-taylor>
  ] <lem:ov-taylor>

  The proof belongs to a calculus course and we omit it. In words: the
  error of the first-order model at $z$ is exactly the quadratic term,
  with the second derivative taken at some unknown point between $x$
  and $z$. When $z$ is close to $x$, the error is very small, because
  of the factor $(z - x)^2$.

  #theorem(title: "Local convergence of Newton's method")[
    Let $f in C^3$ on an open interval that contains a point $x^*$ with
    $f'(x^*) = 0$ and $f''(x^*) != 0$. Then there is an interval
    $[x^* - r, x^* + r]$, with $r > 0$, such that for every $x_0$ in it
    the iterates @eq:ov-newton are well defined, stay in the interval
    and converge to $x^*$, and for a constant $C$
    $ abs(x_(k+1) - x^*) <= C abs(x_k - x^*)^2 quad
      "for all" k. $ <eq:ov-newton-quadratic>
  ] <thm:ov-newton-local>

  The hypothesis $f''(x^*) != 0$ excludes saddle points like $0$ in
  @ex:ov-newton, but it allows both local minima ($f''(x^*) > 0$) and
  local maxima ($f''(x^*) < 0$): the theorem does not care whether we
  are minimizing.

  #proof[
    The idea is to write the new error as the error of the first-order
    model of $f'$, and to bound it with @lem:ov-taylor.

    _Constants._ Since $f''$ is continuous and $f''(x^*) != 0$, there
    is $rho > 0$ such that $abs(f''(x)) >= K_2 > 0$ on
    $J = [x^* - rho, x^* + rho]$ (for example
    $K_2 = abs(f''(x^*)) \/ 2$). Since $f'''$ is continuous, it is
    bounded on $J$: $abs(f'''(x)) <= K_1$ there. Set
    $C = K_1 \/ (2 K_2)$ and $r = min(rho, 1 \/ (2 C))$.

    _One step._ Let $x_k$ be in $[x^* - r, x^* + r]$. Then
    $f''(x_k) != 0$, so the step is defined. We subtract $x^*$ from both
    sides of @eq:ov-newton, and we add $f'(x^*)$, which is zero, to the
    numerator:
    $ x_(k+1) - x^* = x_k - x^* - f'(x_k) / f''(x_k)
      = (f'(x^*) - f'(x_k) - f''(x_k) (x^* - x_k)) / f''(x_k). $
    <nonum-eq>
    The numerator is the error made by the first-order model of $f'$
    at $x_k$ when it is used to predict $f'(x^*)$. By @lem:ov-taylor
    applied to $g = f'$ (which is $C^2$ because $f in C^3$), with
    $x = x_k$ and $z = x^*$, it equals
    $1 / 2 f'''(xi) (x^* - x_k)^2$ for some $xi$ between $x_k$ and
    $x^*$. This is where the third derivative enters, and why we need
    $f in C^3$. Since $xi$ and $x_k$ are in $J$,
    $ abs(x_(k+1) - x^*) = abs(f'''(xi)) / (2 abs(f''(x_k)))
      abs(x_k - x^*)^2 <= C abs(x_k - x^*)^2. $ <nonum-eq>

    _Convergence._ Since $abs(x_k - x^*) <= r <= 1 \/ (2 C)$, the
    bound gives
    $abs(x_(k+1) - x^*) <= C r abs(x_k - x^*)
    <= 1 / 2 abs(x_k - x^*)$. So $x_(k+1)$ is again in the interval,
    and by induction all iterates are, the bound
    @eq:ov-newton-quadratic holds for all $k$, and
    $abs(x_k - x^*) <= 2^(-k) abs(x_0 - x^*) -> 0$.
  ]

  The bound @eq:ov-newton-quadratic is quadratic convergence: if
  $C abs(x_k - x^*) approx 10^(-d)$, then
  $C abs(x_(k+1) - x^*) <= 10^(-2 d)$, so the number of correct digits
  doubles at every iteration. The proof also shows where things go
  wrong. The ratio $K_1 \/ (2 K_2)$ must stay bounded, so $f''$ must
  stay away from zero: near a point where $f'' = 0$ the method loses
  its guarantee. And the size $r$ of the good interval depends on
  constants that exist but are almost never computable in practice. So
  we know that a region of fast convergence exists around each
  minimum with $f'' > 0$, but in general we do not know how large it
  is.

  #important-box[
    Local methods can be very fast: bisection converges linearly,
    safeguarded interpolation superlinearly near the minimum, and
    Newton's method quadratically. But the fast rates are local: they
    hold only close enough to a stationary point where $f'' != 0$, and
    Newton's method without safeguards can diverge or converge to a
    maximum. Make sure you can derive @eq:ov-newton from the
    second-order model and explain each step of the proof of
    @thm:ov-newton-local, in particular the trick of adding
    $f'(x^*) = 0$.
  ]

  == Convexity and Global Optimization <sec:ov-convexity>

  A local method gives us, possibly very quickly, a local minimum. This
  local minimum can be an arbitrarily bad approximation of the global
  one, and Newton's method may even give a maximum. There is one case
  where this cannot happen: when $f$ has no local minima other than
  global ones. When does this happen?

  Suppose $f$ has two local minima $x_1 < x_2$, the second one better
  than the first. To go from $x_1$ to $x_2$, the function must first go
  up, because near $x_1$ every point is at least as high as $x_1$, and
  only later go down to $x_2$. So between them there is a local
  maximum. To exclude this, we can ask that at every stationary point
  the second derivative is positive, so that every stationary point is
  a local minimum (@thm:ov-second-order). A crude but effective way to
  obtain this is to ask that $f'' >= 0$ everywhere. Then $f'$ is
  non-decreasing, so the graph of $f'$ can only have one shape: it is
  negative, then possibly zero for a while, then positive for good. It
  can never become negative again after being positive.

  #proposition(title: "Stationary points of convex functions")[
    Let $f in C^2$ on $RR$ with $f''(x) >= 0$ for all $x$. Then every
    stationary point of $f$ is a global minimum. In particular, every
    local minimum of $f$ is a global minimum.
  ] <prop:ov-convex-1d>

  #proof[
    Since $f'' >= 0$, the derivative $f'$ is non-decreasing (by the
    mean value theorem, as in the proof of @thm:ov-second-order). Let
    $f'(overline(x)) = 0$. Then $f'(x) <= 0$ for $x < overline(x)$ and
    $f'(x) >= 0$ for $x > overline(x)$. So $f$ is non-increasing up to
    $overline(x)$ and non-decreasing after it, and
    $f(x) >= f(overline(x))$ for every $x$. The second statement
    follows because every local minimum is a stationary point
    (@thm:ov-first-order).
  ]

  A function with $f'' >= 0$ everywhere is called _convex_. For
  functions in $C^2$ of one variable this agrees with the general
  definition of @def:convex, which asks that the graph lies below its
  chords. For example, a quadratic function $a x^2 + b x + c$
  has $f'' = 2 a$, so it is convex when $a >= 0$. Convex functions
  need not be differentiable; we will meet such functions later. A
  simple example is $abs(x)$. For convex functions, local
  minimization and global minimization are the same thing, in any
  number of variables (@prop:mo-convex-local-global). So for convex
  functions the fast local methods of this chapter are also global
  methods.

  Convex functions are few compared with all functions, but there are
  many of them, and there are simple rules to build new ones. Some
  basic functions are convex: linear functions, and quadratic functions
  $1 / 2 x^T Q x + q^T x$ with $Q succ.eq 0$. Some operations preserve
  convexity: the sum of two convex functions is convex, and a convex
  function multiplied by a positive number is convex. Starting from
  the basic functions and applying the rules, we can build infinitely
  many functions that are guaranteed to be convex, and there is
  modeling software for convex optimization (for instance CVX) that is
  built on exactly these rules. We return to them in
  @sec:mv-convexity.

  === Global optimization with convex models

  When $f$ is not convex and we really want its global minimum on an
  interval $[x_(-), x_(+)]$, with a guarantee, we can split the
  interval into many small pieces as in grid search (@thm:ov-grid),
  but this is very expensive. Global optimization methods try to do
  better, again with the help of a model. This time the model $ell$
  must have two properties: it is _convex_, and it lies _below_ $f$,
  $ell(x) <= f(x)$ on the interval. How to build such a model, and
  build it well, is the difficult part, and we do not discuss it: we
  assume that someone does it for us.

  Since $ell$ is convex (and differentiable), we can minimize it
  quickly with a local method, and the local minimum $overline(x)$
  that we find is a global minimum of $ell$. The value
  $ell(overline(x))$ is a number of a new kind: a _lower bound_ on the
  optimal value, $ell(overline(x)) <= f^*$, because $ell$ lies below
  $f$ everywhere and $ell(overline(x))$ is the smallest value of $ell$.
  We can also evaluate $f(overline(x))$, which is an _upper bound_,
  $f^* <= f(overline(x))$, like the value of every feasible point. So
  now $f^*$ is trapped between two known numbers:
  $ ell(overline(x)) <= f^* <= f(overline(x)). $ <eq:ov-bounds>
  If the gap $f(overline(x)) - ell(overline(x))$ is small, we stop:
  $overline(x)$ is an $epsilon$-optimal solution with
  $epsilon = f(overline(x)) - ell(overline(x))$ (@def:epsilon-optimal),
  and we know it, which no local method can say.

  #figure(diagram(plot.plot(..fig-plot-style, x-label: $x$,
    y-label: $y$, x-min: 0.45, x-max: 2.55, y-min: -2.4, y-max: 2.5,
    x-tick-step: 0.5, y-tick-step: 1, legend: none, {
      plot.add(domain: (0.5, 2.5), samples: 100, ov-poly,
        style: (stroke: fig-colors.primary + 1pt))
      plot.add(domain: (0.5, 2.5), samples: 100,
        x => ov-poly(x) + 1.5841 * (x - 0.5) * (x - 2.5),
        style: (stroke: fig-colors.secondary + 1pt))
      plot.add(((0.45, -2.0848), (2.55, -2.0848)),
        style: (stroke: (paint: fig-colors.secondary, dash: "dashed")))
      plot.add(((0.45, -0.7127), (2.55, -0.7127)),
        style: (stroke: (paint: fig-colors.primary, dash: "dashed")))
      plot.add(((1.8658, -2.0848),), mark: "o", mark-size: 0.15,
        style: (stroke: none), mark-style: (fill: fig-colors.secondary,
          stroke: fig-colors.secondary))
      plot.add(((1.8658, -0.7127),), mark: "o", mark-size: 0.15,
        style: (stroke: none), mark-style: (fill: fig-colors.primary,
          stroke: fig-colors.primary))
    })), caption: [A convex model below a non-convex function. The
  function $f$ (blue) is the polynomial of @ex:ov-poly on
  $[0.5, 2.5]$; the convex model $ell$ (red) lies below it. The
  minimum of $ell$ gives a lower bound $-2.08$ on $f^*$ (lower dashed
  line); the value of $f$ at the same point gives an upper bound
  $-0.71$ (upper dashed line). The true optimal value, $-0.8$, lies
  between the two. This model was built as
  $ell(x) = f(x) + 1.5841 (x - 0.5)(x - 2.5)$, one simple way to
  obtain a convex function below $f$.#extra]) <fig:ov-lower-model>

  Usually the gap is not small, because a single convex model of a
  complicated function on a large interval is a poor model
  (@fig:ov-lower-model). Then we split the interval into a few pieces,
  chosen cleverly rather than many pieces chosen blindly, and we treat
  each piece separately; the global minimum is the best of the minima
  over the pieces. On each piece we build a new convex model that only
  has to lie below $f$ on that piece. On a smaller interval the model
  can be much closer to $f$, so the bounds are tighter. Two things can
  then happen on a piece. If its lower and upper bounds are close
  enough, we have solved the problem on that piece. If its lower bound
  is larger than the best value of $f$ found so far on any other piece,
  then no point of this piece can be better than that point, and we
  discard the whole piece without looking at it any further. Otherwise
  we split the piece again. This scheme is called _branch and bound_.#extra

  When things go well, a few splits are enough to prove that a point
  is $epsilon$-optimal. In the worst case, however, the method keeps
  splitting until the pieces are as small as in grid search, so it is
  not efficient in the worst case: its cost grows like that of grid
  search, and in many variables it grows exponentially. In practice its
  speed depends on the function. If $f$ is almost convex, with small
  oscillations, the method usually works well. If $f$ goes up and down
  all the time, with many deep valleys of similar depth, it struggles,
  because it is hard to prove that one low point is better than all the
  others.

  We will not discuss global optimization further, but two of its
  ideas will stay with us: the use of a model, and convexity. For a
  large part of what follows, the functions and problems will be
  convex, because for them local optimization is efficient and is the
  same as global optimization. For non-convex problems we will use
  local methods anyway, and accept a local minimum. Minimization in one
  variable will also come back, as a building block of the methods for
  many variables.

  #important-box[
    Convexity is the most valuable property an optimization problem can
    have. For a convex function every local minimum is global, so the
    fast local methods solve the global problem. For a function of one
    variable in $C^2$, convexity means $f'' >= 0$ everywhere, and then
    every stationary point is a global minimum (@prop:ov-convex-1d).
    For non-convex functions, global optimization is possible with
    convex models that give lower bounds, but it can be very expensive.
  ]
]
