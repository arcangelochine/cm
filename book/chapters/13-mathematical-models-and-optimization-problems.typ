#import "../lib.typ": *

#let chapter-abstract = [
  This chapter opens the optimization part of the book. It explains
  why we build mathematical models and why fitting a model to data
  leads to an optimization problem. It fixes the vocabulary: level
  sets, objective, feasible set and constraints, optimal value and
  optimal solutions, simple reformulations, and the ways in which a
  minimum can fail to exist. It explains why an objective must return
  a single number, and how problems with several conflicting
  objectives are reduced to one. Since computers work in finite
  precision, and since no algorithm can minimize an adversarial
  function, we look for $epsilon$-optimal solutions, measured by an
  absolute or relative gap. Four examples show the range of problems
  we meet: linear estimation, low-rank approximation, support vector
  machines and clustering, the last one a hard non-convex problem
  solved only approximately by $k$-means. The chapter ends with the
  main themes of what follows: convex problems are easy and others
  hard, size makes efficiency essential, and an algorithm needs a way
  to recognize an optimal solution.
]

#chapter(
  title: "Mathematical Models and Optimization Problems",
  abstract: chapter-abstract,
  toc: true,
)[
  == Mathematical Models <sec:mo-models>

  The world produces far more data than we can work with directly. To
  understand a phenomenon, to predict it or to control it, we replace
  it by something smaller that we can handle: a _mathematical model_.
  The word itself says this. It comes from the Latin _modulus_, a small
  _modus_, and _modus_ means measure: a model is something small and
  measurable, something we can work with.

  Models are used before anything expensive is built. The dome of the
  cathedral of Florence, designed by Brunelleschi, was not built by
  trial and error, hoping that it would not fall: its builders argued
  with computations that it would stand. In the same way, nobody
  starts building a bridge, a plane or a car without being almost
  sure, from a model, that it will work. Mathematics lets us study
  what happens to the model before the real object exists.

  A good model has three qualities. It is _accurate_: it describes
  the object well. It is _computable_: we can actually carry out
  computations with it. A very detailed model, with many variables and
  a formulation so complicated that nothing can be computed from it,
  is useless. Finally, it is _general_: it applies to many settings,
  for example to every dome of a certain kind and not only to one.
  Some models lead to problems that are too difficult to solve, others
  to problems that we can solve; this book concentrates on the second
  kind, and starts from the simplest ones, the linear models.

  There are two different ways to build a model. In the _analytic_
  approach we start from knowledge of the object. To model a plane, we
  describe the wings in one way, the tail in another and the airflow
  in a third, and then we combine the pieces. In the _data-driven_
  approach we start from measurements. Suppose that we have the
  temperature of a city measured since 1980. It goes up in summer and
  down in winter, and it may slowly grow over the years. We can try to
  describe the data by a sine wave (for the seasons) plus a straight
  line (for the long-term trend).

  Both kinds of model contain _parameters_: numbers that the model
  leaves free, such as the slope of the line or the height of the sine
  wave. In an analytic model the parameters are chosen from knowledge
  of the object. In a data-driven model they are _fitted_: we choose
  the values for which the model agrees best with the data. Fitting is
  at the heart of machine learning, and, as the following sections
  show, it is an optimization problem.

  #important-box[
    A model is not reality. It approximates reality, and it is never
    exact. After solving the mathematical problem, we must go back to
    where the problem came from and ask whether its solution really
    describes what happens.
  ]

  == Optimization Problems <sec:mo-optimization-problems>

  All the examples of this chapter end with the same kind of question:
  among many possible choices, which one is the best? This is an
  optimization problem. To discuss the examples precisely, we fix the
  vocabulary now. The definitions may look obvious, but everything
  that follows builds on them, and they let us say exactly what it
  means to solve a problem.

  We start from a function $f: RR^n -> RR$. Its _graph_ is the set of
  all pairs $(x, f(x))$, and its _image_ is the set of all the values
  $f(x)$ that it takes, without caring which input produced them. In
  pictures we use $n = 1$, so that the graph is a curve in the plane;
  the definitions are the same for every $n$. One more notion will be
  used again and again.

  #definition(title: "Level set, sublevel set")[
    Let $f: RR^n -> RR$ and $v in RR$. The _level set_ and the
    _sublevel set_ of $f$ at $v$ are
    $ L(f, v) = {x in RR^n : f(x) = v}, quad
      S(f, v) = {x in RR^n : f(x) <= v}. $ <nonum-eq>
  ] <def:level-set>

  For $n = 1$ the level set is easy to find: draw the horizontal line
  at height $v$, and take the points where it meets the graph
  (@fig:mo-optimal-set). The level set at $v = 0$ is the set of the
  _roots_ of $f$.

  #definition(title: "Optimization problem")[
    An _optimization problem_ asks to find
    $ f^* = min_(x in X) f(x), $ <eq:mo-problem>
    where $x in RR^n$ is the vector of _variables_, the function
    $f: RR^n -> RR$ is the _objective function_ and the set
    $X subset.eq RR^n$ is the _feasible set_ (or _feasible region_);
    its points are called _feasible_, and the points outside $X$
    _infeasible_. A feasible point $x^*$ such that $f(x^*) <= f(x)$
    for every $x in X$ is an _optimal solution_ (or _global minimum_),
    and $f^* = f(x^*)$ is the _optimal value_. The problem is
    _unconstrained_ if $X = RR^n$ and _constrained_ otherwise; in the
    constrained case, $X$ is usually described by _constraints_, that
    is, equations and inequalities that $x$ must satisfy.
  ] <def:optimization-problem>

  The optimal value can be read from the picture. Imagine a horizontal
  line that starts very high and moves down. As long as it meets the
  graph of $f$ above some feasible point, the level set at its height
  contains feasible points. The last height at which this happens is
  $f^*$. In other words, the optimal value is the smallest element of
  the image $f(X) = {f(x) : x in X}$, or the smallest $v$ for which
  $L(f, v) inter X$ is not empty.

  Two facts about this definition matter. First, the optimal value is
  a single real number, and it is unique if it exists (we discuss
  below when it does not exist). Second, optimal solutions need not be
  unique. The set of all optimal solutions,
  $ X^* = {x in X : f(x) = f^*} = L(f, f^*) inter X, $ <nonum-eq>
  may contain one point, several points or infinitely many, as in
  @fig:mo-optimal-set. This is why we write
  $ x^* in argmin_(x in X) f(x) $ <nonum-eq>
  with the symbol $in$ and not $=$: the notation $argmin$ (the
  _argument_ that gives the minimum) denotes the whole set $X^*$.

  #let mo-fopt(x) = if x <= 2 * calc.pi { (1 - calc.cos(x)) / 2 } else if (
    x <= 2 * calc.pi + 1.5) { 0 } else { (1 - calc.cos(x - 1.5)) / 2 }
  #figure(diagram(plot.plot(..fig-plot-style, x-label: $x$,
    y-label: $f(x)$, x-min: -2, x-max: 10.4, y-min: -0.15, y-max: 1.6,
    legend: "inner-north", {
      plot.add(domain: (-2, 10.38), samples: 200, mo-fopt,
        style: (stroke: fig-colors.primary + 1pt), label: $f$)
      plot.add(((-2, 0.75), (10.38, 0.75)),
        style: (stroke: (paint: fig-colors.muted, dash: "dashed")))
      plot.add(((2.0944, 0.75), (4.1888, 0.75), (9.8776, 0.75)),
        mark: "o", mark-size: 0.12, style: (stroke: none),
        mark-style: (fill: fig-colors.secondary,
          stroke: fig-colors.secondary), label: $L(f, 0.75)$)
      plot.add(((7.7832, 0), (6.2832, 0)),
        style: (stroke: fig-colors.tertiary + 2pt))
      plot.add(((0, 0),), mark: "o", mark-size: 0.12,
        style: (stroke: none), mark-style: (fill: fig-colors.tertiary,
          stroke: fig-colors.tertiary), label: $X^*$)
    })), caption: [A function with optimal value $f^* = 0$. The dashed
    line at height $v = 0.75$ meets the graph in three points: they
    form the level set $L(f, 0.75)$. The optimal set $X^*$ consists of
    the isolated point $x = 0$ and of the whole flat segment
    $[2 pi, 2 pi + 1.5]$: every point of $X^*$ is an optimal
    solution.]) <fig:mo-optimal-set>

  So "find the optimal solution" is an ambiguous request: which one?
  We remove the ambiguity in the simplest way. _Solving_ an
  optimization problem means finding the optimal value $f^*$ and _one_
  optimal solution, any of them. There is no reason to prefer one
  optimal solution to another: the objective function was designed by
  someone who wants it minimized, and we have no other information
  that could help us choose.

  #important-box[
    The optimal value $f^*$ of a problem is unique, if it exists; the
    optimal solutions may be many. Solving a problem means finding
    $f^*$ and one element of $X^* = argmin_(x in X) f(x)$, it does not
    matter which.
  ]

  === Simple reformulations

  The same problem can be written in many ways. Transforming a problem
  into a different one that has the same solutions, or solutions from
  which the original ones are easily recovered, is called a
  _reformulation_. It is one of the most powerful ideas of
  optimization; @sec:mo-kmeans uses a non-trivial one. Three
  reformulations are so simple that we will use them without comment.

  First, maximization needs no separate theory. Maximizing $f$ is the
  same as minimizing $-f$: the points where $-f$ is smallest are
  exactly the points where $f$ is largest. Only the optimal value
  changes sign, so
  $ max_(x in X) f(x) = -min_(x in X) (-f(x)), quad
    argmax_(x in X) f(x) = argmin_(x in X) (-f(x)). $ <eq:mo-max-min>
  Two sign changes are needed: one on the function and one on the
  optimal value. Because of @eq:mo-max-min, we always write our
  problems as minimization problems. This does not mean that
  minimizing $f$ and maximizing the same $f$ are the same thing: they
  are completely different problems.

  #example(title: "Two sign changes")[
    Let $f(x) = x^2 + 1$ on $RR$. Its minimum is at $x^* = 0$, with
    optimal value $f^* = 1$. The function $-f(x) = -x^2 - 1$ has its
    maximum at the same point $x = 0$, but the maximum value is $-1$.
    To recover $f^* = 1$ we must change the sign once more:
    $min f = -max(-f) = -(-1) = 1$.
  ] <ex:mo-max-min>

  Second, adding a constant $d$ to the objective moves its graph up or
  down by $d$. The optimal solutions do not move, and the optimal value
  becomes $f^* + d$. So we may drop constants from the objective while
  we look for $x^*$. Third, multiplying the objective by a constant
  $c > 0$ stretches or compresses its graph vertically. Again the
  optimal solutions do not move, and the optimal value becomes
  $c f^*$. (A negative factor first flips the graph upside down, which
  turns minima into maxima, and then scales it.) In formulas, for every
  $c > 0$ and $d in RR$,
  $ argmin_(x in X) (c f(x) + d) = argmin_(x in X) f(x). $ <nonum-eq>

  === Constraints

  In an unconstrained problem every point of $RR^n$ is allowed. In a
  constrained problem we may look at $f$ only on the feasible set $X$:
  the points outside $X$ do not count, even where $f$ is smaller.
  Since $f(X)$ is a subset of the whole image of $f$, its smallest
  element cannot be smaller: the optimal value of a constrained
  problem is never smaller, and usually larger, than the optimal value
  of the same objective without constraints.

  Sometimes constraints change nothing. If $X$ contains at least one
  optimal solution of the unconstrained problem, the constrained and
  the unconstrained problems have the same optimal value, and every
  unconstrained optimal solution that lies in $X$ solves the
  constrained problem. The constraints may remove some optimal
  solutions, but since any optimal solution is as good as any other,
  the two problems are the same for us as long as one optimal solution
  survives. Constrained problems are much harder than unconstrained
  ones. For this reason most of this part of the book is about
  unconstrained problems, and general constraints return only in its
  last chapters.

  How do we describe $X$? A general subset of $RR^n$ can be extremely
  complicated: think of a fractal, where moving a tiny bit from a
  point of the set may lead out of it. We keep sets simple by defining
  them through simple functions. Given $g: RR^n -> RR$, an _equality
  constraint_ $g(x) = 0$ asks $x$ to lie in the level set $L(g, 0)$,
  and an _inequality constraint_ $g(x) <= 0$ asks $x$ to lie in the
  sublevel set $S(g, 0)$. The right-hand side $0$ is no restriction: a
  constraint $g(x) <= v$ is the same as $g(x) - v <= 0$, and a
  constraint $g(x) >= 0$ is the same as $-g(x) <= 0$. One simple
  function is rarely enough to describe a useful set, so the feasible
  set is usually the intersection of several constraints,
  $ X = {x in RR^n : g_i (x) <= 0, quad i = 1, dots, m}, $
    <eq:mo-constraints>
  possibly together with some equality constraints. Inequality
  constraints are usually easier to work with. A level set tends to be
  thin (for $n = 1$, often a few isolated points, as in
  @fig:mo-optimal-set), while a sublevel set tends to be a thick region
  in which an algorithm can move.

  The simplest constraints involve the variables directly. For
  $n = 1$, the constraint $x - x_(+) <= 0$ is the _bound_ $x <= x_(+)$, and
  similarly $x_(-) - x <= 0$ is the bound $x >= x_(-)$. The two bounds
  together form a _box constraint_ $x_(-) <= x <= x_(+)$, that is,
  $x in [x_(-), x_(+)]$. In $RR^n$ the bounds $x_(-), x_(+) in RR^n$ apply to
  each component.#extra Boxes are the only constraints that we will use
  before the chapters on constrained optimization
  (@sec:lq-linear).

  === When the minimum does not exist

  An optimization problem may have no optimal solution, for two
  different reasons. The first is that $f$ is _unbounded below_ on
  $X$: its values decrease without limit. For $f(x) = x$ on $RR$,
  whatever value we name, say $-10^24$, the point $x = -10^24 - 1$
  does better. We then write $f^* = -infinity$. In applications this
  usually means that the model is wrong, since nothing in reality is
  infinite; mathematically, however, it is a legitimate answer. So
  the answer to an optimization problem is of one of two kinds: either
  "here is an optimal solution", or "there is none, because there are
  feasible points as good as we like". In machine learning the
  objective is usually a loss function, which is bounded below by $0$:
  a model that fits the data perfectly has loss $0$, and the terms
  added to the loss are usually nonnegative. Unless we say otherwise,
  we will assume that our problems are bounded below.

  The second reason is subtler: $f$ is bounded below, but no feasible
  point attains the bound. The function $f(x) = e^x$ on $RR$ takes
  values as close to $0$ as we like, but never the value $0$. A
  discontinuous function can do the same at a finite point: the
  function equal to $abs(x - 1)$ for $x != 1$ and to $1$ at $x = 1$
  approaches $0$ as $x$ approaches $1$, but jumps away exactly there.
  In both cases the largest number that is below every value $f(x)$,
  $x in X$, is $0$. It is called the _infimum_ of $f$ over $X$ and is
  written $inf_(x in X) f(x)$. The infimum always exists if we allow
  the values $-infinity$ and $+infinity$ (the _extended real numbers_
  $RR union {-infinity, +infinity}$; by convention, the infimum over
  the empty set is $+infinity$ and the supremum over it is
  $-infinity$). So an infeasible problem, one with $X$ empty, has
  $f^* = +infinity$.#extra The minimum exists only when the infimum is
  attained at some feasible point. When it is not attained, we still
  call the infimum the optimal value $f^*$, but there is no optimal
  solution. We will not insist on the difference between infimum and
  minimum: on a computer it disappears, as @sec:mo-approximate
  explains.

  === Local minima

  Finding a global minimum can be very hard, because an algorithm
  usually only sees what happens near its current point. A point that
  is the best in its neighborhood, but not overall, is a local
  minimum.

  #definition(title: "Local minimum")[
    A feasible point $overline(x)$ is a _local minimum_ of
    @eq:mo-problem if there is a radius $epsilon > 0$ such that
    $f(overline(x)) <= f(x)$ for every feasible $x$ with
    $norm(x - overline(x)) <= epsilon$.
  ] <def:local-minimum>

  Every global minimum is a local minimum, but the converse is false,
  as @fig:mo-local-global shows. A method that only moves downhill
  from its current point can stop at a local minimum and never see
  the better one. @sec:ov-local explains why, in spite of this, local
  minima are what optimization algorithms look for.

  #figure(diagram(plot.plot(..fig-plot-style, x-label: $x$,
    y-label: $f(x)$, x-min: -2.1, x-max: 2.1, y-min: -4, y-max: 4, {
      plot.add(domain: (-2.05, 2.05), samples: 100,
        x => calc.pow(x, 4) - 3 * x * x + x,
        style: (stroke: fig-colors.primary + 1pt))
      plot.add(((-1.3008, -3.5139),), mark: "o", mark-size: 0.14,
        style: (stroke: none), mark-style: (fill: fig-colors.secondary,
          stroke: fig-colors.secondary), label: [global minimum])
      plot.add(((1.1309, -1.0702),), mark: "o", mark-size: 0.14,
        style: (stroke: none), mark-style: (fill: fig-colors.tertiary,
          stroke: fig-colors.tertiary), label: [local minimum])
    })), caption: [The function $f(x) = x^4 - 3 x^2 + x$ on $RR$ has a
    global minimum at $x approx -1.30$, with $f approx -3.51$, and a
    local minimum at $x approx 1.13$, with $f approx -1.07$. Near the
    local minimum every point is higher, so a method that only goes
    downhill cannot leave it.]) <fig:mo-local-global>

  == Problems with Several Objectives <sec:mo-multi-objective>

  In @def:optimization-problem the objective function has many inputs
  but only one output: a single real number. This may look like a
  strong limitation. Many models, neural networks for instance, produce
  several outputs, so why not allow an objective with several outputs
  too? The answer comes from the role of the objective. Its only job is
  to compare candidate solutions: given two points $x'$ and $x''$, it
  must tell us which one is better. It does so by attaching a number
  to each point and comparing the two numbers.

  This works because the real numbers are _totally ordered_: for any
  two real numbers, one is smaller than or equal to the other. Vectors
  of $RR^k$ with $k > 1$ have no such order. Take two vectors of
  quality measures, one for each candidate. If the first vector is
  better in every component, the first candidate is clearly better. But
  very often the first vector is better in some components and worse in
  others, and then the two candidates cannot be compared. This is not a
  mathematical accident; it is a fact of life. When you buy a car, you
  look at its price, its number of seats, its fuel consumption and how
  much you like it, and the car that is best in one respect is rarely
  the best in all the others. In machine learning, we want a model that
  fits the data well and, at the same time, is simple; the two goals
  pull in opposite directions, and a compromise is needed.

  #example(title: "Portfolio selection")[
    An investor can divide a sum of money among several financial
    instruments, such as government bonds, shares and cryptocurrencies;
    a particular division is called a _portfolio_. Each portfolio comes
    with two numbers. The first is its _expected return_: how much
    money it is expected to earn over a given time horizon, which we
    want to maximize. The second is its _risk_: roughly, how likely it
    is that the actual return is much lower than expected, which we
    want to minimize. (There are several precise ways of measuring
    risk; we do not need them here.) The two goals conflict. Stable
    government bonds give an almost certain but small return, for
    example slightly more than 1% over three years; a volatile
    cryptocurrency may multiply the investment by thirty in a year, or
    lose almost all of it. As a rule, the instruments with the highest
    return are also those with the highest risk.
  ] <ex:mo-portfolio>

  Picture each available portfolio as a point in the plane, with its
  risk on the horizontal axis and its return on the vertical axis, as
  in @fig:mo-pareto. We cannot say which portfolio the investor should
  choose. We can only say which ones they should _not_ choose: those
  for which another portfolio has a smaller (or equal) risk and a
  larger (or equal) return.

  #definition(title: "Dominance, Pareto frontier")[
    Consider $k >= 2$ objectives $f_1, dots, f_k: RR^n -> RR$, all to be
    minimized over a feasible set $X$. A point $y in X$ _dominates_ a
    point $x in X$ if $f_i (y) <= f_i (x)$ for every $i$, with strict
    inequality for at least one $i$. A feasible point that is not
    dominated by any other feasible point is _Pareto optimal_, and the
    set of the values $(f_1 (x), dots, f_k (x))$ of all Pareto optimal
    points is the _Pareto frontier_.
  ] <def:pareto>

  To fit portfolio selection into this definition, we minimize
  $f_1 = $ risk and $f_2 = -$return, using the reformulation
  $max f = -min(-f)$ of @sec:mo-optimization-problems.

  #figure(diagram(length: 1.1cm, {
    import cetz.draw: *
    let nd = ((0.5, 1.0), (1.0, 2.2), (1.6, 3.2), (2.4, 4.0),
      (3.3, 4.6), (4.2, 4.9))
    let dom = ((1.4, 1.6), (2.2, 2.5), (3.8, 2.8), (2.8, 1.7),
      (4.0, 4.0), (1.9, 1.2), (3.5, 4.2))
    rect((0, 3.4), (3.0, 5.4), fill: fig-fill(fig-colors.tertiary),
      stroke: none)
    fig-axes((0, 0), (5, 5.6), labels: ([risk], [return]))
    line(..nd, stroke: (paint: fig-colors.primary, dash: "dashed"))
    for p in nd { fig-point(p, color: fig-colors.primary) }
    for p in dom { fig-point(p, color: fig-colors.secondary) }
    fig-point((3.0, 3.4), color: fig-colors.secondary,
      label: text(fill: fig-colors.secondary, $x$),
      label-anchor: "north-west")
    fig-point((2.4, 4.0), color: fig-colors.primary,
      label: text(fill: fig-colors.primary, $y$),
      label-anchor: "south-east")
  }), caption: [Each dot is a portfolio, placed by its risk and its
  return. The portfolio $y$ has a smaller risk and a larger return than
  $x$, so it dominates $x$: every portfolio in the shaded region would
  dominate $x$. The dominated portfolios are drawn in the second color.
  The non-dominated ones, joined by the dashed line, form the Pareto
  frontier: moving along it, more return always costs more
  risk.]) <fig:mo-pareto>

  Which Pareto optimal portfolio to choose depends on the investor's
  attitude to risk. A young person investing a small amount of money
  that they will not need for many years may accept a high risk in
  exchange for a high expected return. A person close to retirement,
  who will live on that money, prefers a small but nearly certain
  return. Both choices are reasonable, and no mathematical argument can
  decide between them. (For this reason, financial advisers are usually
  required to ask their clients about their attitude to risk.)

  For optimization this is a real problem: we want to compute _the_
  answer, and a multi-objective problem does not have one. The standard
  way out is to let the person who owns the problem make the choice
  first, and turn the problem into one with a single objective. There
  are two common ways to do this, for two objectives $f_1$ and $f_2$ to
  be minimized.

  The first is _scalarization_. We choose a weight $alpha > 0$ and
  minimize the single objective
  $ min_(x in X) f_1 (x) + alpha f_2 (x). $ <eq:mo-scalarization>
  The weight converts the unit of measure of $f_2$ into that of $f_1$:
  it says how much one unit of $f_2$ is worth in units of $f_1$, like
  an exchange rate between pears and bananas. In finance, this is the
  idea behind a _risk-adjusted return_.

  The second is _budgeting_. We choose a budget $beta$ for one of the
  objectives, turn it into a constraint, and minimize the other:
  $ min_(x in X) {f_1 (x) : f_2 (x) <= beta_2}
    quad "or" quad
    min_(x in X) {f_2 (x) : f_1 (x) <= beta_1}. $ <eq:mo-budgeting>
  For the investor, the first form means "the smallest risk with at
  least a given return", and the second "the largest return with at
  most a given risk".

  By sweeping the weight $alpha$, or the budget $beta_1$ or $beta_2$,
  over all possible values, we move along the Pareto frontier: each
  value gives one point of the frontier, and, roughly speaking, all the
  points of the frontier are obtained in this way. Making this precise
  needs some care. One direction is easy: if $x^*$ minimizes
  @eq:mo-scalarization with $alpha > 0$, then $x^*$ is Pareto optimal.
  Indeed, if some feasible $y$ dominated $x^*$, then $f_1 (y) <= f_1
  (x^*)$ and $f_2 (y) <= f_2 (x^*)$ with at least one strict
  inequality, so $f_1 (y) + alpha f_2 (y) < f_1 (x^*) + alpha f_2
  (x^*)$, which contradicts the optimality of $x^*$.#extra The converse
  fails in general: when the frontier is not convex, some of its points
  are not the minimum of @eq:mo-scalarization for any $alpha$, while
  budgeting can still reach them.#extra

  The same compromise appears throughout machine learning. A training
  problem typically minimizes a loss, which measures how badly the
  model fits the data, plus a parameter $lambda > 0$ times a measure of
  the complexity of the model: this is a scalarization of two
  objectives. Tikhonov regularization (@def:tikhonov) is an example,
  with the residual $norm(A x - b)_2^2$ and the size $norm(x)_2^2$ as
  the two objectives.#extra Choosing $lambda$ is hard, and in practice
  it is done by trying many values and comparing the results, for
  instance with $k$-fold cross-validation and a grid search over
  $lambda$. Part of the difficulty is precisely that it is a choice
  between two incomparable goals.

  #important-box[
    An objective function must return a single real number, because
    only real numbers can always be compared. A problem with several
    conflicting objectives has no single best solution, only a Pareto
    frontier of non-dominated ones. Before optimizing, it must be turned
    into a single-objective problem, by scalarization (a weighted sum)
    or by budgeting (all objectives but one become constraints). From
    now on, every objective function returns one real number.
  ]

  == Linear Estimation <sec:mo-linear-estimation>

  Our first example is the simplest data-driven model. A phenomenon
  is measured by a number $y$, which is believed to depend on an input
  $t$: for example, the average temperature $y$ of a year depends on
  the year $t$. We have $m$ observations
  $(t_1, y_1), dots, (t_m, y_m)$, and the points look roughly like a
  line. So we try the simplest model, a line:
  $ y approx c_1 t + c_2. $ <nonum-eq>
  The slope $c_1$ and the intercept $c_2$ are the parameters to fit.
  In general no line passes through all the points, but some lines are
  clearly better than others: a nearly flat line through the cloud of
  points of @fig:mo-line-fit is worse than a line that follows their
  trend. To compare lines, we measure the error of the line on each
  observation, $c_1 t_i + c_2 - y_i$, and we choose the line that
  minimizes the sum of the squared errors:
  $ min_(c in RR^2) sum_(i=1)^m (c_1 t_i + c_2 - y_i)^2
    = min_(c in RR^2) norm(V c - y)_2^2,
    quad V = mat(t_1, 1; dots.v, dots.v; t_m, 1). $ <eq:mo-line-fit>
  This is a linear least squares problem, studied in
  @sec:lsq-problem. In the language of machine learning, the sum of
  squared errors is the _loss function_ that the fitting minimizes.
  This problem is easy: its solution has a closed formula, given by
  the normal equations $V^T V c = V^T y$ (@thm:normal-equations),
  and it can be computed stably with the QR factorization
  (@sec:lsq-qr).

  #example(title: "Fitting a line", extra: true)[
    Take the $m = 8$ observations $t_i = i$ for $i = 1, dots, 8$, with
    $ y = (2.1, 2.9, 2.6, 4.2, 4.0, 5.3, 5.1, 6.4). $ <nonum-eq>
    Solving @eq:mo-line-fit gives $c_1 approx 0.583$ and
    $c_2 = 1.45$, with a sum of squared errors of about $1.14$. The
    horizontal line at the mean value $y = 4.075$ has a sum of squared
    errors of about $15.4$, more than ten times larger.
  ] <ex:mo-line-fit>

  #let lf-t = (1, 2, 3, 4, 5, 6, 7, 8)
  #let lf-y = (2.1, 2.9, 2.6, 4.2, 4.0, 5.3, 5.1, 6.4)
  #figure(diagram(plot.plot(..fig-plot-style, x-label: $t$,
    y-label: $y$, x-min: 0, x-max: 9, y-min: 0, y-max: 7,
    legend: "inner-south-east", {
      plot.add(domain: (0.5, 8.5), samples: 2,
        t => 0.58333 * t + 1.45,
        style: (stroke: fig-colors.primary + 1pt), label: [best line])
      plot.add(((0.5, 4.075), (8.5, 4.075)),
        style: (stroke: (paint: fig-colors.secondary, dash: "dashed")),
        label: [flat line])
      plot.add(lf-t.zip(lf-y), mark: "o", mark-size: 0.12,
        style: (stroke: none), mark-style: (fill: black, stroke: black))
    })), caption: [Linear estimation (@ex:mo-line-fit). No line passes
    through all eight observations. The least squares line (solid)
    follows their trend, with a sum of squared errors of about $1.14$;
    the flat line at the mean value (dashed) has a sum of about
    $15.4$.]) <fig:mo-line-fit>

  The same idea works when $y$ depends on several inputs collected in
  a vector $a in RR^n$: the model $y approx a^T c$ is again linear in
  the parameters $c$, and fitting it is again a least squares problem
  (see @ex:lsq-salary). When a line is clearly not enough, we may want
  a more complicated model. Sometimes the new model is still linear in
  its parameters, and then we are back to linear estimation: a
  polynomial of any degree is an example (@ex:lsq-polyfit). Sometimes
  it is not, and we get a _nonlinear estimation_ problem. For instance,
  the seasonal model $y approx c_1 sin(t + c_2)$ is nonlinear in the
  phase $c_2$, but the identity
  $c_1 sin(t + c_2) = (c_1 cos c_2) sin t + (c_1 sin c_2) cos t$
  turns it into a model that is linear in the two new parameters
  $c_1 cos c_2$ and $c_1 sin c_2$. A model such as
  $y approx sin(c_1 t)$, with an unknown frequency, cannot be
  rewritten in this way.#extra

  == Low-Rank Approximation <sec:mo-low-rank>

  The second example concerns a large matrix $M in RR^(m times n)$ that
  describes a phenomenon depending on pairs of objects. A famous case
  is the "Netflix matrix": each row corresponds to a user, each column
  to a movie, and the entry $(i, j)$ is the rating that user $i$ gave
  to movie $j$. Since there are many users and many movies, this
  matrix is huge.

  To compress this information, we look for two much smaller matrices
  $A in RR^(m times k)$, with few columns, and $B in RR^(k times n)$,
  with few rows, such that
  $ M approx A B. $ <nonum-eq>
  Storing $M$ requires $m n$ numbers, while storing $A$ and $B$
  requires $k (m + n)$ numbers. When $k$ is much smaller than $m$ and
  $n$, this is a huge saving. Operations become cheaper too: computing
  $(A B) x = A (B x)$ costs about $2 k (m + n)$ flops instead of the
  $2 m n$ flops of a product with $M$ (@prop:cost-matvec).#extra The
  product $A B$ has rank at most $k$ (@prop:rank-product), and every
  matrix of rank at most $k$ can be written in this form, so the
  problem is to find the matrix of rank at most $k$ closest to $M$.
  Measuring the distance with a matrix norm, we get the optimization
  problem
  $ min_(A in RR^(m times k), B in RR^(k times n)) norm(M - A B)_F.
  $ <eq:mo-low-rank>
  This problem, too, is easy: by the Eckart--Young theorem
  (@thm:eckart-young), an optimal solution comes from the truncated
  SVD, $A = U_k Sigma_k$ and $B = V_k^T$ (@sec:mn-low-rank). Low-rank
  approximation has many applications, for example in model order
  reduction and in neural networks.

  A classical illustration is image compression (see also
  @sec:mn-applications). A grayscale image is a matrix whose entries
  are the brightness of the pixels. Take an image of $512 times 512$
  pixels, whose matrix has rank $512$. Its best rank-$1$ approximation
  does not resemble the image at all; with rank $10$ the image is
  already recognizable; with rank $50$ it is almost indistinguishable
  from the original. The rank-$50$ approximation is the product of a
  $512 times 50$ and a $50 times 512$ matrix, $51 thin 200$ numbers
  instead of $262 thin 144$: about one fifth. Real image formats use
  more sophisticated methods, but this example shows low-rank
  approximation at work.

  In the real Netflix problem most entries of $M$ are unknown, because
  each user rates only a few movies, and the goal is to predict the
  missing ratings. The error is then measured only on the known
  entries, and the truncated SVD no longer solves the problem
  directly. This variant is called _matrix completion_.#extra

  This example shows two themes that run through the whole book. The
  first is _efficiency_. A naive way to find $A$ and $B$, such as
  trying random factors and keeping the best, is hopeless. Even
  reasonable steps can be costly: algorithms avoid forming products
  such as $M^T M$, which are expensive for a large $M$ and, as for the
  normal equations, may lose accuracy (@prop:cs-normal-condition). The
  second theme is _structure_. Some matrices have a structure that
  makes computations easier: diagonal, lower or upper triangular,
  symmetric, symmetric positive definite (even better, @def:spd), and
  sparse, that is, with so many zeros that far fewer than $m n$
  numbers must be stored (@sec:sp-sparse). A good algorithm takes the
  structure of its data into account, uses it and does not destroy it.

  #important-box[
    For every algorithm, ask two questions. How much does it cost, in
    operations and in memory? Does it exploit and preserve the
    structure of the data (diagonal, triangular, symmetric, positive
    definite, sparse)?
  ]

  == Support Vector Machines <sec:mo-svm>

  The third example comes from machine learning. We have $m$ points
  $x_1, dots, x_m in RR^n$, and each point belongs to one of two
  classes: for example, each point describes a cell, which is either
  cancerous or not. We write $y_i = +1$ if $x_i$ is in the first class
  ("red") and $y_i = -1$ if it is in the second ("blue"). When a new
  point arrives, we want to decide its class.

  A _support vector machine_ (SVM) looks for a straight line that
  separates the two classes, with all the red points on one side and
  all the blue points on the other. In $RR^n$ the line becomes a
  _hyperplane_, a set of the form
  $ H = {x in RR^n : w^T x = gamma}, quad w in RR^n, w != 0, quad
    gamma in RR, $ <nonum-eq>
  which has dimension $n - 1$: a line in the plane, a plane in space.
  The vector $w$ is orthogonal to $H$. The hyperplane divides the space
  into two half-spaces, $w^T x > gamma$ and $w^T x < gamma$, and a new
  point is classified by the side on which it falls.

  Usually many hyperplanes separate the two classes. Which one is the
  best? Intuitively, the one that keeps the two classes as far apart
  as possible. If a separating line is good, often the lines parallel
  to it are also separating, up to a certain distance on each side.
  Together they form a _band_ that contains no data point, and the
  width of the band tells how robust the classification is: a new
  point that is slightly different from the data still falls on the
  correct side. The SVM chooses the separating hyperplane with the
  widest band. This is a constrained optimization problem: we maximize
  the width of the band, subject to the constraints that all the red
  points lie on one side of the band and all the blue points on the
  other.

  Let us write this problem with formulas. Multiplying $w$ and $gamma$
  by the same nonzero number does not change $H$, so we may scale them
  so that the band is the set of points with
  $-1 <= w^T x - gamma <= 1$, bounded by the two hyperplanes
  $w^T x = gamma - 1$ and $w^T x = gamma + 1$. The constraints then
  say that every red point satisfies $w^T x_i - gamma >= 1$ and every
  blue point satisfies $w^T x_i - gamma <= -1$; with the labels, both
  cases are the single inequality $y_i (w^T x_i - gamma) >= 1$.#extra

  #proposition(title: "Width of the band", extra: true)[
    For $w != 0$, the distance between the parallel hyperplanes
    $w^T x = gamma - 1$ and $w^T x = gamma + 1$ is $2 \/ norm(w)_2$.
  ] <prop:mo-band-width>

  #proof[
    The idea is to walk from one hyperplane to the other along the
    direction $w$, which is orthogonal to both. Take a point $x$ with
    $w^T x = gamma - 1$ and move it to $x + s w \/ norm(w)_2$, with
    $s >= 0$. Then
    $ w^T (x + s w \/ norm(w)_2) = gamma - 1 + s norm(w)_2, $ <nonum-eq>
    because $w^T w = norm(w)_2^2$. The moved point reaches the second
    hyperplane when $s norm(w)_2 = 2$, that is, after a distance
    $s = 2 \/ norm(w)_2$. Since we moved orthogonally to the
    hyperplanes, this is their distance.
  ]

  Maximizing the width $2 \/ norm(w)_2$ is the same as minimizing
  $norm(w)_2$, or the smoother function $1/2 norm(w)_2^2$. So the SVM
  solves
  $ min_(w in RR^n, gamma in RR) 1/2 norm(w)_2^2
    quad "subject to" quad y_i (w^T x_i - gamma) >= 1,
    quad i = 1, dots, m. $ <eq:mo-svm>
  Here the variables are $w$ and $gamma$; the points $x_i$ and the
  labels $y_i$ are data. Each constraint is linear in the variables,
  since saying that a point lies on a given side of a hyperplane is a
  linear condition.#extra

  #example(title: "A small SVM", extra: true)[
    In $RR^2$, take the red points $(2.5, 2.5)$, $(3, 3.5)$,
    $(4, 2.5)$, $(3.5, 4.5)$ and the blue points $(1, 2)$, $(2, 1)$,
    $(0.5, 0.8)$, $(1.2, 0.3)$. The solution of @eq:mo-svm is
    $w = (1, 1)$, $gamma = 4$: the separating line is $x_1 + x_2 = 4$
    and the band is $3 <= x_1 + x_2 <= 5$. Indeed, every red point has
    $x_1 + x_2 >= 5$ and every blue point has $x_1 + x_2 <= 3$, so all
    the constraints hold; the width is $2 \/ norm(w)_2 = sqrt(2)$. No
    band can be wider. A band is the region between two parallel lines,
    so if it leaves the blue points $(1, 2)$ and $(2, 1)$ on one side,
    it also leaves the whole segment between them on that side. Its
    width is therefore at most the distance from the red point
    $(2.5, 2.5)$ to that segment, attained at the midpoint $(1.5, 1.5)$:
    $norm((1, 1))_2 = sqrt(2)$. The three points that touch the
    boundary of the band, $(2.5, 2.5)$, $(1, 2)$ and $(2, 1)$, are the
    _support vectors_ that give the method its name: the other points
    could move a little without changing the solution.
  ] <ex:mo-svm>

  #figure(diagram(length: 1.1cm, {
    import cetz.draw: *
    line((0, 3), (3, 0), (5, 0), (0, 5), close: true, stroke: none,
      fill: fig-fill(fig-colors.quaternary))
    fig-axes((0, 0), (5.3, 5.3))
    let dash = (paint: fig-colors.muted, thickness: 0.6pt, dash: "dashed")
    line((0, 3), (3, 0), stroke: dash)
    line((0, 5), (5, 0), stroke: dash)
    line((0, 4), (4, 0), stroke: fig-colors.quaternary + 1pt)
    content((3.6, 0.4), text(fill: fig-colors.quaternary, $H$),
      anchor: "south-west")
    fig-vector((1.2, 2.8), (1.7, 3.3), label: $w$,
      color: fig-colors.quaternary, label-anchor: "south-east")
    for p in ((2.5, 2.5), (3, 3.5), (4, 2.5), (3.5, 4.5)) {
      fig-point(p, color: fig-colors.secondary)
    }
    for p in ((1, 2), (2, 1), (0.5, 0.8), (1.2, 0.3)) {
      fig-point(p, color: fig-colors.primary)
    }
  }), caption: [The SVM of @ex:mo-svm. The separating line
  $H: x_1 + x_2 = 4$ is orthogonal to $w = (1, 1)$. The shaded band
  between the dashed lines $x_1 + x_2 = 3$ and $x_1 + x_2 = 5$ contains
  no data point and has the largest possible width, $sqrt(2)$. Three
  points touch its boundary: they alone determine the
  solution.]) <fig:mo-svm>

  Sometimes no hyperplane separates the classes. Imagine blue points
  in a disc around the origin of $RR^2$ and red points in a ring around
  them: no straight line separates them. A way out is to embed the
  points in a larger space. With the map
  $phi(x) = (x_1, x_2, x_1^2 + x_2^2) in RR^3$, which lifts every point
  to a height equal to its squared distance from the origin, the blue
  points stay low and the red points go high, and a horizontal plane
  separates them in $RR^3$.#extra In general it is not easy to find a
  good embedding, and a wrong one does not help.

  Here a second, deeper idea enters. Problem @eq:mo-svm has a _dual_
  problem, built on the same data, that looks completely different
  and yet is equivalent to it; readers who know linear programming may
  have met duality there, and here the dual problem is a quadratic
  one. In the dual problem the data appear only through inner products
  $x_i^T x_j$. One can replace these by inner products in other,
  even infinite-dimensional, spaces, and so perform an embedding like
  the one above efficiently, without ever computing the embedded
  points. This greatly increases what an SVM can learn, and the dual
  problem is usually also easier to solve. This replacement is known
  as the _kernel trick_; the word kernel here has nothing to do with
  the kernel of a matrix.#extra We will meet duality again when we
  study constrained optimization (@sec:du-dual).

  == Clustering and the $k$-Means Algorithm <sec:mo-kmeans>

  In the previous example we knew the class of every data point and
  had to learn the rule that separates the classes. In _clustering_ we
  do not know any class. We have points $x_1, dots, x_m in RR^n$ and we
  believe that they form $k$ groups: genetic measurements of
  individuals that come from three species, or credit card
  transactions that are good, bad or suspicious. We want to partition
  the points into $k$ _clusters_, so that points in the same cluster
  are close to each other and far from the points of other clusters.

  A natural idea is to describe each cluster by one representative
  point, its _centroid_. We can think of it as the common ancestor of
  the points of the cluster, which then moved a little away from it.
  The centroid need not be one of the data points. Once we have $k$
  centroids $c_1, dots, c_k$, every point is assigned to its nearest
  centroid, and a new point is classified in the same way: it belongs
  to the cluster of the nearest centroid.

  "Nearest" requires a choice of distance. The usual choice is the
  Euclidean norm, whose balls are round, but the $1$-norm and the
  $infinity$-norm (@def:p-norms) are perfectly reasonable too: their
  balls are a diamond and a square (@fig:unit-spheres), and the same
  centroids can work better or worse depending on the choice. With
  the squared Euclidean distance, which is the standard choice, the
  clustering problem is
  $ min_(c_1, dots, c_k in RR^n) sum_(i=1)^m
    min_(j = 1, dots, k) norm(x_i - c_j)_2^2. $ <eq:mo-kmeans>
  For every point, the inner minimum selects the nearest centroid and
  keeps only that distance. This formula expresses our intuition
  precisely, but the problem is hard. The inner minimum makes the
  objective non-convex (@sec:mo-easy-hard), with many local minima.
  In general the problem is NP-hard, even for $k = 2$.#extra

  === Reformulation with assignment variables

  A key trick for hard problems is _reformulation_: we write the same
  problem in a different way. Here we make explicit that there are two
  kinds of decisions: where the centroids are, and which point goes to
  which centroid. For the second decision we introduce the _assignment
  variables_ $z_(i j)$, equal to $1$ if point $i$ is assigned to
  cluster $j$ and $0$ otherwise:
  $ min_(c_1, dots, c_k in RR^n, thin z in {0, 1}^(m times k))
    sum_(i=1)^m sum_(j=1)^k z_(i j) norm(x_i - c_j)_2^2
    quad "subject to" quad sum_(j=1)^k z_(i j) = 1,
    quad i = 1, dots, m. $ <eq:mo-kmeans-z>
  The constraint says that every point is assigned to exactly one
  cluster. The second decision is _combinatorial_: a point is assigned
  wholly to one cluster, never half to one and half to another. For
  fixed centroids, the best assignment puts each point in the cluster
  of its nearest centroid, so the objective becomes that of
  @eq:mo-kmeans: the two problems are equivalent.

  The reformulation does not make the problem easier, but it reveals
  its structure: deciding both things together is hard, while each
  decision is easy once the other is fixed. If the centroids are fixed,
  the best assignment is obvious: each point goes to the nearest
  centroid. If the assignment is fixed, so that we know which points
  form each cluster, the best centroid of a cluster is the mean of its
  points, as the next lemma shows.

  #lemma(title: "The mean minimizes the sum of squared distances",
    extra: true)[
    Let $x_1, dots, x_p in RR^n$ and let
    $mu = 1/p sum_(i=1)^p x_i$ be their mean. Then for every
    $c in RR^n$
    $ sum_(i=1)^p norm(x_i - c)_2^2
      = sum_(i=1)^p norm(x_i - mu)_2^2 + p norm(mu - c)_2^2. $
      <nonum-eq>
    Hence $mu$ is the unique minimizer of
    $sum_(i=1)^p norm(x_i - c)_2^2$ over $c$.
  ] <lem:mo-mean>

  #proof[
    The idea is to pass through $mu$. We write
    $x_i - c = (x_i - mu) + (mu - c)$ and expand the squared norm with
    the inner product:
    $ norm(x_i - c)_2^2 = norm(x_i - mu)_2^2
      + 2 (x_i - mu)^T (mu - c) + norm(mu - c)_2^2. $ <nonum-eq>
    Summing over $i$, the middle terms give
    $2 (sum_(i=1)^p (x_i - mu))^T (mu - c)$, which is zero because
    $sum_(i=1)^p x_i = p mu$. This proves the identity. The first term
    on the right does not depend on $c$, and the second is positive
    unless $c = mu$, so $mu$ is the unique minimizer.
  ]

  The mean is the best centroid only for the squared Euclidean
  distance. With the $1$-norm, for instance, the best centroid is the
  vector of the componentwise medians.#extra

  === The $k$-means algorithm

  The structure we have just found suggests an obvious algorithm:
  start with one block of variables fixed and optimize the other, then
  fix the other block and optimize the first, and repeat. This is the
  famous _$k$-means algorithm_.

  #algorithm(title: [$k$-means])[
    Input: points $x_1, dots, x_m in RR^n$, the number of clusters $k$,
    initial centroids $c_1, dots, c_k$ (for example, $k$ data points
    chosen at random).
    + Assignment step: assign each point $x_i$ to the cluster of its
      nearest centroid, keeping the current cluster in case of a tie.
    + Update step: replace each centroid $c_j$ by the mean of the
      points assigned to it.
    + If the assignment did not change, stop; otherwise go to step 1.
  ] <alg:k-means>

  Each iteration computes the $m k$ distances between points and
  centroids, about $3 m k n$ flops, plus about $m n$ flops for the
  means. If a cluster becomes empty, its mean is undefined, and
  practical implementations choose a new centroid for it, for example
  a random data point.#extra

  #proposition(title: [$k$-means terminates], extra: true)[
    The objective of @eq:mo-kmeans-z never increases during
    @alg:k-means, and the algorithm stops after finitely many
    iterations.
  ] <prop:mo-kmeans-terminates>

  #proof[
    The idea is that each step solves its own subproblem exactly. The
    assignment step replaces each term $norm(x_i - c_j)_2^2$ by the
    smallest distance from $x_i$ to a centroid, so the objective cannot
    increase; if the assignment changes, some point moves to a
    strictly closer centroid (ties do not move points), and the
    objective strictly decreases. The update step cannot increase the
    objective by @lem:mo-mean. So, as long as the algorithm runs, the
    objective after each update step strictly decreases. This value is
    determined by the assignment, so no assignment can occur twice.
    There are at most $k^m$ assignments, hence the algorithm stops.
  ]

  #example(title: [$k$-means on a line], extra: true)[
    Take the five points $0, 2, 3, 9, 11$ in $RR$, $k = 2$, and the
    initial centroids $c_1 = 0$, $c_2 = 3$. The first assignment step
    gives the clusters ${0}$ and ${2, 3, 9, 11}$, with objective
    $0 + 1 + 0 + 36 + 64 = 101$. The update step moves the centroids
    to $c_1 = 0$ and $c_2 = 25 \/ 4 = 6.25$, and the objective drops to
    $58.75$. In the second assignment step, the points $2$ and $3$ are
    closer to $c_1$ ($2 < 4.25$ and $3 < 3.25$), so the clusters become
    ${0, 2, 3}$ and ${9, 11}$, with objective $43.125$. The update
    step gives $c_1 = 5 \/ 3$ and $c_2 = 10$, with objective
    $20 \/ 3 approx 6.67$. In the third iteration the assignment does
    not change, and the algorithm stops. Splitting the points into a
    left and a right group in the other three possible ways gives the
    objectives $58.75$, $36.67$ and $45$, so the result is the best
    such split.
  ] <ex:mo-kmeans>

  The $k$-means algorithm does not always find the optimal solution:
  it can stop at a clustering that is much worse than the best one,
  as the next example and @fig:mo-kmeans-local show.

  #example(title: "A poor stopping point", extra: true)[
    Take the four corners $(0, 0)$, $(0, 1)$, $(4, 0)$, $(4, 1)$ of a
    $4 times 1$ rectangle and $k = 2$. The optimal clusters are the left
    pair and the right pair, with centroids $(0, 0.5)$ and $(4, 0.5)$
    and objective $4 dot.op 0.25 = 1$. Now start from the centroids
    $(2, 0)$ and $(2, 1)$. The point $(0, 0)$ has squared distance $4$
    from $(2, 0)$ and $5$ from $(2, 1)$, so it is assigned to $(2, 0)$;
    in the same way, the bottom pair goes to $(2, 0)$ and the top pair to
    $(2, 1)$. The means of these clusters are again $(2, 0)$ and
    $(2, 1)$, so nothing changes and the algorithm stops, with
    objective $4 dot.op 4 = 16$.
  ] <ex:mo-kmeans-local>

  #figure(diagram(length: 1cm, {
    import cetz.draw: *
    let pts = ((0, 0), (0, 1), (4, 0), (4, 1))
    // left panel: poor stopping point (top / bottom clusters)
    rect((-0.3, -0.3), (4.3, 0.3), radius: 0.15, stroke: none,
      fill: fig-fill(fig-colors.secondary))
    rect((-0.3, 0.7), (4.3, 1.3), radius: 0.15, stroke: none,
      fill: fig-fill(fig-colors.tertiary))
    for p in pts { fig-point(p) }
    fig-point((2, 0), color: fig-colors.secondary)
    fig-point((2, 1), color: fig-colors.tertiary)
    content((2, -0.8), [objective $16$])
    // right panel: optimal clusters (left / right)
    let dx = 6
    rect((dx - 0.3, -0.3), (dx + 0.3, 1.3), radius: 0.15, stroke: none,
      fill: fig-fill(fig-colors.secondary))
    rect((dx + 3.7, -0.3), (dx + 4.3, 1.3), radius: 0.15, stroke: none,
      fill: fig-fill(fig-colors.tertiary))
    for p in pts { fig-point((p.at(0) + dx, p.at(1))) }
    fig-point((dx, 0.5), color: fig-colors.secondary)
    fig-point((dx + 4, 0.5), color: fig-colors.tertiary)
    content((dx + 2, -0.8), [objective $1$])
  }), caption: [Two clusterings of the corners of a $4 times 1$
  rectangle (@ex:mo-kmeans-local); black dots are data points, colored
  dots are centroids. Left: top and bottom pairs, a point where
  $k$-means stops with objective $16$. Right: the optimal left and
  right pairs, with objective $1$.]) <fig:mo-kmeans-local>

  So $k$-means is a _heuristic_: a method that does not guarantee the
  best solution, but is simple, fast, and typically gives very good
  solutions. In practice it is often run from several random starting
  centroids, keeping the best result.#extra This is the right choice
  in learning. The exact problem cannot be solved even for a moderate
  number of points, while the heuristic handles billions of them. And
  solving the hard problem exactly would typically not lead to better
  learning: an approximate solution already gives a good picture of
  the data. Between a problem solved a little less accurately and a
  problem that cannot be solved at all, the choice is easy.

  The same happens with neural networks. Training a neural network is
  an optimization problem that is not convex, and finding its global
  minimum is NP-hard: it could not be done even for a thousand
  weights, while modern networks have billions or trillions. The
  methods used in practice do not find the best possible solution, but
  they find one that is good enough, fast enough to be practical, and
  the resulting networks, including today's large language models,
  work very well.

  == Approximate Solutions <sec:mo-approximate>

  The definitions of @sec:mo-optimization-problems are about real
  numbers. A computer does not work with real numbers but with
  floating-point numbers (@sec:cs-floating-point), usually doubles,
  with 64 bits and about 16 significant decimal digits. In machine
  learning even fewer bits are common: single precision, 8-bit
  numbers, and on some hardware accelerators 4-bit numbers, which can
  represent only 16 different values. Two real numbers that agree in
  their first 16 digits become the same double.

  Exact computation is possible in principle. A computer algebra
  system can keep $sqrt(2)$ as a symbol instead of a rounded number,
  and compute with expressions such as $(sqrt(2) + 1) sqrt(3)$
  exactly; optimization algorithms can even be written in exact
  arithmetic. The price is speed. A double always takes 64 bits,
  whatever operations produced it, while an exact expression becomes
  longer with every operation, and the computation becomes extremely
  slow. Practical optimization, and machine learning in particular,
  goes the other way, towards fewer bits.

  So we can never tell an optimal solution from a point that is very
  close to optimal. If $f^* = 1$ and $f(x) = 1 + 10^(-20)$, the
  difference is in the twentieth digit, and for us $x$ is optimal. We
  therefore look for approximate solutions.

  #definition(title: [$epsilon$-optimal solution])[
    Let $epsilon > 0$ and let @eq:mo-problem have a finite optimal
    value $f^*$. The _absolute gap_ of a feasible point $x$ is
    $f(x) - f^*$, and, if $f^* != 0$, its _relative gap_ is
    $ (f(x) - f^*) / abs(f^*). $ <nonum-eq>
    The point $x$ is an _$epsilon$-optimal solution_ (in the absolute
    or in the relative sense) if its absolute or relative gap is at
    most $epsilon$.
  ] <def:epsilon-optimal>

  This definition also settles the problems whose infimum is not
  attained. For $f(x) = e^x$ on $RR$ there is no optimal solution, but
  every $x <= ln epsilon$ is $epsilon$-optimal in the absolute sense. A
  mathematician would say that the problem has no solution; for a
  computation it has as many good solutions as we want.

  Which gap should we use? A request such as "accuracy $10^(-5)$" is
  ambiguous. If $f^* = 1$, an absolute gap of $10^(-5)$ means five
  correct digits, and a value of $1.00001$ is acceptable. If
  $f^* = 10^20$, an absolute gap of $10^(-5)$ would require 25 correct
  digits, but a double has only about 16: the request cannot be met.
  The relative gap removes the problem because it scales with $f^*$. A
  relative gap of $10^(-5)$ means that the first five digits of $f^*$
  are correct, whatever its size; for $f^* = 10^20$ it allows an
  absolute error of $10^15$. This is also how floating-point accuracy
  is measured, in correct digits. So the relative gap is the right
  measure, and "accuracy $10^(-k)$" means $k$ correct digits. In the
  analysis of algorithms, however, the absolute gap is easier to work
  with, and we will often use it. The two gaps differ only by the
  factor $abs(f^*)$, but this factor is not known in advance: $f^*$ is
  exactly what we are trying to compute.

  === Why general functions cannot be minimized

  Suppose that we know a function $f: RR -> RR$ only through an
  _oracle_: a black box that returns $f(x)$ for any $x$ we give it, and
  nothing else. Can an algorithm find the minimum of $f$ in a finite
  number of steps? In general it cannot. Let $f$ be constant except on
  a very narrow interval, where it has a deep downward spike
  (@fig:mo-adversarial). An algorithm queries finitely many points, and
  the spike can always lie between two of them, so that every query
  returns the same constant value. The oracle may even decide where
  the spike is only after seeing the queries, like a player of
  battleship who answers "miss" to every shot. Continuity does not
  help: the spike can be continuous, only narrow. Restricting $x$ to a
  bounded interval does not help either: the interval still contains
  infinitely many points, and the spike can be narrower than the gap
  between any two queries. And the error is not small: the spike can
  be as deep as we like, so the best value found may be $10^12$ when
  $f^* = 0$.

  #figure(diagram(plot.plot(..fig-plot-style, x-label: $x$,
    y-label: $f(x)$, x-min: 0, x-max: 1, y-min: -3.5, y-max: 2,
    legend: "inner-south-west", {
      plot.add(((0, 1), (0.615, 1), (0.63, -3), (0.645, 1), (1, 1)),
        style: (stroke: fig-colors.primary + 1pt), label: $f$)
      plot.add(range(11).map(k => (k / 10, 1)), mark: "o",
        mark-size: 0.12, style: (stroke: none),
        mark-style: (fill: fig-colors.secondary,
          stroke: fig-colors.secondary), label: [queries])
      plot.add(((0.63, -3),), mark: "o", mark-size: 0.12,
        style: (stroke: none), mark-style: (fill: fig-colors.tertiary,
          stroke: fig-colors.tertiary), label: [minimum])
    })), caption: [An adversarial function. All the queried points
    $x = 0, 0.1, dots, 1$ return the value $1$, while the minimum is at
    the bottom of a narrow spike between two of them. Whatever finite
    set of points an algorithm queries, the spike can be placed where
    no query falls, and it can be made as deep as we like.])
    <fig:mo-adversarial>

  A function built in this way to defeat every algorithm is called an
  _adversarial_ function. So no algorithm can minimize all functions.
  To have any hope, we must assume properties of $f$ that exclude
  adversarial behavior; finding such assumptions, and the algorithms
  that they make possible, is much of what follows. Even then, finite
  precision means that we look only for $epsilon$-optimal solutions.

  #important-box[
    Except for very simple problems, an optimization algorithm
    computes an $epsilon$-optimal solution for a given $epsilon$, and
    its cost depends on $epsilon$. Asking for accuracy $10^(-10)$
    instead of $10^(-5)$ can cost far more than twice as much: the work
    may grow very quickly as the required accuracy increases.
  ]

  == Easy and Hard Problems <sec:mo-easy-hard>

  Just as some matrices are nicer than others (a symmetric matrix is
  nicer than a general one), some optimization problems are nicer than
  others. Two properties matter most. A problem with a _convex_
  objective is nicer than one with a non-convex objective, and _linear_
  constraints are nicer than nonlinear ones.

  #definition(title: "Convex set, convex function")[
    A set $X subset.eq RR^n$ is _convex_ if, for any two points
    $x, y in X$, the whole segment between them lies in $X$:
    $theta x + (1 - theta) y in X$ for every $theta in [0, 1]$. A
    function $f: RR^n -> RR$ is _convex_ if, for all $x, y in RR^n$ and
    $theta in [0, 1]$,
    $ f(theta x + (1 - theta) y) <= theta f(x) + (1 - theta) f(y). $
      <nonum-eq>
  ] <def:convex>

  In words, the graph of a convex function lies below each of its
  chords: the function curves upward, like a bowl. The function of
  @fig:mo-local-global is not convex: the chord between its two minima
  passes below the bump between them. A half-space
  ${x : a^T x <= beta}$ is convex, and the intersection of convex sets
  is convex, so a feasible set described by linear inequalities is
  always convex (@sec:co-convex-sets). The main reason why convexity is so valuable is
  the following.

  #proposition(title: "For convex problems, local minima are global")[
    If $X$ is convex and $f$ is convex, every local minimum of
    $min_(x in X) f(x)$ is a global minimum.
  ] <prop:mo-convex-local-global>

  #proof(extra: true)[
    The idea is that a better point anywhere would create better points
    arbitrarily close to the local minimum. Let $overline(x)$ be a
    local minimum and suppose that some $y in X$ has
    $f(y) < f(overline(x))$. For $theta in (0, 1]$ the point
    $x_theta = theta y + (1 - theta) overline(x)$ is feasible, because
    $X$ is convex, and by convexity of $f$
    $ f(x_theta) <= theta f(y) + (1 - theta) f(overline(x))
      < f(overline(x)). $ <nonum-eq>
    Since $norm(x_theta - overline(x)) = theta norm(y - overline(x))$,
    taking $theta$ small gives feasible points as close to
    $overline(x)$ as we like with a smaller value of $f$. This
    contradicts the definition of local minimum.
  ]

  So for a convex problem an algorithm that only looks around its
  current point cannot be trapped: if it finds a local minimum, it has
  found a global one (@sec:ov-convexity shows the same fact for
  functions of one variable). Our examples cover the whole range. Linear
  estimation and low-rank approximation are easy and can be solved
  directly with linear algebra. The SVM problem @eq:mo-svm has a
  convex quadratic objective and linear constraints, which is a nice
  combination.#extra Clustering has a non-convex objective, or, after
  reformulation, combinatorial variables, and it is hard. When we meet
  an optimization algorithm, we must always ask which class of
  problems it solves: convex or non-convex, with which type of
  constraints.

  This leads to a fundamental principle of the book. The problems we
  study are mathematically easy, or we treat them as if they were:
  when the real problem is hard, we solve a different one that we can
  solve, as $k$-means does. What makes them difficult is their _size_.
  Learning requires enormous data sets, models with billions of
  parameters, and matrices that do not fit in memory. Even a linear
  system, which we can solve by hand when it is small, requires many
  techniques when it is huge, as Part I showed. The algorithms used to
  train neural networks are in themselves simple; running them at this
  scale is what makes everything complicated. So the questions we ask
  are: what could we do in principle, and what can we really do? Why
  and when is a problem easy or difficult? And, since even heuristics
  can be computed in many different ways, which of them are better?

  Linear algebra is everywhere in this story. Some problems, such as
  least squares and low-rank approximation, are pure linear algebra.
  Others require optimization methods that cannot be written directly
  as linear algebra, but these methods use linear algebra again and
  again in their inner steps. We have already seen this connection
  from the other side: the conjugate gradient method solves a linear
  system by minimizing a quadratic function (@sec:cg-gradient-descent).

  == Recognizing an Optimal Solution <sec:mo-optimality>

  We look for an optimal solution of a problem. Here is the central
  question: if we stumble upon an optimal solution, can we recognize
  it? A characterization of the optimal solutions, called an
  _optimality condition_, seems to have nothing to do with algorithms:
  it describes the solution, it does not say how to compute it. In
  fact it has everything to do with algorithms, because an algorithm
  must eventually produce a point that satisfies it, and its stopping
  test checks it approximately. Once we know what we are looking for,
  algorithms follow almost naturally. We have seen a first instance:
  the minimizer of the quadratic function of @sec:cg-gradient-descent
  is the point where the gradient $A x - b$ vanishes, and the norm of
  this gradient, the residual, is what the stopping test
  measures.#extra

  Starting to write an algorithm without knowing what it must produce
  is like the drunk man who searches for his car keys under a street
  lamp, not because he lost them there, but because that is where the
  light is. The style of software development in which one starts
  coding from a vague idea and corrects it step by step works well for
  many applications, but not here. An algorithm designed for one
  optimization problem can fail completely on a problem that looks
  only slightly different. We must understand the properties of the
  problem precisely before we program anything.

  Reformulation, which we used for clustering, is another recurring
  tool: a problem is turned into a different but equivalent one that
  we can solve, as with the dual problem of the SVM. This idea will
  lead to the methods for constrained optimization, the most
  complicated part of this subject. The plan of this part follows the
  logic just described: the background in calculus, the theory of
  unconstrained optimization (what an optimal solution looks like),
  numerical methods for unconstrained optimization, then the theory of
  constrained optimization and the methods built on it.

  Finally, theory and practice are different. Once the mathematical
  principle of an algorithm is clear, implementing it well is not
  easy: details that books often skip, such as the stopping rule and
  the accuracy to require, decide whether the code works. And the
  theory must be right. Mathematics is brittle: a statement that is
  not true is false, and an algorithm built on a false statement will
  not work. Every claim about an algorithm should rest on a theorem
  that has been proved.

  #important-box[
    Before designing an algorithm, know how to recognize the solution
    it must produce. Optimality conditions describe the target;
    algorithms are ways to reach it, and their stopping tests check
    the optimality conditions approximately.
  ]
]
