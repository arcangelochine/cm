#import "../lib.typ": *

#let chapter-abstract = [
  Since no algorithm can minimize every function, we start from
  functions so simple that their minima can be found exactly. In one
  variable, a linear function $b x$ on a box is minimized at an
  endpoint, a quadratic $a x^2$ with $a > 0$ at the point closest to its
  vertex, and a general quadratic is reduced to $a x^2$ by a change of
  variables. With many variables, pictures fail, so we introduce three
  tools: the angle given by the inner product, level sets, and
  tomographies, the restrictions of a function to a line. The level sets
  of a linear function $b^T x$ are orthogonal to $b$, and $-b$ is its
  direction of fastest decrease. For a quadratic form $x^T Q x$, with
  $Q$ symmetric, the eigenvalues tell everything: whether a minimum
  exists, the steepness along each direction, and the axes of its
  elliptical level sets. With box constraints, however, the problem
  becomes NP-hard. Finally, a general quadratic
  $1/2 x^T Q x + q^T x$ with $Q$ positive semidefinite has a minimum
  exactly when the linear system $Q x = -q$ has a solution: our first
  optimality condition.
]

#chapter(
  title: "Linear and Quadratic Functions",
  abstract: chapter-abstract,
  toc: true,
)[
  == Starting from Simple Functions <sec:lq-simple>

  @sec:mo-approximate showed that no algorithm can minimize every
  function: an adversarial function hides its minimum where no
  algorithm looks. So we go to the other end of the scale. We take the
  simplest functions there are, find their minima exactly, and then
  move step by step to more complicated ones. The simple cases are
  worth the time: the terminology, the ideas and the tricks that solve
  them return, in more complicated forms, in the methods of the
  following chapters. We begin with functions of a single real number
  $x$, which can be drawn, and then move to linear and quadratic
  functions of many variables, where new tools are needed to picture
  them.

  Every statement below is a mathematical statement and has a proof.
  For these functions the proofs are short, and a picture already
  shows why each statement holds. We use the conventions of
  @sec:mo-optimization-problems: problems are minimization problems,
  constants in the objective are dropped, and constraints, when
  present, are boxes $x_(-) <= x <= x_(+)$.

  == Linear Functions of One Variable <sec:lq-linear>

  The simplest function that is not constant is a _linear function_
  of one variable,
  $ f(x) = b x, $ <eq:lq-linear>
  where $b in RR$ is fixed. (A constant term, as in $b x + d$, would
  change nothing in a minimization, so we leave it out.) The number $b$
  is the _linear coefficient_, also called the _slope_. If $b > 0$ the
  function is increasing, and if $b < 0$ it is decreasing; the larger
  $abs(b)$, the steeper the graph. If $b = 0$ the function is constant:
  it is non-decreasing and non-increasing at the same time
  (@fig:lq-linear). Even a tiny positive slope, such as $b = 0.01$,
  makes the function increasing, although the graph looks almost flat.

  #figure(diagram(plot.plot(..fig-plot-style, x-label: $x$,
    y-label: $f(x)$, x-min: -2, x-max: 2, y-min: -4, y-max: 8,
    legend: "inner-north-west", {
      plot.add(domain: (-2, 2), samples: 2, x => 2 * x,
        style: (stroke: fig-colors.primary + 1pt), label: $b = 2$)
      plot.add(domain: (-2, 2), samples: 2, x => 0.5 * x,
        style: (stroke: fig-colors.tertiary + 1pt), label: $b = 0.5$)
      plot.add(domain: (-2, 2), samples: 2, x => 0,
        style: (stroke: (paint: fig-colors.muted, dash: "dashed")),
        label: $b = 0$)
      plot.add(domain: (-2, 2), samples: 2, x => -1 * x,
        style: (stroke: fig-colors.secondary + 1pt), label: $b = -1$)
    })), caption: [Linear functions $f(x) = b x$ for four slopes. A
    positive slope gives an increasing function, steeper for larger
    $b$; a negative slope gives a decreasing one; $b = 0$ gives a
    constant function.]) <fig:lq-linear>

  Minimizing a linear function on the whole real line is hopeless,
  unless it is constant. If $b > 0$, moving to the left decreases $f$
  without limit; if $b < 0$, moving to the right does. In both cases
  $f^* = -infinity$ and there is no optimal solution. In the same way,
  the maximum is $+infinity$. If $b = 0$, the function is identically
  $0$: the minimum and the maximum are both $0$, and every $x in RR$ is
  an optimal solution.

  With a box constraint the problem becomes interesting, although
  still easy. We allow _degenerate_ boxes, where $x_(-) = -infinity$ or
  $x_(+) = +infinity$ (or both), so that the case without constraints is
  included.

  #proposition(title: "Linear function on a box")[
    Let $f(x) = b x$ and $x_(-) <= x_(+)$, where $x_(-)$ may be
    $-infinity$ and $x_(+)$ may be $+infinity$. Consider $f$ on the box
    $[x_(-), x_(+)]$. If $b > 0$, the minimum is at $x_(-)$ and the
    maximum at $x_(+)$. If $b < 0$, the minimum is at $x_(+)$ and the
    maximum at $x_(-)$. If $b = 0$, every point of the box is both a
    minimum and a maximum.
  ] <prop:lq-linear-box>

  #proof(extra: true)[
    The idea is that multiplying an inequality by $b$ keeps or reverses
    it, depending on the sign of $b$. Let $x_(-) <= x <= x_(+)$. If
    $b > 0$, multiplying by $b$ keeps the inequalities:
    $b x_(-) <= b x <= b x_(+)$. If $b < 0$, it reverses them:
    $b x_(+) <= b x <= b x_(-)$. If $b = 0$, all values are $0$.
  ]

  So one sign test, a constant number of operations, tells us exactly
  where the minimum is. When the chosen endpoint is infinite, for
  example $b > 0$ and $x_(-) = -infinity$, the statement means that
  $f^* = -infinity$ and there is no optimal solution. We will treat
  $-infinity$ and $+infinity$ almost as numbers; this is also what
  computers do, since the IEEE double format contains the two values
  $+infinity$ and $-infinity$ (@sec:cs-floating-point). This trivial
  result will be useful much later.

  #example(title: "A linear function on a box")[
    Minimize $f(x) = -2 x$ on $[-1, 4]$. The slope $b = -2$ is
    negative, so $f$ decreases: the minimum is at $x^* = x_(+) = 4$, with
    $f^* = -8$, and the maximum is at $x_(-) = -1$, with value $2$.
  ] <ex:lq-linear-box>

  === Open intervals

  What if the endpoints are excluded, that is, $x in (x_(-), x_(+))$? If
  $b > 0$, the infimum of $f$ is $b x_(-)$, but it is not attained,
  because $x_(-)$ is not allowed: mathematically, the problem has no
  optimal solution. In practice this makes no difference. With
  floating-point numbers there is no such thing as "strictly larger
  than $x_(-)$ but arbitrarily close to it": we can return the smallest
  double larger than $x_(-)$, which is an $epsilon$-optimal solution
  (@def:epsilon-optimal) that we cannot even distinguish from $x_(-)$
  numerically. Said differently, someone who forbids the endpoints
  must also tell us how far from them we must stay, because a distance
  that is too small cannot be represented. Then the problem is a
  closed box, slightly smaller than the original one. For this reason
  our boxes are always closed.

  == Quadratic Functions of One Variable <sec:lq-quadratic>

  The next functions are the _homogeneous quadratic functions_
  $ f(x) = a x^2, $ <eq:lq-quadratic-homogeneous>
  with $a in RR$ fixed; "homogeneous" means that there is only the
  quadratic term. The number $a$ is the _quadratic coefficient_, also
  called the _curvature_, because the larger $abs(a)$, the faster the
  graph curves. If $a > 0$ the graph is a parabola that opens upward,
  narrow when $a$ is large and flat when $a$ is small. Even a very
  flat parabola is not a line: far enough from $0$ it grows to
  $+infinity$. If $a = 0$ the function is constant. If $a < 0$ the
  parabola opens downward. In the language of @def:convex, the
  function is convex for $a >= 0$ and concave (its negative is convex)
  for $a <= 0$.

  Without constraints, the minimum finally exists when $a > 0$: it is
  at $x^* = 0$, with $f^* = 0$, while the maximum does not exist,
  because $f$ grows to $+infinity$ on both sides. For $a < 0$ the
  situation is reversed: the maximum is $0$, at $x = 0$, and the
  minimum is $-infinity$.

  On a box, we must look at where the vertex $0$ of the parabola lies
  with respect to the box. For $a > 0$, the value $f(x) = a abs(x)^2$
  grows with the distance $abs(x)$ from the vertex. So the minimum is
  at the point of the box closest to $0$, and the maximum at the point
  farthest from $0$.

  #proposition(title: "Homogeneous quadratic on a box")[
    Let $f(x) = a x^2$ with $a > 0$, and let $x_(-) <= x_(+)$, with
    $x_(-) = -infinity$ or $x_(+) = +infinity$ allowed. Consider $f$ on
    $[x_(-), x_(+)]$. If $x_(-) <= 0 <= x_(+)$, the minimum is at
    $x^* = 0$, and the maximum is at the endpoint with the larger
    value: $x_(-)$ if $f(x_(-)) >= f(x_(+))$, and $x_(+)$ otherwise. If
    $x_(+) < 0$, the minimum is at $x_(+)$ and the maximum at $x_(-)$.
    If $0 < x_(-)$, the minimum is at $x_(-)$ and the maximum at
    $x_(+)$. For $a < 0$ the roles of minimum and maximum are
    exchanged.
  ] <prop:lq-quadratic-box>

  #proof[
    The idea is that, for $a > 0$, comparing values of $f$ is the same
    as comparing distances from $0$: $f(x) <= f(y)$ if and only if
    $abs(x) <= abs(y)$. If $0$ is in the box, it is the closest point,
    and the farthest point is one of the two endpoints, the one with
    the larger $abs(x)$, that is, the larger $f(x)$. If $x_(+) < 0$, the
    whole box lies to the left of $0$: its closest point to $0$ is
    $x_(+)$ and its farthest point is $x_(-)$. If $0 < x_(-)$, the box lies
    to the right of $0$, and the closest and farthest points are $x_(-)$
    and $x_(+)$. For $a < 0$, $f(x) = -abs(a) abs(x)^2$ decreases with
    the distance from $0$, so the closest point gives the maximum and
    the farthest the minimum.
  ]

  Again a test or two locates the minimum and the maximum exactly
  (@fig:lq-quadratic-box). The infinite cases follow the same rule:
  if $0 < x_(-)$ and $x_(+) = +infinity$, the minimum is at $x_(-)$ and the
  maximum is $+infinity$.

  #figure(diagram(plot.plot(..fig-plot-style, x-label: $x$,
    y-label: $f(x)$, x-min: -3, x-max: 3, y-min: -2.2, y-max: 9,
    legend: "inner-north", {
      plot.add(domain: (-3, 3), samples: 100, x => x * x,
        style: (stroke: fig-colors.primary + 1pt), label: $x^2$)
      for (lo, hi, y, col, lab) in (
        (-1, 2, -0.5, fig-colors.tertiary, $[-1, 2]$),
        (1, 2.5, -1.1, fig-colors.secondary, $[1, 2.5]$),
        (-2.8, -1.5, -1.7, fig-colors.quaternary, $[-2.8, -1.5]$),
      ) {
        let xmin = if lo <= 0 and 0 <= hi { 0 } else if hi < 0 { hi } else {
          lo }
        plot.add(((lo, y), (hi, y)), style: (stroke: col + 2pt),
          label: lab)
        plot.add(((xmin, xmin * xmin),), mark: "o", mark-size: 0.12,
          style: (stroke: none), mark-style: (fill: col, stroke: col))
      }
    })), caption: [Minimizing $f(x) = x^2$ on three boxes, drawn as
    segments below the axis. The box $[-1, 2]$ contains the vertex, so
    the minimum is at $0$. The box $[1, 2.5]$ lies to the right of the
    vertex and the box $[-2.8, -1.5]$ to its left: in both cases the
    minimum (dot of the same color) is at the endpoint closest to
    $0$.]) <fig:lq-quadratic-box>

  #example(title: "A quadratic function on a box")[
    Minimize and maximize $f(x) = x^2$ on $[-1, 3]$. The vertex $0$
    lies in the box, so the minimum is at $x^* = 0$, with $f^* = 0$.
    For the maximum we compare the endpoints: $f(-1) = 1$ and
    $f(3) = 9$, so the maximum is at $x = 3$.
  ] <ex:lq-quadratic-box>

  == Changing Variables <sec:lq-change-variables>

  We now add a linear term and obtain the _non-homogeneous quadratic
  function_
  $ f(x) = a x^2 + b x, $ <eq:lq-quadratic>
  again without a constant term, which changes nothing in a
  minimization. The case $a = 0$ is a linear function, and the case
  $b = 0$ is a homogeneous quadratic: we know how to handle both. So
  we assume $a != 0$ and $b != 0$.

  We know how to minimize each of the two terms separately, but the
  minimum of a sum is not the sum of the minima. For $a > 0$, the term
  $a x^2$ has minimum $0$ and the term $b x$ has minimum $-infinity$,
  yet the sum, as we will see, has a finite minimum. The difficulty
  comes entirely from the linear term: if $b$ were $0$, we would know
  the answer.

  Here is an idea that we will meet again and again, in more
  complicated forms: if a problem is too complicated, look at it in a
  different space, chosen so that the problem becomes simple there.
  Solve the simple problem, and then translate its solution back. In
  this case the right change of space is a translation. We introduce
  a new variable
  $ z = x + s, quad "that is," quad x = z - s, $ <nonum-eq>
  where the shift $s in RR$ is still to be chosen. The map from $x$ to
  $z$ is a bijection: every $x$ corresponds to exactly one $z$, and
  vice versa. So if we find a minimum $z^*$ of the function expressed
  in $z$, then $x^* = z^* - s$ is a minimum of $f$.

  Substituting $x = z - s$ into @eq:lq-quadratic and expanding the
  square gives
  $ f(z - s) & = a (z - s)^2 + b (z - s) \
             & = a z^2 + (b - 2 a s) z + (a s^2 - b s). $ <nonum-eq>
  The last term does not depend on $z$: it is a constant, and it does
  not affect where the minimum is. The middle term is the only
  obstacle, and we can remove it by choosing the shift so that its
  coefficient vanishes:
  $ b - 2 a s = 0 quad <==> quad s = b / (2 a). $ <nonum-eq>
  With this choice the constant term is
  $a s^2 - b s = b^2 / (4 a) - b^2 / (2 a) = -b^2 / (4 a)$, and
  $ f(x) = a (x + b / (2 a))^2 - b^2 / (4 a). $ <eq:lq-completed-square>
  In the variable $z = x + b / (2 a)$, the function is the homogeneous
  quadratic $a z^2$ plus a constant, and we know everything about it.

  #proposition(title: "Minimum of a quadratic function of one variable")[
    Let $f(x) = a x^2 + b x + d$ with $a > 0$ and $b, d in RR$. Then $f$
    has the unique minimum
    $ x^* = -b / (2 a), quad f^* = d - b^2 / (4 a). $ <nonum-eq>
  ] <prop:lq-quadratic-min>

  #proof[
    By @eq:lq-completed-square, $f(x) = a z^2 + d - b^2 / (4 a)$ with
    $z = x + b / (2 a)$. Since $a > 0$, the homogeneous quadratic
    $a z^2$ has its unique minimum at $z^* = 0$, where it is $0$
    (@sec:lq-quadratic). Translating back, $x^* = z^* - b / (2 a) =
    -b / (2 a)$, and $f^* = d - b^2 / (4 a)$.
  ]

  For $a < 0$ the same computation shows that $-b / (2 a)$ is the
  unique maximum, and the minimum is $-infinity$.#extra Many readers
  know the formula $x^* = -b / (2 a)$ by heart, as the vertex of a
  parabola or as the root of the derivative $f'(x) = 2 a x + b$. What
  matters here is not the formula but the method: the function looked
  complicated, we changed the space with a very simple map, we
  recognized a function that we can minimize, and we translated the
  answer back.

  #example(title: "Completing the square")[
    Minimize $f(x) = 2 x^2 - 8 x$. Here $a = 2$ and $b = -8$, so
    $s = b / (2 a) = -2$ and $z = x - 2$. In the new variable,
    $f = 2 z^2 - 8$, whose minimum is at $z^* = 0$. Translating back,
    $x^* = 2$ and $f^* = -8$; indeed $f(2) = 8 - 16 = -8$.
  ] <ex:lq-completing-square>

  The change of variables also solves the problem on a box. In the
  variable $z$ the box $[x_(-), x_(+)]$ becomes $[x_(-) + s, x_(+) + s]$, and
  @prop:lq-quadratic-box applies to $a z^2$ on this box. Translated
  back, for $a > 0$ the minimum is at the point of $[x_(-), x_(+)]$ closest
  to the vertex $-b / (2 a)$. For example, $f(x) = 2 x^2 - 8 x$ on
  $[3, 5]$ has its vertex $2$ to the left of the box, so the minimum is
  at $x^* = 3$, with $f^* = -6$, and the maximum at $x = 5$, with
  $f(5) = 10$.#extra

  #important-box[
    When a problem is too hard, change the space in which you look at
    it. A good change of variables (here, a translation) turns the
    problem into one whose solution we recognize; the solution is then
    mapped back to the original variables. This idea returns, in more
    elaborate forms, throughout optimization.
  ]

  These examples show that some optimization problems are not only
  solvable but easy, when the functions are simple enough. The rest of
  this part of the book moves slowly away from this situation: a
  little more complexity makes problems somewhat harder, and a little
  more, if we are not careful, makes them very hard. The first step
  away is to let the function depend on many variables.

  == Functions of Many Variables <sec:lq-many-variables>

  The functions of real applications do not depend on one variable but
  on $n$ of them, and $n$ can be huge: in the largest machine learning
  models it is in the billions or more. For most of the theory, the
  exact value of $n$ does not matter; what matters is that $n > 1$. We
  will draw examples with $n = 2$ or $n = 3$, simply because these are
  the only cases we can draw, but the reader should keep in mind that
  the same ideas must work when $n$ is very large.

  Adding variables is not free. The space $RR^n$ is the Cartesian
  product of $n$ copies of $RR$, and every new variable multiplies the
  number of places where the minimum could be. A simple count makes
  this concrete. Suppose that we know that the minimum lies in the
  unit box $[0, 1]^n$, and suppose, even more, that each variable can
  only take the value $0$ or $1$. Then the candidates are the corners
  of the box, and there are $2^n$ of them: the number of points to
  check doubles with every new variable. With $n = 10$ there are about
  a thousand corners, with $n = 30$ about a billion, and with $n = 100$
  about $10^30$, far more than any computer will ever examine one by
  one.#extra

  A second difficulty is our intuition, which does not work beyond two
  or three dimensions. We cannot imagine a space with ten thousand
  dimensions. So we need tools that let us study, in two or three
  dimensions, what happens in many. This section introduces three of
  them: the geometric meaning of the inner product, level sets, and
  the restriction of a function to a line.

  === Angles and the inner product

  The inner product $x^T y$ of two vectors of $RR^n$
  (@def:inner-product) is a single number, and for optimization its
  most important meaning is geometric: it tells whether, and how much,
  two vectors point in the same direction. For non-zero vectors, the
  Cauchy--Schwarz inequality (@thm:cauchy-schwarz) says that
  $x^T y \/ (norm(x)_2 norm(y)_2)$ lies between $-1$ and $1$, so there
  is exactly one angle $theta in [0, pi]$ with
  $ x^T y = norm(x)_2 norm(y)_2 cos theta. $ <eq:lq-cosine>
  This $theta$ is the _angle_ between $x$ and $y$. In the plane and in
  space it is the usual angle between two arrows; in $RR^n$, formula
  @eq:lq-cosine is its definition. For unit vectors the norms are $1$,
  and the inner product is just $cos theta$.

  The sign of the inner product therefore has a simple meaning. If
  $x^T y > 0$, the angle is less than $90$ degrees: the two vectors
  point roughly in the same direction, and the larger $x^T y$ (for
  fixed norms), the better they agree. If $x^T y = 0$, they are
  orthogonal. If $x^T y < 0$, the angle is more than $90$ degrees: they
  point in roughly opposite directions, and exactly opposite when
  $cos theta = -1$. This reading of the inner product will be used
  again and again to decide in which direction to move.

  === Graphs, level sets and contour plots

  The graph of $f: RR^n -> RR$ is a subset of $RR^(n+1)$, one dimension
  more than the space of the variables. So we can draw it only for
  $n = 2$, as a surface in three-dimensional space. The level sets
  $L(f, v)$ of @def:level-set, instead, live in the space of the
  variables $RR^n$. For $n = 2$ they are curves in the plane, and for
  $n = 3$ surfaces in space. A _contour plot_ shows several level sets
  together, usually for equally spaced values $v$. It works exactly
  like the contour lines of a topographic map, drawn every $100$
  meters of altitude: where the lines are close together, the function
  changes quickly, as on a steep slope; where they are far apart, it
  changes slowly.

  === Tomography

  The third tool reduces a function of many variables to a function of
  one variable, which we know how to picture. It comes from the way an
  algorithm works. An algorithm that minimizes $f$ sits at some point
  $x$ and asks whether there is a better point nearby. Any other point
  can be reached from $x$ by moving along some direction $d$. (How to
  choose $d$ is the subject of later chapters.) So it is natural to
  forget all of $RR^n$ except the line through $x$ along $d$, and to
  look at what $f$ does on that line.

  #definition(title: "Tomography")[
    Let $f: RR^n -> RR$, a point $x in RR^n$ and a direction
    $d in RR^n$, $d != 0$. The _tomography_ of $f$ at $x$ along $d$ is
    the function of one real variable
    $ phi_(x, d) (alpha) = f(x + alpha d), quad alpha in RR. $ <eq:lq-tomography>
  ] <def:tomography>

  The number $alpha$ is the step: how far we move from $x$ along $d$.
  Often only positive steps interest us, and then $alpha >= 0$ and we
  look at a half-line. The name is not universal; the same object is
  often simply called the restriction of $f$ to a line.#extra It comes
  from computed tomography (CT) in medicine, where a scanner takes many
  images of thin slices of the body and puts them together to show
  what is inside. Here each tomography is a slice of the graph of $f$:
  the intersection of the graph with the vertical plane that contains
  the line ${x + alpha d : alpha in RR}$. By looking at the slices
  along enough directions, we get a sense of the shape of $f$. A
  special case is $d = e_i$, a vector of the canonical basis: then all
  the variables except $x_i$ are kept fixed, and we see how $f$ changes
  when only $x_i$ changes.

  Only the direction of $d$ matters, not its length. If we replace $d$
  by $c d$ with $c > 0$, then $phi_(x, c d) (alpha) = f(x + alpha c d)
  = phi_(x, d) (c alpha)$: the same points are reached with a step $c$
  times shorter, and the graph of the tomography is only compressed
  horizontally. For this reason we usually take $norm(d)_2 = 1$.

  == Linear Functions of Several Variables <sec:lq-linear-n>

  The linear function $b x$ of @sec:lq-linear has a direct analogue
  with many variables. Since $x$ is now a vector, the fixed coefficient
  must be a vector too, and the product becomes an inner product:
  $ f(x) = b^T x = b_1 x_1 + b_2 x_2 + dots.c + b_n x_n, $ <eq:lq-linear-n>
  with $b in RR^n$ fixed. In other words, a linear function of $n$
  variables is a sum of $n$ linear functions of one variable each.
  There is also a second, more abstract definition: $f$ is linear if
  $f(alpha x) = alpha f(x)$ and $f(x + z) = f(x) + f(z)$ for all
  $x, z in RR^n$ and $alpha in RR$. The two definitions agree.

  #proposition(title: "The two definitions of a linear function agree")[
    A function $f: RR^n -> RR$ satisfies $f(alpha x) = alpha f(x)$ and
    $f(x + z) = f(x) + f(z)$ for all $x, z in RR^n$ and $alpha in RR$ if
    and only if there is a vector $b in RR^n$ with $f(x) = b^T x$ for
    every $x$. This vector is unique, and $b_i = f(e_i)$.
  ] <prop:lq-linear-characterization>

  #proof(extra: true)[
    If $f(x) = b^T x$, the two properties follow from the rules of the
    inner product: $b^T (alpha x) = alpha b^T x$ and
    $b^T (x + z) = b^T x + b^T z$. Conversely, assume the two properties
    and set $b_i = f(e_i)$. Every $x$ is the combination
    $x = x_1 e_1 + dots.c + x_n e_n$ of the canonical basis. Applying
    additivity $n - 1$ times and then homogeneity to each term gives
    $ f(x) = f(x_1 e_1) + dots.c + f(x_n e_n)
      = x_1 f(e_1) + dots.c + x_n f(e_n) = b^T x. $ <nonum-eq>
    The vector is unique because any $b$ with $f(x) = b^T x$ must
    satisfy $b_i = b^T e_i = f(e_i)$.
  ]

  For $n = 2$ the graph of a linear function is a plane through the
  origin in three-dimensional space. Its level sets are more
  informative: for equally spaced values they are parallel, equally
  spaced lines, all orthogonal to the vector $b$ (@fig:lq-linear-levels).

  #proposition(title: "Level sets of a linear function")[
    Let $f(x) = b^T x$ with $b != 0$. If $x$ and $z$ belong to the same
    level set of $f$, then $b^T (z - x) = 0$: every level set is
    orthogonal to $b$. For $n = 2$ the level sets are parallel lines,
    and the level sets for equally spaced values are equally spaced.
  ] <prop:lq-linear-levels>

  #proof[
    If $x$ and $z$ are in $L(f, v)$, then $b^T x = v = b^T z$, so
    $b^T z - b^T x = b^T (z - x) = 0$: the segment from $x$ to $z$ is
    orthogonal to $b$. For $n = 2$, the set ${x : b^T x = v}$ is
    therefore the line through any one of its points orthogonal to $b$,
    and the lines for different $v$ are parallel. The point
    $v b \/ norm(b)_2^2$ belongs to $L(f, v)$ and lies on the line
    spanned by $b$, at distance $abs(v) \/ norm(b)_2$ from the origin;
    so increasing $v$ by a fixed amount always moves the line by the
    same distance.#extra
  ]

  #figure(diagram(length: 1.2cm, {
    import cetz.draw: *
    fig-axes((-2.4, -2.4), (2.4, 2.4))
    for v in (-4, -2, 0, 2, 4) {
      let lo = calc.max(-2.2, (v - 2.2) / 2)
      let hi = calc.min(2.2, (v + 2.2) / 2)
      line((lo, v - 2 * lo), (hi, v - 2 * hi), stroke: fig-colors.muted)
    }
    content((-2.2, 0.4), $f = -4$, anchor: "east")
    content((-1.1, 2.2), $f = 0$, anchor: "south")
    content((0.9, 2.2), $f = 4$, anchor: "south")
    fig-vector((0, 0), (2, 1), label: $b$)
    fig-vector((0, 0), (-0.894, -0.447), label: $-b \/ norm(b)_2$,
      color: fig-colors.secondary, label-anchor: "north-east")
  }), caption: [Level sets of the linear function $f(x) = 2 x_1 + x_2$,
  that is, $b = [2, 1]^T$, for the values $-4, -2, 0, 2, 4$. They are
  parallel, equally spaced lines orthogonal to $b$, and the function
  increases in the direction of $b$. The unit vector $-b \/ norm(b)_2$
  is the direction along which $f$ decreases fastest.])
  <fig:lq-linear-levels>

  A linear function looks the same everywhere: the picture around any
  point is the same as around the origin. So, to compute its
  tomographies, we may as well start at $x = 0$. For any direction $d$,
  by @eq:lq-cosine,
  $ phi_(0, d) (alpha) = b^T (alpha d) = alpha thin b^T d
    = alpha norm(b)_2 norm(d)_2 cos theta, $ <nonum-eq>
  where $theta$ is the angle between $d$ and $b$. (From any other point
  $x$ the tomography is the same line shifted up by the constant
  $f(x)$.) For a fixed direction, this is a linear function of the
  step $alpha$, with slope $norm(b)_2 norm(d)_2 cos theta$. This is no
  surprise: the graph of $f$ is a plane, the tomography is its
  intersection with a vertical plane, and two planes meet in a line.

  Now let the direction $d$, of unit length, turn around the origin,
  like the beam of a radar. When $d$ points along $b$, $theta = 0$ and
  the slope is $norm(b)_2$: the tomography is the steepest increasing
  line. As $d$ turns away from $b$, $cos theta$ decreases and the line
  becomes less steep, until $d$ is orthogonal to $b$: then the slope is
  $0$ and the tomography is flat, since $d$ runs along a level set.
  Turning further, the slope becomes negative, and when $d$ points
  exactly against $b$, $theta = pi$, the tomography is the steepest
  decreasing line, with slope $-norm(b)_2$. Then the slope grows again
  until it becomes positive.

  A linear function with $b != 0$ has no minimum on $RR^n$. But
  suppose that we must take one step of a fixed length from the
  current point, and may only choose its direction. Which direction
  gives the smallest value? The sweep above answers the question: the
  slope of the tomography is smallest when $cos theta = -1$.

  #proposition(title: "Steepest decrease of a linear function")[
    Let $f(x) = b^T x$ with $b != 0$. Among all directions $d$ with
    $norm(d)_2 = 1$, the slope $b^T d$ of the tomography is smallest
    for $d = -b \/ norm(b)_2$, where it equals $-norm(b)_2$; it is
    largest for $d = b \/ norm(b)_2$, where it equals $norm(b)_2$.
  ] <prop:lq-steepest-linear>

  #proof[
    By @eq:lq-cosine, $b^T d = norm(b)_2 cos theta$, and
    $-1 <= cos theta <= 1$. The value $cos theta = -1$ is reached only
    when $d$ points exactly against $b$, that is, $d = -b \/ norm(b)_2$,
    and the value $cos theta = 1$ only for $d = b \/ norm(b)_2$.
  ]

  So a step of length $1$ along $-b \/ norm(b)_2$ decreases $f$ by
  $norm(b)_2$, the most that any step of that length can achieve; a
  step orthogonal to $b$ leaves the value unchanged; a step along $b$
  increases it as much as possible. We will see later that $b$ is the
  gradient of $f$, and that moving against the gradient is the basic
  idea of the simplest minimization method.

  #important-box[
    For a linear function $b^T x$, the level sets are orthogonal to
    $b$, the function grows fastest along $b$, and it decreases fastest
    along $-b$. The inner product $b^T d = norm(b)_2 norm(d)_2 cos theta$
    tells, through the sign of $cos theta$, whether a direction $d$ goes
    up, stays level, or goes down.
  ]

  == Quadratic Forms <sec:lq-quadratic-forms>

  Linear functions are too simple to be interesting: they have no
  minimum at all. The next step is quadratic functions. The most
  direct analogue of @eq:lq-linear-n is a sum of quadratic functions of
  one variable each,
  $ f(x) = sum_(i=1)^n (a_i x_i^2 + b_i x_i), $ <nonum-eq>
  which we call _separable_, because each variable appears in its own
  term. The most important example is the squared Euclidean norm
  $norm(x)_2^2 = x_1^2 + dots.c + x_n^2$. (The norm $norm(x)_2$ and its
  square have the same level sets, so we often do not distinguish
  them.) If all $a_i != 0$, the linear terms can be removed by the
  change of variables of @sec:lq-change-variables, applied to each
  variable separately: $z_i = x_i + b_i \/ (2 a_i)$ moves the origin to
  the point where every term has its vertex. So we may look only at
  homogeneous functions, centered at the origin.

  Consider, for $n = 2$, the family $f(x) = a x_1^2 + x_2^2$ with
  $a > 0$. For $a = 1$ the function is the squared norm, and its level
  sets are circles centered at the origin. For $a != 1$ they are
  ellipses. The level set $f = 1$ meets the $x_1$ axis at
  $x_1 = plus.minus 1 \/ sqrt(a)$ and the $x_2$ axis at
  $x_2 = plus.minus 1$. So if $a < 1$, the function grows more slowly
  along $x_1$ than along $x_2$, the level set reaches farther along
  $x_1$, and the ellipses are stretched horizontally; if $a > 1$ they
  are stretched vertically. The farther $a$ is from $1$, the more
  elongated the ellipses.

  These separable functions are not the general quadratic functions.
  The general _homogeneous quadratic function_ of $n$ variables is
  $ f(x) = x^T Q x = sum_(i=1)^n sum_(j=1)^n q_(i j) x_i x_j, $ <eq:lq-quadratic-form>
  where $Q in RR^(n times n)$ is a fixed square matrix. This is the
  quadratic form of $Q$ already met in @sec:oe-spectral. For example,
  with
  $ Q = mat(1, 2; 2, 3), quad
    Q x = mat(x_1 + 2 x_2; 2 x_1 + 3 x_2), quad
    x^T Q x = x_1^2 + 4 x_1 x_2 + 3 x_2^2. $ <nonum-eq>
  Besides the squares $x_1^2$ and $x_2^2$, which come from the diagonal
  entries of $Q$, there is a _cross term_ $x_1 x_2$, which comes from
  the off-diagonal entries. A separable homogeneous quadratic is the
  special case of a diagonal matrix $Q$: no cross terms.

  The matrix $Q$ can always be taken symmetric. This is a small
  observation with large consequences.

  #proposition(title: "Symmetrizing a quadratic form")[
    For every $Q in RR^(n times n)$ and every $x in RR^n$,
    $ x^T Q x = x^T ((Q + Q^T) / 2) x, $ <eq:lq-symmetrize>
    and the matrix $(Q + Q^T) \/ 2$ is symmetric.
  ] <prop:lq-symmetrize>

  #proof[
    The idea is that a number is equal to its own transpose. The
    product $x^T Q x$ is a number, that is, a $1 times 1$ matrix, and
    the transpose of a $1 times 1$ matrix is the matrix itself. So,
    using $(A B C)^T = C^T B^T A^T$,
    $ x^T Q x = (x^T Q x)^T = x^T Q^T x. $ <nonum-eq>
    A number is also the average of itself with itself, so
    $ x^T Q x = 1 / 2 (x^T Q x + x^T Q^T x) = x^T ((Q + Q^T) / 2) x. $ <nonum-eq>
    Finally, $((Q + Q^T) \/ 2)^T = (Q^T + Q) \/ 2$, so the matrix is
    symmetric.
  ]

  For instance, the non-symmetric matrix $mat(1, 3; 1, 3)$ gives
  $x_1^2 + 4 x_1 x_2 + 3 x_2^2$, the same function as the symmetric
  matrix of the example above, which is its symmetrized version.#extra
  Symmetrizing changes the matrix but not the function. So in the rest
  of this part of the book _every square matrix $Q$ that defines a
  quadratic function is symmetric_: if it is not, we replace it by
  $(Q + Q^T) \/ 2$. As a small bonus, a symmetric matrix needs only
  about half the memory, since the entries below the diagonal repeat
  those above it. The real reward, as we will see now, is that
  symmetric matrices have real eigenvalues and orthonormal
  eigenvectors (@thm:spectral).

  The function $x^T Q x$ is a multivariate parabola, and like the
  parabola $a x^2$ it is symmetric with respect to the origin:
  $ f(-x) = (-x)^T Q (-x) = x^T Q x = f(x), $ <nonum-eq>
  because the two minus signs cancel. So the origin is the natural
  center from which to look at $f$. Its tomographies at $x = 0$ are
  $ phi_(0, d) (alpha) = (alpha d)^T Q (alpha d)
    = alpha^2 thin d^T Q d. $ <eq:lq-quadratic-tomography>
  Each of them is a homogeneous quadratic function of one variable, as
  in @sec:lq-quadratic, with curvature $d^T Q d$. This number depends
  only on $Q$ and on the direction $d$. Its sign says whether the
  parabola along $d$ opens upward or downward, and its size how steep
  it is. To understand $f$, we must understand which values $d^T Q d$
  can take as $d$ changes, and this is exactly what the eigenvalues of
  $Q$ tell us.

  == Eigenvalues and the Shape of a Quadratic Form <sec:lq-quadratic-shape>

  Recall that an eigenvector of $Q$ is a vector $v != 0$ with
  $Q v = lambda v$ (@def:eigenvalue): a direction that $Q$ maps onto
  itself, only stretched by the factor $lambda$. If $v$ is an
  eigenvector, so is $-v$, with the same eigenvalue, so the sign of an
  eigenvector does not matter. Since $Q$ is symmetric, the spectral
  theorem (@thm:spectral) gives
  $ Q = U D U^T = sum_(i=1)^n lambda_i u_i u_i^T,
    quad D = diag(lambda_1, dots, lambda_n), $ <nonum-eq>
  where the eigenvalues are real and the eigenvectors $u_1, dots, u_n$,
  the columns of the orthogonal matrix $U$, form an orthonormal basis
  of $RR^n$. Non-symmetric matrices may have complex eigenvalues, which
  are pairs of real numbers and cannot be ordered: one more reason to
  work only with symmetric matrices. We order the eigenvalues from the
  largest to the smallest,
  $ lambda_1 >= lambda_2 >= dots.c >= lambda_n, $ <nonum-eq>
  so that $lambda_max = lambda_1$ and $lambda_min = lambda_n$.

  The spectral theorem has a simple geometric meaning for quadratic
  functions. In the rotated coordinates $z = U^T x$, which measure $x$
  along the eigenvectors, we have $x = U z$ and
  $ x^T Q x = z^T U^T U D U^T U z = z^T D z
    = sum_(i=1)^n lambda_i z_i^2. $ <eq:lq-rotated>
  So every quadratic form is separable after a rotation of the space.
  If all the eigenvalues are positive, a further stretch of each axis,
  $w_i = sqrt(lambda_i) thin z_i$, turns it into $norm(w)_2^2$, whose
  level sets are circles. We will use this change of space many times.

  The eigenvalues also give the range of the curvatures $d^T Q d$ in
  @eq:lq-quadratic-tomography. Since $(c d)^T Q (c d) = c^2 d^T Q d$
  and $(c d)^T (c d) = c^2 d^T d$, only the direction of $d$ matters if
  we divide by $d^T d$, or, equivalently, take $norm(d)_2 = 1$.

  #proposition(title: "Variational characterization of the extreme eigenvalues")[
    Let $Q in RR^(n times n)$ be symmetric with eigenvalues
    $lambda_1 >= dots.c >= lambda_n$ and orthonormal eigenvectors
    $u_1, dots, u_n$. Then
    $ lambda_n = min_(d != 0) (d^T Q d) / (d^T d)
      = min_(norm(d)_2 = 1) d^T Q d, quad
      lambda_1 = max_(d != 0) (d^T Q d) / (d^T d)
      = max_(norm(d)_2 = 1) d^T Q d. $ <nonum-eq>
    The minimum is attained at $d = plus.minus u_n$ and the maximum at
    $d = plus.minus u_1$. More generally, $u_i^T Q u_i = lambda_i$ for
    every $i$.
  ] <prop:lq-rayleigh>

  #proof[
    By @thm:quadratic-form-bounds,
    $lambda_n norm(d)_2^2 <= d^T Q d <= lambda_1 norm(d)_2^2$ for every
    $d$, so for $d != 0$ the ratio lies between $lambda_n$ and
    $lambda_1$. The bounds are attained: for a unit eigenvector $u_i$,
    using $Q u_i = lambda_i u_i$,
    $ u_i^T Q u_i = u_i^T (lambda_i u_i) = lambda_i norm(u_i)_2^2
      = lambda_i. $ <nonum-eq>
    With $i = n$ and $i = 1$ this gives the minimum and the maximum, and
    $-u_i$ gives the same value.
  ]

  The ratio $d^T Q d \/ d^T d$ is called the _Rayleigh quotient_ of
  $Q$.#extra In terms of tomographies, the proposition says that along
  any unit direction $d$ the tomography at the origin is the parabola
  $alpha^2 d^T Q d$, with a curvature between $lambda_n$ and
  $lambda_1$; it is exactly $lambda_i$ along the eigenvector $u_i$.
  The eigenvalues tell us how steep the tomographies can be, and with
  which sign. The signs are so important that the possible cases have
  names.

  #definition(title: "Definite, semidefinite and indefinite matrices")[
    A symmetric matrix $Q$ with eigenvalues
    $lambda_1 >= dots.c >= lambda_n$ is _positive definite_, written
    $Q succ 0$, if $lambda_n > 0$, that is, if all its eigenvalues are
    positive. It is _positive semidefinite_, written $Q succ.eq 0$, if
    $lambda_n >= 0$. It is _negative definite_, written $Q prec 0$, if
    $lambda_1 < 0$, and _negative semidefinite_, written
    $Q prec.eq 0$, if $lambda_1 <= 0$. It is _indefinite_ if it has
    both positive and negative eigenvalues, that is, if
    $lambda_1 > 0 > lambda_n$.
  ] <def:definiteness>

  The first two cases are the SPD and SPSD matrices of @def:spd, and
  by @prop:spd-quadratic-form $Q succ 0$ means $x^T Q x > 0$ for all
  $x != 0$. A matrix is negative (semi)definite exactly when $-Q$ is
  positive (semi)definite. A matrix can be both positive and negative
  semidefinite only if all its eigenvalues are $0$, that is, $Q = 0$.

  Let us now look at the four main cases on matrices of size $2$ that
  share the same eigenvectors, so that only the eigenvalues change.

  #example(title: "Tomographies of three quadratic forms")[
    Take the orthonormal eigenvectors
    $u_1 = [1, 1]^T \/ sqrt(2)$ and $u_2 = [-1, 1]^T \/ sqrt(2)$, and
    three choices of eigenvalues:
    $ Q_1 = mat(6, 2; 2, 6) quad (lambda = 8, 4), quad
      Q_2 = mat(4, 4; 4, 4) quad (lambda = 8, 0), quad
      Q_3 = mat(2, 6; 6, 2) quad (lambda = 8, -4). $ <nonum-eq>
    One checks directly that $Q_1 u_1 = 8 u_1$ and
    $Q_1 u_2 = 4 u_2$, and similarly for the others. Along the unit
    direction $d = [cos theta, sin theta]^T$, the curvature of the
    tomography at the origin is
    $ d^T Q d = lambda_1 cos^2 (theta - pi \/ 4)
      + lambda_2 sin^2 (theta - pi \/ 4), $ <nonum-eq>
    because $theta - pi \/ 4$ is the angle between $d$ and $u_1$.
    @fig:lq-curvature-sweep plots it for the three matrices. For
    instance, along $d = e_1$ the curvatures are the entries
    $(Q_k)_(1 1)$, that is $6$, $4$ and $2$; along $u_1$ they are all
    $8$, and along $u_2$ they are $4$, $0$ and $-4$.
  ] <ex:lq-three-forms>

  #figure(diagram(plot.plot(..fig-plot-style, x-label: [$theta$ (degrees)],
    y-label: $d^T Q d$, x-min: 0, x-max: 180,
    y-min: -6, y-max: 11, x-tick-step: 45, y-tick-step: 4,
    legend: "inner-north-east", {
      let curv(l1, l2) = t => {
        let s = (t - 45) * calc.pi / 180
        l1 * calc.pow(calc.cos(s), 2) + l2 * calc.pow(calc.sin(s), 2)
      }
      plot.add(((0, 0), (180, 0)), style: (stroke: (paint:
        fig-colors.muted, dash: "dashed")))
      plot.add(domain: (0, 180), samples: 90, curv(8, 4),
        style: (stroke: fig-colors.primary + 1pt), label: $Q_1$)
      plot.add(domain: (0, 180), samples: 90, curv(8, 0),
        style: (stroke: fig-colors.secondary + 1pt), label: $Q_2$)
      plot.add(domain: (0, 180), samples: 90, curv(8, -4),
        style: (stroke: fig-colors.tertiary + 1pt), label: $Q_3$)
    })), caption: [Curvature $d^T Q d$ of the tomography at the origin
  along the unit direction $d = [cos theta, sin theta]^T$, for the three
  matrices of @ex:lq-three-forms. All curves reach their maximum
  $lambda_1 = 8$ along $u_1$ ($theta = 45$ degrees) and their minimum
  $lambda_2$ along $u_2$ ($theta = 135$ degrees). For $Q_1$ every
  parabola opens upward; for $Q_2$ one direction gives a flat
  tomography; for $Q_3$ the directions near $u_2$ give parabolas that
  open downward.]) <fig:lq-curvature-sweep>

  In the positive definite case $Q_1$, every tomography at the origin
  is a parabola that opens upward. Turning $d$ only changes its
  curvature, between the flattest one, $4 alpha^2$ along $plus.minus
  u_2$, and the steepest one, $8 alpha^2$ along $plus.minus u_1$.
  Moving away from $0$ in any direction, the function grows, so the
  origin is the unique minimum, and there is no maximum.

  In the positive semidefinite case $Q_2$, the picture is the same,
  except that along $plus.minus u_2$ the curvature is $0$: the
  tomography is completely flat. Indeed
  $x^T Q_2 x = 4 (x_1 + x_2)^2$, which is $0$ on the whole line
  $x_2 = -x_1$ spanned by $u_2$. The minimum value is still $0$, but
  now every point of this line is a minimum: the optimal value is
  unique, and the optimal solutions are infinitely many, as anticipated
  in @sec:mo-optimization-problems.

  In the indefinite case $Q_3$, the curvature $d^T Q_3 d$ is positive
  for some directions, negative for others, and zero in between, where
  the tomography is flat. Along $u_2$ the tomography is
  $-4 alpha^2$, the steepest parabola that opens downward, so going
  far enough along $u_2$ makes $f$ as negative as we like; along $u_1$
  it is $8 alpha^2$, and $f$ becomes as large as we like. There is
  neither a minimum nor a maximum. Finally, if both eigenvalues are
  negative, all the tomographies are parabolas that open downward,
  the steepest along the eigenvector of the most negative eigenvalue.
  Then there is no minimum, and the maximum is $0$, at the origin.

  #theorem(title: "Minima and maxima of a homogeneous quadratic function")[
    Let $Q in RR^(n times n)$ be symmetric and $f(x) = x^T Q x$ on
    $RR^n$. If $Q succ 0$, the unique minimum is $x^* = 0$, with
    $f^* = 0$, and $f$ is unbounded above. If $Q succ.eq 0$, the minimum
    value is $f^* = 0$, attained at $x = 0$ and possibly at other
    points, and $f$ is unbounded above unless $Q = 0$. If $Q prec 0$ or
    $Q prec.eq 0$, the same holds with minimum and maximum exchanged:
    the maximum value is $0$ and the minimum is $-infinity$ (unless
    $Q = 0$). If $Q$ is indefinite, $f$ has neither a minimum nor a
    maximum.
  ] <thm:lq-homogeneous-min>

  #proof[
    By @thm:quadratic-form-bounds,
    $lambda_n norm(x)_2^2 <= f(x) <= lambda_1 norm(x)_2^2$. If
    $Q succ.eq 0$, then $lambda_n >= 0$, so $f(x) >= 0 = f(0)$ for every
    $x$: the minimum value is $0$, at the origin. If moreover
    $Q succ 0$, then $f(x) >= lambda_n norm(x)_2^2 > 0$ for every
    $x != 0$, so the origin is the only minimum. In both cases, if
    $lambda_1 > 0$, the tomography along $u_1$ is
    $f(alpha u_1) = lambda_1 alpha^2$ by @prop:lq-rayleigh, which grows
    to $+infinity$, so there is no maximum. If $Q$ is indefinite, then
    $f(alpha u_n) = lambda_n alpha^2 -> -infinity$ and
    $f(alpha u_1) = lambda_1 alpha^2 -> +infinity$ as
    $alpha -> infinity$, so neither a minimum nor a maximum exists. The
    negative cases follow by applying the positive ones to $-f$, whose
    matrix is $-Q$.
  ]

  In the semidefinite case, the theorem says "possibly at other
  points". These other points can be described exactly: they form the
  kernel of $Q$. Indeed, in the rotated coordinates @eq:lq-rotated,
  $f(x) = sum_i lambda_i z_i^2$ with all $lambda_i >= 0$, so $f(x) = 0$
  if and only if $z_i = 0$ for every $i$ with $lambda_i > 0$, that is,
  $D z = 0$, which is the same as $Q x = U D z = 0$. So the set of
  minima is $ker(Q)$, the span of the eigenvectors with eigenvalue
  $0$.#extra

  === Level sets: ellipses and their axes

  The eigenvalues also describe the level sets of $f$. For $Q = I$,
  the function is $norm(x)_2^2$, all the eigenvalues are $1$, every
  direction is an eigenvector, and the level sets are circles: no
  direction is special. For a positive definite $Q$ with different
  eigenvalues, the level sets are ellipses (ellipsoids for $n > 2$),
  as in @fig:lq-ellipses. A level set passes through points at the
  same height. If it reaches farther from the origin in one direction
  than in another, the function grows more slowly in that direction.
  The slowest growth is along the eigenvector of the smallest
  eigenvalue and the fastest along the eigenvector of the largest, so
  the long axis of the ellipse lies along $u_n$ and the short axis
  along $u_1$.

  #proposition(title: "Axes of the level sets")[
    Let $Q succ 0$ with eigenvalues $lambda_1 >= dots.c >= lambda_n > 0$
    and orthonormal eigenvectors $u_1, dots, u_n$, and let $c > 0$. The
    level set $L(f, c)$ of $f(x) = x^T Q x$ is an ellipsoid centered at
    the origin, whose axes point along the eigenvectors; the half-axis
    along $u_i$ has length $sqrt(c \/ lambda_i)$.
  ] <prop:lq-ellipse-axes>

  #proof[
    The idea is to move along one eigenvector and find where the
    function reaches the value $c$. By @prop:lq-rayleigh, the
    tomography along the unit eigenvector $u_i$ is
    $ phi_(0, u_i) (alpha) = alpha^2 u_i^T Q u_i = lambda_i alpha^2. $ <nonum-eq>
    It equals $c$ when $lambda_i alpha^2 = c$, that is, for
    $alpha = plus.minus sqrt(c \/ lambda_i)$. So the level set meets the
    line spanned by $u_i$ at distance $sqrt(c \/ lambda_i)$ from the
    origin, on both sides. To see that the whole level set is an
    ellipsoid with these axes, use the rotated coordinates
    @eq:lq-rotated: the equation $f(x) = c$ becomes
    $ sum_(i=1)^n z_i^2 / (c \/ lambda_i) = 1, $ <nonum-eq>
    the equation of an ellipsoid with half-axes $sqrt(c \/ lambda_i)$
    along the coordinate axes of $z$, which are the directions
    $u_i$.#extra
  ]

  #figure(diagram(length: 1.6cm, {
    import cetz.draw: *
    fig-axes((-1.8, -1.8), (1.8, 1.8))
    let r = 1 / calc.sqrt(2)
    for c in (1, 4, 9) {
      let a1 = calc.sqrt(c / 8)
      let a2 = calc.sqrt(c / 4)
      let pts = range(0, 73).map(k => {
        let t = k * 2 * calc.pi / 72
        let z1 = a1 * calc.cos(t)
        let z2 = a2 * calc.sin(t)
        ((z1 - z2) * r, (z1 + z2) * r)
      })
      line(..pts, close: true, stroke: fig-colors.primary)
    }
    fig-vector((0, 0), (r, r), label: $u_1$,
      color: fig-colors.secondary, label-anchor: "west")
    fig-vector((0, 0), (-r, r), label: $u_2$,
      color: fig-colors.tertiary, label-anchor: "east")
  }), caption: [Level sets $f = 1, 4, 9$ of $f(x) = x^T Q_1 x$ with
  $Q_1 = mat(6, 2; 2, 6)$, whose eigenvalues are $8$ (eigenvector $u_1$)
  and $4$ (eigenvector $u_2$). The axes of the ellipses lie along the
  eigenvectors. Along $u_1$ the function grows faster, so the half-axes
  are shorter: $sqrt(c \/ 8)$, against $sqrt(c \/ 4)$ along $u_2$.])
  <fig:lq-ellipses>

  The half-axis $sqrt(c \/ lambda_i)$ grows when $lambda_i$ shrinks: the
  closer an eigenvalue is to $0$, the more the ellipse is stretched in
  the direction of its eigenvector, and when the eigenvalue becomes $0$
  the axis becomes infinitely long. This is the positive semidefinite
  case. For $Q_2$ of @ex:lq-three-forms the level set $f = c$ is the
  pair of parallel lines $x_1 + x_2 = plus.minus sqrt(c) \/ 2$: an
  "ellipse" with one infinite axis along $u_2$ (left part of
  @fig:lq-degenerate). The graph is a degenerate paraboloid: a
  parabola across the lines and flat along them. Note that the lines
  for equally spaced values are not equally spaced, as they would be
  for a linear function: the function grows faster and faster as we
  move away from the line $x_2 = -x_1$.

  In three dimensions the same happens with surfaces. Take $Q_1$ in the
  variables $x_1, x_2$ and add a third, independent variable with its
  own eigenvalue $lambda$ and eigenvector $e_3 = [0, 0, 1]^T$. The level
  set $f = 1$ is an ellipsoid. As $lambda$ shrinks, the ellipsoid
  becomes longer and longer in the vertical direction, and when
  $lambda = 0$ it becomes an infinite elliptic cylinder around the
  $x_3$ axis. With $n$ variables, several eigenvalues can be zero, and
  the level sets are then infinite in several directions.

  In the indefinite case, the graph is shaped like a saddle. A
  horse's saddle curves up from front to back, to hold the rider in
  place, and curves down from side to side, to sit on the horse. In
  the same way, the graph of $x^T Q_3 x$ curves up along $u_1$ and
  down along the orthogonal direction $u_2$. Its level sets are
  hyperbolas (right part of @fig:lq-degenerate). Points of this kind,
  called _saddle points_, will appear again later. Finally, for a
  negative definite matrix, the graph is a paraboloid upside down, and
  the level sets are again ellipses.

  #figure(grid(columns: 2, column-gutter: 1.5em,
    diagram(length: 1.1cm, {
      import cetz.draw: *
      fig-axes((-1.8, -1.8), (1.8, 1.8))
      for c in (1, 2, 3, 4) {
        for sgn in (-1, 1) {
          let s = sgn * calc.sqrt(c) / 2
          let lo = calc.max(-1.6, s - 1.6)
          let hi = calc.min(1.6, s + 1.6)
          line((lo, s - lo), (hi, s - hi), stroke: fig-colors.primary)
        }
      }
      line((-1.6, 1.6), (1.6, -1.6),
        stroke: (paint: fig-colors.tertiary, dash: "dashed"))
      content((-1.6, 1.6), text(fill: fig-colors.tertiary, $ker(Q_2)$),
        anchor: "south")
    }),
    diagram(length: 1.1cm, {
      import cetz.draw: *
      fig-axes((-1.8, -1.8), (1.8, 1.8))
      let r = 1 / calc.sqrt(2)
      let rot(z1, z2) = ((z1 - z2) * r, (z1 + z2) * r)
      for sgn in (-1, 1) {
        let p4 = range(0, 41).map(k => {
          let z2 = -1.3 + k * 2.6 / 40
          rot(sgn * calc.sqrt((4 + 4 * z2 * z2) / 8), z2)
        })
        line(..p4, stroke: fig-colors.primary)
        let m4 = range(0, 41).map(k => {
          let z1 = -0.9 + k * 1.8 / 40
          rot(z1, sgn * calc.sqrt(1 + 2 * z1 * z1))
        })
        line(..m4, stroke: fig-colors.secondary)
        line(rot(-1.1, sgn * -1.1 * calc.sqrt(2)),
          rot(1.1, sgn * 1.1 * calc.sqrt(2)),
          stroke: (paint: fig-colors.muted, dash: "dashed"))
      }
      content(rot(calc.sqrt(0.5), 0), text(fill: fig-colors.primary,
        $f = 4$), anchor: "south-west")
      content(rot(0, 1), text(fill: fig-colors.secondary, $f = -4$),
        anchor: "south-east")
    })),
    caption: [Left: level sets $f = 1, 2, 3, 4$ of the positive
    semidefinite form $f(x) = x^T Q_2 x = 4 (x_1 + x_2)^2$. Each is a
    pair of parallel lines, and they get closer together as $f$ grows;
    $f$ is zero on the whole dashed line, the kernel of $Q_2$. Right:
    level sets $f = 4$ and $f = -4$ of the indefinite form
    $x^T Q_3 x = 8 z_1^2 - 4 z_2^2$, where $z_i$ is the coordinate along
    $u_i$. They are hyperbolas, separated by the dashed lines on which
    $f = 0$.]) <fig:lq-degenerate>

  #important-box[
    For a homogeneous quadratic function $x^T Q x$ with $Q$ symmetric,
    the eigenvalues tell everything. Their signs say whether there is a
    minimum (all $lambda_i >= 0$), a maximum (all $lambda_i <= 0$) or
    neither (indefinite). Along the eigenvector $u_i$ the function is
    the parabola $lambda_i alpha^2$, and the level sets of a positive
    definite form are ellipsoids with axes along the eigenvectors and
    half-axes proportional to $1 \/ sqrt(lambda_i)$: a small eigenvalue
    means a long, stretched ellipsoid.
  ]

  === Boxes make things hard

  For one variable, once the unconstrained problem was solved, the
  problem on a box was easy too (@prop:lq-quadratic-box). One might
  expect the same here. It is not so: minimizing an indefinite
  quadratic function over a box is NP-hard, even when the function is
  homogeneous, so no efficient algorithm for it is known. We do not
  prove this result, but its source is easy to see. If $Q$ is negative
  definite, the minimum over a box is attained at one of its corners,
  and a box in $RR^n$ has $2^n$ corners, the count we met at the start
  of @sec:lq-many-variables. Essentially, no method is known that
  avoids examining a number of candidates that grows exponentially
  with $n$. So for a long time we will not consider constraints, not
  even boxes, and we will first study unconstrained problems.

  Here _NP-hard_ has a practical meaning: no known algorithm finds an
  optimal solution, or even a solution guaranteed to be approximately
  optimal, in a time that grows only polynomially with the number $n$
  of variables. All known algorithms need, in the worst case, a time
  that grows exponentially with $n$, which is hopeless for the large
  problems we are interested in.

  == Non-Homogeneous Quadratic Functions <sec:lq-nonhomogeneous>

  For a homogeneous quadratic function the answer is simple: the
  minimum, if it exists, is at the origin. To obtain a more
  interesting problem we add a linear term, as we did in one variable
  in @sec:lq-change-variables. From now on we write the general
  quadratic function of $n$ variables as
  $ f(x) = 1/2 x^T Q x + q^T x, quad x in RR^n, $ <eq:lq-quadratic-n>
  where $Q in RR^(n times n)$ is symmetric and $q in RR^n$. The factor
  $1/2$ is only a convenience: multiplying a function by a positive
  constant does not move its minima, and with the $1/2$ the formulas
  below have no factors $2$. As in one variable, we leave out the
  constant term, because it only moves the graph up or down.

  Which matrices $Q$ should we expect? By @thm:lq-homogeneous-min, if
  $Q$ has a negative eigenvalue, the quadratic part goes to $-infinity$
  along the corresponding eigenvector, and we will see that the linear
  term cannot stop it. A model whose objective goes to $-infinity$ is
  a broken model (@sec:mo-optimization-problems). So in practice we
  build our models so that the minimization makes sense, which means
  that $Q$ is positive semidefinite or, even better, positive
  definite. Still, we first treat every non-singular $Q$, because the
  algebra is the same.

  === Non-singular matrices

  Assume that $Q$ is non-singular, that is, none of its eigenvalues is
  $0$; their signs are arbitrary. We use exactly the trick of
  @sec:lq-change-variables: a translation of the space that removes
  the linear term. Set
  $ z = x + s, quad "that is," quad x = z - s, $ <nonum-eq>
  with a shift $s in RR^n$ still to be chosen. Substituting and
  expanding,
  $ f(z - s) & = 1/2 (z - s)^T Q (z - s) + q^T (z - s) \
    & = 1/2 z^T Q z - s^T Q z + 1/2 s^T Q s + q^T z - q^T s \
    & = 1/2 z^T Q z + (q - Q s)^T z + (1/2 s^T Q s - q^T s). $ <eq:lq-translated>
  In the second line, the two cross terms $-1/2 z^T Q s$ and
  $-1/2 s^T Q z$ have been merged into $-s^T Q z$: they are equal
  because $z^T Q s$ is a number, so it equals its transpose
  $s^T Q^T z = s^T Q z$, as $Q$ is symmetric. In the third line,
  $s^T Q z = (Q s)^T z$, again by symmetry. The last term does not
  depend on $z$, so it does not move the minima. The linear term
  vanishes if $Q s = q$, and since $Q$ is non-singular this system
  has exactly one solution, $s = Q^(-1) q$. With this shift,
  $f(z - s) = 1/2 z^T Q z + "const"$ is a homogeneous quadratic
  function of $z$, and @thm:lq-homogeneous-min tells us everything
  about it (the factor $1/2$ changes nothing). Its only candidate
  point is $z = 0$, which corresponds to $x = -s = -Q^(-1) q$.

  #proposition(title: "Quadratic functions with a non-singular matrix")[
    Let $Q in RR^(n times n)$ be symmetric and non-singular, let
    $q in RR^n$, and let $f$ be as in @eq:lq-quadratic-n. If
    $Q succ 0$, the point $-Q^(-1) q$ is the unique minimum of $f$, and
    $f$ is unbounded above. If $Q prec 0$, the point $-Q^(-1) q$ is the
    unique maximum of $f$, and $f$ is unbounded below. If $Q$ is
    indefinite, $f$ has neither a minimum nor a maximum.
  ] <prop:lq-nonsingular-quadratic>

  #proof[
    By @eq:lq-translated with $s = Q^(-1) q$, we have
    $f(x) = 1/2 (x + s)^T Q (x + s) + c$ for every $x$, with a constant
    $c$. The map $x |-> x + s$ is a bijection of $RR^n$, so $f$ has a
    minimum (a maximum) at $x$ exactly when the homogeneous function
    $z |-> 1/2 z^T Q z$ has one at $z = x + s$. By
    @thm:lq-homogeneous-min, for $Q succ 0$ the only minimum is $z = 0$,
    that is, $x = -s = -Q^(-1) q$, and there is no maximum; the case
    $Q prec 0$ is symmetric; for $Q$ indefinite there is neither.
  ]

  In other words, the bowl of a positive definite quadratic function
  is the bowl of $1/2 x^T Q x$ moved so that its bottom is at
  $-Q^(-1) q$. The optimal value is obtained by putting $x^* =
  -Q^(-1) q$ into $f$: $f^* = 1/2 q^T Q^(-1) q - q^T Q^(-1) q =
  -1/2 q^T Q^(-1) q$.#extra In the indefinite case the point
  $-Q^(-1) q$ still exists, but it is neither a minimum nor a maximum:
  through it, some lines see the function as a parabola that opens
  upward and others as a parabola that opens downward. Such a point is
  a _saddle point_ (right part of @fig:lq-degenerate, moved to
  $-Q^(-1) q$); we will meet saddle points again.

  #example(title: "A non-homogeneous quadratic function")[
    Let
    $ Q = mat(6, -2; -2, 6), quad q = vec(10, 5). $ <nonum-eq>
    This matrix has the eigenvalues $8$ and $4$ of $Q_1$ in
    @ex:lq-three-forms, with the eigenvectors exchanged: now
    $Q [1, -1]^T = 8 [1, -1]^T$ and $Q [1, 1]^T = 4 [1, 1]^T$. So
    $Q succ 0$, and the unique minimum solves $Q x = -q$. Since
    $Q^(-1) = 1/32 mat(6, 2; 2, 6)$,
    $ x^* = -Q^(-1) q = -1/32 vec(70, 50) = vec(-2.1875, -1.5625),
    quad f^* = 1/2 q^T x^* = -14.84375. $ <nonum-eq>
    (For a solution of $Q x = -q$ we have $1/2 x^(* T) Q x^* =
    -1/2 q^T x^*$, so $f^* = 1/2 q^T x^*$.)#extra The level sets are ellipses
    centered at $x^*$, with the short axis along $[1, -1]^T$ and the
    long axis along $[1, 1]^T$. We will use this function again to
    test an algorithm in @sec:gm-experiments.
  ] <ex:lq-nonhomogeneous>

  With box constraints nothing new happens: the translation
  $z = x + s$ turns a box into another box, so the problem becomes a
  homogeneous quadratic problem on a box, which is as hard as the one
  discussed in the previous section.

  === Singular matrices: kernel and image

  The interesting case is when $Q$ is singular. Let us keep $Q
  succ.eq 0$, so that its eigenvalues are of two kinds: the good ones,
  strictly positive, and the bad ones, equal to $0$. Negative
  eigenvalues are excluded, because with them there is no minimum at
  all (we prove this below). In two variables there can be one
  eigenvalue of each kind; in a thousand variables there could be,
  for example, $900$ positive eigenvalues and $100$ zero eigenvalues.

  Recall the picture of @sec:lq-quadratic-shape. The level sets of a
  positive definite form are ellipses whose half-axes, along the
  eigenvectors, are proportional to $1 \/ sqrt(lambda_i)$: the smaller
  the eigenvalue, the longer the axis. When an eigenvalue becomes $0$,
  the axis becomes infinitely long and the ellipses become pairs of
  parallel lines (left part of @fig:lq-degenerate). Along the
  eigenvector $u$ of the zero eigenvalue, the homogeneous function does
  not change, and the whole line through the origin along $u$ is made
  of minima.

  What does the linear term do along such a direction? Take any point
  $x$ and any vector $u$ with $Q u = 0$, and look at the tomography of
  $f$ at $x$ along $u$:
  $ f(x + alpha u) & = 1/2 (x + alpha u)^T Q (x + alpha u)
      + q^T (x + alpha u) \
    & = f(x) + alpha (Q x + q)^T u + 1/2 alpha^2 u^T Q u
      = f(x) + alpha q^T u. $ <eq:lq-kernel-tomography>
  The quadratic term is $0$ because $Q u = 0$, and
  $(Q x)^T u = x^T Q u = 0$ for the same reason. So along a direction
  where the quadratic part is flat, only the linear part remains, and
  a linear function has no minimum unless its slope $q^T u$ is $0$.
  This is a general rule: when we add a quadratic and a linear
  function, the quadratic part wins far from the origin, because
  $alpha^2$ grows faster than $alpha$, except along the directions
  where the quadratic part vanishes. There the linear part decides,
  and if it is not flat, $f$ goes to $-infinity$. In two variables,
  with $Q u_2 = 0$, the function has a minimum only if $q$ is
  orthogonal to $u_2$. In general, $q$ must be orthogonal to every
  eigenvector with eigenvalue $0$.

  To state this cleanly we need the two subspaces of
  @sec:svd-subspaces, the kernel $ker(Q) = {x : Q x = 0}$ and the
  image $Im(Q) = {Q x : x in RR^n}$. By definition, the system
  $Q x = w$ has a solution exactly when $w in Im(Q)$. For a symmetric
  matrix both subspaces can be read from the eigenvectors.

  #proposition(title: "Kernel and image of a symmetric matrix")[
    Let $Q = U D U^T$ be symmetric (@thm:spectral), with orthonormal
    eigenvectors $u_1, dots, u_n$ and eigenvalues
    $lambda_1, dots, lambda_n$. Then $ker(Q)$ is spanned by the
    eigenvectors $u_i$ with $lambda_i = 0$, and $Im(Q)$ is spanned by
    the eigenvectors $u_i$ with $lambda_i != 0$. Moreover, every
    $v in RR^n$ can be written in exactly one way as $v = v_0 + v_+$
    with $v_0 in ker(Q)$ and $v_+ in Im(Q)$, and then $v_0^T v_+ = 0$.
  ] <prop:lq-kernel-image>

  #proof(extra: true)[
    The idea is to write everything in the basis of eigenvectors.
    Since the $u_i$ form an orthonormal basis, every $x$ is
    $x = sum_i (u_i^T x) u_i$, and then
    $Q x = sum_i lambda_i (u_i^T x) u_i$. The terms with $lambda_i = 0$
    disappear, so $Q x$ is a combination of the $u_i$ with
    $lambda_i != 0$. Because the $u_i$ are linearly independent, $Q x
    = 0$ holds exactly when $u_i^T x = 0$ for every $i$ with
    $lambda_i != 0$, that is, when $x$ is a combination of the $u_i$
    with $lambda_i = 0$; this is the first claim. For the second, we
    have just seen that every $Q x$ lies in the span of the $u_i$ with
    $lambda_i != 0$. Conversely, a vector $w = sum_(lambda_i != 0) c_i
    u_i$ of this span equals $Q x$ for
    $x = sum_(lambda_i != 0) (c_i \/ lambda_i) u_i$. For the third
    claim, let $v_0$ collect the terms of $v = sum_i (u_i^T v) u_i$
    with $lambda_i = 0$ and $v_+$ the others; they are orthogonal
    because different $u_i$ are, and the decomposition is unique
    because the coefficients in a basis are unique.
  ]

  In words, the eigenvectors split the space into two orthogonal
  parts. On the kernel part, $Q$ acts as zero; on the image part, it
  acts as an invertible map. The system $Q x = w$ can be solved only
  if $w$ has no component in the kernel, because $Q$ can never produce
  such a component.

  Now we repeat the translation trick, but we can no longer solve
  $Q s = q$ if $q$ has a kernel component. So we split
  $q = q_0 + q_+$ with $q_0 in ker(Q)$ and $q_+ in Im(Q)$, and we
  remove only the part that can be removed: we choose $s$ with
  $Q s = q_+$, which is possible because $q_+ in Im(Q)$. Then the
  linear coefficient in @eq:lq-translated is $q - Q s = q_0$, and
  $ f(z - s) = 1/2 z^T Q z + q_0^T z + "const". $ <eq:lq-singular-translated>
  The term $q_0^T z$ cannot be removed by any translation. If
  $q_0 = 0$, the function is a homogeneous quadratic in $z$ plus a
  constant, with infinitely many minima along the kernel. If
  $q_0 != 0$, the function goes to $-infinity$ along $-q_0$, which lies
  in the kernel. This is the algebraic version of the picture above.

  #theorem(title: "Minima of a quadratic function")[
    Let $Q in RR^(n times n)$ be symmetric, $q in RR^n$, and $f$ as in
    @eq:lq-quadratic-n.

    (i) If $Q$ has a negative eigenvalue, $f$ has no minimum.

    (ii) Let $Q succ.eq 0$. Then $f$ has a minimum if and only if
    $q in Im(Q)$, that is, if and only if the linear system
    $ Q x = -q $ <eq:lq-optimality>
    has a solution. In this case the minima of $f$ are exactly the
    solutions of @eq:lq-optimality: if $x^*$ is one of them, the set
    of minima is $x^* + ker(Q) = {x^* + v : v in ker(Q)}$. The minimum
    is unique if and only if $Q succ 0$, and then $x^* = -Q^(-1) q$.

    (iii) If $Q succ.eq 0$ and $q in.not Im(Q)$, then $f$ is unbounded
    below.
  ] <thm:lq-quadratic-optimality>

  #proof[
    The idea is to remove, by a translation, as much of the linear term
    as possible, and to look at what is left.

    (i) Let $Q u = lambda u$ with $lambda < 0$ and $norm(u)_2 = 1$. As
    in @eq:lq-kernel-tomography, for any $x$,
    $f(x + alpha u) = f(x) + alpha (Q x + q)^T u + 1/2 lambda alpha^2$,
    a parabola in $alpha$ that opens downward. It goes to $-infinity$,
    so no point is a minimum.

    (ii) and (iii). Split $q = q_0 + q_+$ as in @prop:lq-kernel-image, choose
    $s$ with $Q s = q_+$, and write $x = z - s$, so that
    @eq:lq-singular-translated holds with a constant $c$. First let
    $q_0 = 0$. Then $f(x) = 1/2 z^T Q z + c >= c$, because
    $Q succ.eq 0$, with equality exactly when $z^T Q z = 0$. In the
    eigenvector basis, $z^T Q z = sum_i lambda_i (u_i^T z)^2$ with all
    $lambda_i >= 0$, so $z^T Q z = 0$ exactly when $u_i^T z = 0$ for
    every $lambda_i > 0$, that is, when $z in ker(Q)$
    (@prop:lq-kernel-image). So the minima are the points
    $x = z - s$ with $Q z = 0$. For such $x$, $Q x = Q z - Q s = -q_+
    = -q$. Conversely, if $Q x = -q$, then $Q (x + s) = -q + q_+ = 0$,
    so $z = x + s$ is in the kernel. Hence the minima are exactly the
    solutions of @eq:lq-optimality. Two solutions differ by a vector
    of the kernel (@prop:ls-solution-set), which gives the set
    $x^* + ker(Q)$; it is a single point exactly when
    $ker(Q) = {0}$, that is, when no eigenvalue is $0$, which for
    $Q succ.eq 0$ means $Q succ 0$.

    Now let $q_0 != 0$, which is the same as $q in.not Im(Q)$. Take
    $z = -t q_0$ with $t > 0$. Since $Q q_0 = 0$,
    @eq:lq-singular-translated gives $f(z - s) = -t norm(q_0)_2^2 + c$,
    which goes to $-infinity$ as $t -> infinity$. Finally, $q in Im(Q)$
    is the same as $-q in Im(Q)$, which is the same as the solvability
    of @eq:lq-optimality.
  ]

  The value at a minimum is $f^* = 1/2 q^T x^*$ for any solution $x^*$
  of @eq:lq-optimality, as in @ex:lq-nonhomogeneous.#extra

  #example(title: "A singular quadratic function, with and without a minimum")[
    Take the positive semidefinite matrix $Q_2 = mat(4, 4; 4, 4)$ of
    @ex:lq-three-forms, with eigenvalues $8$ and $0$. Its image is
    spanned by $u_1 = [1, 1]^T \/ sqrt(2)$, its kernel by
    $u_2 = [-1, 1]^T \/ sqrt(2)$.

    With $q = [4, 4]^T$, the vector $q$ lies in the image, and
    $f(x) = 2 (x_1 + x_2)^2 + 4 (x_1 + x_2)$. The system
    $Q_2 x = -q$ reduces to the single equation $x_1 + x_2 = -1$, so
    every point of this line is a minimum, with value $f^* = 2 - 4 =
    -2$.

    With $q = [4, 0]^T$, the split of @prop:lq-kernel-image is
    $q_0 = [2, -2]^T$ and $q_+ = [2, 2]^T$, and $q_0 != 0$. The system
    $Q_2 x = -q$ would require $4 (x_1 + x_2) = -4$ and
    $4 (x_1 + x_2) = 0$ at the same time, so it has no solution. Indeed
    $f(x) = 2 (x_1 + x_2)^2 + 4 x_1$, and along the kernel direction,
    at the points $x = t [-1, 1]^T$, we get $f = -4 t$, which goes to
    $-infinity$. @fig:lq-singular shows the two cases.
  ] <ex:lq-singular-quadratic>

  #figure(grid(columns: 2, column-gutter: 1.5em,
    diagram(length: 1cm, {
      import cetz.draw: *
      fig-axes((-2.6, -2.6), (2.6, 2.6))
      for w in (-3, -2, 0, 1) {
        let lo = calc.max(-2.4, w - 2.4)
        let hi = calc.min(2.4, w + 2.4)
        line((lo, w - lo), (hi, w - hi), stroke: fig-colors.primary)
      }
      line((1.4, -2.4), (-2.4, 1.4),
        stroke: (paint: fig-colors.tertiary, thickness: 1.2pt,
          dash: "dashed"))
      content((-2.4, 1.4), text(fill: fig-colors.tertiary, $f = -2$),
        anchor: "south")
      content((1.2, -0.2), text(fill: fig-colors.primary, $f = 0$),
        anchor: "west")
      content((2.4, -1.4), text(fill: fig-colors.primary, $f = 6$),
        anchor: "west")
    }),
    diagram(length: 1cm, {
      import cetz.draw: *
      fig-axes((-2.6, -2.6), (2.6, 2.6))
      for c in (-4, 0, 4) {
        let pts = range(0, 121).map(k => {
          let t = -3 + k * 6 / 120
          let x1 = (c - 2 * t * t) / 4
          (x1, t - x1)
        }).filter(p => calc.abs(p.at(0)) <= 2.4 and calc.abs(p.at(1)) <= 2.4)
        line(..pts, stroke: fig-colors.primary)
      }
      content((1, -1), text(fill: fig-colors.primary, $f = 4$),
        anchor: "west")
      content((-2.2, 0.9), text(fill: fig-colors.primary, $f = -4$),
        anchor: "south")
      fig-vector((0.3, -0.3), (-1.7, 1.7), label: $-q_0$,
        color: fig-colors.secondary, label-anchor: "south-east")
    })),
    caption: [Level sets of $f(x) = 1/2 x^T Q_2 x + q^T x$ for the
    singular matrix $Q_2 = mat(4, 4; 4, 4)$. Left: $q = [4, 4]^T$ lies
    in the image of $Q_2$; the level sets are parallel lines, and every
    point of the dashed line $x_1 + x_2 = -1$ is a minimum. Right:
    $q = [4, 0]^T$ has the kernel component $q_0 = [2, -2]^T$; the
    level sets $f = -4, 0, 4$ are parabolas, and $f$ decreases without
    end along $-q_0$.]) <fig:lq-singular>

  #important-box[
    For $Q succ.eq 0$, the minima of $f(x) = 1/2 x^T Q x + q^T x$ are
    exactly the solutions of the linear system $Q x = -q$. If the
    system has a unique solution ($Q succ 0$), it is the unique
    minimum; if it has infinitely many, they are all minima; if it has
    none ($q in.not Im(Q)$), the function is unbounded below. This is
    our first optimality condition: it describes exactly what an
    optimal solution looks like.
  ]

  This single equation shows why this book has two parts. Solving
  $Q x = -q$ is a problem of numerical linear algebra, and Part I
  explains how to solve it or how to detect that it has no solution.
  Finding the minimum of $f$ is a problem of optimization. They are the
  same problem seen from two sides: @sec:cg-minimization went from the
  linear system to the quadratic function (with $A = Q$ and $b = -q$),
  and here we went the other way. As announced in
  @sec:mo-optimality, knowing how an optimal solution is made is the
  first step towards an algorithm that finds it. In the next chapter
  we use this optimality condition to build our first optimization
  algorithm.
]
