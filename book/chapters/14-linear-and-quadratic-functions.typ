#import "../lib.typ": *

#let chapter-abstract = [
  Since no algorithm can minimize every function, we start from the
  other end of the scale: functions so simple that their minima can be
  found exactly, by inspection. This chapter treats linear and
  quadratic functions of one real variable. A linear function
  $b x$ has no minimum on the real line unless it is constant, but on
  a box its minimum is always at an endpoint, chosen by the sign of
  the slope. A quadratic function $a x^2$ with positive curvature has
  its minimum at the origin, and on a box the minimum is the point of
  the box closest to the origin. A general quadratic $a x^2 + b x$ is
  reduced to the homogeneous case by a translation of the variable.
  This change of variables, which turns a problem we cannot solve
  into one we can, is a first instance of an idea that returns in
  many later methods.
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
  following chapters. In this chapter the variable is a single real
  number $x$, so that every function can be drawn.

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
  more, if we are not careful, makes them very hard.
]
