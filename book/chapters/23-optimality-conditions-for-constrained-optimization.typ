#import "../lib.typ": *

#let chapter-abstract = [
  Most problems outside neural network training have constraints: the
  variables may only take values in a feasible set. This chapter asks
  how to recognize an optimal solution when constraints are present. At
  points inside the feasible set nothing changes, and the gradient must
  vanish; the new questions arise on the boundary. There, the right
  object is the tangent cone, which collects the directions along which
  one can leave a point without leaving the set: at a local minimum, no
  such direction may be a descent direction. For convex problems this
  condition is also sufficient for global optimality, so the chapter
  develops the convex sets and their algebra. Finally it describes
  feasible sets by inequality and equality constraints, explains why
  equality constraints should be linear, introduces polyhedra, and
  solves the case of linear equality constraints, where optimality is
  certified by a vector of multipliers.
]

#chapter(title: "Optimality Conditions for Constrained Optimization", abstract: chapter-abstract, toc: true)[
  == From Unconstrained to Constrained Problems <sec:co-intro>

  So far we have minimized functions over the whole space $RR^n$,
  apart from a few simple boxes. This is the typical situation when
  training a neural network, but in many other applications the
  variables cannot take any value: a quantity must be nonnegative, a
  budget cannot be exceeded, some weights must sum to one. We now study
  the _constrained_ problem
  $ min_(x in X) f(x), $ <eq:co-problem>
  where the feasible set $X$ is a proper subset of $RR^n$
  (@def:optimization-problem). How $X$ is described will become
  important later (@sec:co-constraints); for a while we only use the
  fact that it is a set.

  Our guiding principle does not change: to find an optimal solution,
  we must first be able to recognize one (@sec:mo-optimality). For
  unconstrained problems, the first-order condition
  $nabla f(x) = 0$ (@thm:mv-first-order) was the test that every
  algorithm tried to satisfy. This chapter looks for the corresponding
  test in the presence of constraints. As we will see, the test becomes
  more complicated, but many ideas carry over nicely.

  === Why we do not hide the constraints in the objective

  Mathematically, we could pretend that constraints do not exist. The
  objective tells us how much we like each point; we can make it tell
  us, very loudly, that we do not like the points outside $X$. Define
  the _indicator function_ of $X$,
  $ iota_X (x) = cases(0 & "if" x in X, +infinity & "if" x in.not X,) $
    <eq:co-indicator>
  and minimize the _essential objective_ $f + iota_X$ over all of
  $RR^n$. Its value is $f(x)$ inside $X$ and $+infinity$ outside, so a
  minimizer can never be outside $X$, and the two problems have the
  same solutions.

  This is a bad idea for computation. The essential objective jumps to
  $+infinity$ as soon as we cross the border of $X$: it is not
  continuous, so it is certainly not differentiable, and none of the
  methods of the previous chapters applies to it. We will therefore
  treat constraints as constraints, and not hide them in the objective.

  The opposite trick is sometimes useful in practice. We can move all
  the difficulty of the objective into the constraints by adding one
  variable $v in RR$, called an _epigraphical variable_:
  $ min_(x, v) {v : f(x) <= v, thick x in X}. $ <eq:co-epigraph-form>
  A pair $(x, v)$ is feasible if $v$ is at least $f(x)$, and minimizing
  $v$ pushes it down to $f(x)$, so the problem has the same optimal
  value and the same optimal $x$ as @eq:co-problem. Now the objective
  is linear, and all the complexity lies in the constraints. Still, it
  is useful to keep the two roles apart in our minds. The objective is
  a _criterion of preference_: it compares any two points, and both can
  be chosen. The feasible set is a list of _prohibitions_: it tells us
  where we are not allowed to go.

  === Empty feasible sets

  With constraints, a new and unpleasant situation can arise: the
  feasible set may be empty. This seems a silly problem (who would ask
  us to choose among nothing?), but it is less silly than it looks.
  When $X$ is described by many constraints, as in
  @sec:co-constraints, it is often not clear at all whether some point
  satisfies all of them. Deciding whether $X$ is empty can be as hard
  as solving the optimization problem itself: there are deep results on
  the equivalence between finding a feasible point and optimizing, and
  for combinatorial or general nonlinear problems, just proving that a
  feasible point exists may be NP-hard or even undecidable. So solving
  a constrained problem means one of three things: finding an optimal
  solution; proving that there is none because there are feasible
  points as good as we like (@sec:mo-optimization-problems); or proving
  that there is none because there are no feasible points at all. In
  the applications to machine learning the feasible set is never
  empty, and in this book we will stay away from empty feasible sets
  as much as possible. Note that "empty" really means that no point at
  all is feasible; for instance, the zero vector need not be feasible.

  === Local minima, interior and boundary

  As in the unconstrained case, finding a global minimum is in general
  hard, and adding constraints cannot make it easier. We will be
  content with local minima. @def:local-minimum already covers
  constraints: $overline(x) in X$ is a local minimum if there is a ball
  around $overline(x)$ such that no point of the ball that also lies in
  $X$ is better than $overline(x)$. The only new ingredient is the
  intersection of the ball with $X$.

  When does this intersection matter? Look at
  @fig:co-interior-boundary. Around the point $x_1$ we can draw a ball,
  small but with positive radius, that lies entirely inside $X$. Inside
  this ball the constraints are invisible: $x_1$ can move a little in
  every direction. Whether $x_1$ is a local minimum of the constrained
  problem is then exactly the same question as whether it is a local
  minimum of $f$, and we already know the answer: $nabla f(x_1)$ must be
  zero (and the Hessian tells us more, if we can afford it). The point
  $x_2$ is different. However small we draw a ball around it, part of
  the ball is outside $X$. Only for points like $x_2$ do the
  constraints change the notion of local minimum.

  #definition(title: "Interior and boundary")[
    Let $X subset.eq RR^n$. A point $x$ is in the _interior_ of $X$,
    written $x in op("int")(X)$, if there is a radius $epsilon > 0$ such
    that the ball ${z : norm(z - x) <= epsilon}$ is contained in $X$. A
    point $x$ is on the _boundary_ of $X$, written $x in partial X$, if
    every ball around $x$, however small, contains both points of $X$
    and points not in $X$.
  ] <def:co-interior>

  #figure(diagram({
    import cetz.draw: *
    hobby((0, 0), (2, -0.4), (3.4, 0.4), (3.2, 1.8), (2.1, 1.3),
      (0.8, 2.2), (-0.4, 1.2), close: true,
      stroke: fig-colors.primary + 1pt, fill: fig-fill(fig-colors.primary))
    content((2.6, 0.9), text(fill: fig-colors.primary, $X$))
    circle((1.0, 0.8), radius: 0.4,
      stroke: (paint: fig-colors.tertiary, dash: "dashed", thickness: 0.8pt))
    fig-point((1.0, 0.8), label: $x_1$, label-anchor: "south-west")
    circle((2, -0.4), radius: 0.4,
      stroke: (paint: fig-colors.secondary, dash: "dashed", thickness: 0.8pt))
    fig-point((2, -0.4), label: $x_2$, label-anchor: "south-west")
  }), caption: [A non-convex feasible set $X$. The interior point $x_1$
  has a small ball (green, dashed) entirely inside $X$: near $x_1$ the
  set looks like the whole space, and the constraints play no role.
  Every ball around the boundary point $x_2$ (red, dashed) contains
  points of $X$ and points outside it: only at such points do the
  constraints matter.]) <fig:co-interior-boundary>

  So the optimality conditions for interior points are the ones we
  already know: a local minimum in the interior is a stationary point.
  (Recall that the converse is false: a stationary point need not be a
  local minimum unless, for instance, the Hessian is positive definite,
  @thm:mv-second-order-sufficient.) The new work concerns the points on
  the boundary.

  A careful mathematical treatment would also distinguish between
  sets that contain their boundary (_closed_ sets) and sets that do not
  (_open_ sets), and many theorems in the literature ask, for instance,
  that a function be differentiable on an open set containing $X$. We
  avoid these subtleties with a convention. Recall the problem of
  minimizing $x$ over the open interval $(0, 1)$: the infimum $0$ is a
  boundary point that does not belong to the set, so there is no
  optimal solution, and on a computer "arbitrarily close to $0$ but
  never $0$" has no meaning anyway (@sec:lq-linear). In this book
  every feasible set is closed: the points of its boundary belong to
  it.

  #important-box[
    Constraints matter only on the boundary of the feasible set. At an
    interior point the set looks, locally, like the whole space, and the
    optimality condition is the unconstrained one, $nabla f(x) = 0$.
    All the new theory of constrained optimization is about boundary
    points.
  ]

  == The Tangent Cone <sec:co-tangent-cone>

  Take a boundary point $overline(x)$ of $X$. We want to know which
  directions $d$ allow us to move away from $overline(x)$ while staying
  in $X$; if $f$ decreases along one of them, $overline(x)$ is not a
  local minimum. If we zoom in very close to $overline(x)$, so close
  that only the local shape of $X$ matters, the set looks like a
  _cone_: a set of directions, with the property that if $d$ is in it,
  then so is $lambda d$ for every $lambda >= 0$. The precise object is
  defined through limits.

  A first attempt would be to take a sequence of feasible points $z_i$
  that converge to $overline(x)$ and to look at the limit of the
  directions $z_i - overline(x)$. This fails, because
  $z_i - overline(x) -> 0$: the limit is always the zero vector. We
  must rescale the directions before taking the limit, dividing them
  by positive numbers $t_i$ that also go to zero.

  #definition(title: "Tangent cone")[
    Let $X subset.eq RR^n$ and $overline(x) in X$. A direction
    $d in RR^n$ is _tangent_ to $X$ at $overline(x)$ if there are
    feasible points $z_i in X$ with $z_i -> overline(x)$ and positive
    numbers $t_i -> 0$ such that
    $ d = lim_(i -> infinity) (z_i - overline(x)) / t_i. $
      <eq:co-tangent>
    The set of all tangent directions is the _tangent cone_
    $T_X (overline(x))$.
  ] <def:co-tangent-cone>

  In words, $d$ is tangent if we can approach $overline(x)$ from inside
  $X$ along points whose directions, seen from $overline(x)$, line up
  with $d$. If $d$ is tangent, so is $lambda d$ for $lambda > 0$ (use
  $t_i \/ lambda$ instead of $t_i$), and $d = 0$ is tangent (take
  $z_i = overline(x)$), so $T_X (overline(x))$ is indeed a cone. At an
  interior point, every direction is tangent, since the points
  $z_i = overline(x) + t_i d$ are in $X$ for $t_i$ small: the tangent
  cone is all of $RR^n$. @fig:co-tangent-cone shows the tangent cone at
  a corner of a polygon.

  #figure(diagram({
    import cetz.draw: *
    line((0, 0), (3.3, 1.1), (3.3, 3.3), (0.6875, 3.3), close: true,
      stroke: none, fill: fig-fill(fig-colors.secondary))
    line((0, 0), (3.3, 1.1),
      stroke: (paint: fig-colors.secondary, dash: "dashed", thickness: 0.8pt))
    line((0, 0), (0.6875, 3.3),
      stroke: (paint: fig-colors.secondary, dash: "dashed", thickness: 0.8pt))
    line((0, 0), (2.4, 0.8), (2.2, 2.2), (0.5, 2.4), close: true,
      stroke: fig-colors.primary + 1pt, fill: fig-fill(fig-colors.primary))
    content((1.3, 1.5), text(fill: fig-colors.primary, $X$))
    content((2.9, 2.9), text(fill: fig-colors.secondary,
      $overline(x) + T_X (overline(x))$))
    line((-1.2, 0.9), (1.2, -0.9),
      stroke: (paint: fig-colors.muted, dash: "dashed", thickness: 0.6pt))
    fig-vector((0, 0), (0.6, 0.8), label: $nabla f(overline(x))$,
      color: fig-colors.tertiary, label-anchor: "south-east")
    fig-point((0, 0), label: $overline(x)$, label-anchor: "north-east")
  }), caption: [The tangent cone at the corner $overline(x)$ of a
  polygon $X$ (blue), drawn with its apex moved to $overline(x)$ (red
  region, bounded by the dashed rays along the two edges). For the
  linear function $f$ whose gradient is the green arrow, every direction
  of the cone forms an acute angle with $nabla f(overline(x))$, so no
  direction of the cone is a descent direction: the tangent cone
  condition holds. The gray dashed line is the level set of $f$ through
  $overline(x)$; all of $X$ lies on the side where $f$ is larger, and
  $overline(x)$ is the minimum.]) <fig:co-tangent-cone>

  The tangent cone is everything we need to state a first-order
  necessary condition. Recall that the derivative of $f$ at
  $overline(x)$ along $d$ is $nabla f(overline(x))^T d$
  (@sec:mv-differentiability). If some tangent direction had a negative
  derivative, we could move a little along it, stay (almost) in $X$,
  and decrease $f$. At a local minimum this must be impossible.

  #theorem(title: "Tangent cone condition")[
    Let $f$ be differentiable at $overline(x) in X$. If $overline(x)$ is
    a local minimum of $min_(x in X) f(x)$, then
    $ nabla f(overline(x))^T d >= 0 quad "for every" d in
      T_X (overline(x)). $ <eq:co-tangent-condition>
  ] <thm:co-tangent-necessary>

  In other words, at a local minimum no tangent direction is a descent
  direction. The strange-looking definition of the tangent cone is
  built exactly to make the following proof work.

  #proof(extra: true)[
    The idea is to compare $f(z_i)$ with $f(overline(x))$ along the
    sequence that defines $d$, and to use the first-order model of $f$.
    Let $d in T_X (overline(x))$, with $z_i$ and $t_i$ as in
    @def:co-tangent-cone. Since $z_i -> overline(x)$, for $i$ large
    enough $z_i$ lies in the ball of @def:local-minimum, and $z_i in X$,
    so $f(z_i) >= f(overline(x))$. By differentiability
    (@def:mv-differentiable),
    $ f(z_i) = f(overline(x)) + nabla f(overline(x))^T (z_i -
      overline(x)) + r_i, $ <nonum-eq>
    where the remainder satisfies $r_i \/ norm(z_i - overline(x)) -> 0$
    (and $r_i = 0$ if $z_i = overline(x)$). We subtract
    $f(overline(x))$ and divide by $t_i > 0$:
    $ 0 <= nabla f(overline(x))^T (z_i - overline(x)) / t_i
      + r_i / norm(z_i - overline(x)) dot.op
        norm(z_i - overline(x)) / t_i. $ <nonum-eq>
    As $i -> infinity$, the first term tends to
    $nabla f(overline(x))^T d$. In the second term, the first factor
    tends to $0$ and the second factor tends to $norm(d)$, so the term
    tends to $0$. Hence $nabla f(overline(x))^T d >= 0$.
  ]

  The tangent cone condition plays, for constrained problems, the role
  that stationarity plays for unconstrained ones. In fact it
  generalizes stationarity. If $nabla f(overline(x)) = 0$, the condition
  holds trivially, whatever $X$ is. Conversely, at an interior point
  the tangent cone is all of $RR^n$, so it contains both $d$ and $-d$
  for every $d$; the condition then gives
  $nabla f(overline(x))^T d >= 0$ and $-nabla f(overline(x))^T d >= 0$,
  so $nabla f(overline(x))^T d = 0$ for every $d$, which happens only
  if $nabla f(overline(x)) = 0$. The two conditions differ only at
  boundary points where the gradient is not zero.

  Like stationarity, the tangent cone condition is necessary but not
  sufficient, and it is local. @fig:co-tangent-cone shows the good case.
  But imagine a non-convex set and a linear function $f$, the nicest
  convex function there is. The tangent cone condition can then hold at
  a boundary point $overline(x)$ where the set bulges out against the
  level sets of $f$, while another boundary point, far away, has a
  lower value. The point $overline(x)$ is a local minimum but not a
  global one: to reach the better point we would first have to go
  through points with larger values of $f$. Without constraints this
  could not happen for a linear (or any convex) $f$; here it happens
  because the set is not convex. The condition can fail in a worse way:
  it can hold at a point that is not even a local minimum, as the next
  example shows.

  #example(title: "The condition holds, but the point is not a local minimum", extra: true)[
    Minimize $f(x) = x_2$ over the non-convex set
    $X = {x in RR^2 : x_2 >= -x_1^2}$, the region above a downward
    parabola, at the point $overline(x) = (0, 0)$. Points of $X$ near
    $overline(x)$ have $x_2 >= -x_1^2$; dividing by $t_i$ and letting
    $i -> infinity$ shows that every tangent direction has
    $d_2 >= 0$ (the term $-x_1^2 \/ t_i$ tends to $0$, because $x_1$
    goes to zero as fast as $t_i$). Conversely, if $d_2 >= 0$, the
    points $t d$ are feasible for every $t > 0$, so $d$ is tangent.
    Hence $T_X (overline(x)) = {d : d_2 >= 0}$.
    Since $nabla f(overline(x)) = (0, 1)$, we get
    $nabla f(overline(x))^T d = d_2 >= 0$ on the whole cone: the
    tangent cone condition holds. Yet $overline(x)$ is not a local
    minimum: the feasible points $(t, -t^2)$ on the boundary are as
    close to $overline(x)$ as we like and have $f = -t^2 < 0$.
  ] <ex:co-curved>

  #figure(diagram(length: 1.3cm, {
    import cetz.draw: *
    let pts = range(-13, 14).map(i => (i / 10, -calc.pow(i / 10, 2)))
    line((-1.3, 1.2), ..pts, (1.3, 1.2), close: true,
      stroke: none, fill: fig-fill(fig-colors.primary))
    line(..pts, stroke: fig-colors.primary + 1pt)
    fig-axes((-1.8, -1.9), (1.8, 1.4))
    content((-0.7, 0.7), text(fill: fig-colors.primary, $X$))
    line((-1.6, -1), (1.6, -1),
      stroke: (paint: fig-colors.muted, dash: "dashed", thickness: 0.6pt))
    fig-vector((0, 0), (0, 0.8), label: $nabla f(overline(x))$,
      color: fig-colors.tertiary, label-anchor: "west")
    fig-point((0, 0), label: $overline(x)$, label-anchor: "north-east")
    fig-point((1, -1), label: $z$, color: fig-colors.secondary,
      label-anchor: "north-west")
  }), caption: [@ex:co-curved. The feasible set $X$ (blue) lies above
  the parabola $x_2 = -x_1^2$. At $overline(x) = 0$ the tangent cone is
  the upper half-plane, and every tangent direction forms a
  non-obtuse angle with the gradient of $f(x) = x_2$ (green). Moving
  along straight lines from $overline(x)$, we cannot decrease $f$; but
  moving along the curved boundary we reach points such as
  $z = (1, -1)$, on the level line $f = -1$ (gray, dashed), which are
  better than $overline(x)$.]) <fig:co-curved>

  The example shows what goes wrong. The tangent cone condition looks
  at $f$ along straight lines, because it uses the scalar product of
  the gradient with directions; along straight lines out of
  $overline(x)$ we cannot decrease $f$. But along the curved boundary
  we can. As we will see next, this cannot happen when both $f$ and $X$
  are convex. Before that, we need to know more about convex sets.

  == Convex Sets <sec:co-convex-sets>

  Convexity is the source of almost all nice properties in
  optimization. We have used convex functions since @def:convex; now
  convex sets become just as important, because they will make the
  difference between easy and hard constrained problems.

  Given two points $x, z in RR^n$, the _segment_ between them is
  ${theta x + (1 - theta) z : theta in [0, 1]}$: the set of points
  that lets us travel in a straight line from $x$ to $z$. A set $X$ is
  _convex_ if, for any two of its points, the segment between them lies
  entirely in $X$ (@def:convex). A disc, a square and a half-plane are
  convex. A potato with a dent is not, because a segment between two
  points on either side of the dent leaves the set; a set with a hole
  is not convex either. Every set made of two separate pieces is
  non-convex, since a segment from one piece to the other must leave
  the set. Just as there are far more non-convex functions than convex
  ones, there are far more non-convex sets than convex ones.

  === The convex hull

  Convexity is a "conquering" property: we can always make a set convex
  by adding points to it. Trivially, $RR^n$ is convex and contains
  every set. The interesting question is to add as few points as
  possible.

  #definition(title: "Convex hull")[
    The _convex hull_ $op("conv")(S)$ of a set $S subset.eq RR^n$ is the
    smallest convex set that contains $S$.
  ] <def:co-convex-hull>

  There are two ways to picture it. From the inside: take any two
  points of $S$, add the segment between them, and repeat this,
  infinitely many times, with the new points as well. From the outside:
  start from $RR^n$, a convex set containing $S$, and keep shrinking it
  while it stays convex and contains $S$; the convex hull is the
  intersection of all convex sets that contain $S$. A set is convex if
  and only if it equals its own convex hull: for a convex set, the
  operation adds nothing.

  When $S = {x_1, dots, x_k}$ is a finite set of points, the convex
  hull has a simple formula:
  $ op("conv")(S) = {sum_(i=1)^k alpha_i x_i : alpha_i >= 0,
    thick sum_(i=1)^k alpha_i = 1}. $ <eq:co-hull-points>
  It contains all weighted averages of the points, with weights $alpha$
  in the _unit simplex_ (nonnegative weights that sum to one). Such a
  weighted average is called a _convex combination_. For two points
  this is exactly the segment; for three points in the plane it is the
  triangle they span.

  === Convex functions and convex sets

  In many books convex sets are defined before convex functions,
  because a convex function is simply a function that "is" a convex
  set. Which set? Not the graph: the graph of a function is a thin
  surface, and a curved surface is never convex (the segment between
  two of its points leaves it), unless the function is linear. The
  right set is the region above the graph.

  #proposition(title: "Convex functions have convex epigraphs")[
    The _epigraph_ of $f: RR^n -> RR$ is the set of points on or above
    its graph,
    $ op("epi")(f) = {(x, v) in RR^n times RR : f(x) <= v}. $
      <nonum-eq>
    The function $f$ is convex if and only if $op("epi")(f)$ is a
    convex set.
  ] <prop:co-epigraph>

  #proof[
    The idea is that both properties say that chords stay above the
    graph. If $f$ is convex and $(x, v), (z, w) in op("epi")(f)$, then
    for $theta in [0, 1]$
    $ f(theta x + (1 - theta) z) <= theta f(x) + (1 - theta) f(z)
      <= theta v + (1 - theta) w, $ <nonum-eq>
    so the point $theta (x, v) + (1 - theta) (z, w)$ of the segment is
    in the epigraph. Conversely, if the epigraph is convex, apply its
    definition to the points $(x, f(x))$ and $(z, f(z))$ of the graph:
    the chord between them lies in the epigraph, that is, above the
    graph, which is @def:convex.
  ]

  A related fact: if $f$ is convex, every sublevel set
  $S(f, v) = {x : f(x) <= v}$ (@def:level-set) is convex. Geometrically,
  we cut the epigraph with the horizontal plane at height $v$ and look
  at what lies below the cut. Algebraically, if $f(x) <= v$ and
  $f(z) <= v$, convexity gives
  $f(theta x + (1 - theta) z) <= theta v + (1 - theta) v = v$. The
  converse is false: there are functions whose sublevel sets are all
  convex but which are not convex, for instance
  $f(x) = sqrt(abs(x))$ on $RR$, whose sublevel sets are intervals.#extra
  Such functions are called _quasiconvex_. They are about as easy to
  minimize as convex functions, but they are rarely used, because they
  lack the rich algebra that lets us build convex functions from
  simpler ones and be sure that the result is convex.

  === An algebra of convex sets

  Convex sets have such an algebra too: a list of basic convex sets,
  and a list of operations that preserve convexity. The basic sets
  include the following.

  The convex hull of finitely many points, @eq:co-hull-points, is
  convex by definition. The sublevel sets of convex functions are
  convex, as we just saw. Linear functions deserve special attention,
  since they are the only functions that are both convex and concave
  (@sec:mv-convexity). For $f(x) = a^T x$ with $a != 0$, both
  sublevel sets ${x : a^T x <= b}$ and ${x : -a^T x <= -b}$ are
  convex; they are the two _half-spaces_ on either side of the
  _hyperplane_ ${x : a^T x = b}$, which is their intersection and is
  therefore convex too (see below). For a nonlinear function, instead,
  the level sets are thin curved surfaces and are never convex, just
  like graphs. The sublevel sets of a convex quadratic function are the
  ellipsoids that we met in @sec:lq-quadratic-shape. Finally, an
  important convex set lives in the space of matrices: the set of
  symmetric positive semidefinite $n times n$ matrices. It is a convex
  cone, the _positive semidefinite cone_: if $A$ and $B$ are positive
  semidefinite and $theta in [0, 1]$, then
  $x^T (theta A + (1 - theta) B) x = theta x^T A x + (1 - theta)
  x^T B x >= 0$ for every $x$, and positive multiples of a positive
  semidefinite matrix are positive semidefinite.#extra This is why
  some optimization problems over matrices are easy: for instance,
  finding the positive definite matrix closest to a given one, a step
  of the modified Newton method, has a closed-form solution
  (@prop:nm-shift-optimal).

  #proposition(title: "Operations that preserve convexity")[
    + The intersection of two (or more) convex sets is convex.
    + The Cartesian product $X times Y = {(x, y) : x in X, y in Y}$ of
      two convex sets is convex.
    + If $X subset.eq RR^n$ is convex and $A in RR^(m times n)$,
      $b in RR^m$, then the image ${A x + b : x in X}$ is convex, and
      for a convex $Y subset.eq RR^m$ the preimage
      ${x in RR^n : A x + b in Y}$ is convex.
  ] <prop:co-convex-operations>

  #proof[
    For the intersection: take two points in $X inter Y$. They lie in
    $X$, which is convex, so the segment between them lies in $X$; for
    the same reason it lies in $Y$; so it lies in $X inter Y$. The same
    argument works for any number of sets. The other two parts follow
    from the same kind of one-line check.#extra For the product, the
    segment between $(x, y)$ and $(x', y')$ is made of the points
    $(theta x + (1 - theta) x', theta y + (1 - theta) y')$, whose two
    parts lie in $X$ and in $Y$. For the image and the preimage, the map
    $x -> A x + b$ sends the segment between $x$ and $x'$ onto the
    segment between $A x + b$ and $A x' + b$, because
    $A (theta x + (1 - theta) x') + b = theta (A x + b) +
    (1 - theta) (A x' + b)$.
  ]

  Convexity, in short, likes linearity a lot. With these rules we can
  build many convex sets and be sure of their convexity from the
  start. This matters because the algorithms for constrained problems
  will always work in convex sets, and they can do so because we know
  how to construct them. The theory, however, must also cover
  non-convex sets, as in @ex:co-curved.

  == Feasible Directions and Convex Problems <sec:co-feasible-directions>

  The tangent cone is the object that makes @thm:co-tangent-necessary
  work, but it is not the object we would really like. What we would
  like is the set of directions along which we can actually move.

  #definition(title: "Feasible direction")[
    Let $X subset.eq RR^n$ and $overline(x) in X$. A direction $d$ is
    _feasible_ at $overline(x)$ if there is $overline(epsilon) > 0$
    such that $overline(x) + epsilon d in X$ for every
    $epsilon in [0, overline(epsilon)]$. The feasible directions form
    the _cone of feasible directions_ $F_X (overline(x))$.
  ] <def:co-feasible-direction>

  This set is a cone: if we multiply $d$ by $c > 0$, it is enough to
  divide $overline(epsilon)$ by $c$. The words "for every
  $epsilon in [0, overline(epsilon)]$" are essential. It would be much
  weaker to ask only that $overline(x) + overline(epsilon) d in X$ for
  one step $overline(epsilon)$: such a step might leave $X$ and come
  back into it later, as happens in a non-convex set like the one of
  @fig:co-interior-boundary when the segment between two of its points
  crosses the dent. A feasible direction must keep us in $X$ for all
  steps that are not too long.

  Every feasible direction is tangent: if $d in F_X (overline(x))$, the
  points $z_i = overline(x) + (overline(epsilon) \/ i) d$ are in $X$,
  and with $t_i = overline(epsilon) \/ i$ we get
  $(z_i - overline(x)) \/ t_i = d$ for every $i$. So
  $F_X (overline(x)) subset.eq T_X (overline(x))$. The converse fails
  when the boundary is curved. Take the unit disc and the point
  $overline(x) = (1, 0)$ on its boundary. The direction $d = (0, 1)$,
  tangent to the circle, is in the tangent cone, since it is the limit
  of the directions of the chords from $overline(x)$ to nearby points of
  the circle (suitably rescaled). But it is not feasible: any positive
  step along it leaves the disc, which curves away from the tangent
  line. Where the boundary is flat (linear), instead, the extreme
  directions of the tangent cone are also feasible.

  For convex sets the two cones are almost the same. If $X$ is convex
  and $y in X$, then $d = y - overline(x)$ is a feasible direction:
  $overline(x) + epsilon d = (1 - epsilon) overline(x) + epsilon y$ is
  on the segment between $overline(x)$ and $y$ for every
  $epsilon in [0, 1]$. So from $overline(x)$ we can reach every point of
  $X$ along a feasible direction, and
  $X subset.eq overline(x) + F_X (overline(x))$. The tangent cone can
  contain more directions, like the tangent direction of the disc, but
  only on the border of the cone. Precisely, for a convex set the
  tangent cone is the closure of the cone of feasible directions: it is
  obtained by adding the limits of feasible directions.#extra For our
  purposes the difference between the two cones is irrelevant, and we
  will often treat them as the same object.

  #theorem(title: "Sufficient condition for convex problems")[
    Let $X$ be a convex set, let $f in C^1$ be a convex function, and
    let $overline(x) in X$ satisfy the tangent cone condition
    @eq:co-tangent-condition. Then $overline(x)$ is a global minimum of
    $min_(x in X) f(x)$.
  ] <thm:co-convex-sufficient>

  #proof[
    The idea is that a better point $y$ would give a feasible descent
    direction $y - overline(x)$, which the condition forbids. Let
    $y in X$. Since $X$ is convex, $d = y - overline(x)$ is a feasible
    direction, hence a tangent one, so
    $nabla f(overline(x))^T (y - overline(x)) >= 0$ by assumption. Since
    $f$ is convex, its first-order model lies below it
    (@eq:mv-convex-first-order):
    $ f(y) >= f(overline(x)) + nabla f(overline(x))^T (y - overline(x))
      >= f(overline(x)). $ <nonum-eq>
    So no feasible point is better than $overline(x)$. Seen along the
    segment, the argument says: if $y$ were better, then $f$, which is
    convex along the segment from $overline(x)$ to $y$, would have a
    negative derivative at $overline(x)$ in the direction of $y$; but
    the gradient forms a non-obtuse angle with every direction of the
    cone, so this direction cannot be a descent direction.
  ]

  Convexity of $f$ is needed only on $X$, but we do not use this
  refinement. The theorem is the exact analogue of
  @cor:mv-convex-stationary: for a convex problem, meaning that both
  the objective and the feasible set are convex, the first-order
  condition is also sufficient, and gives a global minimum. In
  @ex:co-curved the objective is linear, hence convex, but the set is
  not, and the theorem does not apply.

  #important-box[
    The tangent cone condition, "no tangent direction is a descent
    direction", is the constrained version of $nabla f(x) = 0$. It is
    always necessary for a local minimum (@thm:co-tangent-necessary).
    If the objective and the feasible set are both convex, it is also
    sufficient for a global minimum (@thm:co-convex-sufficient);
    otherwise, it may hold at a point that is a local but not global
    minimum, or not even a local minimum. Algorithms for constrained
    problems will look for points that satisfy it, just as
    unconstrained algorithms look for stationary points.
  ]

  If a point does not satisfy the condition, there is a tangent (for
  us, essentially feasible) direction with a negative directional
  derivative: we can move along it, stay in $X$, and find a better
  point. This is the constrained analogue of the step along the
  anti-gradient. But there is a practical difficulty. Checking
  $nabla f(x) = 0$ was trivial: we compute the gradient and look at
  it. Checking the tangent cone condition requires us, first, to
  produce the tangent cone, and then to verify the sign of the scalar
  product of the gradient with each of its infinitely many directions.
  To do this, we must stop treating $X$ as an arbitrary set and say how
  it is described.

  == Describing the Feasible Set by Constraints <sec:co-constraints>

  We are familiar with functions, so we describe sets through
  functions, as in @sec:mo-optimization-problems: a function $g$ and a
  value $delta$ define the sublevel set ${x : g(x) <= delta}$ and the
  level set ${x : g(x) = delta}$. We can always take $delta = 0$ by
  replacing $g$ with $g - delta$, and a constraint $g(x) >= 0$ becomes
  $-g(x) <= 0$. So the only kind of feasible set that we will consider
  is
  $ X = {x in RR^n : g_i (x) <= 0, thick i = 1, dots, m, quad
    h_j (x) = 0, thick j = 1, dots, p}, $ <eq:co-standard-form>
  defined by $m$ _inequality constraints_ and $p$ _equality
  constraints_. We keep the two kinds separate, because they play
  different roles. In compact form, we stack the functions into
  vector-valued functions $g: RR^n -> RR^m$ and $h: RR^n -> RR^p$ and
  write $g(x) <= 0$, $h(x) = 0$, where inequalities between vectors
  hold component by component. All the constraints must hold
  together, so $X$ is the intersection of the corresponding sublevel
  and level sets.

  === Convex constraints

  Why an intersection? Because, once again, of convexity. If every
  $g_i$ is convex, each sublevel set ${x : g_i (x) <= 0}$ is convex
  (@sec:co-convex-sets), and so is their intersection
  (@prop:co-convex-operations). Equality constraints need more.
  The level sets of a convex function are usually not convex: the
  level set of a convex quadratic function is the border of an
  ellipsoid, a curved line, not the full ellipsoid. To see which
  equality constraints give convex sets, write $h(x) = 0$ as the two
  inequalities $h(x) <= 0$ and $-h(x) <= 0$. Both give convex sets if
  $h$ and $-h$ are convex, that is, if $h$ is both convex and concave:
  $h$ must be linear (an affine function $a^T x - b$).

  #proposition(title: "Convex feasible sets")[
    If the functions $g_1, dots, g_m$ are convex and the functions
    $h_1, dots, h_p$ are affine, the set @eq:co-standard-form is convex.
  ] <prop:co-convex-feasible>

  #important-box[
    Inequality constraints may use any convex function; equality
    constraints, if we want a convex feasible set, must be linear.
    Throughout this book, equality constraints are linear.
  ]

  There is also a practical reason to avoid nonlinear equality
  constraints, even if we accept non-convex sets. With one nonlinear
  equality constraint in the plane, the feasible set is a curved line.
  To go from a starting point $x_0$ to the minimum $x^*$, an algorithm
  must produce a sequence of points along this winding line. But as
  soon as it moves along a straight direction it leaves the line; the
  only option is to step out of the feasible set and then come back.
  This is much more delicate than working in a set where, from every
  point, there are many directions along which we can move for a while.
  Nonlinear equality constraints will not appear in this book. The
  trick of writing one equality as two inequalities, instead, will be
  useful again.

  === Why not a single constraint?

  Why use many functions at all? If we want $g_1(x) <= 0, dots,
  g_m(x) <= 0$, we could define the single function
  $g(x) = max_i g_i (x)$: it is at most $0$ exactly when all the $g_i$
  are. One function could do the work of ten, or of ten thousand.
  The reason not to do so is differentiability. To handle constraints
  we will need their gradients, and continuous ones. The maximum
  destroys this property: $x$ and $-x$ are infinitely differentiable,
  but their maximum $abs(x)$ has no derivative at $0$
  (@sec:nd-smoothing). So we keep each constraint function separate,
  and we ask each one to be in $C^1$.

  In practice we will almost always use simple functions. Quadratic
  constraints will appear only occasionally; most of the time the
  constraints will be linear, and the algorithms will be developed for
  this case.

  == Linear Constraints and Polyhedra <sec:co-polyhedra>

  A single linear inequality constraint $a^T x <= b$, with
  $a in RR^n$ nonzero, defines a _half-space_. Its border is the
  hyperplane $a^T x = b$, where the constraint holds with equality.
  The vector $a$ is the gradient of $a^T x$, so it points toward the
  side where $a^T x$ grows: that half of the space violates the
  constraint, and the other half satisfies it. A linear inequality
  cuts the space in two and keeps one half. A linear equality
  constraint $a^T x = b$ keeps only the hyperplane: a line in two
  dimensions, a plane in three. As we said, it is the same as the two
  inequalities $a^T x <= b$ and $-a^T x <= -b$, whose gradients point
  in exactly opposite directions.

  Equality constraints remove a lot of space. The constraint
  $x_1 + x_2 = c$ can be rewritten as $x_1 = c - x_2$: one variable is
  a function of the others, and the dimension of the feasible set drops
  by one. Each linearly independent linear equality constraint reduces
  the dimension by one, so there can be at most $n$ of them; with $n$
  independent constraints, a single point remains. More constraints,
  or dependent ones that contradict each other, easily leave nothing:
  the feasible set is empty. We must therefore pay attention to linear
  dependence among the constraints. For linear equalities, emptiness can
  be detected with linear algebra: the system $A x = b$ has a solution
  if and only if $rank(mat(A, b)) = rank(A)$.#extra

  Inequality constraints are more permissive: each one only removes
  half of the space, so we can pile up very many of them. (If two of
  them squeeze the set from opposite sides, as $a^T x <= b$ and
  $a^T x >= b$ do, they become an equality.)

  #definition(title: "Polyhedron and polytope")[
    A _convex polyhedron_ is a set defined by finitely many linear
    constraints,
    $ P = {x in RR^n : A x <= b}, quad A in RR^(m times n), b in RR^m, $
      <eq:co-polyhedron>
    possibly together with linear equality constraints. A bounded
    polyhedron is called a _polytope_.
  ] <def:co-polyhedron>

  A polyhedron is convex, as an intersection of half-spaces. It can be
  unbounded: there can be directions along which we can travel forever
  without leaving it. Polytopes, which have no such directions, are
  the sets we will meet most often.

  If we pile up too many inequalities, the polyhedron may be empty, and
  this is not obvious to see. Deciding whether a system of linear
  inequalities has a solution can be done in polynomial time, but it is
  as hard as _linear programming_, the minimization of a linear
  function over a polyhedron: if someone gives us ten thousand linear
  inequalities and asks for a point that satisfies them all, or a proof
  that none exists, the task is as hard as minimizing a linear function
  subject to the same ten thousand constraints. So "there is no feasible
  point" is not something we can see at a glance; it may take as much
  work as solving the problem.

  #important-box[
    Polyhedra, defined by linear equalities and inequalities, are the
    feasible sets of almost all the problems in the rest of this book.
    They are always convex. Each independent equality removes one
    dimension; inequalities only cut away half-spaces, but too many of
    them can make the set empty, and detecting this is as hard as
    solving a linear program.
  ]

  == Linear Equality Constraints <sec:co-equality>

  For the simplest kind of polyhedron, the one defined only by linear
  equalities, we can already characterize the tangent cone condition
  completely. Consider
  $ min {f(x) : A x = b}, quad A in RR^(m times n), $
    <eq:co-equality-problem>
  with rows $a_1^T, dots, a_m^T$, and assume that the feasible set is not
  empty. First, every feasible point is a boundary point (when $m >= 1$):
  a line in the plane has no interior, since every ball around one of
  its points contains points off the line. Second, the tangent cone is
  the same at every point. Indeed, if $A overline(x) = b$, then
  $A (overline(x) + epsilon d) = b + epsilon A d$, which equals $b$ for
  some (or all) $epsilon > 0$ exactly when $A d = 0$. Every direction
  $d$ with $A d = 0$ is feasible for all steps, and no other direction
  is feasible for any step, so
  $ F_X (overline(x)) = T_X (overline(x)) = ker(A). $
    <eq:co-equality-cone>
  (For the tangent cone: the directions $(z_i - overline(x)) \/ t_i$ in
  @def:co-tangent-cone all lie in $ker(A)$, and so does their
  limit.)#extra In words, the feasible directions are those orthogonal to
  all the rows $a_i$: moving along them does not change any of the
  values $a_i^T x$. Geometrically, if $z$ is another feasible point,
  $a_i^T z = a_i^T overline(x) = b_i$, so the direction
  $z - overline(x)$ has zero scalar product with every $a_i$.

  Now picture the problem in the plane with one constraint
  $a^T x = b$, a line, and a convex objective, as in
  @fig:co-linear-equality. Since the line is convex,
  @thm:co-convex-sufficient tells us that the global minimum is the
  only kind of point where the tangent cone condition holds. We see it
  in the picture: it is the point where the level set with the
  smallest value that still touches the line meets it. There, the
  level set is tangent to the line. The gradient is orthogonal to the
  level set (@sec:mv-geometry), and $a$ is orthogonal to the line;
  since the level set and the line have the same tangent at that
  point, the gradient and $a$ are parallel. The next theorem turns
  this picture into algebra.

  #theorem(title: "Optimality with linear equality constraints")[
    Let $A in RR^(m times n)$, $b in RR^m$, let $f$ be differentiable,
    and let $A overline(x) = b$. The tangent cone condition
    @eq:co-tangent-condition holds at $overline(x)$ if and only if
    there is a vector $mu in RR^m$ such that
    $ nabla f(overline(x)) = A^T mu = sum_(i=1)^m mu_i a_i. $
      <eq:co-multipliers>
    Hence this is a necessary condition for $overline(x)$ to be a local
    minimum of @eq:co-equality-problem, and, if $f$ is convex and in
    $C^1$, a sufficient condition for a global minimum.
  ] <thm:co-linear-equality>

  In words: at a minimum, the gradient of the objective is a linear
  combination of the gradients $a_i$ of the constraints. The
  coefficients $mu_i$ are called _multipliers_ of the constraints.

  #proof[
    The idea is that the tangent cone $ker(A)$ contains, with each
    direction $d$, also its opposite $-d$, so the inequality of the
    tangent cone condition must be an equality. Assume the condition
    holds, and let $d in ker(A)$. Then $-d in ker(A)$ too, so
    @eq:co-tangent-condition gives both $nabla f(overline(x))^T d >= 0$
    and $-nabla f(overline(x))^T d >= 0$, that is,
    $nabla f(overline(x))^T d = 0$. So $nabla f(overline(x))$ is
    orthogonal to every vector of $ker(A)$. By @thm:svd-subspaces, if
    $A = U Sigma V^T$ has rank $r$, then $ker(A)$ is spanned by
    $v_(r+1), dots, v_n$ and $Im(A^T)$ by $v_1, dots, v_r$. Writing
    $nabla f(overline(x)) = sum_(j=1)^n c_j v_j$ in the orthonormal basis
    of the $v_j$, orthogonality to $v_(r+1), dots, v_n$ gives
    $c_j = 0$ for $j > r$, so $nabla f(overline(x)) in Im(A^T)$: there
    is $mu$ with $nabla f(overline(x)) = A^T mu$. Conversely, if
    $nabla f(overline(x)) = A^T mu$, then for every $d in ker(A)$ we
    have $nabla f(overline(x))^T d = mu^T A d = 0 >= 0$. The last
    statement follows from @thm:co-tangent-necessary and
    @thm:co-convex-sufficient, since the feasible set is convex.
  ]

  #example(title: "A circle touching a line", extra: true)[
    Minimize $f(x) = x_1^2 + x_2^2$ subject to $x_1 + x_2 = 2$, so
    $A = mat(1, 1)$, $b = 2$, and $ker(A)$ is spanned by $(1, -1)$. The
    gradient is $nabla f(x) = (2 x_1, 2 x_2)$. The condition
    $nabla f(overline(x)) = mu (1, 1)$ requires $2 overline(x)_1 = 2
    overline(x)_2 = mu$, so $overline(x)_1 = overline(x)_2$; together
    with the constraint this gives $overline(x) = (1, 1)$ and
    $mu = 2$. Since $f$ is convex, $overline(x) = (1, 1)$ is the global
    minimum, with $f(overline(x)) = 2$. At the feasible point
    $y = (0.5, 1.5)$, instead, $nabla f(y) = (1, 3)$ is not a multiple of
    $(1, 1)$, and the feasible direction $d = (1, -1)$ gives
    $nabla f(y)^T d = 1 - 3 = -2 < 0$: moving from $y$ along $d$ stays
    on the line and decreases $f$.
  ] <ex:co-linear-equality>

  #figure(diagram(length: 1.4cm, {
    import cetz.draw: *
    fig-axes((-1.9, -1.9), (2.8, 2.8))
    circle((0, 0), radius: calc.sqrt(2),
      stroke: (paint: fig-colors.muted, dash: "dashed", thickness: 0.6pt))
    circle((0, 0), radius: calc.sqrt(2.5),
      stroke: (paint: fig-colors.muted, dash: "dashed", thickness: 0.6pt))
    line((-0.5, 2.5), (2.5, -0.5), stroke: fig-colors.primary + 1pt)
    content((2.5, -0.5), text(fill: fig-colors.primary,
      $x_1 + x_2 = 2$), anchor: "north-west")
    fig-vector((1, 1), (1.5, 1.5), label: $nabla f(overline(x))$,
      color: fig-colors.tertiary, label-anchor: "west")
    fig-point((1, 1), label: $overline(x)$, label-anchor: "north-east")
    fig-vector((0.5, 1.5), (0.75, 2.25), label: $nabla f(y)$,
      color: fig-colors.secondary, label-anchor: "east")
    fig-vector((0.5, 1.5), (0.9, 1.1), label: $d$,
      color: fig-colors.quaternary, label-anchor: "south-west")
    fig-point((0.5, 1.5), label: $y$, label-anchor: "east")
  }), caption: [@ex:co-linear-equality. The feasible set is the line
  $x_1 + x_2 = 2$ (blue); the dashed circles are level sets of
  $f(x) = x_1^2 + x_2^2$, for the values $2$ and $2.5$. At the minimum
  $overline(x) = (1, 1)$ the smallest circle touching the line is
  tangent to it, and the gradient (green, scaled by $1\/4$) is
  orthogonal to the line, that is, parallel to $a = (1, 1)$. At
  $y = (0.5, 1.5)$ the gradient (red, scaled by $1\/4$) is not
  orthogonal to the line, and the feasible direction $d$ (scaled by
  $0.4$) forms an obtuse angle with it: $f$ decreases along
  $d$.]) <fig:co-linear-equality>

  This is a small revolution. In the unconstrained case, to convince
  someone that $overline(x)$ is optimal we only show them the point;
  they compute the gradient and see that it is zero. With constraints,
  the point alone is not enough. We must also produce a new object
  that we never needed before, the vector of multipliers $mu$. Given
  $overline(x)$ and $mu$, anyone can compute $nabla f(overline(x))$ and
  check @eq:co-multipliers, and then be sure that $overline(x)$
  satisfies the optimality condition. For linear equality constraints,
  finding $mu$ is easy: @eq:co-multipliers is a linear system in $mu$.
  If it has a solution we are done; if it has none, linear algebra can
  prove it, for instance by solving the least squares problem
  $min_mu norm(A^T mu - nabla f(overline(x)))_2$
  (@sec:lsq-problem) and finding a nonzero residual.

  #important-box[
    With constraints, an optimality certificate is a pair: the point
    $overline(x)$ and a vector of multipliers $mu$, one per constraint.
    For linear equality constraints, $overline(x)$ satisfies the
    first-order condition if and only if the gradient of $f$ is a linear
    combination of the gradients of the constraints,
    $nabla f(overline(x)) = A^T mu$, which is a linear system in $mu$.
  ]

  === Eliminating variables

  The same condition can be derived in a completely different way,
  using linear equalities to eliminate variables. If the $m < n$ rows of
  $A$ are linearly independent, we can use the constraints to express
  $m$ of the variables as functions of the other $n - m$. On the
  remaining variables there is no constraint left, so we obtain an
  unconstrained problem in $n - m$ variables, and we know how to handle
  it: compute its gradient and set it to zero. Doing this calculation
  gives exactly @eq:co-multipliers.

  Here is the calculation.#extra Reorder the variables so that
  $A = mat(B, N)$, where the $m times m$ block $B$ is invertible
  (possible because $A$ has rank $m$), and split $x = (x_B, x_N)$
  accordingly. The constraint $B x_B + N x_N = b$ gives
  $x_B = B^(-1) (b - N x_N)$, so the problem becomes the unconstrained
  minimization of
  $ r(x_N) = f(B^(-1) (b - N x_N), thick x_N) $ <nonum-eq>
  over $x_N in RR^(n - m)$. Writing $nabla_B f$ and $nabla_N f$ for the
  parts of the gradient of $f$ with respect to $x_B$ and $x_N$, the
  chain rule gives
  $nabla r(x_N) = nabla_N f - N^T B^(-T) nabla_B f$. Define
  $mu = B^(-T) nabla_B f$, so that $nabla_B f = B^T mu$. Then
  $nabla r(x_N) = 0$ becomes $nabla_N f = N^T mu$, and together the two
  equations read $nabla f = mat(B, N)^T mu = A^T mu$: the stationary
  points of the reduced problem are exactly the points that satisfy
  @eq:co-multipliers.

  This idea, to project away some variables until no constraints remain
  and then solve a reduced problem, is also interesting for algorithms.
  It works for linear equality constraints. With inequality constraints
  the situation is more complicated, because a constraint may hold with
  equality at some points and not at others; extending the
  multipliers to that case is the next step of the theory.
]
