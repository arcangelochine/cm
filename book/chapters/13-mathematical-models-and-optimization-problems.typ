#import "../lib.typ": *

#let chapter-abstract = [
  This chapter opens the optimization part of the book. It explains
  why we build mathematical models, how analytic and data-driven
  models differ, and why fitting a model to data leads to an
  optimization problem. Four examples show the range of problems we
  meet: linear estimation, which is a least squares problem;
  low-rank approximation, solved by the truncated SVD; support vector
  machines, a constrained problem with a convex objective and linear
  constraints; and clustering, a hard non-convex problem that the
  $k$-means algorithm solves only approximately. The examples
  introduce the vocabulary of optimization (objective, feasible set,
  global and local minima, convexity) and the main themes of what
  follows: some problems are easy and others are hard, size makes
  efficiency essential, and before designing an algorithm we must
  know how to recognize an optimal solution.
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
  vocabulary now.

  #definition(title: "Optimization problem", extra: true)[
    An _optimization problem_ asks to find
    $ min_(x in X) f(x), $ <eq:mo-problem>
    where $x in RR^n$ is the vector of _variables_, the function
    $f: RR^n -> RR$ is the _objective function_ and the set
    $X subset.eq RR^n$ is the _feasible set_; its points are called
    _feasible_. A feasible point $x^*$ such that $f(x^*) <= f(x)$ for
    every $x in X$ is an _optimal solution_ (or _global minimum_), and
    $f^* = f(x^*)$ is the _optimal value_. The problem is
    _unconstrained_ if $X = RR^n$ and _constrained_ otherwise; in the
    constrained case, $X$ is usually described by _constraints_, that
    is, equations and inequalities that $x$ must satisfy.
  ] <def:optimization-problem>

  A problem may have no optimal solution at all: $f(x) = e^x$ on
  $X = RR$ takes values as close to $0$ as we like, but never the value
  $0$. In this case the optimal value is still defined as the largest
  number that is below every $f(x)$ (the _infimum_), here $f^* = 0$.
  Maximization problems need no separate theory, because maximizing
  $f$ is the same as minimizing $-f$: the optimal solutions are the
  same and $max_(x in X) f(x) = -min_(x in X) (-f(x))$.#extra

  Finding a global minimum can be very hard, because an algorithm
  usually only sees what happens near its current point. A point that
  is the best in its neighborhood, but not overall, is a local
  minimum.#extra

  #definition(title: "Local minimum", extra: true)[
    A feasible point $overline(x)$ is a _local minimum_ of
    @eq:mo-problem if there is a radius $epsilon > 0$ such that
    $f(overline(x)) <= f(x)$ for every feasible $x$ with
    $norm(x - overline(x)) <= epsilon$.
  ] <def:local-minimum>

  Every global minimum is a local minimum, but the converse is false,
  as @fig:mo-local-global shows. A method that only moves downhill
  from its current point can stop at a local minimum and never see
  the better one.#extra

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
  study constrained optimization.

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

  == Easy and Hard Problems <sec:mo-easy-hard>

  Just as some matrices are nicer than others (a symmetric matrix is
  nicer than a general one), some optimization problems are nicer than
  others. Two properties matter most. A problem with a _convex_
  objective is nicer than one with a non-convex objective, and _linear_
  constraints are nicer than nonlinear ones.

  #definition(title: "Convex set, convex function", extra: true)[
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
  always convex.#extra The main reason why convexity is so valuable is
  the following.

  #proposition(title: "For convex problems, local minima are global",
    extra: true)[
    If $X$ is convex and $f$ is convex, every local minimum of
    $min_(x in X) f(x)$ is a global minimum.
  ] <prop:mo-convex-local-global>

  #proof[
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
  found a global one.#extra Our examples cover the whole range. Linear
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
