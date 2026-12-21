#import "../lib.typ": *

#let chapter-abstract = [
  Numerical linear algebra studies how to solve basic linear-algebra
  problems on a computer, fast and to the highest accuracy that the machine
  allows. This chapter collects the tools that the rest of the book uses all
  the time. We start from vectors in $RR^n$, bases and dimension. We then
  measure the size of a vector with norms, and see that different norms
  answer the question "how big is this vector?" in different ways. The
  inner product connects vectors with each other. Next come matrices: we
  look at the matrix--vector product from three points of view, interpret
  a matrix as a linear transformation of space, and multiply matrices,
  with the rules for the transpose and the inverse of a product and the
  notion of rank. Finally, we count the arithmetic operations that an
  algorithm needs, with big-O notation, because the cost of a method
  matters as much as its result.
]

#chapter(
  title: "Linear Algebra Essentials",
  abstract: chapter-abstract,
  toc: true,
)[
  == Why Numerical Linear Algebra <sec:la-why-nla>

  Many problems in data analysis and machine learning lead, sooner or later,
  to a few simple linear-algebra tasks: multiply a matrix by a vector, solve
  a linear system, approximate a matrix with a simpler one. It may seem
  strange to devote a whole field to such simple problems, but there are
  good reasons for it.

  First, simple problems are well understood. For this reason we can design
  algorithms that are very efficient and that give very accurate solutions.
  We can even design special algorithms for special classes of matrices,
  for example symmetric or symmetric positive definite matrices, which are
  faster than the general ones. Second, simple problems appear inside more
  complicated ones. An optimization method, for example, often solves a
  linear system at every step. If we know how to solve the inner problem
  well, the outer method becomes faster and more reliable.

  Numerical linear algebra is also demanding about the quality of the
  solution. A computer stores numbers with a finite number of digits, so
  there is a limit to the accuracy we can reach, called the machine
  precision. We cannot go beyond this limit, but the goal is to get as close
  to it as possible. A solution with only two or three correct digits is
  usually not acceptable.

  #important-box[
    Two questions follow us through the whole book: how accurate is the
    solution that an algorithm computes, and how much work does the
    algorithm need? A good method answers both well.
  ]

  Before we study algorithms, we review the linear algebra that we need,
  and we fix the notation.

  == Vectors <sec:la-vectors>

  A vector of $n$ real numbers is written
  $ v = vec(v_1, v_2, dots.v, v_n), $ <nonum-eq>
  and the set of all such vectors is $RR^n$. The numbers $v_1, dots, v_n$
  are the _components_ (or entries) of $v$. We do not write vectors in bold
  or with an arrow: the context always tells whether a letter is a number
  or a vector.

  #important-box[
    In this book every vector is a _column_ vector. When we need a row
    vector, we write the transpose $v^T = [v_1, v_2, dots, v_n]$.
  ]

  For $n = 2$ or $n = 3$ we can draw vectors. Take $x = vec(2, 4)$ and
  $y = vec(2, 1)$ in $RR^2$. If we read the two components as coordinates
  with respect to the usual horizontal and vertical axes, each vector is a
  point of the plane, or an arrow from the origin to that point. We add
  vectors component by component:
  $ x + y = vec(2 + 2, 4 + 1) = vec(4, 5). $ <nonum-eq>
  In the picture (@fig:vector-sum), $x + y$ is the diagonal of the
  parallelogram with sides $x$ and $y$ (the _parallelogram rule_). We
  multiply a vector by a real number $lambda$ (a _scalar_) component by
  component as well:
  $lambda v = [lambda v_1, dots, lambda v_n]^T$; geometrically, this
  stretches or shrinks the arrow, and reverses it when $lambda < 0$.#extra In
  $RR^4$ or $RR^(1000)$ we cannot draw anymore, but the rules are exactly
  the same, and it still helps to think of vectors as points or arrows.

  #figure(diagram(length: 0.8cm, {
    import cetz.draw: *
    fig-axes((-0.5, -0.5), (5, 5.6))
    line((0, 0), (2, 4), (4, 5), (2, 1), close: true,
      fill: fig-fill(fig-colors.muted), stroke: none)
    line((2, 4), (4, 5), stroke: (paint: fig-colors.muted, dash: "dashed"))
    line((2, 1), (4, 5), stroke: (paint: fig-colors.muted, dash: "dashed"))
    fig-vector((0, 0), (2, 4), label: $x$, label-anchor: "south-east")
    fig-vector((0, 0), (2, 1), label: $y$, label-anchor: "north-west",
      color: fig-colors.tertiary)
    fig-vector((0, 0), (4, 5), label: $x + y$, label-anchor: "south-west",
      color: fig-colors.secondary)
  }), caption: [The vectors $x = [2, 4]^T$ and $y = [2, 1]^T$ as arrows
    from the origin. Their sum $x + y = [4, 5]^T$ is the diagonal of the
    parallelogram with sides $x$ and $y$ (dashed sides are copies of $x$
    and $y$).]) <fig:vector-sum>

  More generally, a _vector space_ is a set $V$ where we can add elements
  and multiply them by scalars, with the usual rules of arithmetic. In this
  book $V$ is almost always $RR^n$, or a subset of $RR^n$ closed under
  these two operations (a _subspace_).#extra

  == Linear Combinations, Bases and Dimension <sec:la-bases>

  The two operations of a vector space, sum and multiplication by a scalar,
  can be combined.

  #definition(title: "Linear combination")[
    Let $v_1, dots, v_k$ be vectors of a vector space $V$ and
    $alpha_1, dots, alpha_k$ real numbers. The vector
    $ alpha_1 v_1 + alpha_2 v_2 + dots.c + alpha_k v_k $ <nonum-eq>
    is the _linear combination_ of $v_1, dots, v_k$ with coefficients
    $alpha_1, dots, alpha_k$. The set of all linear combinations of
    $v_1, dots, v_k$ is their _span_, written $span(v_1, dots, v_k)$.
  ] <def:linear-combination>

  Note that each $v_i$ is a vector and each $alpha_i$ is a number, so a
  linear combination is again a vector of the same space. A natural
  question is whether a few vectors are enough to build every vector of the
  space by linear combinations, and whether they do it without redundancy.
  This leads to the idea of a basis.

  #definition(title: "Basis")[
    A set of vectors $\{v_1, dots, v_k\}$ of a vector space $V$ is a
    _basis_ of $V$ if every element of $V$ can be written as a linear
    combination of $v_1, dots, v_k$ in a _unique_ way.
  ] <def:basis>

  The definition asks for two things at once: every vector must be
  reachable (existence), and there must be only one way to reach it
  (uniqueness). Existence means that $v_1, dots, v_k$ _generate_ (or
  _span_) $V$, i.e. $span(v_1, dots, v_k) = V$. Uniqueness is equivalent to
  the following property.

  #definition(title: "Linear independence")[
    The vectors $v_1, dots, v_k$ are _linearly independent_ if
    $ alpha_1 v_1 + dots.c + alpha_k v_k = 0
      quad => quad alpha_1 = dots.c = alpha_k = 0. $ <nonum-eq>
    In words, the only linear combination that gives the zero vector is the
    trivial one, with all coefficients equal to zero. Vectors that are not
    linearly independent are _linearly dependent_.
  ] <def:linear-independence>

  To see why independence gives uniqueness, suppose that a vector $x$ has
  two representations, $x = sum_i alpha_i v_i = sum_i beta_i v_i$.
  Subtracting them gives $sum_i (alpha_i - beta_i) v_i = 0$. If the vectors
  are independent, all the differences $alpha_i - beta_i$ are zero, so the
  two representations are the same. Conversely, if a nontrivial combination
  gives zero, we can add it to any representation of $x$ and get a second,
  different one. So a basis is exactly a set of vectors that span $V$ and
  are linearly independent.#extra

  #example(title: "Canonical basis")[
    In $RR^2$ the vectors $e_1 = vec(1, 0)$ and $e_2 = vec(0, 1)$ form a
    basis: every $x = vec(x_1, x_2)$ is $x = x_1 e_1 + x_2 e_2$, and the
    coefficients are forced to be the components of $x$. More generally,
    in $RR^n$ we call $e_i$ the vector with a $1$ in position $i$ and $0$
    everywhere else. The vectors $e_1, dots, e_n$ form the _canonical
    basis_ of $RR^n$: it is the simplest and most natural basis.
  ] <ex:canonical-basis>

  A space has many bases, and the next examples show how to recognize one.

  #example(title: "Basis or not?")[
    The set $\{vec(1, 0), vec(1, -1)\}$ is a basis of $RR^2$. It spans
    $RR^2$: the difference of the two vectors is $vec(0, -1) = -e_2$, so we
    can build $e_1$ and $e_2$, and from them every vector. The two vectors
    are also independent, since neither is a multiple of the other.

    The set $\{vec(1, 0), vec(2, 1), vec(1, 1)\}$ is not a basis of $RR^2$:
    there is one vector too many. Indeed
    $vec(1, 1) = -vec(1, 0) + vec(2, 1)$, so the vector $vec(1, 1)$ can be
    written in two ways: as itself, and as this combination of the other
    two. Uniqueness fails.

    The set $\{vec(2, 1), vec(-4, -2)\}$ is not a basis of $RR^2$ either.
    The second vector is $-2$ times the first, so the vectors are dependent;
    moreover, all their linear combinations are multiples of $vec(2, 1)$,
    so their span is a line and not the whole plane.

    Finally, in $RR^3$ the set
    $\{vec(1, 0, 2), vec(2, 2, 0), vec(-3, -4, 2)\}$ is not a basis,
    because $vec(-3, -4, 2) = vec(1, 0, 2) - 2 vec(2, 2, 0)$.
  ] <ex:basis-or-not>

  The examples suggest that all bases of $RR^2$ have two elements. This is
  a general fact: all bases of a vector space have the same number of
  elements. We omit the proof, which is part of any first course in linear
  algebra; the intuition is that fewer vectors cannot span the space, and
  more vectors cannot be independent.

  #definition(title: "Dimension")[
    The number of elements of any basis of a vector space $V$ is the
    _dimension_ of $V$, written $dim V$.
  ] <def:dimension>

  The canonical basis shows that $dim RR^n = n$. So, in $RR^n$, a set of
  $n$ vectors is a basis as soon as it is linearly independent (or as soon
  as it spans $RR^n$), and a set with more or fewer than $n$ vectors is
  never a basis.#extra

  == Vector Norms <sec:la-vector-norms>

  Consider the two vectors of $RR^4$
  $ v = vec(2, 2, 2, 2), quad w = vec(4, 0, 0, 0). $ <nonum-eq>
  Which one is bigger? The question has no single answer: $v$ has all its
  entries of moderate size, while $w$ has one large entry and nothing else.
  To compare vectors we must first decide how to measure their size. A
  _norm_ is a rule for doing this, and there are several reasonable rules.
  What they share is a short list of properties that any notion of
  "length" should have.

  #definition(title: "Vector norm")[
    A function $norm(dot) : V -> RR$ on a vector space $V$ is a _vector
    norm_ if it has the following three properties. (i) Positivity:
    $norm(v) >= 0$ for every $v in V$, and $norm(v) = 0$ if and only if
    $v = 0$ (the zero vector, with all entries equal to zero).
    (ii) Homogeneity: $norm(lambda v) = abs(lambda) norm(v)$ for every
    $lambda in RR$ and every $v in V$. (iii) Triangle inequality:
    $norm(v + w) <= norm(v) + norm(w)$ for every $v, w in V$.
  ] <def:vector-norm>

  In words: only the zero vector has length zero; stretching a vector by a
  factor $lambda$ multiplies its length by $abs(lambda)$; and going from
  the origin to $v + w$ directly is never longer than going first along $v$
  and then along $w$, which is where the name "triangle" comes from.

  The three most important norms on $RR^n$ are the following.

  #definition(title: "1-norm, 2-norm and infinity norm")[
    For $v = [v_1, dots, v_n]^T in RR^n$ we define
    $ norm(v)_1 = sum_(i=1)^n abs(v_i), quad
      norm(v)_2 = sqrt(sum_(i=1)^n v_i^2), quad
      norm(v)_oo = max_(i = 1, dots, n) abs(v_i). $ <nonum-eq>
    The 2-norm is also called the _Euclidean norm_.
  ] <def:p-norms>

  The Euclidean norm $norm(v)_2 = sqrt(v_1^2 + dots.c + v_n^2)$ is the
  usual length of the arrow $v$, given by the Pythagorean theorem. The
  1-norm adds the sizes of all entries; it is the distance you walk in a
  city with a square grid of streets, where you cannot cut diagonally. The
  infinity norm only looks at the largest entry.

  All three functions are norms. Positivity and homogeneity are immediate
  from the formulas. For the 1-norm, the triangle inequality follows from
  the same inequality for numbers, $abs(v_i + w_i) <= abs(v_i) + abs(w_i)$,
  summed over $i$. For the infinity norm, for every $i$ we have
  $abs(v_i + w_i) <= abs(v_i) + abs(w_i) <= norm(v)_oo + norm(w)_oo$, and
  taking the maximum over $i$ gives the claim. For the 2-norm the triangle
  inequality needs the Cauchy--Schwarz inequality, which we prove in
  @sec:la-inner-product.#extra

  #example(title: "Different norms, different answers")[
    For the vectors $v = [2, 2, 2, 2]^T$ and $w = [4, 0, 0, 0]^T$ above:
    #align(center, table(
      columns: 4,
      align: center,
      table.vline(x: 1, stroke: 0.6pt + fig-colors.muted),
      table.header([], [$norm(dot)_1$], [$norm(dot)_2$], [$norm(dot)_oo$]),
      [$v$], [$8$], [$sqrt(16) = 4$], [$2$],
      [$w$], [$4$], [$sqrt(16) = 4$], [$4$],
    ))
    In the 2-norm the two vectors have the same length. In the 1-norm $v$ is
    bigger, and in the infinity norm $w$ is bigger. As a second example, for
    $u = [1, 2, -3]^T$ we get $norm(u)_1 = 1 + 2 + 3 = 6$,
    $norm(u)_2 = sqrt(1 + 4 + 9) = sqrt(14)$ and $norm(u)_oo = 3$.
  ] <ex:norms-compare>

  So different norms may rank the same vectors differently, and this is not
  a contradiction: each norm measures a different aspect of size.

  A good way to see the difference between norms is to draw their _unit
  ball_, the set of vectors of norm at most one; its boundary, the _unit
  sphere_, is the set of _unit vectors_, i.e. vectors $x$ with
  $norm(x) = 1$.

  #example(title: "Unit spheres in the plane")[
    Let $x = [x_1, x_2]^T in RR^2$. In the 2-norm, $norm(x)_2 = 1$ means
    $sqrt(x_1^2 + x_2^2) = 1$, i.e. $x_1^2 + x_2^2 = 1$. This is the circle
    of radius 1 centered at the origin. There are infinitely many unit
    vectors, namely all points $[x_1, plus.minus sqrt(1 - x_1^2)]^T$ with
    $-1 <= x_1 <= 1$.

    In the 1-norm, $norm(x)_1 = 1$ means $abs(x_1) + abs(x_2) = 1$. In the
    first quadrant, where $x_1, x_2 >= 0$, this is $x_2 = 1 - x_1$: the
    segment from $e_1$ to $e_2$. The other three quadrants give the
    symmetric segments, and together they form a diamond (a square rotated
    by 45 degrees) with corners $plus.minus e_1$ and $plus.minus e_2$.

    In the infinity norm, $norm(x)_oo = 1$ means
    $max(abs(x_1), abs(x_2)) = 1$: one component is $plus.minus 1$ and the
    other lies between $-1$ and $1$. For $x_1 = 1$ this gives the vertical
    segment from $[1, -1]^T$ to $[1, 1]^T$; the other cases give the
    remaining sides of the square with corners
    $[plus.minus 1, plus.minus 1]^T$.

    The three curves meet in exactly four points, $plus.minus e_1$ and
    $plus.minus e_2$, which are unit vectors in all three norms. The
    diamond lies inside the circle, which lies inside the square
    (@fig:unit-spheres).
  ] <ex:unit-spheres>

  #figure(diagram({
    import cetz.draw: *
    fig-axes((-1.6, -1.6), (1.7, 1.7))
    rect((-1, -1), (1, 1), stroke: fig-colors.tertiary + 1pt)
    circle((0, 0), radius: 1, stroke: fig-colors.primary + 1pt)
    line((1, 0), (0, 1), (-1, 0), (0, -1), close: true,
      stroke: fig-colors.secondary + 1pt)
    let lead(a, b, body, c, anc) = {
      line(a, b, stroke: c + 0.5pt)
      content(b, text(fill: c, body), anchor: anc)
    }
    lead((0.5, 0.866), (1.3, 1.45), $norm(x)_2 = 1$, fig-colors.primary,
      "south-west")
    lead((-0.4, -0.6), (-1.3, -1.45), $norm(x)_1 = 1$,
      fig-colors.secondary, "north-east")
    lead((1, -0.5), (1.5, -1.2), $norm(x)_oo = 1$, fig-colors.tertiary,
      "north-west")
    fig-point((1, 0), label: $e_1$, label-anchor: "north-west")
    fig-point((0, 1), label: $e_2$, label-anchor: "south-west")
    fig-point((-1, 0), label: $-e_1$, label-anchor: "north-east")
    fig-point((0, -1), label: $-e_2$, label-anchor: "north-west")
  }), caption: [The unit spheres of the 1-norm (diamond), the 2-norm
    (circle) and the infinity norm (square) in $RR^2$. They meet only at
    the four points $plus.minus e_1$ and $plus.minus e_2$; elsewhere the
    diamond lies inside the circle and the circle inside the square.])
    <fig:unit-spheres>

  Why do we need more than one norm? There are two reasons. Sometimes the
  application itself asks for a specific norm: if we care about the worst
  error over all components, the infinity norm is the right measure; if we
  care about the total error, the 1-norm may be better. Other times the
  choice decides whether a problem is easy or hard: the same model can be
  simple to solve when written with one norm and difficult with another.
  We will meet this situation with least-squares problems, where the
  2-norm makes the problem easy.

  The 2-norm is the one with the nicest mathematical properties, mainly
  because it comes from the inner product, as we will see in
  @sec:la-inner-product. For this reason it is the default in this book:
  when we write $norm(v)$ without a subscript, we always mean the Euclidean
  norm $norm(v)_2$.

  A simple fact is used very often. Every nonzero vector $v$ can be written
  as its length times a unit vector:
  $ v = norm(v) dot.op v / norm(v), $ <nonum-eq>
  where the division is allowed because $norm(v) != 0$ when $v != 0$. The
  vector $v \/ norm(v)$ has norm one by homogeneity, and points in the same
  direction as $v$. Replacing $v$ by $v \/ norm(v)$ is called _normalizing_
  $v$.

  #important-box[
    A norm is any function with the three properties of
    @def:vector-norm. Different norms measure size in different ways, and
    the choice of the norm is an important decision when we build a model.
  ]

  == The Inner Product <sec:la-inner-product>

  Norms measure single vectors. The inner product relates two vectors.

  #definition(title: "Inner product")[
    The _inner product_ (or _scalar product_) of two vectors
    $v, w in RR^n$ of the same length is the number
    $ v^T w = v_1 w_1 + v_2 w_2 + dots.c + v_n w_n
      = sum_(i=1)^n v_i w_i. $ <nonum-eq>
    It is also written $v dot.op w$.
  ] <def:inner-product>

  The notation $v^T w$ is consistent with our convention on vectors: $v^T$
  is a row vector of length $n$, $w$ is a column vector of length $n$, and
  the product of a row by a column is exactly the sum of the products of
  matching components. For example, with $v = [3, -1]^T$ and
  $w = [1, 2]^T$ we get $v^T w = 3 dot.op 1 + (-1) dot.op 2 = 1$.#extra

  The inner product of a vector with itself is the sum of the squares of
  its entries, so it gives back the Euclidean norm:
  $ norm(v)_2 = sqrt(v^T v). $ <eq:norm2-inner-product>
  The most important inequality about inner products bounds them with
  norms.

  #theorem(title: "Cauchy–Schwarz inequality", extra: true)[
    For all $v, w in RR^n$,
    $ abs(v^T w) <= norm(v)_2 norm(w)_2. $ <nonum-eq>
  ] <thm:cauchy-schwarz>

  #proof(extra: true)[
    The idea is to use the fact that a squared norm is never negative. If
    $w = 0$ both sides are zero, so assume $w != 0$. For every real number
    $t$,
    $ 0 <= norm(v - t w)_2^2 = (v - t w)^T (v - t w)
      = norm(v)_2^2 - 2 t thin v^T w + t^2 norm(w)_2^2, $ <nonum-eq>
    where we expanded the product using $w^T v = v^T w$. The right-hand side
    is a quadratic polynomial in $t$; we choose the $t$ that minimizes it,
    $t = v^T w \/ norm(w)_2^2$. Substituting this value gives
    $ 0 <= norm(v)_2^2 - (v^T w)^2 / norm(w)_2^2. $ <nonum-eq>
    Multiplying by $norm(w)_2^2 > 0$ and taking square roots gives
    $abs(v^T w) <= norm(v)_2 norm(w)_2$.
  ]

  With Cauchy--Schwarz we can complete the proof that the 2-norm is a norm.
  By @eq:norm2-inner-product,
  $ norm(v + w)_2^2 = norm(v)_2^2 + 2 v^T w + norm(w)_2^2
    <= norm(v)_2^2 + 2 norm(v)_2 norm(w)_2 + norm(w)_2^2
    = (norm(v)_2 + norm(w)_2)^2, $ <nonum-eq>
  and taking square roots gives the triangle inequality.#extra

  == Matrices and the Matrix–Vector Product <sec:la-matrix-vector>

  A matrix $A in RR^(m times n)$ is a table of real numbers with $m$ rows
  and $n$ columns. The entry in row $i$ and column $j$ is $a_(i j)$:
  $ A = mat(
      a_(1 1), a_(1 2), dots.c, a_(1 n);
      a_(2 1), a_(2 2), dots.c, a_(2 n);
      dots.v, dots.v, dots.down, dots.v;
      a_(m 1), a_(m 2), dots.c, a_(m n)
    ). $ <nonum-eq>
  It is very useful to picture a matrix as a rectangle of the right shape:
  _tall and thin_ when $m > n$, _short and wide_ when $m < n$, _square_
  when $m = n$. The picture gives a quick sense of the sizes involved.

  The first operation we need is the product of a matrix and a vector. The
  vector must have the right length: if $A$ has $n$ columns, we can only
  multiply it by a vector $b in RR^n$, and the result $c = A b$ is a vector
  with one entry per row of $A$, so $c in RR^m$.

  #definition(title: "Matrix–vector product")[
    Let $A in RR^(m times n)$ and $b in RR^n$. The product $c = A b$ is the
    vector of $RR^m$ with entries
    $ c_i = sum_(j=1)^n a_(i j) b_j, quad i = 1, dots, m. $ <eq:matvec-entries>
  ] <def:matvec>

  #important-box[
    Always check the dimensions. In $A b$ the length of $b$ must equal the
    number of columns of $A$, and the result has as many entries as $A$ has
    rows. If, in the middle of a derivation, a product has dimensions that
    do not match, there is a mistake earlier on: stop and find it.
  ]

  #example(title: "A matrix–vector product")[
    Let
    $ A = mat(2, 0, 1; 3, -1, 0) in RR^(2 times 3), quad
      b = vec(1, 2, 3) in RR^3. $ <nonum-eq>
    By @eq:matvec-entries,
    $ c_1 = 2 dot.op 1 + 0 dot.op 2 + 1 dot.op 3 = 5, quad
      c_2 = 3 dot.op 1 + (-1) dot.op 2 + 0 dot.op 3 = 1, $ <nonum-eq>
    so $c = A b = [5, 1]^T in RR^2$.
  ] <ex:matvec>

  Formula @eq:matvec-entries can be read in two other ways, and each of
  them is useful.

  _Row view._ Call $r_1^T, dots, r_m^T$ the rows of $A$, so that each
  $r_i in RR^n$. Then @eq:matvec-entries says that
  $ c_i = r_i^T b, quad i = 1, dots, m: $ <nonum-eq>
  the $i$-th entry of $A b$ is the inner product of the $i$-th row of $A$
  with $b$. This is the rule "row times column" used in the example above.

  _Column view._ Call $a_1, dots, a_n in RR^m$ the columns of $A$, so that
  $A = [a_1, a_2, dots, a_n]$. Then
  $ A b = b_1 a_1 + b_2 a_2 + dots.c + b_n a_n. $ <eq:matvec-columns>
  Here each $b_j$ is a number and each $a_j$ is a vector: the product $A b$
  is the linear combination of the columns of $A$ with coefficients given
  by the entries of $b$. To check this, look at the $i$-th entry of the
  right-hand side: it is $b_1 a_(i 1) + dots.c + b_n a_(i n)$, which is
  exactly @eq:matvec-entries. In @ex:matvec,
  $ A b = 1 vec(2, 3) + 2 vec(0, -1) + 3 vec(1, 0) = vec(5, 1). $ <nonum-eq>

  #important-box[
    The three views of $A b$ (entry by entry, rows times $b$, linear
    combination of the columns) compute the same vector. The column view
    @eq:matvec-columns is the one that gives the most insight, and we will
    use it often: $A b$ always lies in the span of the columns of $A$.
  ]

  == Matrices as Linear Transformations <sec:la-linear-maps>

  A matrix $A in RR^(m times n)$ defines a function that sends each vector
  $x in RR^n$ to the vector $A x in RR^m$. This function is _linear_:
  $ A (alpha x + beta y) = alpha A x + beta A y quad
    "for all" x, y in RR^n, thick alpha, beta in RR, $ <nonum-eq>
  as follows directly from @eq:matvec-entries. Linear functions are also
  called _linear transformations_ or _linear maps_. This geometric point of
  view helps to understand what a matrix "does".

  The column view @eq:matvec-columns gives a simple way to see it. Since
  $e_j$ has a $1$ in position $j$ and zeros elsewhere, $A e_j = a_j$: the
  $j$-th column of $A$ is the image of the $j$-th canonical basis vector.
  By linearity, once we know where $e_1, dots, e_n$ go, we know where every
  vector $x = x_1 e_1 + dots.c + x_n e_n$ goes: to
  $x_1 a_1 + dots.c + x_n a_n$. So to understand a $2 times 2$ matrix
  geometrically, it is enough to look at what it does to $e_1$ and $e_2$.

  #example(title: "Rotation")[
    Let $A = mat(0, 1; -1, 0)$. For $x = [x_1, x_2]^T$ we get
    $A x = [x_2, -x_1]^T$. In particular
    $ A e_1 = vec(0, -1), quad A e_2 = vec(1, 0) = e_1. $ <nonum-eq>
    The vector $e_1$, which points right, is sent to a vector pointing
    down; the vector $e_2$, which points up, is sent to a vector pointing
    right. Both are turned by 90 degrees clockwise, and so is every other
    vector: for instance $A [2, 2]^T = [2, -2]^T$. The matrix $A$ is the
    clockwise rotation by 90 degrees.
  ] <ex:rotation>

  #example(title: "Shear")[
    Let $A = mat(1, 1; 0, 1)$. Then $A e_1 = e_1$ and $A e_2 = [1, 1]^T$,
    and in general
    $ A vec(x_1, x_2) = vec(x_1 + x_2, x_2). $ <nonum-eq>
    The second component does not change, while the first one is increased
    by the second. Every point slides horizontally by an amount equal to
    its height: points on the horizontal axis stay where they are, and the
    unit square becomes a parallelogram leaning to the right. This kind of
    transformation is called a _shear_.
  ] <ex:shear>

  #example(title: "Scaling and reflection")[
    The matrix $mat(2, 0; 0, 2)$ sends every $x$ to $2 x$: it stretches the
    whole plane by a factor 2. The matrix $mat(0, 1; 1, 0)$ exchanges the
    two components, $[x_1, x_2]^T |-> [x_2, x_1]^T$, so it sends $e_1$ to
    $e_2$ and $e_2$ to $e_1$. This is the reflection across the line
    $x_2 = x_1$, the bisector of the first and third quadrants: points on
    that line do not move, and every other point goes to its mirror image.
  ] <ex:scaling-reflection>

  @fig:linear-maps shows the rotation, the shear and the reflection side
  by side.

  #figure(diagram(length: 1.1cm, {
    import cetz.draw: *
    let panel(dx, a1, a2, m, an1, an2) = group({
      translate((dx, 0))
      fig-axes((-1.3, -1.3), (1.8, 1.6), labels: (none, none))
      rect((0, 0), (1, 1), fill: fig-fill(fig-colors.primary),
        stroke: (paint: fig-colors.primary, dash: "dashed"))
      let a12 = (a1.at(0) + a2.at(0), a1.at(1) + a2.at(1))
      line((0, 0), a1, a12, a2, close: true,
        fill: fig-fill(fig-colors.secondary), stroke: none)
      fig-vector((0, 0), a1, label: $A e_1$, color: fig-colors.secondary,
        label-anchor: an1)
      fig-vector((0, 0), a2, label: $A e_2$, color: fig-colors.secondary,
        label-anchor: an2)
      content((0.5, -1.4), m, anchor: "north")
    })
    panel(0, (0, -1), (1, 0), $mat(0, 1; -1, 0)$, "west", "north-west")
    panel(3.6, (1, 0), (1, 1), $mat(1, 1; 0, 1)$, "north-west",
      "south-east")
    panel(7.2, (0, 1), (1, 0), $mat(0, 1; 1, 0)$, "south-east",
      "north-west")
  }), caption: [Where three $2 times 2$ matrices send the unit square
    (dashed) and the basis vectors: the rotation of
    @ex:rotation, the shear of @ex:shear and the reflection of
    @ex:scaling-reflection. Each image (shaded) is the parallelogram spanned
    by the columns $A e_1$ and $A e_2$.]) <fig:linear-maps>

  #important-box[
    The $j$-th column of a matrix is the image of $e_j$. To understand what
    a matrix does to space, look at where it sends the canonical basis
    vectors.
  ]

  == Matrix Products, Transpose, Inverse and Rank <sec:la-matrix-product>

  If a matrix $B$ sends $x$ to $B x$ and a matrix $A$ then sends $B x$ to
  $A (B x)$, the result of the two steps is again a linear map of $x$. The
  matrix of this combined map is the product $A B$. This is the reason why
  the matrix product is defined in the way it is.

  #definition(title: "Matrix–matrix product")[
    Let $A in RR^(m times n)$ and $B in RR^(n times p)$. The product
    $C = A B$ is the matrix of $RR^(m times p)$ with entries
    $ c_(i j) = sum_(k=1)^n a_(i k) b_(k j), quad
      i = 1, dots, m, quad j = 1, dots, p. $ <nonum-eq>
  ] <def:matrix-product>

  So $c_(i j)$ is the inner product of the $i$-th row of $A$ with the
  $j$-th column of $B$. The product exists only when the number of columns
  of $A$ equals the number of rows of $B$; neither matrix needs to be
  square. Comparing with @eq:matvec-entries, the $j$-th column of $A B$ is
  $A b_j$, where $b_j$ is the $j$-th column of $B$. From this it follows
  that $(A B) x = A (B x)$ for every $x in RR^p$, as we wanted.

  There is a fourth way to read the product, which we will use often. If
  $x in RR^m$ and $y in RR^p$, the _outer product_ $x y^T$ is the
  $m times p$ matrix with entries $x_i y_j$. Each of its columns is a
  multiple of $x$. Now call $a_1, dots, a_n$ the columns of $A$ and
  $r_1^T, dots, r_n^T$ the rows of $B$. Then
  $ A B = a_1 r_1^T + a_2 r_2^T + dots.c + a_n r_n^T
    = sum_(k=1)^n a_k r_k^T, $ <eq:matprod-outer>
  because the $(i, j)$ entry of the right-hand side is
  $sum_k a_(i k) b_(k j)$, the same as in @def:matrix-product. In words, a
  product of matrices is a sum of outer products: column $k$ of $A$ times
  row $k$ of $B$.#extra

  #example(title: "The order of the factors matters", extra: true)[
    Let $P = mat(1, 2; 0, 1)$ and $Q = mat(1, 0; 3, 1)$. Then
    $ P Q = mat(7, 2; 3, 1), quad Q P = mat(1, 2; 3, 7). $ <nonum-eq>
    For instance, the $(1, 1)$ entry of $P Q$ is
    $1 dot.op 1 + 2 dot.op 3 = 7$. The two products are different: in
    general $A B != B A$, even when both products exist.
  ] <ex:matprod-noncommutative>

  The _transpose_ of $A in RR^(m times n)$ is the matrix
  $A^T in RR^(n times m)$ with entries $(A^T)_(i j) = a_(j i)$: rows become
  columns. A square matrix $A in RR^(n times n)$ is _invertible_ if there
  is a matrix $A^(-1) in RR^(n times n)$, its _inverse_, such that
  $A A^(-1) = A^(-1) A = I$. Transposition and inversion behave in the same
  way with respect to products.

  #proposition(title: "Transpose and inverse of a product")[
    For $A in RR^(m times n)$ and $B in RR^(n times p)$,
    $ (A B)^T = B^T A^T. $ <nonum-eq>
    If $A, B in RR^(n times n)$ are both invertible, then $A B$ is
    invertible and
    $ (A B)^(-1) = B^(-1) A^(-1). $ <nonum-eq>
  ] <prop:transpose-inverse-product>

  #proof[
    For the transpose we compare entries. The $(i, j)$ entry of $(A B)^T$
    is the $(j, i)$ entry of $A B$, that is
    $sum_k a_(j k) b_(k i) = sum_k (B^T)_(i k) (A^T)_(k j)$, which is the
    $(i, j)$ entry of $B^T A^T$.#extra

    For the inverse it is enough to check that $B^(-1) A^(-1)$ satisfies
    the definition of the inverse of $A B$. Using the fact that the
    product is associative (we may move the parentheses),
    $ (B^(-1) A^(-1)) (A B) = B^(-1) (A^(-1) A) B = B^(-1) I B
      = B^(-1) B = I, $ <nonum-eq>
    and in the same way $(A B) (B^(-1) A^(-1)) = A (B B^(-1)) A^(-1)
    = A A^(-1) = I$.
  ]

  #important-box[
    When we transpose or invert a product, the order of the factors is
    reversed: $(A B)^T = B^T A^T$ and $(A B)^(-1) = B^(-1) A^(-1)$. This is
    different from numbers, where the order does not matter, and it is a
    frequent source of mistakes.
  ]

  A vector $x in RR^n$ is an $n times 1$ matrix, so the rule also holds
  for matrix--vector products: $(A x)^T = x^T A^T$. We will use this
  identity constantly.

  Finally, we need a number that tells how many "independent directions" a
  matrix produces.

  #definition(title: "Rank")[
    The _rank_ of $A in RR^(m times n)$, written $rank(A)$, is the
    dimension of the span of its columns.
  ] <def:rank>

  Since the span of the columns is a subspace of $RR^m$ spanned by $n$
  vectors, $rank(A) <= min(m, n)$. The identity matrix $I_n$ has rank $n$,
  because its columns are the canonical basis. A nonzero outer product
  $x y^T$ has rank one, because all its columns are multiples of $x$. The
  most useful fact about the rank is that a product cannot have more
  independent directions than its factors.

  #proposition(title: "Rank of a product")[
    For $A in RR^(m times n)$ and $B in RR^(n times p)$,
    $rank(A B) <= rank(A)$.
  ] <prop:rank-product>

  #proof(extra: true)[
    The $j$-th column of $A B$ is $A b_j$, which by @eq:matvec-columns is a
    linear combination of the columns of $A$. So the span of the columns of
    $A B$ is contained in the span of the columns of $A$, and its dimension
    cannot be larger.
  ]

  == Counting Operations: Computational Complexity <sec:la-complexity>

  An algorithm is useful only if it gives its answer in a reasonable time.
  To compare algorithms independently of a particular computer, we count
  the arithmetic operations they perform. An _elementary operation_, or
  _flop_ (floating-point operation), is one addition, subtraction,
  multiplication or division of two numbers (not of vectors).

  #proposition(title: "Cost of the inner product")[
    Computing the inner product $v^T w$ of two vectors of $RR^n$ costs
    $2 n - 1$ flops.
  ] <prop:cost-inner-product>

  #proof[
    We compute the $n$ products $v_i w_i$ ($n$ multiplications) and then add
    the $n$ results, which takes $n - 1$ additions. In total
    $n + (n - 1) = 2 n - 1$ flops.
  ]

  The exact count matters less than the way it grows with $n$. If we double
  the length of the vectors, the work roughly doubles: the cost grows
  _linearly_ in $n$. Big-O notation expresses exactly this.

  #definition(title: "Big-O notation")[
    Let $f$ and $g$ be positive functions of $n$. We write
    $f(n) = O(g(n))$ if there are constants $C > 0$ and $n_0$ such that
    $f(n) <= C g(n)$ for all $n >= n_0$.
  ] <def:big-o>

  In words, $f$ grows at most as fast as $g$, up to a constant factor. For
  the inner product, $2 n - 1 <= 2 n$ for all $n$, so its cost is $O(n)$.
  Big-O hides the constant, which is why, when the constant matters, we
  will give the leading term of the count with its constant, e.g. $2 n$
  flops rather than just $O(n)$.

  The same count for the matrix--vector product follows from the row view:
  $A b$ consists of $m$ inner products of length $n$.

  #proposition(title: "Cost of the matrix–vector product", extra: true)[
    For $A in RR^(m times n)$ and $b in RR^n$, computing $A b$ costs
    $m (2 n - 1)$ flops. For a square matrix ($m = n$) this is
    $2 n^2 - n = O(n^2)$ flops.
  ] <prop:cost-matvec>

  A cost count lets us predict running times. Assume, as a simplification,
  that the running time is proportional to the number of flops. This is
  only approximately true on a real computer, where moving data in memory
  also takes time, but it is a good first model.

  #example(title: "Predicting running times")[
    Suppose that the inner product of two vectors of length $10^7$ takes 3
    seconds. Since the cost is linear in $n$, vectors three times longer
    ($n = 3 dot.op 10^7$) need about three times as many flops, so we expect
    about $3 dot.op 3 = 9$ seconds. Now suppose that a product $A b$ with
    $A in RR^(1000 times 1000)$ takes 3 seconds. The cost is about $2 n^2$,
    so doubling $n$ to $2000$ multiplies it by $2^2 = 4$, and we expect
    about 12 seconds.
  ] <ex:running-times>

  The matrix--matrix product of @def:matrix-product computes one inner
  product of length $n$ for each of the $m p$ entries of the result.

  #proposition(title: "Cost of the matrix–matrix product")[
    For $A in RR^(m times n)$ and $B in RR^(n times p)$, computing $A B$
    with @def:matrix-product costs $m p (2 n - 1)$ flops. For square
    matrices ($m = n = p$) this is $2 n^3 - n^2 = O(n^3)$ flops.
  ] <prop:cost-matmat>

  So doubling the size of two square matrices multiplies the time of their
  product by about $2^3 = 8$.

  #remark(title: "Faster matrix multiplication")[
    The exponent $3$ is not the last word. Any algorithm must at least
    read the $2 n^2$ entries of $A$ and $B$, so at least $n^2$
    operations are needed. In 1969 Strassen found a recursive method
    that multiplies two $n times n$ matrices with $O(n^(log_2 7))$
    flops, about $O(n^(2.81))$, and later methods have lowered the
    exponent further. These algorithms have large constants hidden in
    the $O$ and are rarely used in practice, so in this book the cost
    of a matrix--matrix product is always $2 n^3$.
  ]

  #important-box[
    What matters most in a cost is how it grows with the size of the
    problem: an $O(n)$ method on twice the data takes about twice as long,
    an $O(n^2)$ method about four times as long. Always ask how the cost of
    an algorithm scales.
  ]
]
