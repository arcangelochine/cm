#import "../lib.typ": *

#let chapter-abstract = [
  The QR factorization writes any matrix as the product of an orthogonal
  matrix $Q$ and an upper triangular matrix $R$. It is one of the main
  tools of numerical linear algebra: it is used to solve least squares
  problems, to compute eigenvalues, and to build orthonormal bases. This
  chapter states the factorization for matrices of every shape and
  introduces its thin version for tall matrices. It then studies
  Householder reflectors, simple orthogonal matrices defined by a single
  vector, which reflect space across a hyperplane and can be applied to
  a vector in linear time. A reflector can send any vector to any other
  vector of the same norm, and in particular to a multiple of $e_1$; we
  see how to choose its sign to avoid cancellation in floating point.
  Using reflectors column by column gives the Householder QR algorithm,
  which proves that the factorization exists. We analyze its cost, work
  out a full example and discuss when the factorization is unique.
]

#chapter(
  title: "The QR Factorization",
  abstract: chapter-abstract,
  toc: true,
)[
  == The QR Factorization <sec:qr-definition>

  The SVD (@def:svd) writes a matrix as a product of orthogonal and
  diagonal factors. It reveals a lot about the matrix, but it is
  expensive to compute. In this chapter we meet a second factorization,
  which is cheaper and still contains an orthogonal factor. The second
  factor is no longer diagonal, but it is _triangular_, which is almost
  as good: triangular systems of equations are easy to solve, one
  unknown at a time. We first fix what "triangular" means for a
  rectangular matrix.

  #definition(title: "Upper triangular matrix")[
    A matrix $R in RR^(m times n)$, square or rectangular, is _upper
    triangular_ if all its entries below the main diagonal are zero,
    that is, $r_(i j) = 0$ whenever $i > j$. The _main diagonal_ consists
    of the entries $r_(1 1), r_(2 2), dots, r_(p p)$ with
    $p = min(m, n)$.
  ] <def:upper-triangular>

  The definition puts no condition on the entries on and above the
  diagonal: they may be zero or not. For example,
  $ mat(1, 2, 0; 0, 0, 3), quad mat(1, 2; 0, 3; 0, 0) $ <nonum-eq>
  are both upper triangular. In the first, which is wide, the main
  diagonal is $(1, 0)$ and there are no entries below the diagonal in
  the last column. In the second, which is tall, everything below the
  top $2 times 2$ block is zero.

  #theorem(title: "QR factorization")[
    Let $A in RR^(m times n)$ be any matrix. Then there exist an
    orthogonal matrix $Q in RR^(m times m)$ and an upper triangular
    matrix $R in RR^(m times n)$ such that
    $ A = Q R. $ <nonum-eq>
  ] <thm:qr-existence>

  We do not prove the theorem here. Its proof is constructive: in
  @sec:qr-algorithm we give an algorithm that computes $Q$ and $R$ for
  any $A$, and the algorithm itself is the proof. Note that, unlike the
  eigendecomposition, the QR factorization needs no assumption on $A$:
  it exists for every matrix, like the SVD.

  The factor $Q$ is always square, of size $m times m$, and $R$ always
  has the same shape as $A$. There are three cases. If $A$ is square,
  then $Q$ and $R$ are square and $R$ is an ordinary upper triangular
  matrix. If $A$ is wide ($m < n$), then $Q$ is a small square matrix
  and $R$ is a wide matrix that is upper triangular in the sense of
  @def:upper-triangular. If $A$ is tall ($m > n$), then $Q$ is a large
  square matrix and $R$ is tall: an $n times n$ upper triangular block
  on top of $m - n$ rows of zeros. @fig:qr-shapes shows the three
  cases.

  #figure(diagram(length: 0.4cm, {
    import cetz.draw: *
    let blk(x, y, w, h, c, lab) = {
      rect((x, y), (x + w, y - h), fill: c)
      content((x + w / 2, y - h), lab, anchor: "north")
    }
    // R: w x h cells, zeros below the diagonal shaded.
    let tri(x, y, w, h) = {
      let p = calc.min(w, h)
      line((x, y), (x + p, y - p), (x + p, y - h), (x, y - h),
        close: true, fill: fig-fill(fig-colors.muted), stroke: none)
      line((x, y), (x + p, y - p), stroke: fig-colors.muted + 0.5pt)
      blk(x, y, w, h, none, $R$)
    }
    // A row A = Q R for an m x n matrix, starting at x = 0.
    let row(m, n) = {
      blk(0, 0, n, m, none, $A$)
      content((n + 0.7, -m / 2), $=$)
      blk(n + 1.4, 0, m, m, fig-fill(fig-colors.primary), $Q$)
      tri(n + m + 1.8, 0, n, m)
    }
    row(3, 3)
    group({ translate((12.8, 0)); row(2, 4) })
    group({ translate((7.4, -5)); row(4, 2) })
  }), caption: [The shapes of $A = Q R$ for a square ($3 times 3$, top
    left), a wide ($2 times 4$, top right) and a tall ($4 times 2$,
    bottom) matrix. $Q$ is always square and $R$ has the shape of $A$;
    the shaded part of $R$, below its diagonal, is zero.])
    <fig:qr-shapes>

  #important-box[
    Every matrix has a QR factorization $A = Q R$, with $Q$ square
    orthogonal and $R$ upper triangular of the same shape as $A$. Keep
    the shapes in mind: $Q in RR^(m times m)$, $R in RR^(m times n)$.
  ]

  == The Thin QR Factorization <sec:qr-thin>

  For a tall matrix, the full QR factorization wastes space, exactly as
  the full SVD does (@sec:svd-thin). Let $A in RR^(m times n)$ with
  $m >= n$, and split $Q$ and $R$ into blocks:
  $ Q = mat(Q_0, Q_c), quad R = mat(R_0; 0), quad
    Q_0 in RR^(m times n), quad Q_c in RR^(m times (m - n)), quad
    R_0 in RR^(n times n). $ <nonum-eq>
  Here $Q_0$ holds the first $n$ columns of $Q$, $Q_c$ the remaining
  ones, and $R_0$ is the square upper triangular block on top of $R$.
  Multiplying by blocks,
  $ A = Q R = Q_0 R_0 + Q_c dot.op 0 = Q_0 R_0. $ <nonum-eq>
  The columns of $Q_c$ are multiplied only by zeros, so they play no
  role in representing $A$.

  #definition(title: "Thin QR factorization")[
    Let $A in RR^(m times n)$ with $m >= n$. A factorization
    $ A = Q_0 R_0, $ <nonum-eq>
    where $Q_0 in RR^(m times n)$ has orthonormal columns and
    $R_0 in RR^(n times n)$ is upper triangular, is called a _thin_ (or
    _economy_) QR factorization of $A$. The factorization $A = Q R$ of
    @thm:qr-existence is then called the _full_ QR factorization.
  ] <def:thin-qr>

  When $m$ is much larger than $n$, the thin factorization is far more
  compact: $Q_0$ has $m n$ entries instead of the $m^2$ of $Q$. As for
  the SVD, the full version is convenient in proofs, and the thin
  version is the one to use in computations. For a wide matrix there is
  nothing to save, since $Q$ is already the small $m times m$ factor.

  The QR factorization is useful for several reasons, which we will meet
  in later chapters. It is the standard tool for solving _least squares
  problems_, $min_x norm(A x - b)_2^2$, which is probably its most
  important application. It is the building block of the _QR
  algorithm_, the standard method to compute the eigenvalues of a
  matrix. It can also be used to solve square linear systems, although
  other methods are usually cheaper for that task. Finally, it gives an
  orthonormal basis of the image of a matrix, as the next result shows.

  #proposition(title: "Orthonormal basis of the image")[
    Let $A in RR^(m times n)$ with $m >= n$ and $rank(A) = n$, and let
    $A = Q_0 R_0$ be a thin QR factorization. Then $R_0$ is invertible
    and $Im(A) = Im(Q_0)$, so the columns of $Q_0$ are an orthonormal
    basis of the image of $A$.
  ] <prop:qr-image>

  #proof(extra: true)[
    The idea is to show that each of $A$ and $Q_0$ is the other one
    multiplied by an invertible matrix. By @prop:rank-product,
    $n = rank(A) = rank(Q_0 R_0) <= rank(R_0)$, so the $n times n$ matrix
    $R_0$ has rank $n$ and is invertible. Every vector of $Im(A)$ has the
    form $A x = Q_0 (R_0 x)$, so it lies in $Im(Q_0)$. Conversely, every
    vector of $Im(Q_0)$ has the form $Q_0 y = Q_0 R_0 (R_0^(-1) y) =
    A (R_0^(-1) y)$, so it lies in $Im(A)$. Hence the two images are
    equal. The columns of $Q_0$ are orthonormal, hence linearly
    independent, and they span $Im(Q_0)$: they are an orthonormal basis.
  ]

  In other words, if the columns $a_1, dots, a_n$ of $A$ are linearly
  independent, the columns $q_1, dots, q_n$ of $Q_0$ are an orthonormal
  basis of the same subspace. More is true: since $R_0$ is upper
  triangular, column $j$ of $A = Q_0 R_0$ is
  $a_j = r_(1 j) q_1 + dots.c + r_(j j) q_j$, a combination of the first
  $j$ columns of $Q_0$ only. So, for every $k$, the first $k$ columns of
  $A$ and of $Q_0$ span the same subspace. The QR factorization thus
  turns a basis into an orthonormal basis, step by step.#extra

  Finally, the algorithm we develop in this chapter is _backward
  stable_. We will define this property precisely when we study the
  accuracy of algorithms in floating-point arithmetic; for now, it
  means that the computed factors are as accurate as one can hope for,
  given the rounding errors of the computer.

  == Householder Reflectors <sec:qr-householder>

  To compute a QR factorization we must transform $A$ into an upper
  triangular matrix using orthogonal matrices only. We therefore need
  orthogonal matrices that are simple to describe, cheap to apply, and
  flexible enough to create zeros where we want them. The matrices of
  this section have all three properties.

  Start from a unit vector $v in RR^n$ and a real number $alpha$, and
  consider the matrix $I - alpha v v^T$. It differs from the identity
  by a multiple of the outer product $v v^T$, a matrix of rank one. For
  which values of $alpha$ is it orthogonal?

  #proposition[
    Let $v in RR^n$ with $norm(v)_2 = 1$ and $alpha in RR$, and let
    $Q = I - alpha v v^T$. Then $Q$ is symmetric, and $Q$ is orthogonal
    if and only if $alpha = 0$ or $alpha = 2$.
  ] <prop:householder-alpha>

  #proof[
    The idea is to expand $Q Q^T$ and compare it with $I$. First we
    compute $Q^T$. The transpose of a sum is the sum of the transposes,
    and the transpose of a product is the product of the transposes in
    the reverse order (@prop:transpose-inverse-product). Since $alpha$ is
    a scalar,
    $ Q^T = I^T - alpha (v v^T)^T = I - alpha (v^T)^T v^T
      = I - alpha v v^T = Q. $ <nonum-eq>
    So $Q$ is symmetric, and $Q$ is orthogonal if and only if
    $Q Q^T = Q^2 = I$. We expand the product with the distributive law;
    the only rule to respect is that matrix products cannot be swapped:
    $ Q^2 = (I - alpha v v^T)(I - alpha v v^T)
      = I - 2 alpha v v^T + alpha^2 v (v^T v) v^T. $ <nonum-eq>
    In the last term we grouped $v^T v$ by associativity. It is the
    scalar $norm(v)_2^2 = 1$, so
    $ Q^2 = I + (alpha^2 - 2 alpha) v v^T. $ <nonum-eq>
    Therefore $Q^2 = I$ if and only if $(alpha^2 - 2 alpha) v v^T = 0$.
    Since $v != 0$, the matrix $v v^T$ is not the zero matrix (its
    diagonal entries are $v_i^2$, and they are not all zero). So we need
    $alpha^2 - 2 alpha = alpha (alpha - 2) = 0$, that is, $alpha = 0$ or
    $alpha = 2$.
  ]

  For $alpha = 0$ we get $Q = I$: orthogonal, but useless. The case
  $alpha = 2$ is the interesting one. To allow any nonzero vector $v$,
  not only unit vectors, we divide by $norm(v)_2^2$, which amounts to
  normalizing $v$ first.

  #definition(title: "Householder reflector")[
    Let $v in RR^n$, $v != 0$. The _Householder reflector_ associated
    with $v$ is the matrix
    $ H_v = I - 2 / (v^T v) v v^T = I - 2 (v v^T) / norm(v)_2^2
      in RR^(n times n). $ <eq:householder>
  ] <def:householder>

  Applying @prop:householder-alpha to the unit vector $v \/ norm(v)_2$
  shows that $H_v$ is symmetric and orthogonal. The name comes from Alston
  Householder, who introduced these matrices for the QR factorization,
  and from their geometric meaning, which we now explain.

  Multiply $H_v$ by a vector $x$:
  $ H_v x = x - 2 (v^T x) / (v^T v) v. $ <eq:householder-apply>
  The vector $p = ((v^T x) \/ (v^T v)) v$ is the orthogonal projection of
  $x$ onto the line spanned by $v$: it is the component of $x$ along
  $v$, and $x - p$ is orthogonal to $v$. So $x = (x - p) + p$, and
  $H_v x = (x - p) - p$. The component orthogonal to $v$ is kept, the
  component along $v$ is flipped. This is exactly the mirror image of
  $x$ across the hyperplane orthogonal to $v$, that is, the subspace
  $\{ z in RR^n : v^T z = 0 \}$, which has dimension $n - 1$. In
  @sec:la-linear-maps we saw that orthogonal matrices act as rotations,
  reflections, or combinations of them; Householder reflectors are the
  reflections. @fig:householder shows an example in $RR^2$.

  #figure(diagram(length: 0.8cm, {
    import cetz.draw: *
    fig-axes((-2.4, -2.4), (2.6, 2.4))
    line((-2.2, 2.2), (2.2, -2.2),
      stroke: (paint: fig-colors.muted, dash: "dashed"))
    content((-2.2, 2.2), text(fill: fig-colors.muted, $v^T z = 0$),
      anchor: "south-east")
    line((2, 0.5), (-0.5, -2),
      stroke: (paint: fig-colors.muted, dash: "dotted"))
    fig-vector((0, 0), (1, 1), label: $v$, color: fig-colors.tertiary,
      label-anchor: "south-east")
    fig-vector((0, 0), (2, 0.5), label: $x$, label-anchor: "west")
    fig-vector((0, 0), (-0.5, -2), label: $H_v x$,
      color: fig-colors.secondary, label-anchor: "east")
  }), caption: [The Householder reflector $H_v$ for $v = [1, 1]^T$ maps
    $x = [2, 0.5]^T$ to its mirror image $H_v x = [-0.5, -2]^T$ across
    the line $v^T z = 0$ (dashed). The segment from $x$ to $H_v x$
    (dotted) is parallel to $v$ and is cut in half by the mirror.])
    <fig:householder>

  #proposition(title: "Properties of Householder reflectors")[
    Let $v in RR^n$, $v != 0$. Then:
    (i) $H_v$ is symmetric and orthogonal;
    (ii) $H_v^(-1) = H_v$, that is, $H_v^2 = I$;
    (iii) $H_(c v) = H_v$ for every scalar $c != 0$;
    (iv) $H_v v = -v$, and $H_v z = z$ for every $z$ with $v^T z = 0$.
  ] <prop:householder-properties>

  #proof[
    (i) was shown above. (ii) Since $H_v$ is orthogonal,
    $H_v^(-1) = H_v^T$, and since it is symmetric, $H_v^T = H_v$.
    (iii) In @eq:householder, replacing $v$ by $c v$ multiplies both
    $v v^T$ and $v^T v$ by $c^2$, which cancels. (iv) From
    @eq:householder-apply, $H_v v = v - 2 v = -v$, and if $v^T z = 0$ the
    correction term vanishes, so $H_v z = z$.
  ]

  Property (ii) is natural: reflecting twice across the same mirror
  brings every vector back to where it started. Property (iii) says that
  only the direction of $v$ matters, not its length or its sign.

  The last question is how much it costs to multiply $H_v$ by a vector.
  $H_v$ is an $n times n$ matrix, and a general matrix–vector product
  costs about $2 n^2$ flops (@prop:cost-matvec). But $H_v$ is special:
  it is completely described by the $n$ entries of $v$.

  #proposition(title: "Cost of applying a reflector")[
    Let $v, x in RR^n$ with $v != 0$, and suppose that the scalar
    $v^T v$ is known. Then $H_v x$ can be computed with about $4 n$
    flops, without forming the matrix $H_v$.#extra
  ] <prop:householder-cost>

  #proof[
    We use @eq:householder-apply and choose the order of the operations
    carefully. First compute the scalar $v^T x$ ($2 n - 1$ flops), then
    the scalar $beta = 2 (v^T x) \/ (v^T v)$ (two flops), then the
    vector $x - beta v$ ($n$ multiplications and $n$ subtractions). The
    total is about $4 n$ flops. If $v^T v$ is not known, computing it
    once costs another $2 n - 1$ flops, so the cost stays $O(n)$.
  ]

  The order of the operations is essential. If we first formed the
  matrix $v v^T$ and then multiplied it by $x$, we would spend $O(n^2)$
  flops, as for any dense matrix. Writing $(v v^T) x = v (v^T x)$ by
  associativity replaces a matrix by a scalar.

  #important-box[
    Never form a Householder reflector explicitly. Store the vector $v$
    and apply $H_v x = x - 2 (v^T x) \/ (v^T v) v$, computing the inner
    product $v^T x$ first. This costs $O(n)$ flops instead of the
    $O(n^2)$ of a general matrix–vector product.
  ]

  == Reflecting One Vector onto Another <sec:qr-reflect-vector>

  Householder reflectors are flexible: with a suitable mirror, we can
  send any vector to any other vector of the same length. Geometrically,
  if $x$ and $y$ have the same norm, the mirror that exchanges them must
  be the hyperplane that bisects the angle between them, and this is
  the hyperplane orthogonal to $x - y$ (@fig:householder-map).

  #figure(diagram(length: 0.55cm, {
    import cetz.draw: *
    fig-axes((-1, -1.5), (6.2, 5))
    line((-1.6, -0.8), (6, 3),
      stroke: (paint: fig-colors.muted, dash: "dashed"))
    fig-vector((0, 0), (3, 4), label: $x$, label-anchor: "south-east")
    fig-vector((0, 0), (5, 0), label: $y$, color: fig-colors.secondary,
      label-anchor: "north")
    fig-vector((5, 0), (3, 4), color: fig-colors.tertiary)
    content((4.5, 1.1), text(fill: fig-colors.tertiary, $x - y$),
      anchor: "west")
  }), caption: [Two vectors of the same length, $x = [3, 4]^T$ and
    $y = [5, 0]^T$. The mirror (dashed) is the line orthogonal to
    $x - y = [-2, 4]^T$; it bisects the angle between $x$ and $y$, so
    the reflection across it exchanges $x$ and $y$.])
    <fig:householder-map>

  #lemma[
    Let $x, y in RR^n$ with $norm(x)_2 = norm(y)_2$ and $x != y$, and let
    $v = x - y$. Then $H_v x = y$.
  ] <lem:householder-map>

  #proof[
    The idea is to show that the coefficient $2 (v^T x) \/ (v^T v)$ in
    @eq:householder-apply equals $1$. We use two facts. First,
    $x^T y = y^T x$, because both are the same scalar, the inner product
    of $x$ and $y$. Second, $x^T x = y^T y$, because $x$ and $y$ have the
    same norm. Now
    $ v^T x = (x - y)^T x = x^T x - y^T x, $ <nonum-eq>
    and
    $ v^T v = (x - y)^T (x - y) = x^T x - 2 y^T x + y^T y
      = 2 (x^T x - y^T x) = 2 v^T x. $ <nonum-eq>
    Since $x != y$, $v^T v > 0$, so $2 (v^T x) \/ (v^T v) = 1$. Then
    @eq:householder-apply gives $H_v x = x - v = x - (x - y) = y$.
  ]

  #warning-box[
    The proof used $x^T y = y^T x$. This is true because both sides are
    scalars. The analogous statement for outer products is false: in
    general $x y^T != y x^T$, since these are $n times n$ matrices, each
    the transpose of the other. For example, with $x = (2, 0)^T$ and
    $y = (0, 2)^T$,
    $ x y^T = mat(0, 4; 0, 0), quad y x^T = mat(0, 0; 4, 0). $ <nonum-eq>
    Any two vectors that are not multiples of each other give a
    counterexample. When you manipulate expressions with vectors and
    matrices, always keep track of which quantities are scalars (they
    commute with everything) and which are matrices (they do not).
  ]

  The most important special case sends a vector to a multiple of the
  first canonical basis vector $e_1$, that is, it sets all entries of
  the vector except the first one to zero. The target $y$ must have the
  same norm as $x$, so $y = norm(x)_2 e_1$ or $y = -norm(x)_2 e_1$.

  #corollary[
    Let $x in RR^n$ with $x != 0$. If $x$ is not already a positive
    multiple of $e_1$, then $v = x - norm(x)_2 e_1$ gives
    $H_v x = norm(x)_2 e_1$. If $x$ is not already a negative multiple
    of $e_1$, then $v = x + norm(x)_2 e_1$ gives
    $H_v x = -norm(x)_2 e_1$.
  ] <cor:householder-e1>

  #proof[
    Apply @lem:householder-map with $y = norm(x)_2 e_1$ and with
    $y = -norm(x)_2 e_1$, which both have the norm of $x$; the
    assumptions guarantee $x != y$.
  ]

  Both choices are correct in exact arithmetic. (By property (iii) of
  @prop:householder-properties, using $y - x$ instead of $x - y$ gives
  the same reflector, so these are really the only two choices.) On a
  computer, however, one of them can be disastrous. Computers store
  real numbers in floating point, with about 16 significant decimal
  digits in double precision, and every operation is rounded. When we
  subtract two nearly equal numbers, the leading digits cancel, and the
  few digits that survive are dominated by the earlier rounding errors.
  The result can have a large _relative_ error. This phenomenon is
  called _cancellation_. Adding two numbers of the same sign never
  causes it.

  The vector $v = x minus.plus norm(x)_2 e_1$ differs from $x$ only in its
  first entry, $x_1 minus.plus norm(x)_2$. If $x_1 > 0$ and $x$ is close to
  a multiple of $e_1$, then $x_1 approx norm(x)_2$, and the choice with
  the minus sign subtracts two nearly equal numbers. The remedy is to
  choose the sign so that the first entry is always a sum of two
  numbers with the same sign:
  $ v = x + sign(x_1) norm(x)_2 e_1, quad
    H_v x = -sign(x_1) norm(x)_2 e_1, $ <eq:householder-sign>
  where $sign(x_1) = 1$ if $x_1 >= 0$ and $-1$ if $x_1 < 0$. In words:
  add $norm(x)_2$ to $x_1$ when $x_1$ is positive, subtract it when
  $x_1$ is negative. Then $abs(v_1) = abs(x_1) + norm(x)_2 >= norm(x)_2$,
  so $v$ is never zero and its first entry is computed without
  cancellation.

  #example(title: "Cancellation in a Householder vector")[
    Take $x = (10^4, 10^(-4), 10^(-4), 10^(-4))^T$, which is already
    close to a multiple of $e_1$. The following Octave script (it also
    runs in MATLAB) builds the Householder vector with both signs,
    normalizes it to a unit vector $u$, and applies the reflector as in
    @prop:householder-cost. The command `format long` prints numbers
    with all their digits.

    ```octave
    format long
    x = [1e4; 1e-4; 1e-4; 1e-4];
    % naive choice: v = x - norm(x) e_1 (cancellation)
    u = x;  u(1) = u(1) - norm(x);  u = u / norm(u);
    Hx_naive = x - 2 * u * (u' * x)
    % stable choice: v = x + sign(x_1) norm(x) e_1
    u = x;  u(1) = u(1) + sign(x(1)) * norm(x);  u = u / norm(u);
    Hx_stable = x - 2 * u * (u' * x)
    ```

    In exact arithmetic, the first result is $(10^4, 0, 0, 0)^T$ and the
    second is $(-10^4, 0, 0, 0)^T$. The stable choice gives the last
    three entries equal to $0$, or of the order of $10^(-20)$ with some
    libraries: zero to working accuracy. The naive choice gives about
    $-10^(-4)$ in each of them (with some libraries a value of the same
    order, such as $2.1 dot.op 10^(-5)$): the reflector has not removed
    them at all. The reason is the first entry of $v$. Its
    exact value is $x_1 - norm(x)_2 = -(x_2^2 + x_3^2 + x_4^2) \/
    (x_1 + norm(x)_2) = -1.5 dot.op 10^(-12)$, but $x_1$ and
    $norm(x)_2$ agree in all the digits the computer stores, so the
    computed difference is pure rounding error.#extra A wrong $v$ gives a
    wrong mirror.
  ] <ex:householder-cancellation>

  #important-box[
    Mathematically both signs in @cor:householder-e1 work; numerically,
    only $v = x + sign(x_1) norm(x)_2 e_1$ is safe. Whenever you
    implement Householder reflectors, use this sign choice, and apply
    them with an inner product first, never by forming the matrix.
  ]

  == The Householder QR Algorithm <sec:qr-algorithm>

  We can now compute a QR factorization. The idea is to multiply $A$ on
  the left by a sequence of Householder reflectors, each of which
  creates the zeros below the diagonal in one column, without destroying
  the zeros created before. We first describe the steps for a square
  matrix $A in RR^(n times n)$; the rectangular case is the same with
  different numbers of steps.

  _Step 1._ Let $a_1$ be the first column of $A$. By
  @cor:householder-e1 and @eq:householder-sign, the vector
  $v_1 = a_1 + sign(a_(1 1)) norm(a_1)_2 e_1$ defines a reflector
  $H_1 = H_(v_1)$ with $H_1 a_1 = -sign(a_(1 1)) norm(a_1)_2 e_1$. The
  matrix $H_1 A$ therefore has the first column
  $(minus.plus norm(a_1)_2, 0, dots, 0)^T$; its other columns are changed
  too, in a way that we must compute, but we do not care about their
  structure. With $times$ denoting an entry that is not necessarily
  zero, for $n = 4$:
  $ H_1 A = mat(times, times, times, times; 0, times, times, times;
    0, times, times, times; 0, times, times, times). $ <nonum-eq>

  _Step 2._ Consider the $(n - 1) times (n - 1)$ submatrix of $H_1 A$
  obtained by removing the first row and the first column. Apply to it
  the same idea: let $v_2 in RR^(n - 1)$ be the Householder vector of its
  first column, and $hat(H)_2 = H_(v_2) in RR^((n-1) times (n-1))$. Then
  define the $n times n$ matrix
  $ H_2 = mat(1, 0; 0, hat(H)_2). $ <nonum-eq>
  Multiplying by $H_2$ leaves the first row of $H_1 A$ untouched (the
  first row of $H_2$ is $e_1^T$) and acts with $hat(H)_2$ on the rows
  $2, dots, n$. In the first column, these rows contain only zeros, and
  $hat(H)_2$ maps the zero vector to itself; so the zeros of step 1
  survive, and new zeros appear below the diagonal in the second column:
  $ H_2 H_1 A = mat(times, times, times, times; 0, times, times, times;
    0, 0, times, times; 0, 0, times, times). $ <nonum-eq>

  _Step $k$._ In general, at step $k$ we work on the submatrix made of
  rows and columns $k, dots, n$, compute the Householder vector $v_k$ of
  its first column and the reflector $hat(H)_k$, and set
  $ H_k = mat(I_(k-1), 0; 0, hat(H)_k). $ <eq:householder-qr-step>
  After $n - 1$ steps the matrix is upper triangular, and we call it
  $R$:
  $ H_(n-1) dots.c H_2 H_1 A = R. $ <nonum-eq>

  To obtain $A = Q R$ we move the reflectors to the other side. Each
  $H_k$ is block diagonal. The inverse of a block diagonal matrix is the
  block diagonal matrix of the inverses of the blocks, just as for
  ordinary diagonal matrices. The inverse of $I_(k-1)$ is itself, and
  the inverse of $hat(H)_k$ is itself by @prop:householder-properties;
  so $H_k^(-1) = H_k$, and $H_k$ is symmetric and orthogonal. Recalling
  that the inverse of a product is the product of the inverses in the
  reverse order,
  $ A = (H_(n-1) dots.c H_1)^(-1) R = H_1^(-1) dots.c H_(n-1)^(-1) R
    = H_1 H_2 dots.c H_(n-1) R. $ <nonum-eq>
  So $Q = H_1 H_2 dots.c H_(n-1)$, which is orthogonal as a product of
  orthogonal matrices (@prop:orthogonal-product). Note the order: the
  reflectors appear in $Q$ in the order in which they were computed.

  For a rectangular $A in RR^(m times n)$ the procedure is identical,
  with reflectors of size $m - k + 1$ at step $k$. We stop when no
  entries are left below the diagonal: after $n$ steps if $m > n$ (the
  last column also needs zeros below its diagonal entry), after $m - 1$
  steps if $m <= n$ (the last row has no entries below the diagonal).
  So the number of steps is $p = min(m - 1, n)$. If at some step the
  column to be reduced is already zero, there is nothing to do and we
  take $hat(H)_k = I$.#extra

  #algorithm(title: "Householder QR factorization")[
    Input: $A in RR^(m times n)$. Output: $R$ (overwriting $A$) and the
    vectors $v_1, dots, v_p$ that define $Q = H_1 dots.c H_p$, with
    $p = min(m - 1, n)$.
    + For $k = 1, dots, p$:
    + #h(1em) let $x = A(k:m, k)$, the part of column $k$ from the
      diagonal down;
    + #h(1em) set $v_k = x + sign(x_1) norm(x)_2 e_1$, with
      $e_1 in RR^(m - k + 1)$ (skip the step if $x = 0$);
    + #h(1em) for each column $j = k, dots, n$, replace $A(k:m, j)$ by
      $H_(v_k) A(k:m, j)$, computed as in @prop:householder-cost.
    + Return $R = A$ and $v_1, dots, v_p$.
  ] <alg:householder-qr>

  Here $A(k:m, j)$ denotes the entries in rows $k$ to $m$ of column $j$.
  Columns $1, dots, k - 1$ are not touched at step $k$: in rows
  $k, dots, m$ they contain only zeros, which the reflector leaves
  unchanged.

  #proof(title: [of @thm:qr-existence])[
    @alg:householder-qr can be carried out for every
    $A in RR^(m times n)$. By construction,
    $R = H_p dots.c H_1 A$ is upper triangular, and as shown above
    $Q = H_1 dots.c H_p$ is orthogonal and satisfies $A = Q R$.
  ]

  === Cost

  At step $k$ the algorithm works on the $(m - k + 1) times (n - k + 1)$
  submatrix in the bottom-right corner. Computing $v_k$ costs
  $O(m - k + 1)$ flops, and applying the reflector to each of the
  $n - k + 1$ columns costs about $4 (m - k + 1)$ flops
  (@prop:householder-cost). For a square $n times n$ matrix, the first
  step therefore costs $O(n^2)$, and there are $n - 1$ steps, so the
  total is $O(n^3)$. A careful count sums the cost of all steps:
  $ sum_(k=1)^n 4 (m - k + 1)(n - k + 1) approx 2 m n^2 - 2/3 n^3 $
  <nonum-eq>
  flops, keeping only the leading terms.#extra For a square matrix ($m = n$)
  this is about $4/3 n^3$ flops. For a tall matrix with $m >> n$ it is
  about $2 m n^2$ flops: linear in the large dimension $m$.

  The algorithm returns $R$ and the vectors $v_k$, not $Q$. If $Q$ is
  needed explicitly, it can be built from the right: start from
  $H_(n-1)$ (for a square matrix), multiply it on the left by
  $H_(n-2)$, then by $H_(n-3)$, and so on. Each product of a reflector
  with an $n times n$ matrix costs $O(n^2)$ flops, applying the
  reflector column by column, and there are $n - 1$ products, so this
  also costs $O(n^3)$. In many applications $Q$ is not needed as a
  matrix: to compute $Q^T b = H_p dots.c H_1 b$ for a vector $b$, it is
  enough to apply the stored reflectors one by one, at a cost of
  $O(m n)$ flops.#extra For the thin factorization, $Q_0$ consists of the
  first $n$ columns of $Q$, that is, $Q_0 = H_1 dots.c H_n mat(I_n; 0)$,
  which is obtained by applying the reflectors to the first $n$ columns
  of the identity only.#extra

  #important-box[
    Householder QR introduces zeros one column at a time, by
    multiplying on the left by reflectors $H_k = diag(I_(k-1),
    hat(H)_k)$. It gives $R = H_p dots.c H_1 A$ and
    $Q = H_1 dots.c H_p$. It costs about $4/3 n^3$ flops for an
    $n times n$ matrix and about $2 m n^2$ flops for an $m times n$
    matrix with $m >> n$, and it is backward stable.
  ]

  #example(title: "Householder QR of a 3 by 3 matrix")[
    Let
    $ A = mat(4, -5, -4; 3, 0, 2; 0, 4, -3). $ <nonum-eq>
    _Step 1._ The first column is $a_1 = (4, 3, 0)^T$, with
    $norm(a_1)_2 = 5$. Since $a_(1 1) = 4 > 0$, we add:
    $v_1 = (4 + 5, 3, 0)^T = (9, 3, 0)^T$, and $v_1^T v_1 = 90$. Then
    $ H_1 = I - 2 / 90 mat(81, 27, 0; 27, 9, 0; 0, 0, 0)
      = mat(-4/5, -3/5, 0; -3/5, 4/5, 0; 0, 0, 1), quad
      H_1 A = mat(-5, 4, 2; 0, 3, 4; 0, 4, -3). $ <nonum-eq>
    The first column is $(-5, 0, 0)^T$, as designed. The first row and
    column will not change any more.

    _Step 2._ The remaining submatrix is $mat(3, 4; 4, -3)$, whose first
    column $(3, 4)^T$ has norm $5$. Since $3 > 0$, we add:
    $v_2 = (3 + 5, 4)^T = (8, 4)^T$, $v_2^T v_2 = 80$, and
    $ hat(H)_2 = I - 2 / 80 mat(64, 32; 32, 16)
      = mat(-3/5, -4/5; -4/5, 3/5), quad
      hat(H)_2 mat(3, 4; 4, -3) = mat(-5, 0; 0, -5). $ <nonum-eq>
    With $H_2 = diag(1, hat(H)_2)$ we obtain
    $ R = H_2 H_1 A = mat(-5, 4, 2; 0, -5, 0; 0, 0, -5). $ <nonum-eq>
    The zero in position $(2, 3)$ is a coincidence of this example; only
    the zeros below the diagonal are guaranteed. Finally,
    $ Q = H_1 H_2 = 1/25 mat(-20, 9, 12; -15, -12, -16; 0, -20, 15), $
    <nonum-eq>
    and one checks that $Q R = A$ and $Q^T Q = I$. Note that
    $abs(r_(1 1)) = 5$ is the norm of the first column of $A$, and
    $abs(r_(2 2)) = 5$ is the norm of the first column of the reduced
    submatrix at step 2.
  ] <ex:householder-qr-3x3>

  == Uniqueness <sec:qr-uniqueness>

  @alg:householder-qr proves that a QR factorization always exists. Is
  it unique? No. At every step we chose the sign of the target vector,
  $plus.minus norm(x)_2 e_1$. We chose it for numerical reasons, but
  mathematically the other sign works as well. Changing it changes the
  sign of a row of $R$ and of the corresponding column of $Q$. More
  generally, if $A = Q R$ and $D = diag(d_1, dots, d_m)$ with
  $d_i = plus.minus 1$, then $D$ is orthogonal, $D^2 = I$, and
  $ A = Q R = (Q D)(D R), $ <nonum-eq>
  where $Q D$ is orthogonal and $D R$ is upper triangular. We could also
  use orthogonal matrices other than Householder reflectors. The
  following result shows that, for invertible matrices, signs are the
  only freedom.

  #theorem(title: "Uniqueness of the QR factorization", extra: true)[
    Let $A in RR^(n times n)$ be invertible. Then there is exactly one
    factorization $A = Q R$ with $Q$ orthogonal and $R$ upper triangular
    with positive diagonal entries.
  ] <thm:qr-uniqueness>

  #proof(extra: true)[
    _Existence._ Take any QR factorization $A = Q R$. Since
    $det(A) = det(Q) det(R)$ and $det(A) != 0$, also
    $det(R) = r_(1 1) dots.c r_(n n) != 0$, so no diagonal entry of $R$
    is zero. Let $D = diag(sign(r_(1 1)), dots, sign(r_(n n)))$. Then
    $A = (Q D)(D R)$ as above, and $D R$ has the diagonal entries
    $abs(r_(i i)) > 0$.

    _Uniqueness._ The idea is to show that a matrix that is both
    orthogonal and upper triangular with positive diagonal must be the
    identity. Suppose $A = Q_1 R_1 = Q_2 R_2$, with both $R_i$ upper
    triangular with positive diagonal; they are invertible. Then
    $ T = Q_2^T Q_1 = R_2 R_1^(-1). $ <nonum-eq>
    The left-hand side is orthogonal. The right-hand side is upper
    triangular with positive diagonal, because the inverse of an upper
    triangular matrix is upper triangular with the inverse diagonal
    entries (solving $R_1 z = e_j$ by back substitution, from the last
    unknown up, gives $z_i = 0$ for $i > j$ and $z_j = 1 \/ r_(j j)$),
    and the product of two upper triangular matrices is upper
    triangular, with the products of the diagonal entries on its
    diagonal. So $T$ is orthogonal and upper triangular. Its inverse
    $T^(-1) = T^T$ is then both lower triangular (the transpose of an
    upper triangular matrix) and upper triangular (the inverse of an
    upper triangular matrix). So $T^T$, hence $T$, is diagonal. A
    diagonal orthogonal matrix has diagonal entries $t_(i i)$ with
    $t_(i i)^2 = 1$, and here they are positive, so $T = I$. Therefore
    $Q_1 = Q_2$ and $R_1 = R_2$.
  ]

  In other words, the QR factorization of an invertible matrix is unique
  up to the signs of the diagonal entries of $R$.#extra The diagonal entries
  of $R$ are nonzero exactly when $A$ is invertible, because
  $abs(det(A)) = abs(r_(1 1) dots.c r_(n n))$. The factorization
  computed by @alg:householder-qr does not, in general, have a positive
  diagonal (in @ex:householder-qr-3x3 all diagonal entries are $-5$);
  if a positive diagonal is wanted, one flips signs with $D$ at the end.#extra
]
