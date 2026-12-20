#import "../lib.typ": *

#let chapter-abstract = [
  The singular value decomposition (SVD) writes any matrix, square or
  rectangular, as the product of an orthogonal matrix, a diagonal matrix
  with non-negative entries, and another orthogonal matrix. Unlike the
  eigendecomposition, it exists for every matrix. This chapter
  defines the SVD and its ingredients, the singular values and the left
  and right singular vectors, and proves that it always exists, using the
  spectral theorem applied to $A^T A$. We then introduce the thin SVD,
  which is much cheaper to compute and store for tall matrices. We read
  off from the SVD the rank of a matrix and its four fundamental
  subspaces, and we relate the SVD of a matrix to that of its inverse,
  of its powers, of a rank-one matrix and of a symmetric matrix, which
  leads to the pseudo-inverse. Finally, we see that every matrix acts
  as a rotation or reflection, a stretching along the axes, and another
  rotation or reflection.
]

#chapter(
  title: "The Singular Value Decomposition",
  abstract: chapter-abstract,
  toc: true,
)[
  == Definition and Shapes <sec:svd-definition>

  Many problems of numerical linear algebra become easy once the matrix
  involved is written as a product of simpler matrices. Such a product is
  called a _matrix decomposition_ or _factorization_. We have already met
  one: by the spectral theorem (@thm:spectral), a symmetric matrix can be
  written as $A = U D U^T$ with $U$ orthogonal and $D$ diagonal. The
  trouble is that this works only for symmetric matrices, and a general
  square matrix may not even be diagonalizable (@ex:eig-defective). Most
  matrices in applications are not even square: a data set with $m$
  samples and $n$ features is an $m times n$ matrix. We would like a
  decomposition with the same pleasant ingredients, orthogonal and
  diagonal matrices, that exists for _every_ matrix. The singular value
  decomposition is exactly this. The price to pay is that we use two
  different orthogonal matrices, one on each side.

  Before the definition we need one word. A rectangular matrix
  $Sigma in RR^(m times n)$ is called _diagonal_ if its only nonzero
  entries are among $Sigma_(1 1), Sigma_(2 2), dots, Sigma_(p p)$, where
  $p = min(m, n)$. For a square matrix this is the usual meaning.

  #definition(title: "Singular value decomposition")[
    Let $A in RR^(m times n)$ and $p = min(m, n)$. A _singular value
    decomposition_ (SVD) of $A$ is a factorization
    $ A = U Sigma V^T, $ <nonum-eq>
    where $U in RR^(m times m)$ and $V in RR^(n times n)$ are orthogonal
    matrices and $Sigma in RR^(m times n)$ is diagonal, with diagonal
    entries
    $ sigma_1 >= sigma_2 >= dots.c >= sigma_p >= 0. $ <nonum-eq>
    The numbers $sigma_1, dots, sigma_p$ are the _singular values_ of
    $A$. The columns $u_1, dots, u_m$ of $U$ are the _left singular
    vectors_, and the columns $v_1, dots, v_n$ of $V$ are the _right
    singular vectors_ of $A$.
  ] <def:svd>

  In words: $U$ has as many rows and columns as $A$ has rows, $V$ has as
  many rows and columns as $A$ has columns, and $Sigma$ has the same
  shape as $A$. Recall from @def:orthogonal-matrix that "orthogonal" means
  $U^T U = U U^T = I_m$ and $V^T V = V V^T = I_n$; equivalently, the
  columns of $U$ form an orthonormal basis of $RR^m$ and the columns of
  $V$ an orthonormal basis of $RR^n$. The singular values are always real
  and non-negative, and they are sorted from the largest to the smallest.

  #example(title: "The three possible shapes")[
    For a square matrix ($m = n$) all three factors are square, and
    $Sigma = diag(sigma_1, dots, sigma_n)$. When $A$ is tall, say
    $3 times 2$, the factor $U$ is $3 times 3$, $V^T$ is $2 times 2$ and
    $Sigma$ is tall, with the singular values on top and a row of zeros
    below:
    $ A = U mat(sigma_1, 0; 0, sigma_2; 0, 0) V^T. $ <nonum-eq>
    When $A$ is wide, say $2 times 3$, the factor $U$ is $2 times 2$,
    $V^T$ is $3 times 3$ and $Sigma$ is wide, with a column of zeros on
    the right:
    $ A = U mat(sigma_1, 0, 0; 0, sigma_2, 0) V^T. $ <nonum-eq>
    If you are unsure about the shapes, choose them so that the products
    make sense: $U$ must have as many columns as $Sigma$ has rows, and
    $V^T$ as many rows as $Sigma$ has columns. @fig:svd-shapes draws the
    three cases.
  ] <ex:svd-shapes>

  #figure(diagram(length: 0.4cm, {
    import cetz.draw: *
    // One factor as a box of w x h cells, top-left corner at (x, y).
    let blk(x, y, w, h, c, lab) = {
      rect((x, y), (x + w, y - h), fill: c)
      content((x + w / 2, y - h), lab, anchor: "north")
    }
    // Sigma: diagonal in the leading p x p block, zero block shaded.
    let sig(x, y, w, h) = {
      let p = calc.min(w, h)
      if h > p { rect((x, y - p), (x + w, y - h),
        fill: fig-fill(fig-colors.muted), stroke: none) }
      if w > p { rect((x + p, y), (x + w, y - h),
        fill: fig-fill(fig-colors.muted), stroke: none) }
      rect((x, y), (x + w, y - h))
      line((x + 0.2, y - 0.2), (x + p - 0.2, y - p + 0.2),
        stroke: fig-colors.secondary + 1.5pt)
      content((x + w / 2, y - h), $Sigma$, anchor: "north")
    }
    // A row A = U Sigma V^T for an m x n matrix, starting at x = 0.
    let row(y, m, n) = {
      blk(0, y, n, m, none, $A$)
      content((n + 0.7, y - m / 2), $=$)
      let x = n + 1.4
      blk(x, y, m, m, fig-fill(fig-colors.primary), $U$)
      sig(x + m + 0.4, y, n, m)
      blk(x + m + n + 0.8, y, n, n, fig-fill(fig-colors.tertiary),
        $V^T$)
    }
    row(0, 3, 3)
    group({ translate((16.5, 0)); row(0, 3, 2) })
    group({ translate((7.6, -5)); row(0, 2, 3) })
  }), caption: [The shapes of the factors in $A = U Sigma V^T$ for a
    square ($3 times 3$, top left), a tall ($3 times 2$, top right) and
    a wide ($2 times 3$, bottom) matrix. The singular values lie on the
    diagonal of the leading square block of $Sigma$ (thick line); the
    shaded part of $Sigma$ is zero.]) <fig:svd-shapes>

  There is a second way to write the SVD, which is often more useful.
  Since $Sigma$ is diagonal, the product $U Sigma$ simply multiplies the
  $i$-th column of $U$ by $sigma_i$, for $i <= p$, and kills the other
  columns. Its $i$-th column is therefore $sigma_i u_i$. Now we read the
  product $(U Sigma) V^T$ as a sum of outer products, as in
  @eq:matprod-outer: column $i$ of $U Sigma$ times row $i$ of $V^T$,
  which is $v_i^T$. This gives
  $ A = sum_(i=1)^p sigma_i u_i v_i^T
    = sigma_1 u_1 v_1^T + sigma_2 u_2 v_2^T + dots.c
    + sigma_p u_p v_p^T. $ <eq:svd-expansion>
  In other words, every matrix is a weighted sum of $p$ rank-one matrices
  $u_i v_i^T$, built from unit vectors, and the singular values are the
  weights. The vectors $u_i$ and $v_i$ with $i > p$ do not appear at all.

  #important-box[
    An SVD $A = U Sigma V^T$ has $U$ and $V$ orthogonal and $Sigma$
    diagonal with sorted, non-negative entries, and it can always be
    rewritten as the sum of rank-one matrices
    $A = sum_(i=1)^p sigma_i u_i v_i^T$ of @eq:svd-expansion. Keep both
    forms in mind: most properties of the SVD are proved with one or the
    other.
  ]

  == Existence of the SVD <sec:svd-existence>

  A definition is useful only if the object exists. It is remarkable, and
  not obvious at all, that _every_ real matrix has an SVD. To find out how
  to build one, we first assume that an SVD exists and look for
  properties that its factors must have. This kind of reverse engineering
  will tell us where to look.

  Suppose that $A = U Sigma V^T$. By @prop:transpose-inverse-product,
  $A^T = V Sigma^T U^T$, so
  $ A^T A = V Sigma^T U^T U Sigma V^T = V (Sigma^T Sigma) V^T, $ <nonum-eq>
  because $U^T U = I$. The matrix $Sigma^T Sigma$ is $n times n$ and
  diagonal, with entries $sigma_1^2, dots, sigma_p^2$ followed by zeros
  if $n > p$. So the last formula is a spectral decomposition of the
  symmetric matrix $A^T A$, in the sense of @thm:spectral. This proves the
  following fact.

  #proposition(title: "Singular values and eigenvalues of A^T A")[
    Let $A = U Sigma V^T$ be an SVD of $A in RR^(m times n)$. Then the
    eigenvalues of $A^T A$ are $sigma_1^2, dots, sigma_p^2$, together with
    $n - p$ zeros, and the right singular vectors $v_i$ are corresponding
    eigenvectors. In particular, the singular values of $A$ are the
    square roots of the largest $p$ eigenvalues of $A^T A$, so they are
    uniquely determined by $A$.
  ] <prop:svd-gram>

  The singular vectors, in contrast, are not unique: for example, we can
  change the sign of both $u_i$ and $v_i$ without changing
  $sigma_i u_i v_i^T$.#extra

  #warning-box[
    The singular values of $A$ are _not_ the eigenvalues of $A$. They are
    related to the eigenvalues of $A^T A$. A square matrix may have
    complex eigenvalues, or real eigenvalues very different from its
    singular values (see @ex:svd-2x2 below), and a rectangular matrix has
    no eigenvalues at all, but every matrix has singular values.
  ]

  The proposition suggests a recipe: compute a spectral decomposition of
  $A^T A$, take $V$ to be its eigenvector matrix and the singular values
  to be the square roots of its eigenvalues. Only $U$ is left to find. We
  first carry out this plan for a square invertible matrix, where every
  step is simple, and then for a general matrix.

  #theorem(title: "Existence of the SVD")[
    Every matrix $A in RR^(m times n)$ has a singular value
    decomposition.
  ] <thm:svd-existence>

  #proof(title: [for $A$ square and invertible])[
    The idea is to build $V$ and $Sigma$ from the spectral decomposition
    of $A^T A$, and then to define $U$ by solving $A = U Sigma V^T$ for
    $U$.

    Let $A in RR^(n times n)$ be invertible. By @prop:gram-spsd, $A^T A$
    is symmetric positive semidefinite. It is even positive definite:
    for $x != 0$ we have $A x != 0$, because $A$ is invertible, so
    $x^T A^T A x = norm(A x)^2 > 0$. By the spectral theorem we can write
    $ A^T A = Q D Q^T, $ <nonum-eq>
    with $Q in RR^(n times n)$ orthogonal and
    $D = diag(d_1, dots, d_n)$. After reordering the eigenvalues (and the
    columns of $Q$ in the same way), we may assume
    $d_1 >= d_2 >= dots.c >= d_n$, and $d_n > 0$ because $A^T A$ is
    positive definite.

    Guided by @prop:svd-gram, we set
    $ V = Q, quad
      Sigma = D^(1/2) = diag(sqrt(d_1), dots, sqrt(d_n)). $ <nonum-eq>
    The square roots exist because every $d_i$ is positive, and they are
    sorted in decreasing order because the $d_i$ are. To find $U$, we ask
    that $A = U D^(1/2) Q^T$. Multiplying on the right by $Q$, and using
    $Q^T Q = I$, this becomes $A Q = U D^(1/2)$. The diagonal matrix
    $D^(1/2)$ is invertible, with inverse
    $D^(-1/2) = diag(1 \/ sqrt(d_1), dots, 1 \/ sqrt(d_n))$, so we
    multiply on the right by $D^(-1/2)$ and define
    $ U = A Q D^(-1/2). $ <nonum-eq>
    With these choices, $U Sigma V^T = A Q D^(-1/2) D^(1/2) Q^T
    = A Q Q^T = A$.

    It remains to check that the three factors satisfy
    @def:svd. They are all $n times n$, $Sigma$ is diagonal with sorted
    non-negative entries, and $V = Q$ is orthogonal. For $U$ we compute
    $U^T U$, using $U^T = D^(-1/2) Q^T A^T$ (a diagonal matrix is its own
    transpose) and then substituting $A^T A = Q D Q^T$:
    $ U^T U & = D^(-1/2) Q^T (A^T A) Q D^(-1/2)
      = D^(-1/2) (Q^T Q) D (Q^T Q) D^(-1/2) \
      & = D^(-1/2) D D^(-1/2) = I. $ <nonum-eq>
    The last step multiplies three diagonal matrices, whose $i$-th
    diagonal entries are $1 \/ sqrt(d_i)$, $d_i$ and $1 \/ sqrt(d_i)$,
    with product $1$. For a square matrix, $U^T U = I$ means that
    $U^T = U^(-1)$, so also $U U^T = I$, and $U$ is orthogonal.
  ]

  If $A$ is singular, or rectangular, the same plan almost works. The
  only step that fails is the inversion of $D^(1/2)$, because some
  eigenvalues of $A^T A$ are now zero. The remedy is to build $U$ one
  column at a time: we define the columns that correspond to positive
  eigenvalues by the same formula as before, and we choose the other
  columns freely, as long as $U$ stays orthogonal. We use one standard
  fact: any orthonormal set $u_1, dots, u_r$ in $RR^m$ can be completed
  to an orthonormal basis $u_1, dots, u_m$ of $RR^m$. (One way to do it
  is to add the canonical basis vectors and orthogonalize them with the
  Gram--Schmidt process, which is closely related to the QR
  factorization.)#extra

  #proof(title: [general case], extra: true)[
    Let $A in RR^(m times n)$. As before, $A^T A in RR^(n times n)$ is
    symmetric positive semidefinite (@prop:gram-spsd), so
    $A^T A = Q D Q^T$ with $Q = [q_1, dots, q_n]$ orthogonal and
    $D = diag(d_1, dots, d_n)$, where, after reordering,
    $d_1 >= dots.c >= d_r > 0 = d_(r+1) = dots.c = d_n$ for some
    $r <= n$. We set $V = Q$, so $v_j = q_j$, and $sigma_j = sqrt(d_j)$
    for $j = 1, dots, r$. For these indices we define
    $ u_j = 1 / sigma_j A v_j, quad j = 1, dots, r. $ <nonum-eq>

    These vectors are orthonormal. Since $A^T A v_j = d_j v_j$,
    $ u_i^T u_j = (v_i^T A^T A v_j) / (sigma_i sigma_j)
      = (d_j v_i^T v_j) / (sigma_i sigma_j), $ <nonum-eq>
    which is $0$ if $i != j$, because the $v_i$ are orthonormal, and
    $d_j \/ sigma_j^2 = 1$ if $i = j$. Orthonormal vectors are linearly
    independent, so there are at most $m$ of them: $r <= m$, hence
    $r <= p = min(m, n)$. We complete $u_1, dots, u_r$ to an orthonormal
    basis $u_1, dots, u_m$ of $RR^m$ and let $U = [u_1, dots, u_m]$,
    which is orthogonal. Finally, $Sigma in RR^(m times n)$ is the
    diagonal matrix with entries $sigma_1, dots, sigma_r$ followed by
    $sigma_(r+1) = dots.c = sigma_p = 0$.

    We check that $A = U Sigma V^T$. Since $V$ is orthogonal, this is
    the same as $A V = U Sigma$, that is, $A v_j$ equals the $j$-th column
    of $U Sigma$ for every $j$. For $j <= r$ this column is
    $sigma_j u_j$, and $A v_j = sigma_j u_j$ by the definition of $u_j$.
    For $j > r$ the $j$-th column of $U Sigma$ is zero (either
    $sigma_j = 0$, or $j > m$ and $Sigma$ has no diagonal entry in that
    column). On the other hand,
    $norm(A v_j)^2 = v_j^T A^T A v_j = d_j = 0$, so $A v_j = 0$ as well.
  ]

  #example(title: "An SVD by hand", extra: true)[
    Let $A = mat(3, 0; 4, 5)$. Its eigenvalues are $3$ and $5$ (it is
    triangular). We follow the proof. First,
    $ A^T A = mat(25, 20; 20, 25), $ <nonum-eq>
    whose eigenvalues are $d_1 = 45$ and $d_2 = 5$, with unit eigenvectors
    $q_1 = [1, 1]^T \/ sqrt(2)$ and $q_2 = [1, -1]^T \/ sqrt(2)$. So
    $sigma_1 = sqrt(45) = 3 sqrt(5) approx 6.708$ and
    $sigma_2 = sqrt(5) approx 2.236$. Then
    $ u_1 = 1 / sigma_1 A q_1 = 1 / (3 sqrt(5)) dot.op 1 / sqrt(2)
      vec(3, 9) = 1 / sqrt(10) vec(1, 3), quad
      u_2 = 1 / sigma_2 A q_2 = 1 / sqrt(10) vec(3, -1). $ <nonum-eq>
    Indeed $u_1^T u_2 = (3 - 3) \/ 10 = 0$ and both have norm one. The
    SVD is
    $ A = 1 / sqrt(10) mat(1, 3; 3, -1)
      mat(3 sqrt(5), 0; 0, sqrt(5))
      1 / sqrt(2) mat(1, 1; 1, -1). $ <nonum-eq>
    Note that the singular values, about $6.71$ and $2.24$, have nothing
    to do with the eigenvalues $3$ and $5$.
  ] <ex:svd-2x2>

  #important-box[
    The SVD exists for every matrix. The proof for a square invertible
    matrix is short and worth knowing step by step: take the spectral
    decomposition $A^T A = Q D Q^T$, set $V = Q$, $Sigma = D^(1/2)$ and
    $U = A Q D^(-1/2)$, and check that $U^T U = I$. The singular values
    of $A$ are the square roots of the eigenvalues of $A^T A$, not the
    eigenvalues of $A$.
  ]

  #remark(title: "The SVD of a complex matrix")[
    The SVD also exists for complex matrices. If $A in CC^(m times n)$,
    then $A = U Sigma V^*$, where $V^*$ is the conjugate transpose of $V$
    (see the remark on complex matrices in @sec:oe-spectral), and
    $U in CC^(m times m)$ and $V in CC^(n times n)$ are unitary. The
    matrix $Sigma$ is exactly as in the real case: diagonal, with real,
    non-negative entries sorted in non-increasing order. So the singular
    values of a matrix are always real numbers, even when its entries,
    or its eigenvalues, are complex.
  ]

  == The Thin SVD <sec:svd-thin>

  Consider a tall matrix $A in RR^(m times n)$ with $m > n$. In its SVD,
  $Sigma$ has $n$ rows with the singular values and $m - n$ rows of
  zeros at the bottom (@ex:svd-shapes). In the product $U Sigma$, the
  last $m - n$ columns of $U$ are multiplied only by these zero rows, so
  they do not contribute to $A$. The same fact is visible in
  @eq:svd-expansion, where only $u_1, dots, u_n$ appear. These columns
  can be dropped.

  #definition(title: "Thin SVD")[
    Let $A in RR^(m times n)$ with $m >= n$, and let $A = U Sigma V^T$ be
    an SVD. Let $U_0 = [u_1, dots, u_n] in RR^(m times n)$ be the first
    $n$ columns of $U$, and
    $Sigma_0 = diag(sigma_1, dots, sigma_n) in RR^(n times n)$ the top
    square block of $Sigma$. Then
    $ A = U_0 Sigma_0 V^T $ <nonum-eq>
    is called the _thin_ (or _economy_) SVD of $A$. By contrast,
    $A = U Sigma V^T$ is called the _full_ SVD.
  ] <def:thin-svd>

  The factor $U_0$ is a tall matrix with orthonormal columns, so
  $U_0^T U_0 = I_n$ but $U_0 U_0^T != I_m$ (@sec:oe-orthonormal-columns).
  For a wide matrix ($m < n$) one applies the same idea to the rows, and
  drops the last $n - m$ columns of $V$.#extra

  The same reasoning can be pushed further. If only the first $r$
  singular values are nonzero, then in @eq:svd-expansion the terms with
  $i > r$ vanish, and
  $ A = U_r Sigma_r V_r^T, quad U_r = [u_1, dots, u_r], quad
    Sigma_r = diag(sigma_1, dots, sigma_r), quad
    V_r = [v_1, dots, v_r]. $ <eq:svd-compact>
  This factorization keeps only the first $r$ singular values and the
  corresponding left and right singular vectors. It is also called a thin
  SVD of $A$; we will see in @sec:svd-subspaces that $r$ is the rank of
  $A$.

  Why bother? In theory, the full SVD is convenient: it involves square
  orthogonal matrices, which are easy to manipulate in proofs. In
  practice, the extra columns of $U$ are useless for representing $A$,
  and they are expensive. We will not study algorithms for computing the
  SVD, but their costs are as follows. For $A in RR^(m times n)$ with
  $m >= n$, computing the full SVD costs $O(m^2 n)$ flops, while the thin
  SVD costs $O(m n^2)$ flops. The storage tells a similar story: $U$ has
  $m^2$ entries, while $U_0$ has only $m n$, and $Sigma_0$ and $V$ add
  $n + n^2$ in both cases.

  For a tall and skinny matrix the difference is huge. Take
  $m = 10^6$ samples and $n = 100$ features. The full SVD needs of the
  order of $m^2 n = 10^14$ flops, the thin one $m n^2 = 10^10$: a factor
  $m \/ n = 10^4$ less work. Storing $U$ requires $10^12$ numbers, that is
  $8$ terabytes in double precision ($8$ bytes per number), while $U_0$
  needs $10^8$ numbers, or $800$ megabytes. The full SVD of such a
  matrix is often not even feasible on an ordinary computer.#extra

  #important-box[
    In computations, use the thin SVD. The full SVD is a tool for proofs;
    its extra columns are never needed to represent $A$, and for a tall
    $m times n$ matrix they raise the cost from $O(m n^2)$ to $O(m^2 n)$
    and the memory from $O(m n)$ to $O(m^2)$. Every serious numerical
    library offers an option to compute only the thin (economy) SVD.
  ]

  The difference is easy to see on a computer. The following Octave
  script (it also runs in MATLAB) builds a random tall matrix and times
  the two versions of the SVD. The function `svd` returns the full SVD
  by default; with the option `"econ"` it returns the thin one. The
  first call only warms up the library, so that loading it does not
  spoil the timings.

  ```octave
  A = randn(2000, 100);       % tall random matrix
  svd(A);                     % warm-up call
  tic; [U, S, V] = svd(A);          toc   % full SVD
  tic; [U0, S0, V0] = svd(A, "econ"); toc   % thin SVD
  size(U), size(U0)           % 2000x2000 versus 2000x100
  ```

  On an ordinary laptop the full SVD of a $2000 times 100$ matrix takes
  a sizable fraction of a second, while the thin SVD is much faster, and
  the gap grows with $m$ (try $5000 times 100$). The measured times do
  not follow the ratio $m \/ n$ exactly, because SVD routines are highly
  optimized and other effects, such as memory traffic, also matter. But
  the message is clear. The two calls return the same singular values
  and the same first $n$ left and right singular vectors (up to their
  signs), which is all one needs in most applications.

  == Rank and the Four Fundamental Subspaces <sec:svd-subspaces>

  The SVD is not only a factorization: it also displays the basic
  structure of a matrix. A first piece of information is the rank. By
  @eq:svd-expansion, $A$ is a sum of $p$ rank-one matrices, so one might
  guess that its rank is $p$. But some singular values may be zero, and
  then the corresponding terms disappear. The rank turns out to be the
  number of terms that survive.

  The second piece of information concerns four subspaces attached to
  every matrix $A in RR^(m times n)$. The _image_ (or _range_) of $A$ is
  $ Im(A) = {A x : x in RR^n} subset.eq RR^m, $ <nonum-eq>
  the set of all vectors that $A$ can produce; by @eq:matvec-columns, it
  is the span of the columns of $A$, so $dim Im(A) = rank(A)$. The
  _kernel_ (or _null space_) of $A$ is
  $ ker(A) = {x in RR^n : A x = 0} subset.eq RR^n, $ <nonum-eq>
  the set of vectors that $A$ sends to zero. The image and kernel of
  $A^T$ complete the list of the _four fundamental subspaces_ of $A$.
  Note where each one lives: $Im(A)$ and $ker(A^T)$ contain vectors of
  length $m$, while $ker(A)$ and $Im(A^T)$ contain vectors of length $n$.

  #theorem(title: "Rank and fundamental subspaces from the SVD")[
    Let $A = U Sigma V^T$ be a full SVD of $A in RR^(m times n)$, and let
    $r$ be the number of nonzero singular values, so that
    $sigma_1 >= dots.c >= sigma_r > 0$ and $sigma_i = 0$ for $i > r$.
    Then $rank(A) = r$ and
    $ Im(A) & = span(u_1, dots, u_r), &
      ker(A) & = span(v_(r+1), dots, v_n), \
      Im(A^T) & = span(v_1, dots, v_r), &
      ker(A^T) & = span(u_(r+1), dots, u_m). $ <nonum-eq>
  ] <thm:svd-subspaces>

  #proof[
    The idea is to apply $A$ to vectors using the expansion
    @eq:svd-expansion, keeping only the $r$ nonzero terms:
    $A = sum_(i=1)^r sigma_i u_i v_i^T$.

    _Image._ For any $x in RR^n$,
    $ A x = sum_(i=1)^r sigma_i u_i (v_i^T x)
      = sum_(i=1)^r (sigma_i v_i^T x) u_i, $ <nonum-eq>
    where each $sigma_i v_i^T x$ is a scalar. So $A x$ is a linear
    combination of $u_1, dots, u_r$, and $Im(A) subset.eq
    span(u_1, dots, u_r)$. Conversely, since the $v_i$ are orthonormal,
    $A v_j = sigma_j u_j$ for $j <= r$, so $u_j = A (v_j \/ sigma_j)$
    belongs to $Im(A)$. Hence $Im(A) = span(u_1, dots, u_r)$. The vectors
    $u_1, dots, u_r$ are orthonormal, hence linearly independent, so
    $rank(A) = dim Im(A) = r$.

    _Kernel._ For $j > r$, $A v_j = sum_(i=1)^r sigma_i u_i (v_i^T v_j)
    = 0$, because $v_i^T v_j = 0$ for $i != j$. So every vector of
    $span(v_(r+1), dots, v_n)$ is in $ker(A)$. Conversely, write any
    $x in RR^n$ in the orthonormal basis of the $v_j$ as
    $x = sum_(j=1)^n c_j v_j$. Then $A x = sum_(j=1)^r c_j sigma_j u_j$.
    If $A x = 0$, the linear independence of the $u_j$ gives
    $c_j sigma_j = 0$, hence $c_j = 0$, for $j <= r$. So $x$ is a
    combination of $v_(r+1), dots, v_n$ only.

    _Transpose._ By @prop:transpose-inverse-product,
    $A^T = V Sigma^T U^T$. Here $V$ and $U$ are orthogonal and
    $Sigma^T in RR^(n times m)$ is diagonal with the same diagonal
    entries as $Sigma$, so this is an SVD of $A^T$, in which $V$ and $U$
    have exchanged their roles. Applying the two previous results to it
    gives $Im(A^T) = span(v_1, dots, v_r)$ and
    $ker(A^T) = span(u_(r+1), dots, u_m)$.
  ]

  For instance, if $A$ is $6 times 4$ with rank $3$, the full SVD has
  $u_1, dots, u_6 in RR^6$ and $v_1, dots, v_4 in RR^4$, and
  $sigma_4 = 0$. The theorem gives $Im(A) = span(u_1, u_2, u_3)$,
  $ker(A^T) = span(u_4, u_5, u_6)$, $Im(A^T) = span(v_1, v_2, v_3)$ and
  $ker(A) = span(v_4)$. The dimensions are a useful check: $Im(A)$ and
  $ker(A^T)$ have dimensions $3 + 3 = 6$, filling $RR^6$, while $Im(A^T)$
  and $ker(A)$ have dimensions $3 + 1 = 4$, filling $RR^4$.

  The proof also shows two facts worth stating. First, $A^T$ has the same
  singular values as $A$, so $rank(A^T) = rank(A)$: a matrix has as many
  independent rows as independent columns. Second, since the columns of
  $U$ are orthonormal, every vector of $Im(A)$ is orthogonal to every
  vector of $ker(A^T)$, and every vector of $Im(A^T)$ is orthogonal to
  every vector of $ker(A)$. The SVD thus splits $RR^m$ and $RR^n$ into
  pairs of mutually orthogonal subspaces, and gives an orthonormal basis
  of each.#extra

  The full SVD is needed to obtain the two kernels, which are spanned by
  the singular vectors that the thin SVD drops. The thin SVD
  @eq:svd-compact still gives the rank, the image $Im(A) =
  span(u_1, dots, u_r)$ and the image of $A^T$, which are the subspaces
  most often needed in practice.

  #important-box[
    The rank of a matrix is the number of its nonzero singular values.
    The left singular vectors $u_1, dots, u_r$ of the nonzero singular
    values span the image of $A$, and the remaining ones span the kernel
    of $A^T$; the right singular vectors $v_1, dots, v_r$ span the image
    of $A^T$, and the remaining ones span the kernel of $A$. Before
    answering a question on these subspaces, check the length of the
    vectors they contain.
  ]

  == The SVD of Related Matrices <sec:svd-related>

  If we know an SVD of $A$, can we write down an SVD of a matrix built
  from $A$ without starting from scratch? Answering this question for a
  few cases is a good test of understanding, and it leads to a new
  object, the pseudo-inverse.

  === Rank-one matrices

  #example(title: "Thin SVD of a rank-one matrix")[
    Let $A = x y^T$ with nonzero vectors $x in RR^m$ and $y in RR^n$. It
    has rank one, so its thin SVD @eq:svd-compact has a single term,
    $A = sigma_1 u_1 v_1^T$, with unit vectors $u_1$ and $v_1$. It is
    natural to try $u_1 = x$ and $v_1 = y$, but these need not have norm
    one. So we normalize them, and we put the two norms into $sigma_1$:
    $ u_1 = x / norm(x), quad v_1 = y / norm(y), quad
      sigma_1 = norm(x) norm(y). $ <nonum-eq>
    Then $sigma_1 u_1 v_1^T = x y^T$, as required. For example, with
    $x = [1, 2, 2]^T$ and $y = [3, 4]^T$,
    $ A = x y^T = mat(3, 4; 6, 8; 6, 8), quad
      sigma_1 = 3 dot.op 5 = 15, quad u_1 = 1 / 3 vec(1, 2, 2), quad
      v_1 = 1 / 5 vec(3, 4). #extra $ <nonum-eq>
    By @thm:svd-subspaces, $Im(A) = span(x)$: all columns of $A$ are
    multiples of $x$. In $RR^2$ the kernel of $A$ is spanned by the
    second right singular vector, the unit vector orthogonal to $v_1$,
    namely $v_2 = [4, -3]^T \/ 5$; indeed $A v_2 = 0$.#extra
  ] <ex:svd-rank-one>

  === The inverse and the pseudo-inverse

  Let $A in RR^(n times n)$ be invertible with SVD $A = U Sigma V^T$.
  Then $rank(A) = n$, so by @thm:svd-subspaces all singular values are
  positive and $Sigma$ is invertible. By @prop:transpose-inverse-product
  and $U^(-1) = U^T$, $V^(-1) = V^T$,
  $ A^(-1) = (V^T)^(-1) Sigma^(-1) U^(-1) = V Sigma^(-1) U^T, quad
    Sigma^(-1) = diag(1 / sigma_1, dots, 1 / sigma_n). $ <nonum-eq>
  This looks like an SVD of $A^(-1)$, but it is not quite one: the
  diagonal entries $1 \/ sigma_1 <= dots.c <= 1 \/ sigma_n$ are sorted in
  increasing order. To fix this, we reverse the order of the diagonal
  entries and, accordingly, of the columns of $V$ and of $U$:
  $ A^(-1) = [v_n, dots, v_1]
    diag(1 / sigma_n, dots, 1 / sigma_1)
    [u_n, dots, u_1]^T. $ <nonum-eq>
  This is an SVD, because reordering the columns of an orthogonal matrix
  gives again an orthogonal matrix. (Both forms represent the same
  matrix: by @eq:svd-expansion each is the sum of the terms
  $(1 \/ sigma_i) v_i u_i^T$, only listed in a different order.)

  #proposition(title: "Singular values of the inverse")[
    If $A in RR^(n times n)$ is invertible with singular values
    $sigma_1 >= dots.c >= sigma_n > 0$, then the singular values of
    $A^(-1)$ are $1 \/ sigma_n >= dots.c >= 1 \/ sigma_1$. In
    particular, the largest singular value of $A^(-1)$ is
    $1 \/ sigma_n$.
  ] <prop:svd-inverse>

  For the matrix of @ex:svd-2x2, the singular values of $A^(-1)$ are
  $1 \/ sqrt(5) approx 0.447$ and $1 \/ (3 sqrt(5)) approx 0.149$.#extra

  The formula $V Sigma^(-1) U^T$ needs every singular value to be
  nonzero. If we simply skip the zero ones, we get a matrix that exists
  for every $A$, square or not.

  #definition(title: "Pseudo-inverse")[
    Let $A in RR^(m times n)$ have rank $r$ and SVD $A = U Sigma V^T$.
    The _pseudo-inverse_ of $A$ is the matrix
    $ A^dagger = V Sigma^dagger U^T in RR^(n times m), $ <nonum-eq>
    where $Sigma^dagger in RR^(n times m)$ is diagonal with entries
    $1 \/ sigma_1, dots, 1 \/ sigma_r$ followed by zeros.
  ] <def:pseudo-inverse>

  Equivalently, by @eq:svd-expansion,
  $A^dagger = sum_(i=1)^r (1 \/ sigma_i) v_i u_i^T$. If $A$ is square and
  invertible, then $r = n$ and $A^dagger = A^(-1)$, so the pseudo-inverse
  generalizes the inverse. For the rank-one matrix of @ex:svd-rank-one,
  $A^dagger = (1 \/ 15) v_1 u_1^T = y x^T \/ 225$.#extra The pseudo-inverse
  will be a key tool for solving least squares problems, where the
  matrix is rectangular and an inverse does not exist.

  === Powers of a matrix

  For eigenvalues, powers are easy: the eigenvalues of $A^2$ are the
  squares of those of $A$. For singular values this is false in general.
  If $A = U Sigma V^T$ is square, then
  $ A^2 = U Sigma V^T U Sigma V^T, $ <nonum-eq>
  and nothing simplifies in the middle, because $V^T U$ is in general
  not the identity. So the formula does not give an SVD of $A^2$.

  #example(title: "Singular values of a square", extra: true)[
    Let $A = mat(0, 1; 0, 0)$. Then $A^T A = diag(0, 1)$, so by
    @prop:svd-gram the singular values of $A$ are $1$ and $0$. But
    $A^2 = 0$, whose singular values are $0$ and $0$, not $1^2$ and
    $0^2$.
  ] <ex:svd-square-counterexample>

  #warning-box[
    In general, the singular values of $A^2$ are _not_ the squares of the
    singular values of $A$. This holds for some special classes of
    matrices, but not for all. In contrast, the singular values of
    $A^(-1)$ are always the reciprocals of those of $A$.
  ]

  === Symmetric matrices

  Let $A in RR^(n times n)$ be symmetric, and suppose that we already
  know a spectral decomposition $A = Q D Q^T$ (@thm:spectral), with $Q$
  orthogonal and $D = diag(d_1, dots, d_n)$. Can we get an SVD of $A$
  without new computations? The general method of @thm:svd-existence
  would diagonalize $A^T A = A^2$, but here there is a much shorter way.

  The spectral decomposition already has the right shape: two
  orthogonal matrices around a diagonal one. Two things may be wrong.
  The diagonal entries $d_i$ may be negative, while singular values must
  be non-negative, and they may not be sorted in non-increasing order.
  To fix the signs, we write $A$ as a sum of rank-one matrices, as in
  @eq:eigendecomposition and @eq:svd-expansion:
  $ A = sum_(i=1)^n d_i q_i q_i^T. $ <nonum-eq>
  If $d_i < 0$, we move the minus sign into the left vector:
  $d_i q_i q_i^T = abs(d_i) (-q_i) q_i^T$. So we set
  $ sigma_i = abs(d_i), quad
    u_i = cases(q_i & "if" d_i >= 0, -q_i & "if" d_i < 0), quad
    v_i = q_i. $ <nonum-eq>
  Then $A = sum_i sigma_i u_i v_i^T$. The vectors $u_i$ are orthonormal,
  because changing the sign of some columns of an orthogonal matrix
  gives again an orthogonal matrix. Finally, we sort the $sigma_i$ in
  non-increasing order and reorder the $u_i$ and the $v_i$ in the same
  way, which keeps both matrices orthogonal. The result is an SVD of $A$.

  #example(title: "SVD of a symmetric indefinite matrix", extra: true)[
    Let $A = mat(1, 2; 2, 1)$. Its eigenvalues are $3$ and $-1$, with
    unit eigenvectors $q_1 = [1, 1]^T \/ sqrt(2)$ and
    $q_2 = [1, -1]^T \/ sqrt(2)$, so
    $A = 3 q_1 q_1^T + (-1) q_2 q_2^T$. The recipe gives $sigma_1 = 3$,
    $u_1 = v_1 = q_1$, and $sigma_2 = 1$, $u_2 = -q_2$, $v_2 = q_2$:
    $ A = 1 / sqrt(2) mat(1, -1; 1, 1) mat(3, 0; 0, 1)
      1 / sqrt(2) mat(1, 1; 1, -1). $ <nonum-eq>
    One can check this by multiplying the three matrices. The singular
    values $3$ and $1$ are the absolute values of the eigenvalues $3$
    and $-1$.
  ] <ex:svd-symmetric>

  #proposition(title: "Singular values of a symmetric matrix")[
    Let $A in RR^(n times n)$ be symmetric. Then the singular values of
    $A$ are the absolute values of its eigenvalues, sorted in
    non-increasing order. In particular, if $A$ is symmetric positive
    semidefinite, its singular values coincide with its eigenvalues, and
    an SVD is given by its spectral decomposition, with the eigenvalues
    sorted in non-increasing order.
  ] <prop:svd-symmetric>

  #important-box[
    For a symmetric matrix, singular values are absolute values of
    eigenvalues. For an SPSD matrix, singular values and eigenvalues are
    the same numbers. For a general matrix, there is no such relation
    (@ex:svd-2x2).
  ]

  == The Geometry of the SVD <sec:svd-geometry>

  In @sec:la-linear-maps we saw a matrix as a linear transformation,
  which moves every vector $x$ to $A x$. A general linear map can be
  hard to picture. The SVD splits it into three steps, each of which is
  easy to picture. Since $A x = U (Sigma (V^T x))$, applying $A$ means
  applying, in this order, first $V^T$, then $Sigma$, then $U$. Note the
  order: the factor written on the right acts first.

  The first and the last steps are orthogonal matrices. By
  @thm:orthogonal-norm they preserve lengths and angles, so they are
  rotations, reflections, or combinations of the two (@ex:rotation,
  @ex:scaling-reflection). The middle step is the diagonal matrix
  $Sigma$, which stretches the $i$-th coordinate axis by the factor
  $sigma_i$ (and, if $m != n$, adds or removes coordinates). So every
  matrix acts as a rotation or reflection, followed by a stretching
  along the coordinate axes, followed by another rotation or
  reflection.

  To keep the picture simple, let $A in RR^(n times n)$ be square and
  invertible, and follow what happens to the unit sphere
  ${x : norm(x) = 1}$ of $RR^n$. The step $V^T$ maps it onto itself.
  The step $Sigma$ turns it into an ellipsoid with semi-axes of lengths
  $sigma_1, sigma_2, dots$ along the coordinate axes (in $RR^2$, an
  ellipse). The step $U$ rotates or reflects this ellipsoid. In the end,
  since $A v_i = sigma_i u_i$ (this is the equation $A V = U Sigma$,
  column by column), the image of the unit sphere is an ellipsoid whose
  semi-axes are the vectors $sigma_i u_i$: the left singular vectors
  give the directions of the axes, and the singular values give their
  lengths. The right singular vectors $v_i$ are the unit vectors that
  are sent onto these axes. @fig:svd-ellipse follows the three steps
  for the matrix of @ex:svd-2x2.

  #figure(diagram(length: 0.75cm, {
    import cetz.draw: *
    let r2 = calc.sqrt(2)
    let s = 0.25 // scale of the last two panels
    let (s1, s2) = (3 * calc.sqrt(5), calc.sqrt(5))
    let ax(h) = fig-axes((-h, -h), (h, h), labels: (none, none))
    let shape(a, b, ang) = group({
      rotate(ang)
      circle((0, 0), radius: (a, b), stroke: fig-colors.primary + 1pt,
        fill: fig-fill(fig-colors.primary))
    })
    let pair(p, q, l1, l2, a1, a2) = {
      fig-vector((0, 0), p, label: l1, color: fig-colors.secondary,
        label-anchor: a1)
      fig-vector((0, 0), q, label: l2, color: fig-colors.tertiary,
        label-anchor: a2)
    }
    let step(x, lab) = {
      line((x - 0.4, 0), (x + 0.4, 0), stroke: black + 0.6pt,
        mark: (end: "stealth"))
      content((x, 0), lab, anchor: "south")
    }
    // Unit circle with v_1, v_2.
    ax(1.4)
    shape(1, 1, 0deg)
    pair((1 / r2, 1 / r2), (1 / r2, -1 / r2), $v_1$, $v_2$,
      "south-west", "north-west")
    step(2.1, $V^T$)
    // After V^T: v_1, v_2 become e_1, e_2.
    group({
      translate((4.2, 0))
      ax(1.4)
      shape(1, 1, 0deg)
      pair((1, 0), (0, 1), $e_1$, $e_2$, "north-west", "south-west")
    })
    step(6.3, $Sigma$)
    // After Sigma: axis-aligned ellipse.
    group({
      translate((8.8, 0))
      ax(1.9)
      shape(s * s1, s * s2, 0deg)
      pair((s * s1, 0), (0, s * s2), $sigma_1 e_1$, $sigma_2 e_2$,
        "north-west", "south-west")
    })
    step(11.3, $U$)
    // After U: ellipse with semi-axes sigma_i u_i.
    group({
      translate((13.4, 0))
      ax(1.9)
      shape(s * s1, s * s2, calc.atan2(1, 3))
      pair((s * 3 / r2, s * 9 / r2), (s * 3 / r2, -s / r2),
        $sigma_1 u_1$, $sigma_2 u_2$, "west", "north-west")
    })
  }), caption: [The SVD of $A = mat(3, 0; 4, 5)$ (@ex:svd-2x2) as three
    steps, applied from left to right. $V^T$ turns the unit circle onto
    itself and sends $v_i$ to $e_i$; $Sigma$ stretches the axes by
    $sigma_1 = 3 sqrt(5)$ and $sigma_2 = sqrt(5)$; $U$ rotates the
    ellipse so that its semi-axes become $sigma_1 u_1$ and
    $sigma_2 u_2$. The last two panels are drawn at one quarter of the
    scale of the first two.]) <fig:svd-ellipse>

  #example(title: "The ellipse of a 2 by 2 matrix", extra: true)[
    For $A = mat(3, 0; 4, 5)$ of @ex:svd-2x2, the unit circle is mapped
    onto an ellipse. Its longest semi-axis is
    $sigma_1 u_1 = 3 sqrt(5) dot.op [1, 3]^T \/ sqrt(10)
    = (3 \/ sqrt(2)) [1, 3]^T$, of length $3 sqrt(5) approx 6.71$, and
    it is the image of $v_1 = [1, 1]^T \/ sqrt(2)$. Its shortest
    semi-axis is $sigma_2 u_2 = (1 \/ sqrt(2)) [3, -1]^T$, of length
    $sqrt(5) approx 2.24$, and it is the image of
    $v_2 = [1, -1]^T \/ sqrt(2)$. Indeed,
    $A v_1 = [3, 9]^T \/ sqrt(2)$ and $A v_2 = [3, -1]^T \/ sqrt(2)$.
  ] <ex:svd-ellipse>

  This picture explains why the largest singular value measures how
  much a matrix can stretch a vector, and why the singular vectors of
  the largest singular values point in the "important" directions of
  the map. Both facts are the basis of the next chapter, on matrix norms
  and low-rank approximation.

  #important-box[
    A square invertible matrix maps the unit sphere onto an ellipsoid
    (for a singular matrix, the ellipsoid is flattened in the directions
    of the zero singular values). The semi-axes are
    $sigma_1 u_1, sigma_2 u_2, dots$, and they are the images of the
    right singular vectors $v_1, v_2, dots$. In $A = U Sigma V^T$ the
    factors act from right to left: rotate or reflect, stretch, rotate
    or reflect.
  ]
]
