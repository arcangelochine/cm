#import "../lib.typ": *

#let chapter-abstract = [
  How large is a matrix, and how far apart are two matrices? This
  chapter answers with matrix norms. We define them, show how every
  vector norm induces a matrix norm, and study the two most important
  examples: the spectral norm, which equals the largest singular value,
  and the Frobenius norm, which equals the square root of the sum of the
  squared singular values. Both are invariant under orthogonal
  transformations. With these tools we solve the low-rank approximation
  problem: by the Eckart--Young theorem, the best approximation of rank
  at most $k$ is obtained by truncating the SVD after $k$ terms, and the
  error is given by the discarded singular values. We then use low-rank
  approximation to compress images and to read the structure hidden in
  a table of data, and we show that principal component analysis is
  nothing but the SVD of the centered data matrix.
]

#chapter(
  title: "Matrix Norms and Low-Rank Approximation",
  abstract: chapter-abstract,
  toc: true,
)[
  == Matrix Norms <sec:mn-matrix-norms>

  A vector norm (@def:vector-norm) measures the size of a vector, and
  the norm of a difference, $norm(x - y)$, measures how far apart two
  vectors are. We need the same tools for matrices. When we replace a
  matrix $A$ by a simpler matrix $B$, for instance one that is cheaper
  to store, we want to say how large the error $A - B$ is. When a matrix
  multiplies a vector that contains errors, we want to know by how much
  it can amplify them. Both questions need a notion of size of a matrix.

  Recall that a vector norm is non-negative and zero only at the zero
  vector, that it scales with the absolute value of a scalar factor, and
  that it satisfies the triangle inequality. A matrix norm has the same
  three properties, plus a fourth one that involves the matrix product,
  an operation that vectors do not have.

  #definition(title: "Matrix norm")[
    A _matrix norm_ is a function that assigns to every real matrix $A$
    a real number $norm(A)$, such that, for all matrices $A$ and $B$ of
    sizes for which the expressions make sense and for all
    $alpha in RR$:
    + (non-negativity) $norm(A) >= 0$, and $norm(A) = 0$ if and only if
      $A = 0$;
    + (homogeneity) $norm(alpha A) = abs(alpha) norm(A)$;
    + (triangle inequality) $norm(A + B) <= norm(A) + norm(B)$;
    + (submultiplicativity) $norm(A B) <= norm(A) norm(B)$.
  ] <def:matrix-norm>

  The fourth property says that the size of a product is at most the
  product of the sizes. Some books call a function with only the first
  three properties a matrix norm; all the norms in this book satisfy the
  fourth one too. We use the same double bars as for vectors. This is
  not ambiguous, because the argument tells us which norm is meant: in
  $norm(A v)$ the argument $A v$ is a vector, while in $norm(A)$ it is a
  matrix.

  === Induced norms

  There is a natural way to turn a vector norm into a matrix norm. A
  matrix $A$ maps a vector $v$ to the vector $A v$, and we can ask by
  which factor this map can stretch a vector, in the given vector norm.
  The largest such factor is the norm of $A$.

  #definition(title: "Induced matrix norm")[
    Let $norm(dot.op)$ be a vector norm. The matrix norm _induced_ by it
    is defined, for $A in RR^(m times n)$, by
    $ norm(A) = max_(v in RR^n, v != 0) norm(A v) / norm(v)
      = max_(norm(v) = 1) norm(A v). $ <eq:induced-norm>
  ] <def:induced-norm>

  The two expressions give the same number. Indeed, for $v != 0$ let
  $w = v \/ norm(v)$, a vector of norm one. By homogeneity of the vector
  norm, $norm(A v) \/ norm(v) = norm(A w)$. So the ratio takes exactly
  the same values on all nonzero vectors as $norm(A w)$ on unit vectors.
  In other words, the ratio does not depend on the length of $v$, only
  on its direction, and it is enough to look at unit vectors. (The
  maximum exists because $v |-> norm(A v)$ is a continuous function and
  the unit sphere is a closed and bounded set.)#extra

  An immediate consequence of the definition is that, for every vector
  $x$,
  $ norm(A x) <= norm(A) norm(x). $ <eq:norm-compatible>
  This inequality is the main reason why induced norms are useful: it
  bounds the size of the output of $A$ in terms of the size of the
  input.#extra

  #proposition(title: "Induced norms are matrix norms", extra: true)[
    Every induced norm @eq:induced-norm satisfies the four properties of
    @def:matrix-norm. Moreover, $norm(I) = 1$.
  ] <prop:induced-norm>

  #proof(extra: true)[
    We check the properties one by one, using unit vectors $v$.
    Non-negativity: $norm(A)$ is a maximum of non-negative numbers. If
    $norm(A) = 0$, then $A v = 0$ for every $v$, in particular
    $A e_j = 0$ for every $j$; since $A e_j$ is the $j$-th column of $A$,
    all columns are zero and $A = 0$. Homogeneity:
    $norm(alpha A v) = abs(alpha) norm(A v)$ for every $v$, so the
    maxima differ by the factor $abs(alpha)$. Triangle inequality: by the
    triangle inequality for vectors,
    $norm((A + B) v) <= norm(A v) + norm(B v) <= norm(A) + norm(B)$ for
    every unit vector $v$, so the maximum of the left-hand side is at
    most $norm(A) + norm(B)$. Submultiplicativity: by
    @eq:norm-compatible applied twice,
    $norm(A B x) <= norm(A) norm(B x) <= norm(A) norm(B) norm(x)$; we
    divide by $norm(x)$ and take the maximum over $x != 0$. Finally,
    $norm(I v) = norm(v)$ for every $v$, so $norm(I) = 1$.
  ]

  #important-box[
    The induced norm of $A$ is the largest factor by which $A$ can
    stretch a vector: $norm(A) = max_(norm(v) = 1) norm(A v)$. It always
    satisfies $norm(A x) <= norm(A) norm(x)$ and
    $norm(A B) <= norm(A) norm(B)$.#extra Not every matrix norm is induced by a
    vector norm; the Frobenius norm of @sec:mn-frobenius is an example.
  ]

  == The Spectral Norm <sec:mn-spectral>

  The most important induced norm comes from the most important vector
  norm, the Euclidean norm
  $norm(v)_2 = sqrt(v_1^2 + v_2^2 + dots.c + v_n^2)$.

  #definition(title: "Spectral norm")[
    The _spectral norm_ of $A in RR^(m times n)$ is the matrix norm
    induced by the Euclidean norm:
    $ norm(A)_2 = max_(v != 0) norm(A v)_2 / norm(v)_2. $ <nonum-eq>
  ] <def:spectral-norm>

  As it stands, this definition is not very practical: it asks for a
  maximum over infinitely many vectors. The SVD turns it into a simple
  formula. The geometric picture of @sec:svd-geometry already suggests
  the answer: the unit sphere is mapped onto an ellipsoid whose longest
  semi-axis has length $sigma_1$, so no unit vector can be stretched to
  a length larger than $sigma_1$.

  #theorem(title: "Spectral norm and singular values")[
    For every $A in RR^(m times n)$, $norm(A)_2 = sigma_1$, the largest
    singular value of $A$. The maximum in the definition is attained at
    $v = v_1$, the first right singular vector.
  ] <thm:spectral-norm>

  #proof[
    The idea is to remove the two orthogonal factors of the SVD, which
    do not change Euclidean norms, and to solve the problem for the
    diagonal matrix that remains. Let $A = U Sigma V^T$ be a full SVD,
    so that $U$ and $V$ are square orthogonal matrices. For $x != 0$,
    $ norm(A x)_2 / norm(x)_2 = norm(U Sigma V^T x)_2 / norm(x)_2
      = norm(Sigma V^T x)_2 / norm(x)_2, $ <nonum-eq>
    because multiplying the vector $Sigma V^T x$ by the orthogonal
    matrix $U$ does not change its Euclidean norm (@thm:orthogonal-norm).
    Now we change variable: let $z = V^T x$. Since $V$ is orthogonal,
    $x = V z$, so $x != 0$ if and only if $z != 0$, and
    $norm(x)_2 = norm(V z)_2 = norm(z)_2$, again by
    @thm:orthogonal-norm. As $x$ runs over all nonzero vectors of
    $RR^n$, $z$ does the same, so
    $ norm(A)_2 = max_(z != 0) norm(Sigma z)_2 / norm(z)_2. $ <nonum-eq>
    Note that this does not mean $norm(A)_2 = 1$: $Sigma$ is not
    orthogonal, and it does change norms. But it is diagonal, so it
    simply multiplies the $i$-th entry of $z$ by $sigma_i$. If $r$ is the
    number of nonzero singular values,
    $ norm(Sigma z)_2 / norm(z)_2
      = sqrt(sigma_1^2 z_1^2 + dots.c + sigma_r^2 z_r^2)
      / sqrt(z_1^2 + dots.c + z_n^2). $ <nonum-eq>
    This ratio does not change if $z$ is multiplied by a nonzero
    constant, so we may restrict to $norm(z)_2 = 1$, where the
    denominator is $1$. Since $sigma_i <= sigma_1$ for every $i$,
    $ sigma_1^2 z_1^2 + dots.c + sigma_r^2 z_r^2
      <= sigma_1^2 (z_1^2 + dots.c + z_n^2) = sigma_1^2, $ <nonum-eq>
    so the ratio is at most $sigma_1$. The value $sigma_1$ is attained at
    $z = e_1$, which corresponds to $x = V e_1 = v_1$. Hence
    $norm(A)_2 = sigma_1$.
  ]

  In other words, the spectral norm measures the largest stretching
  that $A$ applies to a vector, and this largest stretching happens in
  the direction of the first right singular vector, which is sent to
  $A v_1 = sigma_1 u_1$.

  #example(title: "Spectral norm of a 2 by 2 matrix", extra: true)[
    For $A = mat(3, 0; 4, 5)$ of @ex:svd-2x2, $norm(A)_2 = sigma_1 =
    3 sqrt(5) approx 6.71$. The canonical basis vectors are stretched
    less: $norm(A e_1)_2 = norm([3, 4]^T)_2 = 5$ and
    $norm(A e_2)_2 = norm([0, 5]^T)_2 = 5$. The largest stretching
    happens along $v_1 = [1, 1]^T \/ sqrt(2)$, a direction that is not
    visible in the entries of $A$. Note also that $norm(A)_2$ is not the
    largest eigenvalue of $A$, which is $5$.
  ] <ex:spectral-norm>

  The theorem has several useful consequences. The first is that
  orthogonal transformations on either side do not change the spectral
  norm.

  #corollary(title: "Unitary invariance of the spectral norm")[
    Let $A in RR^(m times n)$, and let $Q_1 in RR^(m times m)$ and
    $Q_2 in RR^(n times n)$ be orthogonal. Then
    $norm(Q_1 A Q_2)_2 = norm(A)_2$.
  ] <cor:spectral-unitary-invariance>

  #proof(extra: true)[
    If $A = U Sigma V^T$ is an SVD, then
    $Q_1 A Q_2 = (Q_1 U) Sigma (Q_2^T V)^T$. The matrices $Q_1 U$ and
    $Q_2^T V$ are orthogonal, as products of orthogonal matrices
    (@prop:orthogonal-product), so this is an SVD of $Q_1 A Q_2$ with
    the same $Sigma$. The two matrices have the same singular values,
    hence the same largest one.
  ]

  A norm with this property is called _unitarily invariant_ (the name
  comes from the complex case, where orthogonal matrices are replaced
  by unitary ones). Two more consequences follow by combining
  @thm:spectral-norm with earlier results. If $A in RR^(n times n)$ is
  invertible, then by @prop:svd-inverse the largest singular value of
  $A^(-1)$ is $1 \/ sigma_n$, so
  $ norm(A^(-1))_2 = 1 / sigma_n. #extra $ <eq:spectral-norm-inverse>
  If $A$ is symmetric, then by @prop:svd-symmetric
  $norm(A)_2 = max_i abs(lambda_i)$, the largest absolute value of an
  eigenvalue.#extra

  #warning-box[
    The spectral norm is the largest _singular value_, not the largest
    eigenvalue. The two agree (in absolute value) for symmetric
    matrices, but not in general: in @ex:spectral-norm the largest
    eigenvalue is $5$, while $norm(A)_2 approx 6.71$.
  ]

  == The Frobenius Norm <sec:mn-frobenius>

  A second very common matrix norm is defined directly from the
  entries.

  #definition(title: "Frobenius norm")[
    The _Frobenius norm_ of $A in RR^(m times n)$ is
    $ norm(A)_F = sqrt(sum_(i=1)^m sum_(j=1)^n a_(i j)^2). $ <nonum-eq>
  ] <def:frobenius-norm>

  This formula looks familiar: it is the square root of the sum of the
  squares of all the entries. If we reshape $A$ into one long vector of
  length $m n$, for instance by stacking its columns, then $norm(A)_F$
  is the Euclidean norm of that vector. It is important not to confuse
  the two "Euclidean" matrix norms: the Frobenius norm is the Euclidean
  norm of the entries, while the spectral norm is the norm _induced_ by
  the Euclidean norm of vectors. They are different. For example,
  $norm(I_n)_F = sqrt(n)$, while every induced norm gives $norm(I_n) =
  1$ (@prop:induced-norm). So for $n >= 2$ the Frobenius norm is not
  induced by any vector norm.#extra

  Since the Frobenius norm is a Euclidean norm of the entries, it
  inherits non-negativity, homogeneity and the triangle inequality. It
  is also submultiplicative. To see this, let $A in RR^(m times n)$ have
  rows $r_1^T, dots, r_m^T$ and let $B in RR^(n times p)$ have columns
  $b_1, dots, b_p$. The entry $(i, j)$ of $A B$ is $r_i^T b_j$, so by the
  Cauchy--Schwarz inequality (@thm:cauchy-schwarz),
  $(r_i^T b_j)^2 <= norm(r_i)_2^2 norm(b_j)_2^2$. Summing over all $i$
  and $j$,
  $ norm(A B)_F^2 <= (sum_(i=1)^m norm(r_i)_2^2)
    (sum_(j=1)^p norm(b_j)_2^2) = norm(A)_F^2 norm(B)_F^2. $ <nonum-eq>
  So the Frobenius norm is a matrix norm in the sense of
  @def:matrix-norm.#extra

  === The Frobenius norm and the trace

  The _trace_ of a square matrix is the sum of its diagonal entries:
  $tr(M) = m_(1 1) + m_(2 2) + dots.c + m_(n n)$. The Frobenius norm can
  be written with the trace:
  $ norm(A)_F^2 = tr(A^T A). $ <eq:frobenius-trace>
  Indeed, the diagonal entry $j$ of $A^T A$ is $a_j^T a_j =
  norm(a_j)_2^2$, where $a_j$ is the $j$-th column of $A$
  (@eq:gram-entries). Summing over $j$ adds up the squares of all the
  entries of $A$, column by column.#extra

  To compute $tr(A^T A)$ from the SVD we need one property of the
  trace.

  #proposition(title: "Cyclic property of the trace")[
    If $X in RR^(m times n)$ and $Y in RR^(n times m)$, then
    $tr(X Y) = tr(Y X)$. Consequently, for matrices $A$, $B$, $C$ whose
    sizes allow the products,
    $ tr(A B C) = tr(B C A) = tr(C A B). $ <nonum-eq>
  ] <prop:trace-cyclic>

  #proof(extra: true)[
    The diagonal entry $i$ of $X Y$ is $sum_(j=1)^n x_(i j) y_(j i)$, so
    $ tr(X Y) = sum_(i=1)^m sum_(j=1)^n x_(i j) y_(j i). $ <nonum-eq>
    The diagonal entry $j$ of $Y X$ is $sum_(i=1)^m y_(j i) x_(i j)$, and
    summing over $j$ gives the same double sum. For three matrices, we
    apply the first statement with $X = A$ and $Y = B C$, which gives
    $tr(A (B C)) = tr((B C) A)$; then with $X = A B$ and $Y = C$, which
    gives $tr((A B) C) = tr(C (A B))$.
  ]

  The products can be rotated cyclically, moving the first factor to
  the end, without changing the trace. This does not mean that the
  matrices themselves are equal: in general $A B C != B C A$, and the two
  products may not even have the same size. Only their traces agree.

  #theorem(title: "Frobenius norm and singular values")[
    Let $A in RR^(m times n)$ have nonzero singular values
    $sigma_1, dots, sigma_r$. Then
    $ norm(A)_F = sqrt(sigma_1^2 + sigma_2^2 + dots.c + sigma_r^2).
    $ <eq:frobenius-svd>
  ] <thm:frobenius-svd>

  #proof[
    Let $A = U Sigma V^T$ be an SVD. Then $A^T = V Sigma^T U^T$ and, since
    $U^T U = I$,
    $ A^T A = V Sigma^T U^T U Sigma V^T = V Sigma^T Sigma V^T. $ <nonum-eq>
    By @eq:frobenius-trace and the cyclic property
    (@prop:trace-cyclic), moving $V$ from the front to the end,
    $ norm(A)_F^2 = tr(V Sigma^T Sigma V^T)
      = tr(Sigma^T Sigma V^T V) = tr(Sigma^T Sigma), $ <nonum-eq>
    because $V^T V = I$. Finally, $Sigma^T Sigma in RR^(n times n)$ is
    diagonal with entries $sigma_1^2, dots, sigma_r^2$ followed by
    zeros, so its trace is $sigma_1^2 + dots.c + sigma_r^2$.
  ]

  We now have three equivalent expressions for the Frobenius norm: the
  sum of the squares of the entries, the trace of $A^T A$, and the sum
  of the squares of the singular values. Each one is the most
  convenient in some situation. The last one shows, exactly as for the
  spectral norm, that the Frobenius norm is unitarily invariant:
  $norm(Q_1 A Q_2)_F = norm(A)_F$ for orthogonal $Q_1$ and $Q_2$,
  because $Q_1 A Q_2$ has the same singular values as $A$ (proof of
  @cor:spectral-unitary-invariance).#extra

  Comparing @eq:frobenius-svd with @thm:spectral-norm also shows how the
  two norms are related. Since $sigma_1^2 <= sigma_1^2 + dots.c +
  sigma_r^2 <= r sigma_1^2$,
  $ norm(A)_2 <= norm(A)_F <= sqrt(r) norm(A)_2, quad r = rank(A).
  $ <eq:spectral-frobenius>
  So the two norms are never very different for a matrix of small rank,
  and they coincide for a matrix of rank one.#extra

  #example(title: "Three ways to compute a Frobenius norm", extra: true)[
    For $A = mat(3, 0; 4, 5)$ of @ex:svd-2x2, the entries give
    $norm(A)_F = sqrt(9 + 0 + 16 + 25) = sqrt(50) approx 7.07$. The trace
    gives the same: $A^T A = mat(25, 20; 20, 25)$ has trace $50$. The
    singular values $sigma_1 = 3 sqrt(5)$ and $sigma_2 = sqrt(5)$ give
    $sigma_1^2 + sigma_2^2 = 45 + 5 = 50$ once more. As predicted by
    @eq:spectral-frobenius, $norm(A)_2 approx 6.71 <= 7.07 <=
    sqrt(2) dot.op 6.71$.
  ] <ex:frobenius-norm>

  #important-box[
    For every matrix, $norm(A)_2 = sigma_1$ and
    $norm(A)_F = sqrt(sigma_1^2 + dots.c + sigma_r^2)$. The Frobenius
    norm is the Euclidean norm of the entries, $norm(A)_F^2 =
    tr(A^T A)$, but it is not the norm induced by the Euclidean norm of
    vectors: that is the spectral norm. Both norms are unitarily
    invariant.
  ]

  == Low-Rank Approximation <sec:mn-low-rank>

  Large matrices are expensive to store and to multiply. Often,
  however, a large matrix is close to a matrix of much smaller rank, and
  a matrix of rank $k$ can be stored as a product of thin factors with
  only about $k (m + n)$ numbers instead of $m n$. Low rank also reveals
  structure: it means that the columns of the matrix are, up to a small
  error, combinations of only $k$ vectors. This leads to the following
  problem.

  _Low-rank approximation problem._ Given $A in RR^(m times n)$ of rank
  $r$ and a target rank $k < r$, find a matrix $B in RR^(m times n)$ with
  $rank(B) <= k$ that minimizes the error $norm(A - B)$, measured in the
  spectral or in the Frobenius norm:
  $ min_(B in RR^(m times n), thin rank(B) <= k) norm(A - B).
  $ <eq:low-rank-problem>
  The matrix $B$ must have the same size as $A$, since we subtract it
  from $A$.

  To get a feeling for the problem, take
  $ A = mat(1, 2; 3, 4), $ <nonum-eq>
  which has rank $2$ (its columns are not multiples of each other), and
  look for a matrix $B$ of rank one that is close to $A$ in the
  Frobenius norm. A natural guess is to change one entry so that the
  second row becomes a multiple of the first. For example,
  $B = mat(1.5, 2; 3, 4)$ has second row equal to twice the first, so
  it has rank one, and $norm(A - B)_F = 0.5$. Is this the best
  possible? Guessing will not tell us. The SVD gives the complete
  answer.

  #definition(title: "Truncated SVD")[
    Let $A in RR^(m times n)$ have rank $r$ and SVD
    $A = sum_(i=1)^r sigma_i u_i v_i^T$ (@eq:svd-expansion). For
    $k <= r$, the _truncated SVD_ of $A$ of rank $k$ is
    $ A_k = sum_(i=1)^k sigma_i u_i v_i^T
      = U_k Sigma_k V_k^T, $ <eq:truncated-svd>
    where $U_k = [u_1, dots, u_k]$, $Sigma_k = diag(sigma_1, dots,
    sigma_k)$ and $V_k = [v_1, dots, v_k]$.
  ] <def:truncated-svd>

  In words, $A_k$ keeps the first $k$ columns of $U$, the leading
  $k times k$ block of $Sigma$ and the first $k$ rows of $V^T$
  (@fig:truncated-svd). It is a
  thin SVD in the sense of @eq:svd-compact, so $A_k$ has exactly $k$
  nonzero singular values and $rank(A_k) = k$ by @thm:svd-subspaces. Be
  careful with the two indices: the full sum for $A$ goes up to the rank
  $r$ of $A$, the truncated sum up to the target rank $k$.

  #figure(diagram(length: 0.4cm, {
    import cetz.draw: *
    let (m, n, k) = (6, 4, 2)
    let dash = (paint: black, dash: "dashed", thickness: 0.5pt)
    let solid = black + 0.8pt
    content((-0.4, -m / 2), $A_k =$, anchor: "east")
    // U: m x m, first k columns kept.
    rect((0, 0), (m, -m), stroke: dash)
    rect((0, 0), (k, -m), fill: fig-fill(fig-colors.primary),
      stroke: solid)
    content((k / 2, 0), $U_k$, anchor: "south")
    // Sigma: m x n, leading k x k block kept, zero part shaded.
    let x = m + 0.6
    rect((x, -n), (x + n, -m), fill: fig-fill(fig-colors.muted),
      stroke: none)
    rect((x, 0), (x + n, -m), stroke: dash)
    line((x + k, -k), (x + n - 0.2, -n + 0.2),
      stroke: fig-colors.muted + 1.5pt)
    rect((x, 0), (x + k, -k), fill: fig-fill(fig-colors.secondary),
      stroke: solid)
    line((x + 0.2, -0.2), (x + k - 0.2, -k + 0.2),
      stroke: fig-colors.secondary + 1.5pt)
    content((x + k / 2, 0), $Sigma_k$, anchor: "south")
    // V^T: n x n, first k rows kept.
    let x = x + n + 0.6
    rect((x, 0), (x + n, -n), stroke: dash)
    rect((x, 0), (x + n, -k), fill: fig-fill(fig-colors.tertiary),
      stroke: solid)
    content((x + n / 2, 0), $V_k^T$, anchor: "south")
  }), caption: [The truncated SVD inside the full SVD of a $6 times 4$
    matrix, for $k = 2$. Only the solid blocks are kept: the first $k$
    columns of $U$, the leading $k times k$ block of $Sigma$ and the
    first $k$ rows of $V^T$. Everything inside the dashed outlines is
    dropped, including $sigma_3, sigma_4$ (gray diagonal).])
    <fig:truncated-svd>

  #theorem(title: "Eckart--Young")[
    Let $A in RR^(m times n)$ have rank $r$ and singular values
    $sigma_1 >= dots.c >= sigma_r > 0$, let $k < r$, and let $A_k$ be its
    truncated SVD of rank $k$. Then $A_k$ is a solution of the low-rank
    approximation problem @eq:low-rank-problem, both in the spectral and
    in the Frobenius norm: for every $B in RR^(m times n)$ with
    $rank(B) <= k$,
    $ norm(A - B)_2 >= norm(A - A_k)_2 = sigma_(k+1), $ <nonum-eq>
    $ norm(A - B)_F >= norm(A - A_k)_F
      = sqrt(sigma_(k+1)^2 + dots.c + sigma_r^2). $ <nonum-eq>
  ] <thm:eckart-young>

  Before the proof, let us see where the values of the errors come
  from. Subtracting the first $k$ terms from the expansion of $A$ leaves
  the remaining ones:
  $ A - A_k = sigma_(k+1) u_(k+1) v_(k+1)^T + dots.c
    + sigma_r u_r v_r^T
    = [u_(k+1), dots, u_r] diag(sigma_(k+1), dots, sigma_r)
    [v_(k+1), dots, v_r]^T. $ <eq:low-rank-error>
  The right-hand side is a thin SVD of $A - A_k$: the two outer factors
  have orthonormal columns, and the middle factor is diagonal with
  sorted positive entries. So the singular values of $A - A_k$ are
  $sigma_(k+1), dots, sigma_r$. By @thm:spectral-norm its spectral norm
  is the largest of them, $sigma_(k+1)$, and by @thm:frobenius-svd its
  Frobenius norm is the square root of the sum of their squares.

  #proof(extra: true)[
    We prove optimality in the spectral norm. The idea is to find a
    unit vector $x$ that $B$ sends to zero but that $A$ stretches by at
    least $sigma_(k+1)$; then $(A - B) x = A x$ is long, and so
    $A - B$ has a large norm.

    Let $B$ have rank at most $k$. By @thm:svd-subspaces, $ker(B)$ is
    spanned by $n - rank(B) >= n - k$ orthonormal right singular vectors
    of $B$, so $dim ker(B) >= n - k$. Let $W = span(v_1, dots, v_(k+1))$,
    a subspace of dimension $k + 1$. The two subspaces have a nonzero
    vector in common. Indeed, if their only common vector were $0$, then
    a basis of $ker(B)$ together with $v_1, dots, v_(k+1)$ would be a
    set of at least $(n - k) + (k + 1) = n + 1$ linearly independent
    vectors in $RR^n$, which is impossible (@def:dimension). So we can
    pick $x in ker(B) inter W$ with $norm(x)_2 = 1$.

    Since $x in W$, we can write $x = c_1 v_1 + dots.c + c_(k+1) v_(k+1)$
    with $c_i = v_i^T x$, and $c_1^2 + dots.c + c_(k+1)^2 = norm(x)_2^2 =
    1$ because the $v_i$ are orthonormal. Using $A v_i = sigma_i u_i$,
    $ A x = c_1 sigma_1 u_1 + dots.c + c_(k+1) sigma_(k+1) u_(k+1). $ <nonum-eq>
    The $u_i$ are orthonormal too, so by Pythagoras
    $ norm(A x)_2^2 = sum_(i=1)^(k+1) sigma_i^2 c_i^2
      >= sigma_(k+1)^2 sum_(i=1)^(k+1) c_i^2 = sigma_(k+1)^2, $ <nonum-eq>
    where we used $sigma_i >= sigma_(k+1)$ for $i <= k + 1$. Since
    $B x = 0$, we get $(A - B) x = A x$, and by @eq:norm-compatible
    $ norm(A - B)_2 >= norm((A - B) x)_2 = norm(A x)_2 >= sigma_(k+1)
      = norm(A - A_k)_2. $ <nonum-eq>

    The proof for the Frobenius norm requires inequalities between the
    singular values of a sum of matrices that we do not develop here, so
    we omit it. The result is plausible: $A_k$ keeps the $k$ terms of the
    expansion with the largest weights, and the squared error is the sum
    of the squares of the weights that are thrown away.
  ]

  #remark(title: "Other norms and uniqueness")[
    The conclusion of the Eckart--Young theorem holds for every
    unitarily invariant matrix norm, not only for the spectral and
    Frobenius norms (this extension is due to Mirsky). It does not hold
    for all matrix norms. Also, the best approximation is not always
    unique, which is why we said that $A_k$ is _a_ solution. For
    example, if $sigma_k = sigma_(k+1)$, the singular vectors are not
    unique, and different choices give different matrices $A_k$ with
    the same error.#extra
  ]

  #example(title: "Best rank-one approximation of a 2 by 2 matrix")[
    Let $A = mat(1, 2; 3, 4)$ as above. A computer gives the singular
    values $sigma_1 approx 5.465$ and $sigma_2 approx 0.366$, and
    $ A_1 = sigma_1 u_1 v_1^T approx mat(1.274, 1.807; 2.879, 4.085).
    $ <nonum-eq>
    By the Eckart--Young theorem, the error is $norm(A - A_1)_F =
    norm(A - A_1)_2 = sigma_2 approx 0.366$ (with only one discarded
    singular value, the two norms agree), and no matrix of rank one does
    better. The guess $B = mat(1.5, 2; 3, 4)$, with error $0.5$, was
    good but not optimal. Note how the best approximation spreads the
    error over all four entries, instead of concentrating it in one.
  ] <ex:low-rank-2x2>

  How good is a low-rank approximation? The answer depends on the
  singular values. The relative error in the spectral norm is
  $ norm(A - A_k)_2 / norm(A)_2 = sigma_(k+1) / sigma_1. $ <nonum-eq>
  If $sigma_(k+1)$ is much smaller than $sigma_1$, then $A_k$ is a good
  approximation; if the singular values decay slowly, no matrix of rank
  $k$ is close to $A$, and approximating, say, a matrix of rank $100$
  by one of rank $2$ may give a useless result. What "much smaller"
  means depends on the application: on how much error can be tolerated.

  #important-box[
    By the Eckart--Young theorem, the best approximation of rank at most
    $k$, in the spectral and in the Frobenius norm, is the truncated SVD
    $A_k = sum_(i=1)^k sigma_i u_i v_i^T$. The errors are
    $norm(A - A_k)_2 = sigma_(k+1)$ and $norm(A - A_k)_F =
    sqrt(sigma_(k+1)^2 + dots.c + sigma_r^2)$. So the singular values
    tell in advance how well a matrix can be approximated by one of low
    rank.
  ]

  == Applications of Low-Rank Approximation <sec:mn-applications>

  === Image compression

  A grayscale image of $m times n$ pixels can be seen as a matrix
  $A in RR^(m times n)$, whose entry $a_(i j)$ is the brightness of pixel
  $(i, j)$. A color image is made of three such matrices, one for each
  of the red, green and blue channels, which can be treated separately.
  Storing $A$ requires $m n$ numbers. Storing the truncated SVD $A_k$
  requires only the factors $U_k$, $Sigma_k$ and $V_k$, that is
  $k (m + n + 1)$ numbers; whenever the image is needed, the factors
  are multiplied out. For an image of $600 times 402$ pixels, the
  original needs $241 thin 200$ numbers, while $A_30$ needs
  $30 dot.op 1003 = 30 thin 090$, about 12.5% of the original.#extra

  This works because the singular values of a typical image are very
  large at first and then decay quickly. The choice of $k$ is a
  trade-off. With $k = 1$ the image is unrecognizable; with $k$ around
  $10$ the main shapes appear; with a few tens of terms the
  approximation is hard to distinguish from the original by eye. On
  the other hand, if $k$ is too large there is little compression: the
  storage $k (m + n + 1)$ is smaller than $m n$ only if
  $k < m n \/ (m + n + 1)$. Images with simple geometric content, made
  of a few large regions, have faster decaying singular values and can
  be compressed with smaller $k$ than detailed photographs. In $A_k$,
  almost every pixel has a small error; the truncated SVD is the choice
  that minimizes the sum of the squares of these errors
  (@thm:eckart-young). This example is mainly didactic: practical image
  formats use other compression methods.

  // FIGURE SUGGESTION: a grayscale photograph and its approximations of
  // rank 1, 2, 10 and 30, next to a semilogarithmic plot of its singular
  // values.

  === Reading the structure of a data matrix

  A low-rank approximation can also reveal the structure of a table of
  data. Consider four students who took three tests, A, B and C, with
  the following scores. Each row is a student and each column is a test.
  $ M = mat(90, 85, 54; 55, 52, 33; 85, 81, 51; 80, 76, 30). $ <nonum-eq>
  Suppose that $M$ has a good rank-one approximation, $M approx x y^T$
  with $x in RR^4$ and $y in RR^3$. Then
  $ M approx mat(x_1 y_1, x_1 y_2, x_1 y_3;
    x_2 y_1, x_2 y_2, x_2 y_3;
    x_3 y_1, x_3 y_2, x_3 y_3;
    x_4 y_1, x_4 y_2, x_4 y_3), $ <nonum-eq>
  that is, the score of student $i$ in test $j$ is approximately
  $x_i y_j$. All rows of $x y^T$ are multiples of $y^T$, and all columns
  are multiples of $x$. This suggests an interpretation. The number
  $x_i$ measures how well student $i$ performs in general: a stronger
  student has larger scores in every test. The number $y_j$ measures
  how easy test $j$ is: a harder test lowers the scores of every
  student by the same factor, so it has a smaller $y_j$. The model says
  that a score is the product of the ability of the student and the
  easiness of the test.

  #example(title: "Rank-one analysis of test scores")[
    For the matrix $M$ above, a computer gives the singular values
    $sigma_1 approx 233.05$, $sigma_2 approx 14.46$ and
    $sigma_3 approx 0.40$. The relative error of the best rank-one
    approximation is $sigma_2 \/ sigma_1 approx 0.062$, so a rank-one
    model explains the data well. The first singular vectors, with
    both signs changed so that their entries are positive (this does
    not change $sigma_1 u_1 v_1^T$), are
    $ u_1 approx vec(0.579, 0.354, 0.549, 0.488), quad
      v_1 approx vec(0.675, 0.640, 0.367). $ <nonum-eq>
    We can take $x = sigma_1 u_1$ and $y = v_1$. The smallest entry of
    $u_1$ belongs to student 2, the weakest student; the smallest entry
    of $v_1$ belongs to test C, the hardest test. The residual is
    $ M - sigma_1 u_1 v_1^T approx mat(-1.1, -1.4, 4.4;
      -0.7, -0.8, 2.7; -1.3, -0.9, 4.0; 3.3, 3.3, -11.7). $ <nonum-eq>
    Most entries are small compared with the scores, but the entry of
    student 4 in test C stands out: it is large and negative. Student 4
    scored much less in test C than the model predicts from the other
    results, perhaps because of illness or another accident. The
    unusual entry also pulls the approximation a little, which explains
    the moderate residuals in row 4 and in column 3.
  ] <ex:test-scores>

  The sign of a large residual matters. A large positive residual means
  that the observed value is much higher than the model predicts: the
  student did unexpectedly well, which may deserve a closer look. A
  large negative residual means that the student underperformed with
  respect to what was expected. In both cases, the residual of a good
  low-rank approximation points at the outliers of the data.

  With a rank-two approximation, $M approx x y^T + w z^T$, the
  interpretation becomes richer but more subtle. For instance, if the
  course has two main topics, $x$ and $w$ could measure the skills of
  the students in each topic, and $y$ and $z$ how much each test
  depends on each topic. This is a very basic form of data analysis,
  and it rests entirely on the truncated SVD.

  == Principal Component Analysis <sec:mn-pca>

  Principal component analysis (PCA) is a classical method to find the
  most important directions in a cloud of data points. It is usually
  presented with the covariance matrix, but it is in fact an SVD.

  Suppose we have $n$ data points $x_1, dots, x_n in RR^m$, for instance
  $n$ samples with $m$ features each, and collect them as the columns of
  a matrix $X = [x_1, dots, x_n] in RR^(m times n)$. Their mean is
  $mu = (1 \/ n) sum_(i=1)^n x_i$. The first step is to _center_ the
  data, that is, to subtract the mean from every point:
  $ hat(x)_i = x_i - mu, quad hat(A) = [hat(x)_1, dots, hat(x)_n]
    in RR^(m times n). $ <nonum-eq>
  The centered points have mean zero: every row of $hat(A)$ sums to zero.
  Geometrically, we have moved the origin to the center of the cloud.
  The _sample covariance matrix_ of the data is
  $ C = 1 / (n - 1) hat(A) hat(A)^T in RR^(m times m), $ <eq:covariance>
  whose entry $(j, l)$ measures how features $j$ and $l$ vary together.

  #definition(title: "Principal components")[
    Let $hat(A) in RR^(m times n)$ be the centered data matrix and let
    $hat(A) = U Sigma V^T$ be an SVD. The left singular vectors
    $u_1, u_2, dots$ are the _principal components_ of the data: $u_1$ is
    the first principal component, $u_2$ the second, and so on.
  ] <def:principal-components>

  Why are these directions important? The _variance_ of the data along
  a unit direction $w in RR^m$ is the mean square of the coordinates
  $w^T hat(x)_i$ of the centered points along $w$:
  $ 1 / (n - 1) sum_(i=1)^n (w^T hat(x)_i)^2
    = 1 / (n - 1) norm(hat(A)^T w)_2^2 = w^T C w, $ <nonum-eq>
  because the entries of $hat(A)^T w$ are exactly the numbers
  $w^T hat(x)_i$. Since $hat(A)^T = V Sigma^T U^T$ is an SVD of
  $hat(A)^T$, its largest singular value is $sigma_1$ and its first
  right singular vector is $u_1$. By @thm:spectral-norm, the maximum of
  $norm(hat(A)^T w)_2$ over unit vectors $w$ is $sigma_1$, attained at
  $w = u_1$.#extra

  #proposition(title: "Principal components and variance", extra: true)[
    The first principal component $u_1$ is the unit direction along
    which the centered data have the largest variance, and this variance
    is $sigma_1^2 \/ (n - 1)$. More generally, $C = U (Sigma Sigma^T \/
    (n - 1)) U^T$, so the principal components are the eigenvectors of
    the covariance matrix $C$, and the variance along $u_i$ is the
    eigenvalue $sigma_i^2 \/ (n - 1)$.
  ] <prop:pca-variance>

  #proof(extra: true)[
    The first statement was proved just above. For the second, we
    substitute the SVD into @eq:covariance:
    $hat(A) hat(A)^T = U Sigma V^T V Sigma^T U^T = U Sigma Sigma^T U^T$,
    where $Sigma Sigma^T in RR^(m times m)$ is diagonal with entries
    $sigma_i^2$ (and zeros). This is a spectral decomposition of $C$
    (@thm:spectral), with eigenvectors $u_i$ and eigenvalues
    $sigma_i^2 \/ (n - 1)$. Finally, $u_i^T C u_i = sigma_i^2 \/ (n - 1)$
    is the variance along $u_i$.
  ]

  The geometric picture of @sec:svd-geometry helps. The data cloud is
  often shaped like an elongated ellipsoid: long in a few directions and
  thin in all the others. The principal components are the axes of this
  ellipsoid, sorted from the longest to the shortest, and the singular
  values measure their lengths. In PCA we keep only the first $k$
  principal components, the most important ones, and describe each
  point by its $k$ coordinates $u_1^T hat(x)_i, dots, u_k^T hat(x)_i$
  instead of its $m$ original entries. The points rebuilt from these
  coordinates, $U_k U_k^T hat(x)_i$, form the matrix $U_k U_k^T hat(A)
  = hat(A)_k$, the truncated SVD of $hat(A)$.#extra So, by the Eckart--Young
  theorem, the total squared error of this reduction, $norm(hat(A) -
  hat(A)_k)_F^2 = sigma_(k+1)^2 + dots.c + sigma_r^2$, is the smallest
  possible among all ways of representing the data in a $k$-dimensional
  subspace through the origin.#extra

  #example(title: "PCA in the plane", extra: true)[
    Consider the four points $(1, 2)$, $(2, 3)$, $(3, 5)$ and $(4, 6)$ of
    $RR^2$. Their mean is $mu = (2.5, 4)$, and the centered data matrix
    is
    $ hat(A) = mat(-1.5, -0.5, 0.5, 1.5; -2, -1, 1, 2). $ <nonum-eq>
    Its singular values are $sigma_1 approx 3.864$ and
    $sigma_2 approx 0.259$, and the principal components are (up to
    sign) $u_1 approx [0.576, 0.817]^T$ and
    $u_2 approx [-0.817, 0.576]^T$. The variance along $u_1$ is
    $sigma_1^2 \/ 3 approx 4.978$, the variance along $u_2$ is
    $sigma_2^2 \/ 3 approx 0.022$. The total variance, the trace of
    $C = mat(1.667, 2.333; 2.333, 3.333)$, is $5$, so the first principal
    component alone accounts for about 99.6% of it. In practice, these
    points lie almost on a line through $mu$ with direction $u_1$, and
    one coordinate per point, $u_1^T hat(x)_i approx -2.50, -1.10,
    1.10, 2.50$, describes them almost perfectly (@fig:pca-plane).
  ] <ex:pca-plane>

  #figure(diagram(length: 0.75cm, {
    import cetz.draw: *
    let c = (2.5, 4) // the mean mu
    let u1 = (0.576, 0.817)
    let u2 = (-0.817, 0.576)
    let at(t, u) = (c.at(0) + t * u.at(0), c.at(1) + t * u.at(1))
    fig-axes((-0.3, -0.3), (5.2, 7.2), ticks: true)
    line(at(-3.3, u1), at(3.6, u1),
      stroke: (paint: fig-colors.muted, dash: "dashed"))
    // Ellipse with semi-axes sigma_i / sqrt(3) along u_1, u_2.
    group({
      translate(c)
      rotate(calc.atan2(u1.at(0), u1.at(1)))
      circle((0, 0), radius: (2.231, 0.149), stroke: none,
        fill: fig-fill(fig-colors.secondary))
    })
    for p in ((1, 2), (2, 3), (3, 5), (4, 6)) {
      fig-point(p, color: fig-colors.primary)
    }
    fig-vector(c, at(1, u1), color: fig-colors.secondary)
    let q = at(0.6, u1)
    content((q.at(0) + 0.4, q.at(1) - 0.3),
      text(fill: fig-colors.secondary, $u_1$))
    fig-vector(c, at(1, u2), label: $u_2$, color: fig-colors.tertiary,
      label-anchor: "south-east")
    fig-point(c, label: $mu$, label-anchor: "north-west")
  }), caption: [The four points of @ex:pca-plane, their mean $mu$ and
    the principal components $u_1, u_2$ drawn from $mu$. The points lie
    almost on the dashed line through $mu$ along $u_1$; the shaded
    ellipse has semi-axes of length $sigma_1 \/ sqrt(3) approx 2.23$
    along $u_1$ and $sigma_2 \/ sqrt(3) approx 0.15$ along $u_2$ (the
    standard deviations).]) <fig:pca-plane>

  #important-box[
    Principal component analysis is the SVD of the centered data matrix
    $hat(A)$ (data points as columns). The principal components are the
    left singular vectors $u_i$; they are the eigenvectors of the
    covariance matrix $C = hat(A) hat(A)^T \/ (n - 1)$, and the variance
    of the data along $u_i$ is $sigma_i^2 \/ (n - 1)$. Keeping the first
    $k$ components is the same as replacing $hat(A)$ by its truncated SVD
    $hat(A)_k$, which by the Eckart--Young theorem loses as little as
    possible.
  ]
]
