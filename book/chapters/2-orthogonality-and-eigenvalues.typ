#import "../lib.typ": *

#let chapter-abstract = [
  This chapter introduces two families of matrices that are especially
  easy to work with, and the tools to recognize them. Orthogonal matrices
  have orthonormal columns; geometrically they rotate or reflect space and
  never change the length of a vector. Rectangular matrices with
  orthonormal columns keep some of these properties but not all, and the
  difference is a common trap. We then recall eigenvalues and
  eigenvectors, the directions that a matrix only stretches, and the
  diagonalization of a matrix, which makes powers and polynomials of a
  matrix easy to understand. Not every matrix behaves well (eigenvectors
  may be missing), but symmetric matrices do: the spectral theorem says
  that they have real eigenvalues and an orthonormal basis of
  eigenvectors. From it we derive bounds on quadratic forms and the two
  characterizations of symmetric positive definite matrices, which are
  central in both linear algebra and optimization.
]

#chapter(
  title: "Orthogonality and Eigenvalues",
  abstract: chapter-abstract,
  toc: true,
)[
  == Orthogonal Vectors and Orthogonal Matrices <sec:oe-orthogonal-matrices>

  In the plane, two arrows are perpendicular when they form a right angle.
  The inner product of @def:inner-product detects this situation in any
  dimension, and it leads to a class of matrices that move vectors around
  without deforming them. Throughout this chapter, $norm(dot)$ is the
  Euclidean norm.

  #definition(title: "Orthogonal and orthonormal vectors")[
    Two vectors $u, v in RR^n$ are _orthogonal_ if $u^T v = 0$. A set of
    vectors $u_1, dots, u_k in RR^n$ is _orthogonal_ if its vectors are
    pairwise orthogonal, and _orthonormal_ if moreover each of them is a
    unit vector:
    $ u_i^T u_j = cases(1 & "if" i = j, 0 & "if" i != j). $ <nonum-eq>
    An orthonormal set of $n$ vectors in $RR^n$ is called an _orthonormal
    basis_ of $RR^n$.
  ] <def:orthonormal>

  For example, $[1, 1]^T$ and $[1, -1]^T$ are orthogonal, since
  $1 dot.op 1 + 1 dot.op (-1) = 0$, but they are not unit vectors: their
  norm is $sqrt(2)$. After normalizing them we get the orthonormal set
  $[1, 1]^T \/ sqrt(2)$, $[1, -1]^T \/ sqrt(2)$. The canonical basis
  $e_1, dots, e_n$ is the simplest orthonormal basis of $RR^n$. For
  orthogonal vectors the Pythagorean theorem holds in any dimension:
  expanding as in the proof of @thm:cauchy-schwarz,
  $norm(u + v)^2 = norm(u)^2 + 2 u^T v + norm(v)^2 = norm(u)^2 + norm(v)^2$
  when $u^T v = 0$.#extra

  An orthonormal set is always linearly independent. Indeed, suppose that
  $c_1 u_1 + dots.c + c_k u_k = 0$. Multiplying on the left by $u_j^T$
  kills every term except the $j$-th one, and leaves $c_j u_j^T u_j = c_j
  = 0$. Since this holds for every $j$, all coefficients are zero.#extra In
  particular, $n$ orthonormal vectors of $RR^n$ do form a basis, which
  justifies the name "orthonormal basis".

  Now we put orthonormal vectors in the columns of a square matrix.

  #definition(title: "Orthogonal matrix")[
    A square matrix $U in RR^(n times n)$ is _orthogonal_ if
    $ U^T U = U U^T = I. $ <nonum-eq>
    Equivalently, $U$ is invertible with $U^(-1) = U^T$.
  ] <def:orthogonal-matrix>

  To see what the definition says about the columns $u_1, dots, u_n$ of
  $U$, look at the entries of $U^T U$. The $(i, j)$ entry is the $i$-th row
  of $U^T$, which is $u_i^T$, times the $j$-th column of $U$, which is
  $u_j$:
  $ (U^T U)_(i j) = u_i^T u_j. $ <eq:gram-entries>
  So $U^T U = I$ means exactly that $u_i^T u_j$ is $1$ for $i = j$ and $0$
  otherwise: _a square matrix is orthogonal if and only if its columns form
  an orthonormal basis of $RR^n$_. (For a square matrix, $U^T U = I$
  already implies $U U^T = I$, because a one-sided inverse of a square
  matrix is the inverse; so in practice we only check $U^T U = I$.)

  #warning-box[
    The names are confusing but standard. The columns of an orthogonal
    matrix are orthonormal, not just orthogonal; nevertheless the matrix
    is called _orthogonal_, never "orthonormal". A square matrix whose
    columns are pairwise orthogonal but not of unit norm has no special
    name, and it is not an orthogonal matrix.
  ]

  Geometrically, an orthogonal matrix performs rotations and reflections:
  it moves vectors around without stretching or shrinking them. We make
  this precise below, after an example.

  #example(title: "Rotations are orthogonal")[
    For an angle $theta$, consider
    $ U = mat(cos theta, sin theta; -sin theta, cos theta). $ <nonum-eq>
    Its columns are the images of the canonical basis vectors,
    $U e_1 = [cos theta, -sin theta]^T$ and
    $U e_2 = [sin theta, cos theta]^T$: both are turned clockwise by the
    angle $theta$, so $U$ is the clockwise rotation by $theta$. For
    $theta = 90$ degrees we get the matrix of @ex:rotation. To check that
    $U$ is orthogonal we compute
    $ U^T U = mat(cos theta, -sin theta; sin theta, cos theta)
      mat(cos theta, sin theta; -sin theta, cos theta)
      = mat(cos^2 theta + sin^2 theta, 0; 0, sin^2 theta + cos^2 theta)
      = I. $ <nonum-eq>
    The identity matrix and the reflection $mat(0, 1; 1, 0)$ of
    @ex:scaling-reflection are also orthogonal, since their columns are
    the canonical basis vectors in some order.
  ] <ex:orthogonal-rotation>

  Orthogonal matrices form a family that is closed under products.

  #proposition(title: "Product of orthogonal matrices")[
    If $U_1, U_2 in RR^(n times n)$ are orthogonal, then $U_1 U_2$ is
    orthogonal.
  ] <prop:orthogonal-product>

  #proof[
    We check the definition, using the rule $(A B)^T = B^T A^T$ of
    @prop:transpose-inverse-product:
    $ (U_1 U_2)^T (U_1 U_2) = U_2^T U_1^T U_1 U_2 = U_2^T I U_2
      = U_2^T U_2 = I. $ <nonum-eq>
    The first simplification uses $U_1^T U_1 = I$ and the second
    $U_2^T U_2 = I$.
  ]

  Applying the proposition repeatedly, a product of any number of
  orthogonal matrices of the same size is orthogonal. The most important
  property of orthogonal matrices is the following.

  #theorem(title: "Orthogonal matrices preserve the 2-norm")[
    If $U in RR^(n times n)$ is orthogonal, then $norm(U x) = norm(x)$ for
    every $x in RR^n$.
  ] <thm:orthogonal-norm>

  #proof[
    The idea is to write the norm with the inner product,
    @eq:norm2-inner-product, and let $U^T U$ appear. Using
    $(U x)^T = x^T U^T$,
    $ norm(U x) = sqrt((U x)^T (U x)) = sqrt(x^T U^T U x)
      = sqrt(x^T x) = norm(x). $ <nonum-eq>
  ]

  In other words, an orthogonal matrix changes the direction of a vector
  but never its length. For example, with the rotation of
  @ex:orthogonal-rotation and $theta = 30$ degrees, the vector
  $x = [3, 4]^T$ of length $5$ is sent to
  $U x approx [4.598, 1.964]^T$, whose length is again $5$. The same
  computation shows that $(U x)^T (U y) = x^T U^T U y = x^T y$ for all
  $x, y$: orthogonal matrices also preserve inner products, and therefore
  angles.#extra

  #important-box[
    An orthogonal matrix satisfies $U^T U = U U^T = I$, its columns form
    an orthonormal basis, its inverse is simply $U^T$, and it preserves
    lengths: $norm(U x) = norm(x)$. These properties make orthogonal
    matrices the safest matrices to compute with, and many algorithms in
    this book are built from them.
  ]

  == Matrices with Orthonormal Columns <sec:oe-orthonormal-columns>

  Often we need only a few orthonormal vectors in a large space, for
  example $k$ orthonormal vectors in $RR^n$ with $k < n$. Placing them as
  columns gives a rectangular matrix
  $ U = [u_1, dots, u_k] in RR^(n times k), quad
    u_i^T u_j = cases(1 & "if" i = j, 0 & "if" i != j). $ <nonum-eq>
  Such a matrix is said to have _orthonormal columns_. Since orthonormal
  vectors are linearly independent and $RR^n$ has dimension $n$, there can
  be at most $n$ of them: a matrix with orthonormal columns is always tall
  and thin ($k <= n$), or square, in which case it is orthogonal. No short
  and wide matrix has orthonormal columns.

  It is tempting to think that $U$ behaves like an orthogonal matrix. Half
  of this is true.

  #proposition(title: "Matrices with orthonormal columns")[
    Let $U in RR^(n times k)$ have orthonormal columns, with $k < n$. Then:
    (i) $U^T U = I_k$; (ii) $norm(U x) = norm(x)$ for every $x in RR^k$;
    (iii) $U U^T != I_n$; (iv) there are vectors $y in RR^n$ with
    $norm(U^T y) != norm(y)$.
  ] <prop:orthonormal-columns>

  #proof[
    (i) By @eq:gram-entries, the $(i, j)$ entry of the $k times k$ matrix
    $U^T U$ is $u_i^T u_j$, which is $1$ on the diagonal and $0$
    elsewhere.

    (ii) The proof of @thm:orthogonal-norm only used $U^T U = I$, which
    holds by (i): $norm(U x) = sqrt(x^T U^T U x) = sqrt(x^T x) = norm(x)$.

    (iii) The idea is to compare ranks. By @prop:rank-product,
    $rank(U U^T) <= rank(U) <= k$, while $rank(I_n) = n > k$. So the two
    matrices cannot be equal. We can also see this from the outer-product
    form @eq:matprod-outer of the product: the rows of $U^T$ are
    $u_1^T, dots, u_k^T$, so
    $ U U^T = u_1 u_1^T + u_2 u_2^T + dots.c + u_k u_k^T, $ <nonum-eq>
    a sum of only $k$ matrices of rank one, which is not enough to build
    the identity of size $n$.

    (iv) Here a failed proof is not enough; we need a counterexample. The
    matrix $U^T in RR^(k times n)$ has $n$ columns in $RR^k$. Since
    $n > k$, these columns are linearly dependent, so there are numbers
    $v_1, dots, v_n$, not all zero, such that $U^T v = 0$ for
    $v = [v_1, dots, v_n]^T$ (by @eq:matvec-columns). For this $y = v$ we
    get $norm(U^T y) = 0 != norm(y)$.
  ]

  #example(title: "A tall matrix with orthonormal columns", extra: true)[
    Let
    $ U = mat(1 \/ sqrt(2), 0; 1 \/ sqrt(2), 0; 0, 1) in RR^(3 times 2). $ <nonum-eq>
    Both columns have norm one and their inner product is zero. Then
    $ U^T U = mat(1, 0; 0, 1) = I_2, quad
      U U^T = mat(1/2, 1/2, 0; 1/2, 1/2, 0; 0, 0, 1) != I_3. $ <nonum-eq>
    For $y = [1, -1, 0]^T$ we get $U^T y = [0, 0]^T$, while
    $norm(y) = sqrt(2)$: the transpose $U^T$ does not preserve norms.
  ] <ex:orthonormal-columns>

  The same experiment can be done on a computer with larger sizes. The
  following Octave lines (which also run in MATLAB) build a $10 times 3$ matrix with orthonormal
  columns (the command `qr` is studied later in the book; here it is only
  a convenient way to obtain such a matrix) and form both products.

  ```octave
  n = 10; k = 3;
  [U, ~] = qr(randn(n, k), 0);  % U is n-by-k with orthonormal columns
  norm(U(:,1)), U(:,1)' * U(:,2) % 1 and about 1e-16
  U' * U                         % the 3-by-3 identity, up to rounding
  U * U'                         % a 10-by-10 matrix, far from the identity
  ```

  The inner products of different columns come out of the order of
  $10^(-17)$ or $10^(-16)$ instead of exactly zero, and $U^T U$ agrees with $I_3$ to
  about 16 digits: these tiny differences are rounding errors of the
  computer, which we will study later. The product $U U^T$, on the other
  hand, has nothing to do with the identity.

  #important-box[
    For a tall matrix $U$ with orthonormal columns, $U^T U = I$ and
    $norm(U x) = norm(x)$, but $U U^T != I$ and $U^T$ does not preserve
    norms. Do not confuse $U$ with $U^T$: only for square orthogonal
    matrices do both products give the identity.
  ]

  == Eigenvalues and Eigenvectors <sec:oe-eigenvalues>

  A matrix usually changes both the length and the direction of a vector.
  Some special directions, however, are only stretched or shrunk. Along
  them the matrix acts like multiplication by a number, and this makes the
  matrix much easier to understand. Since $A v$ and $v$ must live in the
  same space, this idea only makes sense for square matrices; in the rest
  of this chapter $A in RR^(n times n)$.

  #definition(title: "Eigenvalue and eigenvector")[
    Let $A in RR^(n times n)$. A number $lambda$ is an _eigenvalue_ of $A$,
    and a vector $v$ is a corresponding _eigenvector_, if
    $ A v = lambda v quad "and" quad v != 0. $ <nonum-eq>
    The pair $(lambda, v)$ is called an _eigenpair_ of $A$. In general
    $lambda$ and $v$ may be complex, $lambda in CC$ and $v in CC^n$.
  ] <def:eigenvalue>

  The condition $v != 0$ is essential: $A 0 = lambda 0$ holds for every
  $lambda$, so without it every number would be an eigenvalue.

  #example(title: "Two easy cases")[
    For $A = mat(2, 0; 0, -1)$ we have $A e_1 = 2 e_1$ and
    $A e_2 = -e_2$: the eigenvalues are $2$ and $-1$, with eigenvectors
    $e_1$ and $e_2$. More generally, a diagonal matrix
    $D = diag(d_1, dots, d_n)$ satisfies $D e_i = d_i e_i$, so its
    eigenvalues are its diagonal entries $d_1, dots, d_n$, with the
    canonical basis vectors $e_1, dots, e_n$ as eigenvectors. These are not
    the only eigenvectors. If two diagonal entries are equal, say
    $d_1 = d_2$, then every nonzero vector of the form
    $alpha e_1 + beta e_2$ is also an eigenvector, because
    $D (alpha e_1 + beta e_2) = d_1 (alpha e_1 + beta e_2)$. The extreme
    case is the identity $I$: its only eigenvalue is $1$, and every nonzero
    vector is an eigenvector, since $I x = x$ for all $x$.
  ] <ex:eig-easy>

  The last case shows that eigenvectors are far from unique. In fact,
  this is always so. Let $v$ and $w$ be eigenvectors of $A$ for the same
  eigenvalue $lambda$, and let $alpha, beta$ be numbers. By linearity,
  $ A (alpha v + beta w) = alpha A v + beta A w
    = alpha lambda v + beta lambda w = lambda (alpha v + beta w). $ <nonum-eq>
  So every linear combination $alpha v + beta w$ that is not the zero
  vector is again an eigenvector for $lambda$. With $beta = 0$ this says
  that every nonzero multiple $alpha v$ of an eigenvector is an
  eigenvector. In other words, the eigenvectors for $lambda$, together with
  the zero vector, form a subspace of $RR^n$ (or $CC^n$), called the
  _eigenspace_ of $lambda$: it is the set of solutions of
  $(A - lambda I) v = 0$. The eigenvalues, on the other hand, are uniquely
  determined by $A$, up to the order in which we list them.

  How do we find the eigenvalues of a general matrix? The equation
  $A v = lambda v$ can be written $(A - lambda I) v = 0$. It has a nonzero
  solution $v$ exactly when $A - lambda I$ is singular, that is, when its
  determinant is zero. So the eigenvalues are the roots of the
  _characteristic polynomial_ of $A$:
  $ det(A - lambda I) = 0. $ <eq:characteristic-polynomial>
  This is a polynomial of degree $n$ in $lambda$, so $A$ has at most $n$
  distinct eigenvalues, and exactly $n$ complex eigenvalues if we count
  each root with its multiplicity.#extra Once an eigenvalue is known, its
  eigenvectors are the nonzero solutions of the linear system
  $(A - lambda I) v = 0$.

  #remark(title: "How eigenvalues are computed in practice")[
    The characteristic polynomial is the method of choice for small
    examples by hand, but numerical software does not use it: there is no
    formula for the roots of a general polynomial of degree five or more,
    and the roots are very sensitive to small errors in the coefficients.
    Library functions, such as `eig` in Octave, use algorithms based on
    the QR factorization of matrices. They compute all the eigenvalues and
    eigenvectors of an $n times n$ matrix in a time that grows roughly like
    $n^3$. We do not study these algorithms here.
  ]

  Even for real matrices, eigenvalues may fail to be real, and there may
  be too few eigenvectors. The next two examples show what can go wrong.

  #example(title: "A real matrix with complex eigenvalues")[
    Let $A = mat(0, -1; 1, 0)$, the counterclockwise rotation by 90
    degrees. Its characteristic polynomial is
    $ det mat(-lambda, -1; 1, -lambda) = lambda^2 + 1. $ <nonum-eq>
    This polynomial has no real root, but it has the two complex roots
    $lambda = i$ and $lambda = -i$. This agrees with the geometry: a
    rotation by 90 degrees turns every nonzero real vector, so no real
    direction is left unchanged.
  ] <ex:eig-complex>

  #example(title: "Too few eigenvectors")[
    Let $A = mat(1, 1; 0, 1)$, the shear of @ex:shear. Its characteristic
    polynomial is $det(A - lambda I) = (1 - lambda)^2$, so $1$ is the only
    eigenvalue. The eigenvectors solve
    $(A - I) v = [v_2, 0]^T = 0$, so $v_2 = 0$: they are the nonzero
    multiples of $e_1$. All eigenvectors lie on one line, so we cannot
    build a basis of $RR^2$ from eigenvectors, not even if we allow
    complex numbers.
  ] <ex:eig-defective>

  The last example suggests counting an eigenvalue in two different ways.

  #definition(title: "Algebraic and geometric multiplicity")[
    Let $lambda$ be an eigenvalue of $A in RR^(n times n)$. Its _algebraic
    multiplicity_ is its multiplicity as a root of the characteristic
    polynomial @eq:characteristic-polynomial. Its _geometric
    multiplicity_ is the dimension of its eigenspace, that is, the largest
    number of linearly independent eigenvectors for $lambda$.
  ] <def:multiplicity>

  The geometric multiplicity is at least $1$ and never larger than the
  algebraic multiplicity (we omit the proof).#extra In @ex:eig-defective the
  eigenvalue $1$ is a double root of $(1 - lambda)^2$, so its algebraic
  multiplicity is $2$; but its eigenspace is the line spanned by $e_1$, so
  its geometric multiplicity is only $1$. One eigenvector is missing, and
  this is exactly why no basis of eigenvectors exists. For the identity
  $I in RR^(n times n)$, instead, the eigenvalue $1$ has algebraic and
  geometric multiplicity both equal to $n$.

  == Diagonalization <sec:oe-diagonalization>

  The best situation is when a matrix has enough eigenvectors to form a
  basis. Most matrices have this property.

  #definition(title: "Diagonalizable matrix")[
    A matrix $A in RR^(n times n)$ is _diagonalizable_ if there are an
    invertible matrix $V in CC^(n times n)$ and a diagonal matrix
    $D = diag(lambda_1, dots, lambda_n)$ such that
    $ A = V D V^(-1). $ <eq:eigendecomposition>
    This factorization is called an _eigendecomposition_ of $A$.
  ] <def:diagonalizable>

  Why is this related to eigenvectors? Multiply @eq:eigendecomposition on
  the right by $V$ to get $A V = V D$. Let $v_1, dots, v_n$ be the columns
  of $V$. The $i$-th column of $A V$ is $A v_i$, and the $i$-th column of
  $V D$ is $lambda_i v_i$, so $A V = V D$ says exactly that
  $ A v_i = lambda_i v_i, quad i = 1, dots, n. $ <nonum-eq>
  So the $lambda_i$ are the eigenvalues of $A$, the columns $v_i$ are
  corresponding eigenvectors (they are nonzero because $V$ is invertible),
  and since $V$ is invertible they form a basis. Conversely, if $A$ has
  $n$ eigenvectors that form a basis, putting them in the columns of $V$
  gives @eq:eigendecomposition. In short: _$A$ is diagonalizable if and
  only if there is a basis of eigenvectors of $A$_. The matrix of
  @ex:eig-defective is therefore not diagonalizable.

  The eigendecomposition has a clear geometric meaning. If we describe
  vectors by their coordinates in the basis $v_1, dots, v_n$, then $A$
  simply multiplies the first coordinate by $lambda_1$, the second by
  $lambda_2$, and so on: in this basis, $A$ acts like the diagonal matrix
  $D$.

  There is also a useful algebraic form. Call $w_1^T, dots, w_n^T$ the rows
  of $V^(-1)$. Applying the outer-product rule @eq:matprod-outer to the
  product $(V D) V^(-1)$, whose $i$-th column is $lambda_i v_i$, gives
  $ A = lambda_1 v_1 w_1^T + lambda_2 v_2 w_2^T + dots.c
    + lambda_n v_n w_n^T. $ <eq:rank-one-expansion>
  So a diagonalizable matrix is a sum of $n$ rank-one matrices, each made
  of an eigenvalue, an eigenvector and a row of $V^(-1)$. Rank-one matrices
  are very simple objects: they are determined by two vectors.

  #example(title: "An eigendecomposition", extra: true)[
    Let $A = mat(1, 1; 0, 2)$. Its characteristic polynomial is
    $(1 - lambda)(2 - lambda)$, so the eigenvalues are $lambda_1 = 1$ and
    $lambda_2 = 2$. Solving $(A - I) v = 0$ gives $v_1 = [1, 0]^T$, and
    solving $(A - 2 I) v = 0$ gives $v_2 = [1, 1]^T$. Hence
    $ V = mat(1, 1; 0, 1), quad D = mat(1, 0; 0, 2), quad
      V^(-1) = mat(1, -1; 0, 1), $ <nonum-eq>
    and one checks that $V D V^(-1) = A$. The rows of $V^(-1)$ are
    $w_1^T = [1, -1]$ and $w_2^T = [0, 1]$, and @eq:rank-one-expansion
    reads
    $ A = 1 dot.op mat(1, -1; 0, 0) + 2 dot.op mat(0, 1; 0, 1). $ <nonum-eq>
    Compare with the shear $mat(1, 1; 0, 1)$ of @ex:eig-defective: changing
    a single entry turns a non-diagonalizable matrix into a diagonalizable
    one.
  ] <ex:diagonalization>

  The eigendecomposition makes powers of a matrix easy. Writing
  $A^k = A A dots.c A$ ($k$ factors) and replacing each $A$ by
  $V D V^(-1)$, every inner pair $V^(-1) V$ cancels:
  $ A^k = (V D V^(-1)) (V D V^(-1)) dots.c (V D V^(-1)) = V D^k V^(-1). $ <nonum-eq>
  The power of a diagonal matrix is obtained by raising each diagonal entry
  to the power $k$, so $D^k = diag(lambda_1^k, dots, lambda_n^k)$. The
  formula $A^k = V D^k V^(-1)$ is itself an eigendecomposition: $A^k$ has
  eigenvalues $lambda_i^k$ and the same eigenvectors as $A$.

  The same idea works for polynomials. For
  $p(x) = c_0 + c_1 x + c_2 x^2 + dots.c + c_k x^k$ we define
  $ p(A) = c_0 I + c_1 A + c_2 A^2 + dots.c + c_k A^k. $ <nonum-eq>
  The constant term becomes $c_0 I$, because $A^0 = I$ and because a number
  cannot be added to a matrix.

  #proposition(title: "Eigenvalues of powers and polynomials")[
    Let $A = V D V^(-1)$ be diagonalizable with eigenvalues
    $lambda_1, dots, lambda_n$, and let $p$ be a polynomial. Then
    $ p(A) = V p(D) V^(-1), quad
      p(D) = diag(p(lambda_1), dots, p(lambda_n)). $ <nonum-eq>
    So $p(A)$ has eigenvalues $p(lambda_1), dots, p(lambda_n)$ and the same
    eigenvectors as $A$. In particular $A^k$ has eigenvalues
    $lambda_1^k, dots, lambda_n^k$.
  ] <prop:eig-polynomial>

  #proof[
    Using $A^j = V D^j V^(-1)$ for each power, and $I = V I V^(-1)$,
    $ p(A) = sum_(j=0)^k c_j V D^j V^(-1)
      = V (sum_(j=0)^k c_j D^j) V^(-1) = V p(D) V^(-1). $ <nonum-eq>
    The matrix $p(D)$ is a sum of diagonal matrices, hence diagonal, and
    its $i$-th diagonal entry is $sum_j c_j lambda_i^j = p(lambda_i)$.
  ]

  For example, the matrix $A$ of @ex:diagonalization has
  $A^2 = mat(1, 3; 0, 4)$, with eigenvalues $1 = 1^2$ and $4 = 2^2$ and the
  same eigenvectors $[1, 0]^T$ and $[1, 1]^T$.#extra

  Powers and polynomials of one matrix behave so well because they all
  share the eigenvectors of $A$. Two different matrices, in general, do not
  share eigenvectors, even when they share an eigenvalue. So nothing
  similar holds for sums and products of different matrices: knowing the
  eigenvalues of $A$ and of $B$ does not tell us the eigenvalues of $A + B$
  or of $A B$.

  #example(title: "Eigenvalues of sums and products")[
    Suppose $lambda$ is an eigenvalue of both $A$ and $B$. One might guess
    that $2 lambda$ is an eigenvalue of $A + B$, or that $lambda$ or
    $lambda^2$ is an eigenvalue of $A B$. All these guesses are false in
    general. Take
    $A = diag(1, 5)$ and $B = diag(5, 1)$: both have eigenvalues $1$ and
    $5$, but $A + B = 6 I$ has the single eigenvalue $6$, which is neither
    $2 dot.op 1$ nor $2 dot.op 5$. For products, take $A = diag(2, 3)$ and
    $B = diag(10, 2)$, which share the eigenvalue $2$. Then
    $A B = diag(20, 6)$, whose eigenvalues are $20$ and $6$: neither $2$
    nor $2^2 = 4$ appears. The reason is that the eigenvector of $A$ for
    the eigenvalue $2$ is $e_1$, while that of $B$ is $e_2$.
  ] <ex:eig-sum-product>

  #important-box[
    A matrix is diagonalizable exactly when it has a basis of
    eigenvectors; then $A = V D V^(-1)$. Powers and polynomials of $A$
    keep the eigenvectors and apply the same function to the eigenvalues:
    $p(A)$ has eigenvalues $p(lambda_i)$. Do not extend this to sums or
    products of different matrices: a common eigenvalue $lambda$ of $A$ and
    $B$ does not make $2 lambda$ an eigenvalue of $A + B$, nor $lambda$ or
    $lambda^2$ an eigenvalue of $A B$ (@ex:eig-sum-product).
  ]

  == Symmetric Matrices and the Spectral Theorem <sec:oe-spectral>

  The examples of @sec:oe-eigenvalues show that a general real matrix may
  have complex eigenvalues, or too few eigenvectors. For one important
  class of matrices none of this can happen.

  #definition(title: "Symmetric matrix")[
    A square matrix $A in RR^(n times n)$ is _symmetric_ if $A^T = A$,
    that is, $a_(i j) = a_(j i)$ for all $i, j$.
  ] <def:symmetric>

  In a symmetric matrix the diagonal entries are arbitrary, and the
  entries above the diagonal are the mirror images of those below it. For
  instance $mat(2, 1; 1, 2)$ is symmetric, while $mat(1, 1; 0, 2)$ is not.

  #theorem(title: "Spectral theorem")[
    If $A in RR^(n times n)$ is symmetric, then there are an orthogonal
    matrix $U in RR^(n times n)$ and a real diagonal matrix
    $D = diag(lambda_1, dots, lambda_n)$ such that
    $ A = U D U^T. $ <nonum-eq>
    The $lambda_i$ are the eigenvalues of $A$ and the columns of $U$ are
    corresponding eigenvectors.
  ] <thm:spectral>

  The theorem is an eigendecomposition $A = V D V^(-1)$ with $V = U$,
  since $U^(-1) = U^T$. Its strength lies in what it guarantees, none of
  which holds for general matrices: all $n$ eigenvalues are real; the
  eigenvectors can be taken real; and they can be chosen to form an
  orthonormal basis of $RR^n$. The full proof needs the Schur
  decomposition and is given in @cor:schur-symmetric; one key step,
  however, is short. If
  $A v = lambda v$ and $A w = mu w$ with $lambda != mu$, then, using
  $A^T = A$,
  $ lambda thin v^T w = (A v)^T w = v^T A^T w = v^T A w = mu thin v^T w, $ <nonum-eq>
  so $(lambda - mu) v^T w = 0$ and therefore $v^T w = 0$: eigenvectors of a
  symmetric matrix that belong to different eigenvalues are automatically
  orthogonal.#extra

  Equivalently, the spectral theorem says that _the columns of $U$ form an
  orthonormal basis of $RR^n$ made of eigenvectors of $A$_. In particular,
  every symmetric matrix is diagonalizable. The order of the eigenvalues in
  $D$ is our choice: if we exchange two diagonal entries of $D$ and, at the
  same time, the two corresponding columns of $U$, the product $U D U^T$
  does not change. (Formally, this replaces $U$ by $U P$ and $D$ by
  $P^T D P$ for a permutation matrix $P$, that is, the identity with its
  columns reordered; $U P$ is still orthogonal.) We will often order the
  eigenvalues from the largest to the smallest.

  For a non-symmetric diagonalizable matrix, the columns of $V$ in
  $A = V D V^(-1)$ are still eigenvectors, but in general they are not
  orthogonal, and two of them can even be almost parallel. Then $V$ is
  close to a singular matrix, and this causes numerical difficulties that
  we will meet later. Symmetric matrices never have this problem.

  #example(title: "Spectral decomposition of a 2-by-2 matrix")[
    Let $A = mat(2, 1; 1, 2)$. The characteristic polynomial is
    $(2 - lambda)^2 - 1 = (lambda - 1)(lambda - 3)$, so the eigenvalues
    are $3$ and $1$. The eigenvectors are the multiples of $[1, 1]^T$ for
    $lambda = 3$ and of $[1, -1]^T$ for $lambda = 1$, which are orthogonal
    as predicted. Normalizing them,
    $ A = U D U^T, quad
      U = 1 / sqrt(2) mat(1, 1; 1, -1), quad D = mat(3, 0; 0, 1). $ <nonum-eq>
    By @eq:rank-one-expansion, with $w_i = u_i$ because $U^(-1) = U^T$,
    $ A = 3 dot.op 1/2 mat(1, 1; 1, 1) + 1 dot.op 1/2 mat(1, -1; -1, 1). $ <nonum-eq>#extra
    By @prop:eig-polynomial, $A^2 = mat(5, 4; 4, 5)$ has eigenvalues
    $9$ and $1$ with the same eigenvectors.#extra
  ] <ex:spectral>

  The spectral theorem quickly gives information on the expression
  $x^T A x$, called the _quadratic form_ of $A$. Quadratic forms appear
  everywhere in optimization: near a minimum, a smooth function looks like
  a quadratic form. For a symmetric matrix, we write $lambda_min$ and
  $lambda_max$ for its smallest and largest eigenvalue.

  #theorem(title: "Bounds on the quadratic form")[
    If $A in RR^(n times n)$ is symmetric, then for every $x in RR^n$
    $ lambda_min norm(x)^2 <= x^T A x <= lambda_max norm(x)^2. $ <eq:quadratic-form-bounds>
  ] <thm:quadratic-form-bounds>

  In words, the quadratic form cannot grow faster or slower than the
  squared length of $x$, and the eigenvalues at the two ends of the
  spectrum give the limits.

  #proof[
    The strategy is to prove the claim first for a diagonal matrix, where
    it is easy, and then reduce the general case to the diagonal one with
    the spectral theorem.

    _Diagonal case._ Let $A = D = diag(lambda_1, dots, lambda_n)$. Then
    $x^T D x = lambda_1 x_1^2 + lambda_2 x_2^2 + dots.c + lambda_n x_n^2$.
    Each $x_i^2$ is non-negative, so replacing every $lambda_i$ by the
    larger number $lambda_max$ cannot decrease the sum:
    $ x^T D x <= lambda_max (x_1^2 + dots.c + x_n^2)
      = lambda_max norm(x)^2. $ <nonum-eq>
    In the same way, replacing every $lambda_i$ by $lambda_min$ gives
    $x^T D x >= lambda_min norm(x)^2$.

    _General case._ By @thm:spectral, $A = U D U^T$ with $U$ orthogonal
    and $D$ diagonal with the same eigenvalues as $A$. Put $y = U^T x$.
    Then
    $ x^T A x = x^T U D U^T x = (U^T x)^T D (U^T x) = y^T D y. $ <nonum-eq>
    The diagonal case applied to $y$ gives
    $lambda_min norm(y)^2 <= y^T D y <= lambda_max norm(y)^2$. Finally
    $U^T$ is orthogonal, so $norm(y) = norm(U^T x) = norm(x)$ by
    @thm:orthogonal-norm, and the claim follows.
  ]

  This proof shows the power of the spectral theorem: a symmetric matrix
  may have all its $n^2$ entries different from zero, yet in one line we
  reduced it to a diagonal matrix, where everything is easy.

  When are the bounds attained? If $v$ is an eigenvector for
  $lambda_max$, then
  $ v^T A v = v^T (lambda_max v) = lambda_max v^T v
    = lambda_max norm(v)^2, $ <nonum-eq>
  so the upper bound holds with equality. In the same way, the lower bound
  is attained by the eigenvectors of $lambda_min$.

  The proof also shows that these are the only vectors that attain the
  bounds. Order the eigenvalues so that $lambda_1 = lambda_max$, and look
  at the diagonal case: the inequality
  $sum_i lambda_i y_i^2 <= lambda_max sum_i y_i^2$ is an equality exactly
  when $(lambda_max - lambda_i) y_i^2 = 0$ for every $i$, that is, when
  $y_i = 0$ for every $i$ with $lambda_i < lambda_max$. If $lambda_max$ is
  a simple eigenvalue, this means that $y = U^T x$ is a multiple of $e_1$,
  so $x = U y$ is a multiple of the first column $u_1$ of $U$: an
  eigenvector for $lambda_max$. If $lambda_max$ appears several times,
  $x$ is a combination of the corresponding columns of $U$, which is again
  an eigenvector for $lambda_max$ (or zero). The same reasoning applies to
  $lambda_min$. All other nonzero vectors give values strictly in
  between. For the matrix of @ex:spectral and $x = e_1$, we get
  $x^T A x = a_(1 1) = 2$, which indeed lies between $1 dot.op 1$ and
  $3 dot.op 1$.#extra

  #important-box[
    For a symmetric matrix, the spectral theorem $A = U D U^T$ guarantees
    real eigenvalues and an orthonormal basis of eigenvectors. It is the
    standard tool to reduce a question on a symmetric matrix to the same
    question on a diagonal matrix, as in the proof of
    $lambda_min norm(x)^2 <= x^T A x <= lambda_max norm(x)^2$.
  ]

  #remark(title: "Complex matrices")[
    Everything in this chapter extends to complex matrices if the
    transpose is replaced by the _conjugate transpose_ $A^*$ (also written
    $A^H$), the transpose with every entry replaced by its complex
    conjugate. A matrix $U in CC^(n times n)$ with $U^* U = U U^* = I$ is
    called _unitary_, the complex analog of orthogonal; a matrix with
    $A^* = A$ is called _Hermitian_, the complex analog of symmetric, and
    the spectral theorem holds for it with a unitary $U$ and real
    eigenvalues. In this book we work almost always with real matrices.
  ]

  == Positive Definite Matrices <sec:oe-spd>

  Among symmetric matrices, those whose eigenvalues are all positive are
  even better behaved. They play the role that positive numbers play among
  real numbers, and they appear, for instance, in the normal equations of
  least squares and as Hessians at the minimum of a function.

  #definition(title: "Positive definite and semidefinite matrices")[
    A matrix $A in RR^(n times n)$ is _symmetric positive definite_ (SPD)
    if it is symmetric and all its eigenvalues are strictly positive. It
    is _symmetric positive semidefinite_ (SPSD) if it is symmetric and all
    its eigenvalues are non-negative.
  ] <def:spd>

  An SPD matrix is invertible, because $0$ is not an eigenvalue.#extra An SPSD
  matrix may be singular: it may have one or more eigenvalues equal to
  zero. The eigenvalues are not always easy to compute, so the following
  equivalent characterization, which uses only the quadratic form, is
  often more convenient.

  #proposition(title: "Characterization by the quadratic form")[
    Let $A in RR^(n times n)$ be symmetric. Then $A$ is SPD if and only if
    $x^T A x > 0$ for every $x != 0$, and $A$ is SPSD if and only if
    $x^T A x >= 0$ for every $x in RR^n$.
  ] <prop:spd-quadratic-form>

  #proof(extra: true)[
    We prove the SPD case; the SPSD case is the same with $>$ replaced by
    $>=$. If all eigenvalues are positive, then $lambda_min > 0$, and the
    lower bound of @thm:quadratic-form-bounds gives
    $x^T A x >= lambda_min norm(x)^2 > 0$ for every $x != 0$. Conversely,
    assume $x^T A x > 0$ for every $x != 0$, and let $(lambda, v)$ be an
    eigenpair, with $v$ real by @thm:spectral. Then
    $0 < v^T A v = lambda norm(v)^2$, and since $norm(v)^2 > 0$ we get
    $lambda > 0$.
  ]

  The condition $x != 0$ in the SPD case is necessary, since $x = 0$
  always gives $x^T A x = 0$. Depending on the situation, either the
  eigenvalue definition or the quadratic-form characterization may be the
  easier one to use. Both make clear that every SPD matrix is also SPSD,
  while the converse is false. A symmetric matrix that has both positive
  and negative eigenvalues, so that its quadratic form takes both signs, is
  called _indefinite_.#extra

  #example(title: "Checking definiteness")[
    Diagonal matrices are the easiest case, since their eigenvalues are the
    diagonal entries: $diag(1, 2)$ is SPD, while $diag(1, 0)$ is SPSD but
    not SPD. The signs of the entries are not enough for a non-diagonal
    matrix. The matrix $C = mat(1, 2; 2, 0)$ is symmetric with non-negative
    entries, but it is not SPSD: for $x = [1, -1]^T$,
    $x^T C x = x_1^2 + 4 x_1 x_2 = 1 - 4 = -3 < 0$. Indeed its eigenvalues
    are $(1 plus.minus sqrt(17)) / 2$, one positive and one negative, so
    $C$ is indefinite.

    For $A = mat(2, 1; 1, 2)$ the eigenvalues are $3$ and $1$
    (@ex:spectral), so $A$ is SPD. The quadratic form confirms it:
    $ x^T A x = 2 x_1^2 + 2 x_1 x_2 + 2 x_2^2
      = x_1^2 + x_2^2 + (x_1 + x_2)^2, $ <nonum-eq>
    which is positive unless $x_1 = x_2 = 0$. For
    $B = mat(1, 1; 1, 1)$ the eigenvalues are $2$ and $0$, so $B$ is SPSD
    but not SPD. Indeed $x^T B x = (x_1 + x_2)^2 >= 0$, and it vanishes for
    the nonzero vector $x = [1, -1]^T$.
  ] <ex:spd>

  There is a simple way to build SPSD matrices from any matrix, even a
  rectangular one.

  #proposition(title: "The products A A^T and A^T A")[
    For every $A in RR^(m times n)$, the matrices
    $A A^T in RR^(m times m)$ and $A^T A in RR^(n times n)$ are symmetric
    positive semidefinite.
  ] <prop:gram-spsd>

  #proof[
    Both products exist whatever the shape of $A$. We use the
    characterization of @prop:spd-quadratic-form for $A A^T$. It is
    symmetric, because by @prop:transpose-inverse-product
    $(A A^T)^T = (A^T)^T A^T = A A^T$. For every $x in RR^m$,
    $ x^T A A^T x = (A^T x)^T (A^T x) = norm(A^T x)^2 >= 0, $ <nonum-eq>
    since a squared norm is never negative. For $A^T A$ the argument is
    the same with the roles of $A$ and $A^T$ exchanged:
    $x^T A^T A x = norm(A x)^2 >= 0$ for every $x in RR^n$.
  ]

  For example, with $A = [1, 2] in RR^(1 times 2)$ we get
  $A A^T = [5]$ and $A^T A = mat(1, 2; 2, 4)$, whose eigenvalues are $5$
  and $0$: the second product is SPSD and singular.#extra

  === Structure is valuable

  The classes of matrices met so far can be ranked by how much they
  guarantee. A general square matrix may have complex eigenvalues and too
  few eigenvectors. An invertible matrix at least defines a linear system
  with exactly one solution. A symmetric matrix has real eigenvalues and an
  orthonormal basis of eigenvectors. An SPD matrix adds positive
  eigenvalues and a positive quadratic form, which is almost the best one
  can hope for. Orthogonal matrices, which preserve lengths, are equally
  pleasant in a different way. When a matrix in a computation has one of
  these structures, we should notice it, keep it (for instance, by
  choosing operations that do not destroy symmetry), and use algorithms
  designed for it: such algorithms are usually faster and more accurate
  than general ones. Later chapters give many examples.

  #important-box[
    A symmetric matrix is SPD when all its eigenvalues are positive, or
    equivalently when $x^T A x > 0$ for all $x != 0$; it is SPSD when the
    eigenvalues are non-negative, or equivalently $x^T A x >= 0$ for all
    $x$. Be fluent with both definitions and check small examples with
    each of them. For any matrix $A$, both $A A^T$ and $A^T A$ are SPSD,
    because their quadratic forms are squared norms.
  ]
]
