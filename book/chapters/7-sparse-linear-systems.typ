#import "../lib.typ": *
#import "../figures/7-sparse-linear-systems/patterns.typ": *

#let chapter-abstract = [
  Large matrices from applications are usually sparse: almost all of
  their entries are zero. This chapter shows how to store such matrices
  with memory proportional to the number of nonzero entries, and how
  sums and matrix--vector products then cost the same order. Graphs and
  their adjacency matrices are a first source of examples. For linear
  systems the key question is whether the factors of Gaussian
  elimination stay sparse. For tridiagonal and banded matrices they
  do, and a system costs $O(n)$ flops instead of $O(n^3)$. In general,
  new nonzero entries appear in the factors: the fill-in. We bound the
  fill-in of the Cholesky factor by the envelope of the matrix, and
  predict it exactly with the elimination game on the graph of the
  matrix. Finally we show that reordering the unknowns can reduce the
  fill-in dramatically, and present two classical orderings: minimum
  degree and reverse Cuthill--McKee.
]

#chapter(
  title: "Sparse Linear Systems",
  abstract: chapter-abstract,
  toc: true,
)[
  == Sparse Matrices <sec:sp-sparse>

  The algorithms of @sec:ls-lu cost $O(n^3)$ flops and store $n^2$
  numbers. For $n = 10^6$, a common size in applications, storing the
  matrix alone in double precision would take $8$ terabytes, and an LU
  factorization would take months even on a fast computer. Yet such
  systems are solved every day. The reason is that the matrices of
  large applications are
  almost always _sparse_: in each row only a few entries are nonzero.
  A road network, a social network or the discretization of a physical
  domain connects each object to a few neighbors only, not to all the
  others.

  #definition(title: "Sparse matrix")[
    For $A in RR^(n times n)$, let $op("nnz")(A)$ denote the number of
    nonzero entries of $A$. Informally, $A$ is _sparse_ if
    $op("nnz")(A)$ is much smaller than $n^2$, the total number of
    entries; for example, if $op("nnz")(A) = O(n)$. A matrix that is not
    sparse is called _dense_.
  ] <def:sparse>

  The definition is informal on purpose: what matters is that the
  zeros are so many that it pays to treat them specially. The
  _sparsity pattern_ of $A$ is the set of positions $(i, j)$ where
  $a_(i j)$ may be nonzero. We draw it as a grid with a dot for each
  such position and empty cells for the zeros.

  === Storing a sparse matrix

  There is no need to store the zeros. The simplest sparse format,
  the _coordinate format_, stores each nonzero entry as a triple
  $(i, j, a_(i j))$: row index, column index, value. So the memory is
  $3 op("nnz")(A)$ numbers instead of $n^2$.

  #example(title: "Coordinate format")[
    The matrix
    $ A = mat(1, 0, 0, 0; 0, 0, 2, 0; 0, 0, 0, 0; 0, -1, 0, 0) $
    <nonum-eq>
    has $op("nnz")(A) = 3$ and is stored as the three triples
    $(1, 1, 1)$, $(2, 3, 2)$ and $(4, 2, -1)$. That is $9$ numbers
    instead of $16$: a modest saving for a $4 times 4$ matrix. For
    $n = 10^6$ and $5$ nonzeros per row, it is $1.5 dot 10^7$ numbers
    instead of $10^(12)$.
  ] <ex:sp-coordinate>

  Every serious environment for numerical linear algebra offers sparse
  matrices: in Octave (and MATLAB) the function `sparse` builds a
  matrix from its triples, and in Python the module `scipy.sparse`
  plays the same role. Production codes use more compact variants of
  the coordinate format, for instance storing the entries row by row
  so that the row index need not be repeated, but the principle is the
  same.#extra

  === Operations with sparse matrices

  Sparse storage also makes operations cheaper, because the zeros never
  need to be touched.

  #proposition(title: "Cost of sparse sums and products")[
    Let $A, B in RR^(n times n)$ be stored in a sparse format and
    $x in RR^n$. Then $A + B$ can be computed with
    $O(op("nnz")(A) + op("nnz")(B))$ operations, and $A x$ with at most
    $2 op("nnz")(A)$ flops.
  ] <prop:sp-operations>

  #proof[
    An entry of $A + B$ can be nonzero only if the same entry of $A$ or
    of $B$ is nonzero; all other entries of the sum are zero and need no
    work. So it suffices to go through the stored entries of $A$ and of
    $B$, adding the values that share a position. For the product, entry
    $i$ of $A x$ is $sum_j a_(i j) x_j$, and only the terms with
    $a_(i j) != 0$ contribute. Each stored entry $a_(i j)$ is used once,
    with one multiplication and one addition.
  ]

  For example, the matrix $B$ with $b_(1 1) = 2$, $b_(1 2) = 1$ and
  all other entries zero is stored as two triples, and $A + B$, with
  $A$ of @ex:sp-coordinate, needs one addition, in position $(1, 1)$;
  the other three nonzero entries of the sum are copied. A dense
  algorithm would perform $16$ additions. The general lesson is simple:
  whenever a matrix is sparse, exploit it.

  === Graphs and adjacency matrices

  Graphs are a major source of sparse matrices. A _graph_ consists of
  vertices, numbered $1, dots, n$, and edges, each connecting two
  vertices; we consider undirected graphs, where an edge between $i$
  and $j$ has no direction.

  #definition(title: "Adjacency matrix")[
    The _adjacency matrix_ of a graph with vertices $1, dots, n$ is the
    matrix $A in RR^(n times n)$ with $a_(i j) = 1$ if there is an edge
    between $i$ and $j$, and $a_(i j) = 0$ otherwise.
  ] <def:adjacency-matrix>

  For an undirected graph the adjacency matrix is symmetric, and
  $op("nnz")(A)$ is twice the number of edges. Most graphs of
  applications have far fewer edges than the $n (n - 1) \/ 2$
  possible ones, so their adjacency matrices are sparse.

  #example(title: "A small graph")[
    The graph with vertices $1, dots, 5$ and edges $1$--$2$, $2$--$3$,
    $3$--$4$, $3$--$5$, $4$--$5$ has the adjacency matrix
    $ A = mat(0, 1, 0, 0, 0; 1, 0, 1, 0, 0; 0, 1, 0, 1, 1;
      0, 0, 1, 0, 1; 0, 0, 1, 1, 0), $ <nonum-eq>
    with $10$ nonzero entries out of $25$ (@fig:sp-adjacency).
  ] <ex:sp-adjacency>

  #figure(diagram(length: 1cm, {
    import cetz.draw: *
    let pos = ("1": (0, 0.9), "2": (0.9, 0.9), "3": (1.8, 0.9),
      "4": (2.6, 1.5), "5": (2.6, 0.3))
    let edges = ((1, 2), (2, 3), (3, 4), (3, 5), (4, 5))
    fig-graph(pos, edges)
    let off = ()
    for (i, j) in edges { off.push((i, j)); off.push((j, i)) }
    fig-spy(5, origin: (4, 1.8), layers: ((fig-colors.primary, off),),
      label: $A$)
  }), caption: [A graph with five vertices and the sparsity pattern of
    its adjacency matrix. Each edge $i$--$j$ gives two dots, in
    positions $(i, j)$ and $(j, i)$, so the pattern is symmetric.])
  <fig:sp-adjacency>

  Conversely, every symmetric sparsity pattern defines a graph. This
  correspondence will be the key to understanding the factorization of
  sparse matrices in @sec:sp-elimination-game.

  == Banded Matrices <sec:sp-banded>

  Sums and products are cheap for sparse matrices. What about linear
  systems? The standard tool is a factorization (@sec:ls-lu), so the
  question is whether the factors of a sparse matrix are sparse too.
  If $A$ is diagonal, the answer is trivially yes: $L = I$ and
  $U = A$. The first interesting case is the tridiagonal one.

  #definition(title: "Tridiagonal and banded matrices")[
    A matrix $A in RR^(n times n)$ is _tridiagonal_ if $a_(i j) = 0$
    whenever $abs(i - j) > 1$: its nonzero entries lie on the main
    diagonal, the first superdiagonal and the first subdiagonal. More
    generally, $A$ is _banded_ with _bandwidth_ $p$ if $a_(i j) = 0$
    whenever $abs(i - j) > p$. A matrix is _lower bidiagonal_ if its
    nonzero entries lie on the main diagonal and the first subdiagonal,
    and _upper bidiagonal_ if they lie on the main diagonal and the
    first superdiagonal.
  ] <def:banded>

  A tridiagonal matrix has bandwidth $1$ and at most $3 n - 2$ nonzero
  entries. Tridiagonal matrices are special, but they occur often: for
  example, when a second derivative $u''(t)$ is approximated on a grid
  of equally spaced points $t_i$ by
  $(u(t_(i-1)) - 2 u(t_i) + u(t_(i+1))) \/ h^2$, each equation couples
  a point only with its two neighbors, and the matrix is tridiagonal.
  Some algorithms also first reduce a matrix to tridiagonal form.

  Consider the first step of Gaussian elimination on a tridiagonal
  matrix. Below the pivot $a_(1 1)$ there is only one nonzero entry,
  $a_(2 1)$, so only row $2$ must be modified; rows $3, dots, n$
  already have a zero in column 1. Moreover, row $1$ has only two
  nonzero entries, so subtracting a multiple of it from row $2$
  changes only the entry $a_(2 2)$ (and makes $a_(2 1)$ zero). The
  trailing matrix is again tridiagonal, and every later step looks the
  same. So the Gauss matrix $E_k$ has a single nonzero entry below the
  diagonal, $L$ is lower bidiagonal, and $U$ is upper bidiagonal with
  the same superdiagonal as $A$ (@fig:sp-tridiagonal).

  #example(title: "LU factorization of a tridiagonal matrix", extra: true)[
    For
    $ A = mat(2, -1, 0, 0; -1, 2, -1, 0; 0, -1, 2, -1; 0, 0, -1, 2) $
    <nonum-eq>
    the pivots are $2$, $2 - 1/2 = 3/2$, $2 - 2/3 = 4/3$ and
    $2 - 3/4 = 5/4$, and the multipliers are $-1/2$, $-2/3$, $-3/4$.
    Hence
    $ L = mat(1, 0, 0, 0; -1/2, 1, 0, 0; 0, -2/3, 1, 0; 0, 0, -3/4, 1),
      quad
      U = mat(2, -1, 0, 0; 0, 3/2, -1, 0; 0, 0, 4/3, -1;
        0, 0, 0, 5/4). $ <nonum-eq>
    Each step costs three flops: one division for the multiplier, one
    multiplication and one subtraction for the new pivot.
  ] <ex:sp-tridiagonal>

  #figure(diagram(length: 1cm, {
    import cetz.draw: *
    let n = 6
    let edges = range(1, n).map(i => (i, i + 1))
    let low = range(1, n).map(i => (i + 1, i))
    let up = range(1, n).map(i => (i, i + 1))
    let dg = range(1, n + 1).map(i => (i, i))
    fig-spy(n, origin: (0, 0), layers: ((fig-colors.primary,
      fig-full(n, edges)),), label: $A$)
    fig-spy(n, origin: (3, 0), layers: ((fig-colors.primary, dg + low),),
      label: $L$)
    fig-spy(n, origin: (6, 0), layers: ((fig-colors.primary, dg + up),),
      label: $U$)
  }), caption: [Sparsity patterns of a tridiagonal matrix $A$ and of its
    LU factors. No new nonzero entries appear: $L$ is lower bidiagonal
    and $U$ is upper bidiagonal, so both have about $2 n$ nonzero
    entries.]) <fig:sp-tridiagonal>

  The same argument works for any bandwidth: during elimination, the
  nonzero entries never leave the band.

  #theorem(title: "LU factorization of banded matrices")[
    Let $A in RR^(n times n)$ be banded with bandwidth $p$, and assume
    that Gaussian elimination without pivoting (@alg:lu) meets no zero
    pivot. Then $ell_(i j) = 0$ for $i - j > p$ and $u_(i j) = 0$ for
    $j - i > p$: both factors have bandwidth $p$. The factorization
    costs at most $(2 p^2 + p)(n - 1)$ flops, that is,
    $3 (n - 1)$ for a tridiagonal matrix.#extra
  ] <thm:sp-banded-lu>

  #proof(extra: true)[
    The idea is that step $k$ only combines rows and columns that are
    within distance $p$ of the pivot. In column $k$, only the rows
    $i = k + 1, dots, k + p$ can have a nonzero entry below the pivot,
    so only these rows get a nonzero multiplier, and $ell_(i k) = 0$ for
    $i > k + p$. In row $k$, only the columns $j = k, dots, k + p$ can
    be nonzero, so the update $a_(i j) = a_(i j) - ell_(i k) a_(k j)$
    changes only entries with $k < i <= k + p$ and $k < j <= k + p$.
    For these, $abs(i - j) < p$, so the trailing matrix again has
    bandwidth $p$, and the same holds at every step. The rows of $U$
    are the pivot rows, so $u_(i j) = 0$ for $j - i > p$. Step $k$
    computes at most $p$ multipliers and updates at most $p^2$ entries
    with two flops each, so it costs at most $2 p^2 + p$ flops; there are
    $n - 1$ steps.
  ]

  For a fixed bandwidth, the cost of the factorization is therefore
  $O(n)$ instead of $O(n^3)$. Compared with the general case, two
  things are saved: each step updates $p$ rows instead of $n - k$, and
  in each of these rows it touches $p$ entries instead of $n - k$. For
  example, with $5$ nonzero diagonals ($p = 2$), $L$ has $3$ nonzero
  diagonals (including its unit diagonal) and $U$ has $3$ as well. If
  $A$ is SPD, the Cholesky factor (@def:cholesky) has the same lower
  bandwidth $p$, since it is $L D^(1/2)$ (@thm:cholesky).#extra Row
  exchanges, on the other hand, can widen the band: with partial
  pivoting the upper factor can have bandwidth up to $2 p$.#extra

  === Triangular systems with sparse factors

  The factorization is only half of the work: we still have to solve
  the two triangular systems, which cost $n^2$ flops each for full
  triangular matrices (@prop:ls-cost-triangular). With a bidiagonal
  factor we can do better. Let $L$ be lower bidiagonal, with diagonal
  entries $ell_1, dots, ell_n$ and subdiagonal entries
  $s_1, dots, s_(n-1)$. The equations of $L x = b$ are
  $ ell_1 x_1 = b_1, quad
    s_(k-1) x_(k-1) + ell_k x_k = b_k quad (k = 2, dots, n). $
  <nonum-eq>
  In the general forward substitution the equations become longer and
  longer; here each one has at most two terms, so
  $x_k = (b_k - s_(k-1) x_(k-1)) \/ ell_k$ costs three flops and the
  whole solve costs $3 n - 2$ flops. The general rule is the
  following.

  #proposition(title: "Cost of sparse triangular solves")[
    Let $L in RR^(n times n)$ be lower triangular and invertible. Forward
    substitution (@alg:forward-substitution) that skips the zero entries
    of $L$ solves $L x = b$ with $2 op("nnz")(L) - n$ flops. The same
    holds for backward substitution with an upper triangular matrix.
  ] <prop:sp-triangular-solve>

  #proof(extra: true)[
    In @eq:forward-substitution, each nonzero off-diagonal entry
    $ell_(i j)$ contributes one multiplication and one subtraction, and
    each of the $n$ diagonal entries one division. This gives
    $2 (op("nnz")(L) - n) + n$ flops.
  ]

  For a full lower triangular matrix,
  $op("nnz")(L) = n (n + 1) \/ 2$ and we recover the $n^2$ flops of
  @prop:ls-cost-triangular. So for a tridiagonal $A$ the complete
  solution of $A x = b$ --- factorization and two bidiagonal solves ---
  costs $O(n)$ flops, which is optimal up to the constant, since even
  reading $A$ and $b$ takes $O(n)$ operations.

  #important-box[
    Tridiagonal and, more generally, banded systems with a small
    bandwidth are solved in $O(n)$ flops, because Gaussian elimination
    creates no nonzero entries outside the band. More generally, once
    the factors are known, a solve costs a number of flops proportional
    to the number of nonzero entries of the factors, not to $n^2$.
  ]

  == Fill-In and the Envelope <sec:sp-envelope>

  Banded matrices behave well, but not all sparse matrices do. In
  general, the factors of a sparse matrix have nonzero entries in
  positions where the matrix itself has zeros.

  #definition(title: "Fill-in")[
    Let $A$ be factorized as $A = L U$ or, if $A$ is SPD, as
    $A = L L^T$. The _fill-in_ consists of the positions $(i, j)$ where
    $a_(i j) = 0$ but the factor $L$ (or $U$) has a nonzero entry.
  ] <def:fill-in>

  Fill-in costs memory, since the new entries must be stored, and time,
  since both the factorization and the triangular solves work on them
  (@prop:sp-triangular-solve). The most striking example is the
  _arrow matrix_, which is SPD for a suitable choice of values, with
  nonzero entries only on the diagonal, in the first row and in the
  first column. The first step of elimination subtracts a multiple of
  row 1, which is full, from every other row, so the trailing matrix
  becomes full and so does $L$: a matrix with $3 n - 2$ nonzero entries
  produces a factor with $n (n + 1) \/ 2$. Now number the unknowns in
  the reverse order, so that the full row and column come last. Then
  every elimination step works on a row that has only two nonzero
  entries, its pivot and its last entry, and there is no fill-in at all
  (@fig:sp-arrow). The same matrix, with its rows and columns in a
  different order, gives a factor of size $O(n^2)$ in one case and
  $O(n)$ in the other.

  #figure(diagram(length: 1cm, {
    import cetz.draw: *
    let n = 5
    let arrow = range(2, n + 1).map(j => (1, j))
    let rev = range(1, n).map(j => (n, j))
    let lowA = fig-lower(n, arrow)
    let new = ()
    for i in range(1, n + 1) {
      for j in range(1, i + 1) {
        if not lowA.contains((i, j)) { new.push((i, j)) }
      }
    }
    fig-spy(n, origin: (0, 0), layers: ((fig-colors.primary,
      fig-full(n, arrow)),), label: $A$)
    fig-spy(n, origin: (2.5, 0), layers: ((fig-colors.primary, lowA),
      (fig-colors.secondary, new)), label: $L$)
    fig-spy(n, origin: (6, 0), layers: ((fig-colors.primary,
      fig-full(n, rev)),), label: $P A P^T$)
    fig-spy(n, origin: (8.5, 0), layers: ((fig-colors.primary,
      fig-lower(n, rev)),), label: $tilde(L)$)
  }), caption: [Left: an arrow matrix and its Cholesky factor; the
    fill-in (dots in the second color) makes $L$ completely full.
    Right: the same matrix with the first and last unknowns exchanged;
    its Cholesky factor $tilde(L)$ has no fill-in.]) <fig:sp-arrow>

  === The envelope

  Can we predict where fill-in may occur, before computing the
  factorization? A first answer looks at the leftmost nonzero entry of
  each row.

  #definition(title: "Envelope")[
    Let $A in RR^(n times n)$ have nonzero diagonal entries. For each
    row $i$, let
    $ J_i (A) = min { j : a_(i j) != 0 } $ <nonum-eq>
    be the column index of the leftmost nonzero entry of row $i$. The
    _envelope_ of $A$ is the set of positions
    $ op("Env")(A) = { (i, j) : J_i (A) <= j <= i }. $ <nonum-eq>
  ] <def:envelope>

  In words: in each row, the envelope starts at the first nonzero entry
  and goes right up to the diagonal (included). For a tridiagonal
  matrix the envelope is exactly the lower bidiagonal part, that is,
  the pattern of $L$ found in @sec:sp-banded. For the arrow matrix of
  @fig:sp-arrow the envelope is the whole lower triangle, while for the
  reversed arrow it contains only the diagonal and the last row.

  #theorem(title: "Fill-in stays in the envelope")[
    Let $A in RR^(n times n)$ be SPD with Cholesky factorization
    $A = L L^T$. Then $ell_(i j) = 0$ whenever $(i, j) in.not
    op("Env")(A)$. In other words, the sparsity pattern of $L$ is
    contained in the envelope of $A$.
  ] <thm:sp-envelope>

  #proof(extra: true)[
    The idea is to compute row $i$ of $L$ by forward substitution and to
    see that leading zeros stay zeros. Since $L$ is lower triangular,
    entry $(i, j)$ of $A = L L^T$ with $j < i$ reads
    $ a_(i j) = sum_(k=1)^j ell_(i k) ell_(j k). $ <nonum-eq>
    For $j = 1, dots, i - 1$ these are the equations of the lower
    triangular system whose matrix consists of the first $i - 1$ rows
    and columns of $L$, whose unknowns are $ell_(i 1), dots,
    ell_(i, i-1)$, and whose right-hand side is
    $(a_(i 1), dots, a_(i, i-1))$. Forward substitution gives
    $ ell_(i j) = 1 / ell_(j j) (a_(i j) - sum_(k=1)^(j-1) ell_(i k)
      ell_(j k)). $ <nonum-eq>
    Now let $j < J_i (A)$, so that $a_(i 1) = dots.c = a_(i j) = 0$. For
    $j = 1$ the formula gives $ell_(i 1) = a_(i 1) \/ ell_(1 1) = 0$. If
    $ell_(i 1), dots, ell_(i, j-1)$ are already known to be zero, then
    the sum vanishes and $a_(i j) = 0$, so $ell_(i j) = 0$. By induction,
    $ell_(i j) = 0$ for every $j < J_i (A)$. Entries with $j > i$ are
    zero because $L$ is lower triangular.
  ]

  So a small envelope guarantees a sparse Cholesky factor. The theorem
  explains @fig:sp-arrow: the reversed arrow has no fill-in because its
  envelope contains only positions where $A$ is already nonzero. Note
  that the theorem gives only an upper bound: positions inside the
  envelope may well remain zero. If the only off-diagonal nonzero
  entries of a $4 times 4$ SPD matrix are $a_(4 1) = a_(1 4)$, the
  envelope of row $4$ is the whole row up to the diagonal, but, as we
  will see in @sec:sp-elimination-game, $L$ has no fill-in at all.#extra

  === Reordering

  The arrow example shows that the order of the unknowns matters. To
  reorder, we use a permutation matrix $P$ (@def:permutation-matrix)
  on both sides: $tilde(A) = P A P^T$ permutes the rows and the columns
  of $A$ in the same way. This keeps the matrix symmetric, and also SPD,
  since for $x != 0$ the vector $P^T x$ is nonzero and
  $x^T tilde(A) x = (P^T x)^T A (P^T x) > 0$. Reordering does not change
  the problem. Since $P$ is orthogonal, $A = P^T tilde(A) P$, and
  $ A x = b quad <==> quad P^T tilde(A) P x = b quad <==> quad
    tilde(A) (P x) = P b. $ <nonum-eq>
  So we solve $tilde(A) y = P b$, using the Cholesky factor of
  $tilde(A)$, and recover $x = P^T y$. Multiplying by $P$ and $P^T$
  only moves entries around and costs no flops. In the arrow example,
  $P$ exchanges the first and last unknowns, and the cost of the
  solution drops from $O(n^3)$ to $O(n)$.

  #important-box[
    The Cholesky factor of a sparse matrix need not be sparse: fill-in
    can make it full. But the amount of fill-in depends on the order of
    the unknowns, and a symmetric reordering $P A P^T$ can reduce it
    dramatically, without changing the solution.
  ]

  == The Elimination Game <sec:sp-elimination-game>

  The envelope can overestimate the fill-in. To predict it exactly, we
  look at elimination through the graph of the matrix.

  #definition(title: "Graph of a symmetric matrix")[
    The _graph_ of a symmetric $A in RR^(n times n)$ has vertices
    $1, dots, n$ and an edge between $i != j$ whenever $a_(i j) != 0$.
    The diagonal entries are ignored. The _neighbors_ of a vertex are
    the vertices connected to it by an edge.
  ] <def:matrix-graph>

  Consider the first step of the Cholesky factorization, written as in
  the proof of @thm:ldlt. The trailing block becomes
  $ s_(i j) = a_(i j) - (a_(i 1) a_(1 j)) / a_(1 1), quad
    i, j = 2, dots, n. $ <nonum-eq>
  The entry $s_(i j)$ can be nonzero in two cases: if $a_(i j) != 0$,
  or if both $a_(i 1)$ and $a_(1 j)$ are nonzero, that is, if $i$ and
  $j$ are both neighbors of vertex $1$. In graph terms, eliminating the
  first unknown removes vertex $1$ and connects all its neighbors with
  each other. A set of vertices all connected with each other is called
  a _clique_. Column $1$ of the Cholesky factor is the first column of
  $A$ divided by $sqrt(a_(1 1))$, so it is nonzero exactly at the
  neighbors of $1$. Repeating the argument on the trailing block gives
  the following procedure.#extra

  #algorithm(title: "Elimination game")[
    Input: the graph of a symmetric $A in RR^(n times n)$. Output: the
    fill-in of the Cholesky factor.
    + For $i = 1, dots, n$:
    + #h(1em) connect all the neighbors of vertex $i$ with each other
      (turn them into a clique), recording every new edge;
    + #h(1em) delete vertex $i$ and its edges.
    + The new edges $j$--$k$ with $j > k$ are the fill-in positions
      $(j, k)$ of $L$.
  ] <alg:elimination-game>

  The pattern of the Cholesky factor is then the lower triangle of the
  pattern of $A$ together with the new edges. This prediction is
  exact, except in the rare case where two nonzero numbers cancel
  exactly in the subtraction above; for this reason the predicted
  pattern is also called the _structural_ pattern of $L$. The envelope
  of @thm:sp-envelope, in contrast, is only an upper bound. In the
  $4 times 4$ example of @sec:sp-envelope, vertex $1$ has the single
  neighbor $4$, so no edge is created anywhere and $L$ has the same
  pattern as the lower triangle of $A$, although the envelope also
  contains $(4, 2)$ and $(4, 3)$.#extra

  #example(title: "Running the elimination game")[
    Let $A in RR^(6 times 6)$ be SPD with the graph whose edges are
    $1$--$2$, $1$--$3$, $1$--$5$, $2$--$4$, $2$--$5$, $3$--$6$,
    $4$--$5$, $4$--$6$ (@fig:sp-elimination-game). Eliminating vertex
    $1$, whose neighbors are $2, 3, 5$, creates the edges $2$--$3$ and
    $3$--$5$ ($2$--$5$ already exists). Vertex $2$ now has the neighbors
    $3, 4, 5$, and eliminating it creates $3$--$4$. Vertex $3$ has the
    neighbors $4, 5, 6$, and eliminating it creates $5$--$6$. The
    neighbors of $4$, namely $5$ and $6$, are already connected, and
    the last two steps create nothing. So the fill-in is
    $(3, 2)$, $(5, 3)$, $(4, 3)$, $(6, 5)$, and $L$ has
    $14 + 4 = 18$ nonzero entries, where $14$ is the number of nonzero
    entries in the lower triangle of $A$. In this example the pattern of
    $L$ coincides with the envelope of $A$, which also has $18$
    positions.
  ] <ex:sp-elimination-game>

  #figure(diagram(length: 1cm, {
    import cetz.draw: *
    let pos = ("1": (0, 1), "2": (1, 2), "3": (0.6, 0), "4": (2.2, 1.4),
      "5": (1.4, 1.1), "6": (2, 0))
    let sub(keep) = {
      let d = (:)
      for (k, v) in pos { if int(k) >= keep { d.insert(k, v) } }
      d
    }
    let edges = ((1, 2), (1, 3), (1, 5), (2, 4), (2, 5), (3, 6), (4, 5),
      (4, 6))
    let alive(es, keep) = es.filter(e => calc.min(..e) >= keep)
    let e2 = edges + ((2, 3), (3, 5))
    let e3 = e2 + ((3, 4),)
    fig-graph(pos, edges, new-edges: ((2, 3), (3, 5)), active: 1)
    fig-graph(sub(2), alive(e2, 2), new-edges: ((3, 4),), active: 2,
      origin: (2.9, 0))
    fig-graph(sub(3), alive(e3, 3), new-edges: ((5, 6),), active: 3,
      origin: (5.8, 0))
    let new = ((3, 2), (5, 3), (4, 3), (6, 5))
    fig-spy(6, origin: (8.6, 2.05), shade: fig-envelope(6, edges),
      layers: ((fig-colors.primary, fig-lower(6, edges)),
        (fig-colors.secondary, new)), label: $L$)
  }), caption: [The elimination game of @ex:sp-elimination-game. In
    each graph the vertex about to be eliminated is highlighted, and the
    edges created by its elimination are dashed. Right: the pattern of
    the Cholesky factor, with the fill-in in the second color and the
    envelope of $A$ shaded.]) <fig:sp-elimination-game>

  == Reordering Strategies <sec:sp-orderings>

  Reordering the unknowns is the same as renumbering the vertices of
  the graph: the graph does not change, only the order in which the
  elimination game visits it. We therefore look for an ordering that
  produces little fill-in. Finding an ordering with the minimum
  possible fill-in is a very hard combinatorial problem (it is
  NP-hard#extra), so in practice one uses heuristics, which are fast and
  usually give good orderings, without a guarantee. We present two of
  them on the same example.

  #example(title: "Fill-in in the natural order")[
    Let $A in RR^(6 times 6)$ be SPD with the graph whose edges are
    $1$--$2$, $1$--$3$, $1$--$4$, $1$--$6$, $2$--$5$, $2$--$6$,
    $3$--$4$, $4$--$6$. The lower triangle of $A$ has $6 + 8 = 14$
    nonzero entries. In the given order, vertex $1$ has the four
    neighbors $2, 3, 4, 6$, and eliminating it creates the edges
    $2$--$3$, $2$--$4$ and $3$--$6$. Vertex $2$ then has the neighbors
    $3, 4, 5, 6$, and eliminating it creates $3$--$5$, $4$--$5$ and
    $5$--$6$. The remaining vertices form a clique and nothing else is
    created. The Cholesky factor has $14 + 6 = 20$ nonzero entries
    (@fig:sp-orderings, left).
  ] <ex:sp-natural-order>

  The trouble in this example is that vertex $1$, eliminated first, has
  many neighbors, and they all become connected. This suggests
  eliminating first the vertices with few neighbors.

  === Minimum degree ordering

  The _degree_ of a vertex is its number of neighbors. The _minimum
  degree_ ordering builds the new numbering during the elimination
  game: at each step it chooses, among the vertices still present, one
  of minimum degree in the current graph.

  #algorithm(title: "Minimum degree ordering")[
    Input: the graph of a symmetric $A in RR^(n times n)$. Output: a new
    numbering of the vertices.
    + For $k = 1, dots, n$:
    + #h(1em) choose a vertex $v$ of minimum degree in the current graph
      (ties are broken arbitrarily) and give it the number $k$;
    + #h(1em) connect all the neighbors of $v$ with each other, then
      delete $v$.
  ] <alg:minimum-degree>

  On the graph of @ex:sp-natural-order, the old vertex $5$ has degree
  $1$ and becomes vertex $1$; its only neighbor needs no new edge.
  Next, the old vertices $2$ and $3$ both have degree $2$; we choose
  the old $2$, whose neighbors $1$ and $6$ are already connected, as
  vertex $2$. Now the old vertices $3$ and $6$ have degree $2$; we
  choose the old $6$, whose neighbors $1$ and $4$ are already
  connected, as vertex $3$. The three remaining vertices form
  a triangle and are numbered in any order, for instance old $4$, $3$,
  $1$ as $4$, $5$, $6$. No edge was ever created: the reordered matrix
  $tilde(A)$ has no fill-in at all, and its Cholesky factor has only
  $14$ nonzero entries instead of $20$. One can check this with the
  envelope as well: the edges of $tilde(A)$ are $1$--$2$, $2$--$3$,
  $2$--$6$, $3$--$4$, $3$--$6$, $4$--$5$, $4$--$6$, $5$--$6$, and every
  position of the envelope of $tilde(A)$ is already a nonzero entry,
  so by @thm:sp-envelope there is no room for fill-in.

  Such a perfect result is not always possible, but the minimum degree
  ordering usually reduces the fill-in a lot. Updating the degrees
  exactly after each elimination is expensive, so practical codes use
  _approximate minimum degree_ (AMD) variants, which follow the same
  idea.

  === Reverse Cuthill--McKee ordering

  The second heuristic aims at a small envelope, that is, at a matrix
  whose nonzero entries are close to the diagonal, as in a banded
  matrix. It numbers the vertices in "layers" around a starting vertex,
  so that neighboring vertices get close numbers.

  #algorithm(title: "Reverse Cuthill–McKee ordering")[
    Input: the graph of a symmetric $A in RR^(n times n)$ (connected).
    Output: a new numbering of the vertices.
    + Give the number $1$ to a starting vertex, typically one of minimum
      degree.
    + For $k = 1, 2, dots$, until all vertices are numbered: give the
      next free numbers to the not yet numbered neighbors of vertex
      $k$, in order of increasing degree (ties broken arbitrarily).
    + Reverse the numbering: vertex number $k$ gets the number
      $n + 1 - k$.
  ] <alg:rcm>

  Without the last step, this is the _Cuthill--McKee_ ordering. One can
  prove that the reversed ordering always has an envelope at most as
  large as the original one, and often much smaller; we omit the proof.
  If the graph is not connected, the procedure is repeated on each
  connected piece.#extra

  On the graph of @ex:sp-natural-order, we start from the old vertex
  $5$, of degree $1$, which gets the number $1$. Its only neighbor, the
  old $2$, gets $2$. The unnumbered neighbors of the old $2$ are the
  old $6$ (degree $3$) and the old $1$ (degree $4$), which get $3$ and
  $4$ in this order. The old $6$ adds its unnumbered neighbor, the old
  $4$, as $5$, and the old $1$ adds the old $3$ as $6$. Reversing, the
  old vertices $3, 4, 1, 6, 2, 5$ get the numbers $1, 2, 3, 4, 5, 6$.
  The reordered matrix has the edges $1$--$2$, $1$--$3$, $2$--$3$,
  $2$--$4$, $3$--$4$, $3$--$5$, $4$--$5$, $5$--$6$: it is banded with
  bandwidth $2$. Again its envelope contains only nonzero entries, so
  there is no fill-in and the Cholesky factor has $14$ nonzero entries.
  @tab:sp-orderings collects the three numberings.

  #figure(
    table(
      columns: 7,
      align: center,
      table.vline(x: 1, stroke: 0.6pt + fig-colors.muted),
      table.header([Old vertex], [1], [2], [3], [4], [5], [6]),
      [Minimum degree], [6], [2], [5], [4], [1], [3],
      [Reverse Cuthill--McKee], [3], [5], [1], [2], [6], [4],
    ),
    caption: [New numbers of the vertices of @ex:sp-natural-order under
      the two orderings.],
  ) <tab:sp-orderings>

  #figure(diagram(length: 1cm, {
    import cetz.draw: *
    let nat = ((1, 2), (1, 3), (1, 4), (1, 6), (2, 5), (2, 6), (3, 4),
      (4, 6))
    let md = ((1, 2), (2, 3), (2, 6), (3, 4), (3, 6), (4, 5), (4, 6),
      (5, 6))
    let rcm = ((1, 2), (1, 3), (2, 3), (2, 4), (3, 4), (3, 5), (4, 5),
      (5, 6))
    let new = ((3, 2), (4, 2), (6, 3), (5, 3), (5, 4), (6, 5))
    fig-spy(6, origin: (0, 0), layers: ((fig-colors.primary,
      fig-lower(6, nat)), (fig-colors.secondary, new)),
      label: [natural: $20$])
    fig-spy(6, origin: (3.2, 0), layers: ((fig-colors.primary,
      fig-lower(6, md)),), label: [minimum degree: $14$])
    fig-spy(6, origin: (6.4, 0), layers: ((fig-colors.primary,
      fig-lower(6, rcm)),), label: [RCM: $14$])
  }), caption: [Sparsity patterns of the Cholesky factor of the matrix
    of @ex:sp-natural-order, with the number of nonzero entries. In the
    natural order six fill-in entries appear (second color); after
    either reordering there is none.]) <fig:sp-orderings>

  In Octave, the functions `symamd` (approximate minimum degree) and
  `symrcm` (reverse Cuthill--McKee) compute such orderings for a sparse
  symmetric matrix `A`; they return a permutation vector `p`, and
  `A(p, p)` is the reordered matrix $P A P^T$.#extra

  #important-box[
    The strategy for a sparse symmetric system is: reorder, then
    factorize, then solve. Minimum degree eliminates first the vertices
    that create few new edges; reverse Cuthill--McKee makes the matrix
    as banded as possible. Neither is guaranteed to find the best
    ordering, and for some matrices every ordering leaves a lot of
    fill-in. When the factors are still too large, a direct method is
    no longer practical, and iterative methods, which only need
    products with $A$, become the method of choice.
  ]
]
