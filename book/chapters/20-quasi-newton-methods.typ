#import "../lib.typ": *

#let chapter-abstract = [
  Newton's method converges very fast, but each iteration forms the
  Hessian and solves a linear system with it, at a cost of $O(n^2)$
  memory and $O(n^3)$ operations. Quasi-Newton methods keep most of
  the speed at a fraction of the cost. They replace the Hessian by a
  matrix built only from gradients, chosen by three requirements: it
  is positive definite, it satisfies the secant equation, and it is as
  close as possible to the previous matrix. The Wolfe condition makes
  these requirements compatible. The resulting BFGS formula updates
  an approximation of the inverse Hessian directly, with a rank-two
  correction, so each iteration costs only $O(n^2)$ and needs no
  linear system. In practice BFGS converges superlinearly, almost
  like Newton's method. For very large problems, limited-memory BFGS
  stores only a few recent pairs of vectors and costs $O(k n)$ per
  iteration.
]

#chapter(title: "Quasi-Newton Methods", abstract: chapter-abstract,
  toc: true)[
  == From Newton to Quasi-Newton Methods <sec:qn-motivation>

  All the variants of Newton's method of the previous chapter share
  the same structure. At each iteration they take a symmetric positive
  definite matrix $M_k$ that is the Hessian or close to it, and move
  along the direction $d_k = -M_k^(-1) g_k$. The matrix twists the
  space so that the level sets of the function look rounder, and in
  the twisted space the method is just the gradient method
  (@sec:nm-metric). The trouble is the cost. The matrix changes at
  every iteration, so at every iteration we must form it, with $n^2$
  entries, and factorize it, with $O(n^3)$ operations. For problems
  with millions of variables this is far too much, however few the
  iterations.

  Suppose instead that, by some magic, an approximation of the
  _inverse_ $M_k^(-1)$ were available at every iteration. Then the
  direction would cost one matrix-vector product, that is, $O(n^2)$
  operations, and no linear system would be solved at all. For
  $n = 10^6$ this is the difference between about $10^12$ and $10^18$
  operations per iteration. Quasi-Newton methods achieve exactly this,
  and the magic is a clever but elementary idea.

  How close to the Hessian must the matrix be? Newton's method has
  quadratic convergence because it uses the exact Hessian. A slightly
  weaker property, superlinear convergence, requires much less: the
  matrix only needs to agree with the Hessian along the directions
  that the method actually takes.

  #theorem(title: "Dennis--Moré condition")[
    Let $f$ be twice continuously differentiable, with a Lipschitz
    continuous Hessian near a point $x^*$ where $nabla f(x^*) = 0$
    and $nabla^2 f(x^*)$ is positive definite. Let
    $x_(k+1) = x_k + d_k$ with $d_k = -M_k^(-1) g_k$, where the
    matrices $M_k$ are non-singular, and assume that $x_k -> x^*$ with
    $x_k != x^*$ for all $k$. Then the convergence is superlinear if
    and only if
    $ lim_(k -> infinity)
      norm((M_k - nabla^2 f(x^*)) d_k) / norm(d_k) = 0. $
    <eq:qn-dennis-more>
  ] <thm:qn-dennis-more>

  We do not prove this result. In words: the error $M_k - nabla^2
  f(x^*)$ of the matrix, applied to the direction actually taken and
  measured relative to the length of that direction, must go to zero.
  The division by $norm(d_k)$ makes the condition independent of the
  length of $d_k$. Along the direction $d_k$, the quadratic model
  built with $M_k$ and the one built with the true Hessian must look
  more and more alike; in all other directions $M_k$ may be quite
  wrong. This is a very weak requirement on $M_k$, and it is why many
  matrices other than the Hessian give fast methods.

  The theorem, however, does not tell us how to choose $M_k$: the
  condition involves $d_k$, which is computed from $M_k$ itself. To
  build a method, we follow an axiomatic approach, which is often a
  good idea in mathematics. First describe the space of possible
  choices, then state what we want, and finally look in that space for
  a choice that has the properties we want.

  == The Secant Equation <sec:qn-secant>

  At the iterate $x_k$, a quasi-Newton method uses the
  _quasi-second-order model_
  $ m_k (x) = f(x_k) + g_k^T (x - x_k)
    + 1/2 (x - x_k)^T H_k (x - x_k), $ <eq:qn-model>
  where the first-order part is exact, since we computed the gradient
  $g_k$, while $H_k$ is a symmetric matrix that plays the role of the
  Hessian and was chosen somehow at the previous iterations. We call
  it the _approximate Hessian_. If $H_k$ is positive definite, the
  model has a unique minimum, reached along the _quasi-Newton
  direction_ $d_k = -H_k^(-1) g_k$. The new iterate is
  $x_(k+1) = x_k + alpha_k d_k$, with a step size $alpha_k$ chosen by
  a line search, and there we compute $f(x_(k+1))$ and
  $g_(k+1) = nabla f(x_(k+1))$. The whole question is: how do we
  choose the next matrix $H_(k+1)$? Three requirements, or axioms,
  have proved to be the right ones.

  The first axiom is that $H_(k+1)$ is positive definite. Then the
  quasi-Newton direction is a descent direction, and it points to the
  minimum of the model.

  The second axiom asks the new model to agree with what we know about
  $f$. The gradient of the new model is
  $nabla m_(k+1)(x) = g_(k+1) + H_(k+1) (x - x_(k+1))$, so at
  $x_(k+1)$ it equals the true gradient $g_(k+1)$, whatever
  $H_(k+1)$ is. But we also know the true gradient $g_k$ at the
  previous point $x_k$, and we ask the new model to match it there
  too: $nabla m_(k+1)(x_k) = g_k$, that is,
  $g_(k+1) + H_(k+1) (x_k - x_(k+1)) = g_k$. With the notation
  $ s_k = x_(k+1) - x_k, quad y_k = g_(k+1) - g_k, $ <eq:qn-s-y>
  this condition becomes the _secant equation_
  $ H_(k+1) s_k = y_k. $ <eq:qn-secant>

  The secant equation is natural for another reason. By the integral
  form of the mean value theorem used in the proof of
  @thm:ls-fixed-linear, $y_k = overline(H)_k s_k$, where
  $overline(H)_k = integral_0^1 nabla^2 f(x_k + t s_k) dif t$ is the
  average of the true Hessians along the segment from $x_k$ to
  $x_(k+1)$. So the true Hessian, averaged along the step, satisfies
  the secant equation, and we ask the same of its approximation. In
  one variable the secant equation fixes the approximation completely,
  $h_(k+1) = (f'(x_(k+1)) - f'(x_k)) \/ (x_(k+1) - x_k)$, and Newton's
  method with this approximation of $f''$ is the secant method of
  @sec:ov-models.#extra

  The third axiom asks $H_(k+1)$ to be as close as possible to $H_k$.
  There are two reasons. The first is a principle of economy: do not
  invent new information, change what you know as little as the new
  data require. The second concerns convergence: when the iterates
  converge, $x_k$ and $x_(k+1)$ are close, and so are the true
  Hessians at these points. The approximate Hessian should then also
  change little; it should not jump around while the points are
  almost still.

  === When the axioms can be satisfied

  Before looking for a matrix with these properties, we must check
  that one exists. The secant equation is an unusual linear system:
  the vectors $s_k$ and $y_k$ are known, and the unknown is the matrix
  $H_(k+1)$. Multiply both sides of @eq:qn-secant on the left by
  $s_k^T$:
  $ s_k^T y_k = s_k^T H_(k+1) s_k. $ <nonum-eq>
  If $H_(k+1)$ is positive definite, the right-hand side is positive.
  So the first two axioms can only hold together if
  $ s_k^T y_k > 0, $ <eq:qn-curvature>
  the _curvature condition_. If it fails, we are asking for a positive
  definite matrix whose quadratic form is not positive at $s_k$: such
  a matrix does not exist.

  The vectors $s_k$ and $y_k$ look fixed, but they are not entirely:
  the direction $d_k$ is fixed, but the step size $alpha_k$ is still
  ours to choose. The Wolfe condition is exactly the right choice.

  #proposition(title: "The Wolfe condition gives the curvature condition")[
    Let $d_k$ be a descent direction, $g_k^T d_k < 0$, and let the step
    $alpha_k > 0$ satisfy the Wolfe condition @eq:ls-wolfe with
    $m_2 < 1$. Then $s_k = alpha_k d_k$ and $y_k = g_(k+1) - g_k$
    satisfy $s_k^T y_k > 0$.
  ] <prop:qn-wolfe-curvature>

  #proof(extra: true)[
    The idea is to read the Wolfe condition as a statement about $y_k$.
    In terms of gradients, the Wolfe condition says
    $g_(k+1)^T d_k >= m_2 thin g_k^T d_k$. Subtracting $g_k^T d_k$
    from both sides,
    $ y_k^T d_k = g_(k+1)^T d_k - g_k^T d_k
      >= (m_2 - 1) thin g_k^T d_k > 0, $ <nonum-eq>
    because $m_2 - 1 < 0$ and $g_k^T d_k < 0$. Multiplying by
    $alpha_k > 0$ gives $s_k^T y_k > 0$.
  ]

  So with Armijo--Wolfe steps, which we want anyway for convergence
  (@sec:ls-wolfe), the curvature condition holds automatically. Here
  the Wolfe condition is not just convenient for the theory: without
  it, the method may ask for a matrix that does not exist.

  #important-box[
    A quasi-Newton method chooses the next approximate Hessian
    $H_(k+1)$ by three axioms: it is positive definite; it satisfies
    the secant equation $H_(k+1) s_k = y_k$, so that the new model
    matches the gradients at both $x_k$ and $x_(k+1)$; and it is as
    close as possible to $H_k$. The first two are compatible only if
    $s_k^T y_k > 0$, which an Armijo--Wolfe line search guarantees.
  ]

  == The BFGS Update <sec:qn-bfgs>

  Once the curvature condition holds, there are very many matrices
  that satisfy the first two axioms. A symmetric matrix has about
  $n^2 \/ 2$ free entries, and the secant equation imposes only $n$
  linear conditions on them; positive definiteness excludes many
  matrices, but infinitely many remain. The third axiom selects one of
  them. We obtain once more an optimization problem over matrices, as
  for the modification of the Hessian (@prop:nm-shift-optimal): among
  all symmetric positive definite matrices $H$ with $H s_k = y_k$, find
  the one closest to $H_k$.

  The answer depends on how the distance is measured. With a suitably
  weighted Frobenius norm,#extra the problem has a closed-form
  solution. Write
  $ rho_k = 1 / (y_k^T s_k), $ <nonum-eq>
  which is positive by the curvature condition. The solution is
  $ H_(k+1) = (I - rho_k y_k s_k^T) H_k (I - rho_k s_k y_k^T)
    + rho_k y_k y_k^T, $ <eq:qn-dfp>
  known as the _DFP formula_, after Davidon, Fletcher and
  Powell.#extra The formula looks like magic, but its structure is
  simple. Expanding the product, $H_(k+1)$ is $H_k$ plus a few terms of
  the form $a b^T$, with vectors $a, b$ among $y_k$, $s_k$ and
  $H_k s_k$. Each such term is a matrix of rank one, and together they
  form a correction of rank at most two. So $H_(k+1)$ is obtained from
  $H_k$ with $O(n^2)$ operations, without any matrix-matrix product.

  === Updating the inverse

  This is not enough yet: to compute the direction we still need to
  solve a system with $H_(k+1)$, at a cost of $O(n^3)$. Here the
  low-rank structure helps again, through a classical identity.

  #theorem(title: "Sherman--Morrison--Woodbury formula")[
    Let $A in RR^(n times n)$ be non-singular and
    $U, V in RR^(n times p)$, and assume that the $p times p$ matrix
    $I + V^T A^(-1) U$ is non-singular. Then $A + U V^T$ is
    non-singular and
    $ (A + U V^T)^(-1) = A^(-1)
      - A^(-1) U (I + V^T A^(-1) U)^(-1) V^T A^(-1). $
    <eq:qn-smw>
  ] <thm:qn-smw>

  #proof(extra: true)[
    It is enough to multiply $A + U V^T$ by the right-hand side and
    check that the product is $I$. Write $C = I + V^T A^(-1) U$. The
    product is
    $ I + U V^T A^(-1) - U C^(-1) V^T A^(-1)
      - U V^T A^(-1) U C^(-1) V^T A^(-1)
      = I + U V^T A^(-1) - U (I + V^T A^(-1) U) C^(-1) V^T A^(-1), $
    <nonum-eq>
    and since $(I + V^T A^(-1) U) C^(-1) = I$, the last two terms
    cancel.
  ]

  In words: the inverse of a matrix plus a correction of rank $p$ is
  the old inverse plus a correction of rank $p$. If $A^(-1)$ is known
  and $p$ is small, the new inverse costs $O(n^2 p)$ operations
  instead of $O(n^3)$. Applied to the rank-two update, it means that
  if we know $H_k^(-1)$, we get $H_(k+1)^(-1)$ in $O(n^2)$ operations,
  and the direction $d_(k+1) = -H_(k+1)^(-1) g_(k+1)$ with one more
  matrix-vector product. At the start we choose $H_0 = I$, or a
  multiple $H_0 = (1 \/ delta) I$, whose inverse is trivial. From then
  on, every iteration costs $O(n^2)$.

  We can go one step further. The algorithm never uses $H_k$, only its
  inverse. So why not state the axioms directly for the inverse? Let
  $B_k = H_k^(-1)$. Then $H_(k+1)$ is positive definite if and only if
  $B_(k+1)$ is, and multiplying the secant equation
  @eq:qn-secant by $B_(k+1)$ on the left gives the _inverse secant
  equation_
  $ B_(k+1) y_k = s_k. $ <eq:qn-inverse-secant>
  It has the same form as @eq:qn-secant, with the roles of $s_k$ and
  $y_k$ exchanged. Now ask $B_(k+1)$ to be the positive definite
  matrix that satisfies @eq:qn-inverse-secant and is closest to $B_k$.
  Everything is symmetric: the solution is @eq:qn-dfp with $H$
  replaced by $B$ and $s$ exchanged with $y$.

  #definition(title: "BFGS update")[
    Given a symmetric positive definite $B_k$ and vectors $s_k, y_k$
    with $s_k^T y_k > 0$, let $rho_k = 1 \/ (y_k^T s_k)$. The _BFGS
    update_ is
    $ B_(k+1) = (I - rho_k s_k y_k^T) B_k (I - rho_k y_k s_k^T)
      + rho_k s_k s_k^T. $ <eq:qn-bfgs>
  ] <def:qn-bfgs>

  The name comes from Broyden, Fletcher, Goldfarb and Shanno. The DFP
  formula @eq:qn-dfp and the BFGS formula @eq:qn-bfgs are not the same
  update, even after inverting one of them, because they minimize
  different distances: one between the approximate Hessians, the other
  between their inverses. In practice BFGS works better, and it is
  the quasi-Newton update to use. The next result checks that it
  satisfies the first two axioms.

  #proposition(title: "Properties of the BFGS update")[
    Under the assumptions of @def:qn-bfgs, $B_(k+1)$ is symmetric
    positive definite and satisfies $B_(k+1) y_k = s_k$.
  ] <prop:qn-bfgs-properties>

  #proof(extra: true)[
    Symmetry is clear from @eq:qn-bfgs, since the two outer factors are
    transposes of each other. For the secant equation, note that
    $(I - rho_k y_k s_k^T) y_k = y_k - rho_k y_k (s_k^T y_k) = 0$,
    because $rho_k s_k^T y_k = 1$. So the first term of @eq:qn-bfgs
    vanishes when applied to $y_k$, and
    $B_(k+1) y_k = rho_k s_k (s_k^T y_k) = s_k$.

    For positive definiteness, take $z != 0$ and set
    $w = (I - rho_k y_k s_k^T) z = z - rho_k (s_k^T z) y_k$. Then
    $ z^T B_(k+1) z = w^T B_k w + rho_k (s_k^T z)^2. $ <nonum-eq>
    Both terms are non-negative, because $B_k$ is positive definite and
    $rho_k > 0$. If both were zero, we would have $s_k^T z = 0$, hence
    $w = z$, and then $w^T B_k w = z^T B_k z > 0$, a contradiction. So
    $z^T B_(k+1) z > 0$.
  ]

  To see the cost, expand @eq:qn-bfgs. With $w_k = B_k y_k$ (and
  using the symmetry of $B_k$),
  $ B_(k+1) = B_k - rho_k (s_k w_k^T + w_k s_k^T)
    + rho_k (1 + rho_k y_k^T w_k) s_k s_k^T. $ <eq:qn-bfgs-expanded>
  Computing $w_k$ is one matrix-vector product, and the rest consists
  of scalar products and of adding outer products of vectors to
  $B_k$: in total $O(n^2)$ operations. The quasi-Newton direction
  $d_k = -B_k g_k$ is one more matrix-vector product. No linear system
  is ever solved.

  #example(title: "BFGS on a quadratic function", extra: true)[
    Let $f(x) = 1/2 x^T Q x$ with $Q = diag(1, 4)$, so that
    $x^* = 0$, start from $x_0 = [1, 1]^T$ with $B_0 = I$, and use exact
    line searches. The gradient is $g_0 = Q x_0 = [1, 4]^T$, the first
    direction is $d_0 = -g_0$, a gradient step, and the exact step is
    $alpha_0 = (g_0^T g_0) \/ (g_0^T Q g_0) = 17 \/ 65$. This gives
    $x_1 = [48, -3]^T \/ 65$, $s_0 = -(17 \/ 65) [1, 4]^T$ and
    $y_0 = Q s_0 = -(17 \/ 65) [1, 16]^T$, so
    $s_0^T y_0 = 289 \/ 65 > 0$ and $rho_0 = 65 \/ 289$. The BFGS
    formula gives
    $ B_1 = 1 / 4225 mat(4417, -12; -12, 1057)
      approx mat(1.045, -0.003; -0.003, 0.250), $ <nonum-eq>
    already close to $Q^(-1) = diag(1, 0.25)$, although only one
    gradient difference has been seen. The next direction is
    $d_1 = -B_1 g_1 = (204 \/ 4225) [-16, 1]^T$, which is parallel
    to $-x_1$: it points exactly at the minimum. The exact step
    $alpha_1 = 65 \/ 68 approx 0.96$ lands on $x_2 = x^* = 0$, and the
    second update gives exactly $B_2 = Q^(-1)$. The gradient method
    with exact steps, on the same function, never reaches $x^*$ in a
    finite number of steps. On a quadratic function with exact line
    searches, BFGS always finds the minimum in at most $n$ iterations,
    and then $B_n = Q^(-1)$.
  ] <ex:qn-bfgs-quadratic>

  == The BFGS Method <sec:qn-bfgs-method>

  Putting the pieces together gives the method.

  #algorithm(title: "BFGS method")[
    Input: $f$ with its gradient, a starting point $x_0$, a tolerance
    $epsilon > 0$, a scale $delta > 0$, constants $0 < m_1 < m_2 < 1$.
    + Set $B_0 = delta I$ and compute $g_0 = nabla f(x_0)$.
    + For $k = 0, 1, 2, dots$:
      + If $norm(g_k) <= epsilon$, stop and return $x_k$.
      + Set $d_k = -B_k g_k$.
      + Find $alpha_k$ by the Armijo--Wolfe line search
        (@alg:ls-armijo-wolfe), with first trial step $alpha = 1$.
      + Set $x_(k+1) = x_k + alpha_k d_k$ and compute
        $g_(k+1) = nabla f(x_(k+1))$.
      + Set $s_k = x_(k+1) - x_k$, $y_k = g_(k+1) - g_k$, and compute
        $B_(k+1)$ by @eq:qn-bfgs-expanded.
  ] <alg:qn-bfgs>

  The first iteration is a gradient step: with $B_0 = delta I$, the
  direction is $-delta g_0$, the anti-gradient scaled by $delta$. The
  difference appears from the second iteration on. The gradient method
  uses each gradient once and then forgets it. BFGS does not forget:
  the vector $y_k$ contains the previous gradient, and $s_k$ records
  where it was computed. The method has a memory. Informally, it
  _learns_ the Hessian from the gradients: it accumulates curvature
  information and builds a matrix that behaves more and more like the
  inverse Hessian. Not everywhere, and not necessarily as a close
  approximation of the whole matrix, but along the directions that the
  method actually takes, which is what the Dennis--Moré condition
  @eq:qn-dennis-more asks for.

  The core of an implementation in Octave is short. Here `f` is a
  function that returns the value and the gradient at a point, and
  `armijo_wolfe` implements @alg:ls-armijo-wolfe and returns the step
  together with the value and the gradient at the new point.

  ```octave
  B = delta * eye(n);              % B_0 = delta I
  [v, g] = f(x);
  while norm(g) > tol
    d = -B * g;                    % quasi-Newton direction
    [alpha, v, gn] = armijo_wolfe(f, x, d, v, g);
    s = alpha * d;                 % s_k = x_(k+1) - x_k
    y = gn - g;                    % y_k = g_(k+1) - g_k
    rho = 1 / (y' * s);
    w = B * y;
    B = B - rho * (s * w' + w * s') + rho * (1 + rho * (y' * w)) * (s * s');
    x = x + s;
    g = gn;
  end
  ```

  The update is the expanded formula @eq:qn-bfgs-expanded. Seen
  without the theory behind it, this line looks like black magic; the
  three axioms explain where it comes from. Two practical choices
  deserve a comment. The scale $delta$ of $B_0$ matters: the
  experiments below use $delta = 1$, and better values exist. One could
  even start from a finite-difference approximation of the Hessian,
  but this is rarely worth its cost. The Armijo--Wolfe line search can
  also be replaced by backtracking, but then the curvature condition
  is no longer guaranteed, and an implementation must check
  $s_k^T y_k > 0$ and skip the update when it fails.#extra

  The DFP and BFGS updates are not the only ones. One can take
  combinations of the two, $(1 - phi) B^"BFGS"_(k+1)
  + phi B^"DFP"_(k+1)$, where $B^"DFP"_(k+1)$ is the inverse of
  @eq:qn-dfp. For $phi in [0, 1]$ this is a convex combination of
  positive definite matrices, which is positive definite; under
  suitable conditions even values outside $[0, 1]$ are allowed, and
  some combinations work better than either formula alone. In
  practice, BFGS is the standard choice.

  There is a convergence theory for BFGS, which shows superlinear
  convergence under a number of assumptions; we do not present it.
  What matters is that the method works extremely well in practice. It
  is usually the best method for unconstrained nonlinear optimization
  when matrices cannot be factorized. If the Hessian can be formed and
  factorized, Newton's method is the better choice; methods that use
  third-order models also exist, but they are rarely worth the
  trouble. Quasi-Newton updates can also be used inside trust region
  methods (@sec:nm-trust-region).

  === Finite differences and the meaning of $y_k$

  There is a simple way to see why building a matrix from gradients
  can work at all. It comes from _finite differences_, the oldest way
  to approximate a derivative. In one variable, the derivative is the
  limit of the incremental ratio, so for a small $h > 0$
  $ f'(x) approx (f(x + h) - f(x)) / h. $ <eq:qn-finite-difference>
  In other words, two function values give an approximate derivative,
  with no formula for $f'$. The price is accuracy: the numerator is
  the difference of two nearly equal numbers, so it suffers from
  cancellation. A smaller $h$ makes the ratio closer to the limit, but
  it also makes the cancellation worse. Balancing the two errors gives
  $h$ of the order of $sqrt(u)$, where $u$ is the unit roundoff, and
  then only about half of the significant digits are
  correct.#extra

  In $n$ variables, the same ratio along the canonical vector
  $bold(e)_i$, $(f(x + h bold(e)_i) - f(x)) \/ h$, approximates the
  partial derivative $partial f \/ partial x_i$. The whole gradient
  then needs $f(x)$ and the $n$ values $f(x + h bold(e)_i)$, that is,
  $n + 1$ function evaluations. (The more accurate central
  differences, $(f(x + h bold(e)_i) - f(x - h bold(e)_i)) \/ (2 h)$,
  need $2 n$.#extra) In this book the gradient is always available,
  so we never need this. But the same idea applies one level up. The
  Hessian is the derivative of the gradient, so its $i$-th column is
  approximately
  $ nabla^2 f(x) bold(e)_i approx
    (nabla f(x + h bold(e)_i) - nabla f(x)) / h. $ <nonum-eq>
  So $n$ extra gradient evaluations give an approximate Hessian. This
  is how one could build the finite-difference starting matrix
  mentioned above.

  Now look again at the vector
  $y_k = nabla f(x_k + s_k) - nabla f(x_k)$ of @eq:qn-s-y. It is
  exactly a difference of gradients at two nearby points, as in the
  formula above, only along the direction $s_k$ of the step instead
  of along a canonical vector, and with the step $s_k$ instead of
  $h bold(e)_i$:
  $ y_k approx nabla^2 f(x_k) s_k. $ <nonum-eq>
  When the method converges, the steps $s_k$ become short, and this
  approximation becomes better and better. So BFGS is, in effect,
  collecting finite-difference information on the Hessian, one
  direction per iteration, from gradients it has to compute anyway.
  The secant equation @eq:qn-secant asks the approximate Hessian to
  reproduce exactly this information. This also explains the
  Dennis--Moré condition (@thm:qn-dennis-more): the method learns the
  Hessian only along the directions it actually takes, and that is
  all it needs.

  #important-box[
    The pair $s_k$, $y_k$ is a finite difference of the gradient
    along the step. BFGS builds its picture of the Hessian out of
    these finite differences, at no extra cost, and the picture
    becomes accurate where it matters: near the solution, along the
    directions the method uses.
  ]

  == Numerical Experiments <sec:qn-experiments>

  We run the BFGS method, with $B_0 = I$ and the Armijo--Wolfe line
  search, on the test functions of @sec:nm-experiments.

  On the Rosenbrock function, the badly conditioned case where the
  gradient method is hopeless and Newton's method is excellent, the
  first step is a gradient step and is barely visible. The second step
  is already almost as good as a Newton step: where the gradient
  method would make a tiny step across the valley, BFGS finds the
  valley and goes down along it. In the following iterations it makes
  some zigzags and slows down a little, so its global phase is not as
  good as that of Newton's method, but it is enormously better than
  the gradient method. Near the minimum, the gap falls like $10^(-4)$,
  $10^(-5)$, $10^(-7)$, $10^(-10)$, $10^(-13)$, $10^(-17)$: the
  convergence plot shows a linear phase, then a knee, then a curve
  that gets steeper and steeper, the signature of superlinear
  convergence. The line searches tell the same story: after a few
  searches that need up to four trial steps, the first trial step
  $alpha = 1$ is accepted at every iteration, as in Newton's method.
  The reason is that, near the limit, the gradients are computed at
  points closer and closer to each other, so the pairs $(s_k, y_k)$
  give more and more accurate curvature information, and $B_k$ makes
  the method behave more and more like Newton's method. Newton's
  method obtains this by computing and factorizing the full Hessian
  at each iteration, at a cost of $O(n^3)$; BFGS only does
  matrix-vector products.

  On the six-hump camel function, the first iteration is again a
  gradient step, so the path differs from Newton's method, and BFGS
  converges to a different minimum than Newton's method did; since
  the function is symmetric, the two minima are equally good. After
  the first few iterations the gap falls like $10^(-5)$, $10^(-6)$,
  $10^(-9)$, $10^(-12)$, and then to about $10^(-27)$: superlinear
  convergence again. On this function the gradient method is not bad
  either, but BFGS is better.

  On the function with many shallow local minima, Newton's method
  converged quickly to the shallow local minimum next to the starting
  point, while the gradient method was carried away towards the global
  minimum by its first line search. BFGS starts with a gradient step,
  so it does not necessarily follow Newton's method. The approximate
  Hessian of BFGS is a worse approximation of the Hessian than the
  one Newton's method uses, but this does not mean that the method
  converges worse.

  #important-box[
    BFGS converges almost as well as Newton's method: superlinearly,
    with unit steps near the solution. It needs only gradients, and
    $O(n^2)$ memory and operations per iteration, with no linear
    system to solve. So it can be run with a million variables, where
    Newton's method cannot, and it is the method of choice for
    unconstrained optimization when the Hessian cannot be factorized.
  ]

  == Limited-Memory BFGS <sec:qn-lbfgs>

  For very large problems, say $10^8$ variables, even BFGS is too
  expensive. Its matrices are dense: $B_0$ is diagonal, but the first
  rank-two update already fills it, since $s_0$ and $y_0$ have in
  general no zero entries. Storing a dense $10^8 times 10^8$ matrix
  takes $10^16$ numbers, which is out of reach.

  The way out is to exploit the structure of $B_k$. Each update adds
  a correction of rank two to the previous matrix. In fact, by
  @eq:qn-bfgs-expanded the correction can be written as
  $s_k u_k^T + u_k s_k^T$, with
  $u_k = rho_k (1 + rho_k y_k^T w_k) s_k \/ 2 - rho_k w_k$. So after
  $k$ iterations
  $ B_k = B_0 + sum_(i=0)^(k-1) (s_i u_i^T + u_i s_i^T). $ <nonum-eq>
  Instead of storing $B_k$ as an $n times n$ matrix, we can store
  $B_0 = delta I$ and the $2 k$ vectors $s_i, u_i$. We never need
  $B_k$ itself, only its product with the gradient, and
  $ B_k g = delta g + sum_(i=0)^(k-1)
    (s_i (u_i^T g) + u_i (s_i^T g)) $ <nonum-eq>
  needs only scalar products and sums of vectors: $O(k n)$ operations
  and $O(k n)$ memory, instead of $O(n^2)$ for both. As long as $k$ is
  much smaller than $n$, this is a huge saving.

  But $k$ grows with the iterations. When there is no more room, we
  must throw something away, and the choice is natural: discard the
  oldest information and keep the most recent. The old pairs were
  computed far away, in a part of the space that the iterates have
  left, and they say little about the curvature near the current
  point; the recent ones were computed close to it. This is the idea
  of _limited-memory BFGS_, or L-BFGS: keep only the last $k$ pairs
  $(s_i, y_i)$, and each time a new pair arrives, delete the oldest.
  The _memory_ $k$ is chosen by the user, typically between $3$ and
  $20$ and rarely above $100$.

  In practice, L-BFGS stores the pairs $(s_i, y_i)$ rather than the
  vectors $u_i$, because the $u_i$ depend on all the previous pairs and
  would have to be recomputed when the oldest pair is dropped. The
  product $B_k g$ is then computed by the following procedure, which
  applies the last $k$ BFGS updates to $B_0 = gamma I$ implicitly.

  #algorithm(title: "L-BFGS direction (two-loop recursion)", extra: true)[
    Input: the gradient $g$, the stored pairs $(s_i, y_i)$ with
    $rho_i = 1 \/ (y_i^T s_i)$ for $i = j - k, dots, j - 1$ (most
    recent last), and a scale $gamma > 0$, usually
    $gamma = s_(j-1)^T y_(j-1) \/ y_(j-1)^T y_(j-1)$.
    + Set $q = g$.
    + For $i = j - 1, j - 2, dots, j - k$: set
      $a_i = rho_i s_i^T q$ and $q = q - a_i y_i$.
    + Set $r = gamma q$.
    + For $i = j - k, dots, j - 1$: set $b = rho_i y_i^T r$ and
      $r = r + (a_i - b) s_i$.
    + Return the direction $d = -r$.
  ] <alg:qn-lbfgs>

  Each loop does about $4 k n$ flops, so the direction costs about
  $8 k n$ flops, and the memory is $2 k n$ numbers.#extra

  The cost per iteration of L-BFGS is therefore $O(k n)$ in both time
  and memory: about $k$ times that of the gradient method. The choice
  of $k$ is a trade-off. A small $k$ gives cheap iterations but slower
  convergence; a large $k$ gives faster convergence but more expensive
  iterations, both in time and, above all for very large models, in
  memory. Surprisingly small values work well: $k = 2$ is extreme, but
  values like $5$ or $10$ are usually good. Often the cost of
  computing $f$ and its gradient dominates the iteration anyway.
  L-BFGS does not quite reach the convergence of Newton's method,
  especially for small $k$, but it typically converges linearly with a
  very good rate, without paying $O(n^2)$ for either memory or time.

  Even this has a limit. For models of the size of large language
  models, even $k = 10$ copies of the vector of variables may not fit
  in memory, and $k = 1$ is probably too extreme to give much
  improvement over the gradient method. Such problems need different
  ideas, which do without matrices altogether; they are the subject of
  @sec:dg-deflection.

  #important-box[
    Use Newton's method when the Hessian can be formed and factorized,
    BFGS when $O(n^2)$ memory and time per iteration are affordable,
    and L-BFGS with a small memory $k$ when only $O(k n)$ is
    affordable. All three use the same idea: a positive definite matrix
    that captures the curvature of $f$ along the directions taken,
    combined with an Armijo--Wolfe line search.
  ]
]
