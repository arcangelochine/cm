#import "../lib.typ": *

#let chapter-abstract = [
  A computer stores real numbers with a fixed number of bits, so almost
  every result carries a small relative error. This chapter asks when
  computed results can be trusted. We show that rounding causes a
  relative error of at most the unit roundoff $u approx 10^(-16)$, and
  then separate two questions. The condition number of a problem
  measures how much the exact answer changes when the data change a
  little; no algorithm can improve it. Stability, forward and backward,
  says whether an algorithm adds more error than the problem forces.
  For linear systems and least squares problems the sensitivity is
  governed by $kappa(A)$: this explains why QR and the SVD solve
  ill-conditioned least squares problems as well as the data allow,
  while the normal equations square the condition number. Finally we
  follow rounding errors through inner and matrix products, and show
  why orthogonal transformations make QR backward stable.
]

#chapter(
  title: "Conditioning and Stability",
  abstract: chapter-abstract,
  toc: true,
)[
  == Can We Trust Computed Results? <sec:cs-motivation>

  We now know how to solve linear systems and least squares problems,
  and how to compute eigenvalues. A last question remains, and it is
  more subtle than it looks: can we trust the numbers that come out of
  a computer? A small experiment shows what is at stake.

  #example(title: "The QR factorization of a large matrix")[
    The following Octave code (it also runs in MATLAB) builds a random
    $5 times 3$ matrix with entries of size about $10^16$, computes its
    thin QR factorization (@def:thin-qr) and measures how well the
    factors reproduce $A$.

    ```octave
    A = 1e16 * randn(5, 3);
    [Q, R] = qr(A, 0);           % thin (economy) QR factorization
    norm(A - Q * R)              % absolute error: a few units, e.g. 5.9
    norm(A - Q * R) / norm(A)    % relative error: about 1e-16
    ```

    In exact arithmetic $A - Q R = 0$. The computed value of
    $norm(A - Q R)_2$ is instead a number of order $1$ to $10$, which
    looks like a failure. It is not: $norm(A)_2$ is about $10^16$, and
    the ratio $norm(A - Q R)_2 \/ norm(A)_2$ is about $10^(-16)$. As we
    will see, this is the best accuracy that any computation with
    standard 64-bit numbers can reach.
  ] <ex:cs-qr-scaled>

  The example shows that the size of an error means nothing until it
  is compared with the size of the quantity being computed. This leads
  to two ways of measuring errors.

  #definition(title: "Absolute and relative error")[
    Let $y in RR^m$ be an exact quantity and $hat(y)$ an approximation
    of it. The _absolute error_ is $norm(hat(y) - y)$. If $y != 0$, the
    _relative error_ is $norm(hat(y) - y) \/ norm(y)$.
  ] <def:cs-errors>

  The relative error does not change if the problem is scaled: if
  every quantity is multiplied by $10^16$, both the error and the
  exact value are multiplied by $10^16$, and their ratio stays the
  same. A relative error of $10^(-p)$ means, roughly, that $hat(y)$
  has $p$ correct significant digits. In numerical computation the
  relative error is almost always the right measure, and it is the one
  we use in the rest of this chapter.

  == Floating-Point Numbers <sec:cs-floating-point>

  A computer cannot store every real number: with a fixed number of
  bits it can store only a finite set of numbers. The standard choice,
  used by Octave, MATLAB, Python and most hardware, is the IEEE
  _double precision_ format with 64 bits.

  #definition(title: "Double-precision floating-point numbers")[
    A _double-precision floating-point number_ is stored with 64 bits:
    $1$ bit for a sign $s in {0, 1}$, $11$ bits for an integer exponent
    $e$ with $1 <= e <= 2046$, and $52$ bits $f_1, dots, f_52 in {0, 1}$
    for the fraction. It represents the number
    $ (-1)^s (1.f_1 f_2 dots f_52)_2 dot 2^(e - 1023)
      = (-1)^s (1 + sum_(i=1)^52 f_i 2^(-i)) 2^(e - 1023). $
    <eq:cs-double>
  ] <def:cs-floating-point>

  The number is written in base $2$, like a number in scientific
  notation, $1.234 dot 10^5$, but with binary digits. The first digit
  is always $1$, so it need not be stored. The two remaining values of
  the exponent, $e = 0$ and $e = 2047$, are reserved for zero, for some
  very small numbers, for infinity and for "not a number" results such
  as $0 \/ 0$.#extra The smallest positive number of the form
  @eq:cs-double is $2^(-1022) approx 2.225 dot 10^(-308)$, and the
  largest is $(2 - 2^(-52)) dot 2^(1023) approx 1.798 dot 10^308$.

  Since the set is finite, every number has a next one. For instance,
  the number after $1$ is $1 + 2^(-52)$, obtained by setting the last
  fraction bit $f_52 = 1$. A number such as $1 + 10^(-5000)$, or even
  $1 + 10^(-20)$, cannot be stored: it is replaced by the nearest
  floating-point number, which is $1$. Between two consecutive powers
  of two, $2^p$ and $2^(p+1)$, the floating-point numbers are equally
  spaced, with spacing $2^(p - 52)$; the spacing doubles at each power
  of two.#extra @fig:cs-fp-spacing shows the same structure for a toy format
  with only two fraction bits.

  #figure(diagram(length: 1.4cm, {
    import cetz.draw: *
    line((-0.2, 0), (8.3, 0), stroke: fig-colors.muted + 0.5pt,
      mark: (end: "stealth"))
    let nums = (0,)
    for p in (-1, 0, 1, 2) {
      for f in (0, 1, 2, 3) {
        nums.push((1 + f / 4) * calc.pow(2.0, p))
      }
    }
    for t in nums {
      line((t, -0.12), (t, 0.12), stroke: fig-colors.primary + 1pt)
    }
    for x in (0, 1, 2, 4, 8) {
      content((x, -0.15), $#x$, anchor: "north")
    }
    let gaps = ((0.5, 1, [1/8]), (1, 2, [1/4]), (2, 4, [1/2]),
      (4, 8, [1]))
    for (a, b, g) in gaps {
      line((a + 0.04, 0.3), (b - 0.04, 0.3),
        stroke: fig-colors.muted + 0.5pt, mark: (start: "|", end: "|"))
      content(((a + b) / 2, 0.3), text(fill: fig-colors.muted, g),
        anchor: "south")
    }
  }), caption: [The positive numbers of a toy floating-point format
  $(1.f_1 f_2)_2 dot 2^p$ with two fraction bits and $p in {-1, 0, 1,
  2}$, together with $0$. Above each interval $[2^p, 2^(p+1))$ is the
  spacing between consecutive numbers. The spacing doubles at each power
  of two, so the absolute gaps grow with the numbers while the gaps
  relative to the numbers stay about the same. Double precision has the
  same structure with $52$ fraction bits.]) <fig:cs-fp-spacing>

  The figure suggests that floating-point numbers have a uniform
  _relative_ density. The next theorem makes this precise. It is the
  basic fact about computer arithmetic.

  #theorem(title: "Rounding error")[
    Let $x in RR$ with
    $2.225 dot 10^(-308) <= abs(x) <= 1.798 dot 10^308$, and let
    $fl(x)$ be the double-precision number nearest to $x$. Then
    $ abs(fl(x) - x) / abs(x) <= u, quad u = 2^(-53) approx 1.11 dot
      10^(-16). $ <eq:cs-rounding>
    Equivalently, $fl(x) = x (1 + delta)$ for some $delta$ with
    $abs(delta) <= u$.
  ] <thm:cs-rounding>

  #proof(extra: true)[
    The idea is that the gap between neighbors is proportional to the
    size of the numbers. We may assume $x > 0$. Let $p$ be the integer
    with $2^p <= x < 2^(p+1)$. In this interval the floating-point
    numbers are $(1 + k 2^(-52)) 2^p$, $k = 0, 1, dots, 2^52$ (the last
    one is $2^(p+1)$), spaced by $2^(p-52)$. The number $x$ lies between
    two of them, so the nearest one is at distance at most half the
    spacing: $abs(fl(x) - x) <= 2^(p - 53)$. Dividing by $x >= 2^p$
    gives $abs(fl(x) - x) \/ x <= 2^(-53)$. The second form follows by
    setting $delta = (fl(x) - x) \/ x$.
  ]

  #definition(title: "Unit roundoff and machine epsilon")[
    The number $u = 2^(-53) approx 1.11 dot 10^(-16)$ of
    @thm:cs-rounding is the _unit roundoff_ of double precision. The
    _machine epsilon_ $epsilon_"mach" = 2 u = 2^(-52) approx 2.22 dot
    10^(-16)$ is the distance between $1$ and the next floating-point
    number.
  ] <def:cs-unit-roundoff>

  In this book, as in earlier chapters, the unit roundoff $u$ is also
  called the _machine precision_; some texts give this name to
  $epsilon_"mach"$ instead, which differs only by a factor $2$. The
  Octave constant `eps` is $epsilon_"mach"$.

  #important-box[
    Rounding to floating point makes a _relative_ error of at most
    $u approx 10^(-16)$, about sixteen significant digits. The
    absolute error is small only for numbers of moderate size: a number
    of size $10^16$ is stored with an absolute error that can be as
    large as $1$. Always think in terms of relative errors.
  ]

  A consequence is that two numbers whose relative distance is below
  $u$ cannot be told apart in floating point. In this sense $u$
  defines what "zero" means in practice: a quantity that should
  vanish, such as $norm(A - Q R)_2$ in @ex:cs-qr-scaled, is
  "numerically zero" when it is of order $u$ relative to the data.
  Libraries use the same idea, for instance when they warn that a
  matrix is singular to working precision (compare the numerical rank,
  @def:numerical-rank).

  The IEEE standard also fixes the result of the four operations $+$,
  $-$, $times$, $\/$: the computed result must be the exact result,
  rounded. So for floating-point numbers $x$ and $y$,
  $ fl(x star y) = (x star y)(1 + delta), quad abs(delta) <= u, quad
    star in {+, -, times, \/}, $ <eq:cs-fp-model>
  as long as no result leaves the range of @thm:cs-rounding. Every
  single operation is therefore almost exact; errors become important
  only when they accumulate over many operations, or when they are
  amplified, as we see next.

  #example(title: "Decimal numbers are rounded", extra: true)[
    The number $0.1$ has the infinite binary expansion
    $(0.000110011001100 dots)_2$, so it is not a floating-point number
    and is stored with a relative error below $u$. The same holds for
    $0.2$ and $0.3$. As a result, the computed sum of $0.1$ and $0.2$ is
    not the floating-point number nearest to $0.3$: the two differ by
    $2^(-54) approx 5.6 dot 10^(-17)$. A test of exact equality between
    computed real numbers is therefore almost always a mistake; one
    should test whether their relative difference is small.
  ] <ex:cs-rounding>

  Double precision is not the only format. Single precision uses 32
  bits and half precision 16 bits, and there are several 8-bit formats,
  which split their few bits differently between exponent and fraction
  according to the application. @tab:cs-formats compares the standard
  ones. Fewer bits mean faster computation and less memory, at the
  price of a larger unit roundoff and a narrower range.

  #figure(table(
    columns: 5,
    align: (left, center, center, center, center),
    table.header([Format], [Bits (exponent, fraction)], [Unit roundoff
      $u$], [Smallest normal number], [Largest number]),
    [double], [64 (11, 52)], [$2^(-53) approx 1.1 dot 10^(-16)$],
      [$2.2 dot 10^(-308)$], [$1.8 dot 10^308$],
    [single], [32 (8, 23)], [$2^(-24) approx 6.0 dot 10^(-8)$],
      [$1.2 dot 10^(-38)$], [$3.4 dot 10^38$],
    [half], [16 (5, 10)], [$2^(-11) approx 4.9 dot 10^(-4)$],
      [$6.1 dot 10^(-5)$], [$65504$],
  ), caption: [IEEE floating-point formats.#extra Each also has one sign
  bit.]) <tab:cs-formats>

  Numerical linear algebra usually aims at results with a relative
  error close to $u$, because nothing better is possible: as soon as
  the data are stored, they carry errors of this size. Many
  applications are satisfied with much less; in optimization, for
  instance, a relative accuracy of $10^(-4)$ is often enough. Either
  way, we need to understand how errors of size $u$ in the data and in
  the operations affect the final result. Two different things are
  involved: the problem and the algorithm.

  == The Condition Number of a Problem <sec:cs-conditioning>

  Suppose we want to compute $y = F(x)$ for some input $x$. Even before
  any computation, the input is rounded to $tilde(x) = fl(x)$, with
  $norm(tilde(x) - x) \/ norm(x) <= u$ (entry by entry
  @thm:cs-rounding gives $abs(tilde(x)_i - x_i) <= u abs(x_i)$, hence
  this bound for the norm). So the best we can hope for, even with a
  perfect algorithm, is the exact value $tilde(y) = F(tilde(x))$ at the
  rounded input. Is $tilde(y)$ close to $y$? That depends only on the
  function $F$: on how strongly it amplifies small changes of its
  input. The condition number measures this amplification.

  #definition(title: "Absolute condition number")[
    Let $F : RR^n -> RR^m$ and $x in RR^n$. The _absolute condition
    number_ of $F$ at $x$, written $kappa_"abs" (F, x)$, is the
    smallest constant $c >= 0$ such that
    $ norm(F(x + delta) - F(x)) <= c norm(delta) + o(norm(delta))
      quad "for" delta -> 0. $ <eq:cs-absolute-condition>
  ] <def:cs-absolute-condition>

  Here $o(norm(delta))$ stands for a term that goes to zero faster than
  $norm(delta)$, that is, a term $r(delta)$ with
  $r(delta) \/ norm(delta) -> 0$. In words: if we perturb the input by
  a small $delta$, the output moves by at most
  $kappa_"abs" (F, x) norm(delta)$, up to terms that are negligible for
  small perturbations. Since rounding errors are tiny, these
  higher-order terms do not matter in practice.

  #example(title: "Squaring a number")[
    Let $F(x) = x^2$ with $x in RR$. Then
    $ F(x + delta) - F(x) = (x + delta)^2 - x^2 = 2 x delta + delta^2. $
    <nonum-eq>
    The term $delta^2$ goes to zero faster than $delta$, so it is
    $o(abs(delta))$, and $abs(F(x + delta) - F(x)) = abs(2 x) abs(delta)
    + o(abs(delta))$. No smaller constant than $abs(2 x)$ works, so
    $kappa_"abs" (F, x) = 2 abs(x)$.
  ] <ex:cs-square>

  Absolute changes have the same drawback as absolute errors: they
  depend on the scale. The relative version compares relative changes.

  #definition(title: "Relative condition number")[
    Let $F : RR^n -> RR^m$ and $x in RR^n$ with $x != 0$ and
    $F(x) != 0$. The _relative condition number_ of $F$ at $x$ is
    $ kappa_"rel" (F, x) = kappa_"abs" (F, x) norm(x) / norm(F(x)). $
    <eq:cs-relative-condition>
  ] <def:cs-relative-condition>

  To see what this means, write $tilde(x) = x + delta$,
  $tilde(y) = F(tilde(x))$ and $y = F(x)$. Dividing
  @eq:cs-absolute-condition by $norm(y)$ and writing
  $norm(delta) = norm(x) dot norm(tilde(x) - x) \/ norm(x)$ gives
  $ norm(tilde(y) - y) / norm(y)
    <= kappa_"rel" (F, x) norm(tilde(x) - x) / norm(x)
    + o(norm(delta)), $ <eq:cs-relative-condition-bound>
  and $kappa_"rel" (F, x)$ is the smallest constant with this
  property. In other words, the relative condition number is the
  factor by which a small relative change of the input can be
  amplified in the output. For $F(x) = x^2$ it is
  $2 abs(x) dot abs(x) \/ x^2 = 2$: squaring doubles relative errors,
  whatever $x$ is.#extra

  For a differentiable function the condition number can be computed
  from derivatives. The _Jacobian matrix_ of $F$ at $x$ is the
  $m times n$ matrix $J_F (x)$ with entries
  $partial F_i \/ partial x_j (x)$, the partial derivatives of the
  components of $F$. The function $F$ is _differentiable_ at $x$ if
  $F(x + delta) = F(x) + J_F (x) delta + o(norm(delta))$: near $x$, $F$
  behaves like a linear map. For $n = m = 1$, $J_F (x)$ is just the
  derivative $F'(x)$.

  #proposition(title: "Condition number of a differentiable function")[
    If $F : RR^n -> RR^m$ is differentiable at $x$, then
    $ kappa_"abs" (F, x) = norm(J_F (x)), quad
      kappa_"rel" (F, x) = norm(J_F (x)) norm(x) / norm(F(x)), $
    <eq:cs-condition-jacobian>
    where $norm(J_F (x))$ is the matrix norm induced by the vector norm
    (@def:induced-norm).
  ] <prop:cs-condition-jacobian>

  #proof(extra: true)[
    Write $J = J_F (x)$. By differentiability,
    $F(x + delta) - F(x) = J delta + o(norm(delta))$, and
    $norm(J delta) <= norm(J) norm(delta)$ (@eq:norm-compatible). So
    $c = norm(J)$ satisfies @eq:cs-absolute-condition. No smaller
    constant does: choose a unit vector $v$ with
    $norm(J v) = norm(J)$ (the maximum in the induced norm is attained)
    and take $delta = t v$ with $t > 0$ small. Then
    $norm(F(x + t v) - F(x)) = t norm(J) + o(t)$, which is larger than
    $c t + o(t)$ for small $t$ if $c < norm(J)$. The formula for
    $kappa_"rel"$ follows from @eq:cs-relative-condition.
  ]

  #example(title: "Subtraction of nearly equal numbers", extra: true)[
    Let $F(x_1, x_2) = x_1 - x_2$, from $RR^2$ to $RR$. Its Jacobian is
    the $1 times 2$ matrix $J = [1, -1]$, with $norm(J)_2 = sqrt(2)$.
    So $kappa_"abs" = sqrt(2)$ everywhere, but
    $ kappa_"rel" (F, x) = sqrt(2) norm(x)_2 / abs(x_1 - x_2), $
    <nonum-eq>
    which is huge when $x_1 approx x_2$. For $x = (1, 0.999)$,
    $kappa_"rel" approx sqrt(2) dot 1.414 \/ 0.001 approx 2000$: a
    relative error of $u$ in the inputs can become a relative error of
    about $2000 u$ in the difference, and three of the sixteen digits
    are lost. This is the _cancellation_ already met in
    @sec:qr-reflect-vector. Note that the subtraction itself is
    computed almost exactly (@eq:cs-fp-model); the loss comes from the
    errors already present in $x_1$ and $x_2$.
  ] <ex:cs-subtraction>

  The relative condition number gives a rule of thumb: if the input is
  known with relative accuracy $u$, the output can be trusted only to
  a relative accuracy of about $kappa_"rel" u$, so about
  $log_10 kappa_"rel"$ decimal digits are lost. A problem is called
  _well conditioned_ when its condition number is small and _ill
  conditioned_ when it is large. The error $tilde(y) - y$ caused by
  rounding the input is called the _intrinsic error_: it is due to the
  problem and to the representation of its data, not to the algorithm.

  == Stability of Algorithms <sec:cs-stability>

  The intrinsic error is unavoidable. An algorithm, however, can add
  errors of its own: a complicated $F$ is computed by a long sequence
  of floating-point operations, each with its rounding error
  @eq:cs-fp-model, and some algorithms amplify these errors much more
  than others. We call $hat(y)$ the output that an algorithm actually
  computes in floating point, to distinguish it from the ideal
  $tilde(y) = F(fl(x))$, which no real algorithm achieves exactly. A
  good algorithm adds no more error than the intrinsic one, up to a
  moderate factor.

  #definition(title: "Stable algorithm")[
    An algorithm for computing $y = F(x)$, with $F : RR^n -> RR^m$, is
    _stable_ (or _forward stable_) at the input $x$ if its computed
    output $hat(y)$ satisfies
    $ norm(hat(y) - y) / norm(y) <= kappa_"rel" (F, x) dot O(u). $
    <eq:cs-forward-stable>
  ] <def:cs-forward-stable>

  Here $O(u)$ means a quantity bounded by $C u$, where the constant $C$
  does not depend on $x$ or on $u$; it may grow moderately with the
  dimensions, like $n$ or $n^2$, and this is normally acceptable. The
  definition does not depend on the precision: the same algorithm run
  in single precision satisfies the same bound with the single-precision
  $u$.

  What does stability guarantee? If the problem is well conditioned,
  the computed $hat(y)$ is close to $y$ in the relative sense: it is a
  very accurate answer. If the condition number is large, the
  guarantee is weaker, but often still useful. With
  $kappa_"rel" = 10^4$, for instance, we expect about $12$ correct
  digits instead of $16$. More importantly, we cannot expect more from
  any algorithm: rounding the input alone causes a relative change of
  order $u$, and the exact $F$ applied to the rounded input already
  produces a relative error of order $kappa_"rel" u$ by
  @eq:cs-relative-condition-bound. A stable algorithm is as accurate as
  the problem allows.

  #important-box[
    Conditioning is a property of the _problem_ (of the function $F$
    and the input $x$); stability is a property of the _algorithm_. A
    stable algorithm gives a relative error of about $kappa_"rel" u$.
    If the problem is ill conditioned, no algorithm can remove this
    error: the difficulty is in the problem, not in the method.
  ]

  A second notion of stability looks at errors from the side of the
  input.

  #definition(title: "Backward stable algorithm")[
    An algorithm for computing $y = F(x)$ is _backward stable_ at the
    input $x$ if its computed output can be written as
    $hat(y) = F(hat(x))$ for some $hat(x)$ with
    $ norm(hat(x) - x) / norm(x) = O(u). $ <eq:cs-backward-stable>
  ] <def:cs-backward-stable>

  In words, a backward stable algorithm gives the _exact_ answer to a
  _nearby_ problem: an input that differs from the given one by a
  relative perturbation of the order of the unit roundoff. Since the
  data are affected by errors of this size anyway, such an answer is as
  good as the data deserve. Backward stability is the stronger notion.#extra

  #proposition(title: "Backward stability implies stability", extra: true)[
    A backward stable algorithm is stable, up to higher-order terms: its
    output satisfies
    $norm(hat(y) - y) \/ norm(y) <= kappa_"rel" (F, x) dot O(u)
    + o(u)$.
  ] <prop:cs-backward-forward>

  #proof[
    Write $hat(y) = F(hat(x))$ with
    $norm(hat(x) - x) \/ norm(x) = O(u)$. Apply
    @eq:cs-relative-condition-bound with $tilde(x) = hat(x)$:
    $norm(hat(y) - y) \/ norm(y) <= kappa_"rel" (F, x) dot O(u)$ plus a
    term that goes to zero faster than $norm(hat(x) - x)$, hence faster
    than $u$.
  ]

  @ex:cs-qr-scaled is of this kind. The relative residual
  $norm(A - Q R)_2 \/ norm(A)_2 approx u$ says that the computed
  factors are the exact factors of $A + Delta A$, with $Delta A = Q R -
  A$ a perturbation of relative size $u$ (provided the computed $Q$ is
  orthogonal to working precision, which is also true). The precise
  analysis of the algorithms of the previous chapters is the next step.#extra

  Not every algorithm is stable, and stability is not the only
  criterion. We have already met unstable methods: Gaussian elimination
  without pivoting (@sec:ls-pivoting) and, for least squares, the
  normal equations (@sec:lsq-normal-equations), which square the
  singular values. The normal equations are also faster than the QR
  method, so in practice there can be a trade-off between speed and
  stability. The choice is rarely black and white.

  == Conditioning of Linear Systems <sec:cs-linear-systems>

  We now apply these ideas to the most important problem of numerical
  linear algebra.
  Let $A in RR^(n times n)$ be invertible. Solving the linear system
  $A x = b$ is the map that takes the data $A$ and $b$ to the solution
  $x^* = A^(-1) b$. The data are never exact: they come from
  measurements, or they are at least rounded when stored. How much does
  $x^*$ change when $b$ or $A$ change a little? All norms in this
  section are 2-norms.

  First we perturb the right-hand side. Let $tilde(b) in RR^n$ and let
  $tilde(x)^*$ be the solution of $A tilde(x)^* = tilde(b)$. We assume
  that the relative change $norm(tilde(b) - b) \/ norm(b)$ is small and
  ask whether the relative change of the solution is small too.

  #theorem(title: "Perturbation of the right-hand side")[
    Let $A in RR^(n times n)$ be invertible, $b != 0$, $A x^* = b$ and
    $A tilde(x)^* = tilde(b)$. Then
    $ norm(tilde(x)^* - x^*) / norm(x^*)
      <= kappa(A) norm(tilde(b) - b) / norm(b), quad
      kappa(A) = norm(A) norm(A^(-1)). $ <eq:cs-perturb-rhs>
  ] <thm:cs-perturb-rhs>

  #proof[
    The idea is to bound the numerator from above and the denominator
    from below. Since $tilde(x)^* = A^(-1) tilde(b)$ and
    $x^* = A^(-1) b$,
    $ norm(tilde(x)^* - x^*) = norm(A^(-1) (tilde(b) - b))
      <= norm(A^(-1)) norm(tilde(b) - b), $ <nonum-eq>
    by the compatibility of the induced norm (@eq:norm-compatible).
    This bounds the absolute change; to get a relative one we need a
    lower bound for $norm(x^*)$. From $b = A x^*$ we get
    $norm(b) <= norm(A) norm(x^*)$, that is,
    $1 \/ norm(x^*) <= norm(A) \/ norm(b)$ (all quantities are positive,
    since $b != 0$ implies $x^* != 0$). Multiplying the two inequalities
    term by term gives
    $ norm(tilde(x)^* - x^*) / norm(x^*)
      <= norm(A^(-1)) norm(A) norm(tilde(b) - b) / norm(b). $
    <nonum-eq>
  ]

  The factor $norm(A) norm(A^(-1))$ is the condition number $kappa(A)$
  of @def:condition-number, equal to $sigma_1 \/ sigma_n$. We met it
  as the quantity that controls the convergence of the conjugate
  gradient method (@thm:cg-kappa-bound), and preconditioning was a way
  to make it smaller for the iteration. Here it plays a second role:
  it bounds how much the solution can react to changes in the data.
  If $kappa(A)$ is small, a small relative change of $b$ gives a small
  relative change of $x^*$. If $kappa(A)$ is large, a tiny change of
  $b$ may change the solution completely. This has nothing to do with
  the algorithm used to solve the system: it depends only on $A$. An
  ill-conditioned matrix is a difficult problem, and no method can make
  it easy.

  The bound @eq:cs-perturb-rhs cannot be improved in general. Let
  $A = U Sigma V^T$ be an SVD. If $x^*$ is a multiple of $v_1$, then
  $norm(b) = norm(A x^*) = sigma_1 norm(x^*)$; if $tilde(b) - b$ is a
  multiple of $u_n$, then
  $norm(A^(-1) (tilde(b) - b)) = norm(tilde(b) - b) \/ sigma_n$. In
  this case both inequalities of the proof are equalities, and the
  relative change of the solution is exactly $kappa(A)$ times the
  relative change of $b$. In terms of @sec:cs-conditioning, the map
  $b |-> A^(-1) b$ is linear with Jacobian $A^(-1)$, so by
  @prop:cs-condition-jacobian its relative condition number at $b$ is
  $norm(A^(-1)) norm(b) \/ norm(x^*)$, which is at most $kappa(A)$ and
  equals $kappa(A)$ for the worst right-hand sides.#extra

  #example(title: "An ill-conditioned system", extra: true)[
    Let
    $ A = mat(1, 1; 1, 1.1), quad b = vec(2, 2.1), quad
      tilde(b) = vec(2, 2.2). $ <nonum-eq>
    The solution of $A x = b$ is $x^* = (1, 1)^T$, and the solution of
    $A x = tilde(b)$ is $tilde(x)^* = (0, 2)^T$. The relative change of
    the right-hand side is
    $norm(tilde(b) - b) \/ norm(b) = 0.1 \/ 2.9 approx 0.034$, while the
    relative change of the solution is
    $norm((-1, 1)) \/ norm((1, 1)) = 1$: a change of 3.4% in the
    data changes the solution by 100%. The singular values of $A$
    are about $2.051$ and $0.0488$, so $kappa(A) approx 42.1$, and
    @thm:cs-perturb-rhs gives the bound $42.1 dot 0.034 approx 1.45$,
    which the actual change respects.
  ] <ex:cs-ill-conditioned>

  @fig:cs-ill-conditioned shows the geometry. Each equation of a
  $2 times 2$ system is a line in the plane, and the solution is their
  intersection. When the lines are nearly parallel, which is what a
  large condition number means here, a small shift of one line moves
  the intersection point far away. For an orthogonal matrix, with
  $kappa = 1$, the lines are perpendicular and the intersection moves
  no more than the lines do.#extra

  #figure(diagram(length: 1.5cm, {
    import cetz.draw: *
    fig-axes((-1, -1), (3.2, 3.2))
    line((-0.8, 2.8), (2.8, -0.8), stroke: fig-colors.primary + 1pt)
    line((-0.8, 2.9 / 1.1), (2.8, -0.7 / 1.1),
      stroke: fig-colors.secondary + 1pt)
    line((-0.8, 3.0 / 1.1), (2.8, -0.6 / 1.1),
      stroke: (paint: fig-colors.secondary, dash: "dashed",
        thickness: 1pt))
    content((2.8, -0.8), text(fill: fig-colors.primary, $ell_1$),
      anchor: "north")
    content((2.8, -0.7 / 1.1), text(fill: fig-colors.secondary,
      $ell_2$), anchor: "west")
    content((-0.8, 3.0 / 1.1), text(fill: fig-colors.secondary,
      $tilde(ell)_2$), anchor: "south")
    fig-point((1, 1), label: $x^*$, label-anchor: "north-east")
    fig-point((0, 2), label: $tilde(x)^*$, label-anchor: "north-east")
  }), caption: [The system of @ex:cs-ill-conditioned.#extra The solution
  $x^* = (1, 1)$ is the intersection of the lines
  $ell_1 : x_1 + x_2 = 2$ and $ell_2 : x_1 + 1.1 x_2 = 2.1$. Changing
  the right-hand side $2.1$ to $2.2$ shifts $ell_2$ only slightly, to
  the dashed line $tilde(ell)_2$, but because the two lines are nearly
  parallel the intersection jumps to $tilde(x)^* = (0, 2)$.])
  <fig:cs-ill-conditioned>

  Now we perturb the matrix and keep $b$ fixed. This models
  uncertainty in the entries of $A$, or the rounding of $A$ when it is
  stored. Let $tilde(A) = A + E$ with a small perturbation $E$, and
  write the solution of $tilde(A) tilde(x)^* = b$ as
  $tilde(x)^* = x^* + delta$. Expanding $(A + E)(x^* + delta) = b$
  gives
  $ A x^* + A delta + E x^* + E delta = b. $ <nonum-eq>
  Since $A x^* = b$, the first term cancels with the right-hand side.
  The term $E delta$ is a product of two small quantities, so it is of
  second order and we neglect it. What remains is
  $A delta approx -E x^*$, that is, $delta approx -A^(-1) E x^*$.

  #proposition(title: "Perturbation of the matrix")[
    Let $A in RR^(n times n)$ be invertible, $A x^* = b$ with $b != 0$,
    and $(A + E) tilde(x)^* = b$. To first order in $E$,
    $ norm(tilde(x)^* - x^*) / norm(x^*)
      lt.tilde kappa(A) norm(E) / norm(A). $ <eq:cs-perturb-matrix>
    Exactly, if $A + E$ is invertible,
    $norm(tilde(x)^* - x^*) \/ norm(tilde(x)^*) <= kappa(A)
    norm(E) \/ norm(A)$.#extra
  ] <prop:cs-perturb-matrix>

  #proof[
    With $delta = tilde(x)^* - x^* approx -A^(-1) E x^*$, the
    compatibility of the norm gives
    $ norm(delta) / norm(x^*) lt.tilde
      norm(A^(-1)) norm(E) norm(x^*) / norm(x^*)
      = norm(A^(-1)) norm(A) norm(E) / norm(A), $ <nonum-eq>
    where we multiplied and divided by $norm(A)$ to obtain the relative
    perturbation $norm(E) \/ norm(A)$. For the exact version, subtract
    $A x^* = b$ from $(A + E) tilde(x)^* = b$: this gives
    $A (tilde(x)^* - x^*) = -E tilde(x)^*$, so
    $tilde(x)^* - x^* = -A^(-1) E tilde(x)^*$ with no approximation,
    and the same estimate with $norm(tilde(x)^*)$ in place of
    $norm(x^*)$ follows.#extra
  ]

  Again the amplification factor is $kappa(A)$: the relative change of
  the solution is at most $kappa(A)$ times the relative size of the
  perturbation of the matrix.

  These results also tell us what to expect from a linear system
  solved in floating point. Storing $b$ already perturbs every entry by
  a relative error of at most $u$, so $norm(tilde(b) - b) <= u norm(b)$,
  and storing $A$ has a similar effect. By @thm:cs-perturb-rhs and
  @prop:cs-perturb-matrix, even a perfect algorithm can return a
  solution with relative error of order $kappa(A) u$. The condition
  number is invariant under scaling, $kappa(c A) = kappa(A)$ for
  $c != 0$, so multiplying $A$ by $10^16$ as in @ex:cs-qr-scaled
  changes nothing.#extra

  A small experiment shows that the bound @eq:cs-perturb-rhs is not
  only an upper limit but also a realistic prediction.

  #example(title: "The bound at work")[
    We solve two $2 times 2$ systems with the same right-hand side
    $b = (1, 1)^T$ and perturb its second entry by $10^(-6)$, so that
    $norm(tilde(b) - b) \/ norm(b) = 10^(-6) \/ sqrt(2)
    approx 7.1 dot 10^(-7)$. In Octave, with `cond(A)` computing
    $kappa(A)$ in the 2-norm:

    ```octave
    A = [2 1; 1 1];  b = [1; 1];  bt = b + [0; 1e-6];
    x = A \ b;  xt = A \ bt;
    norm(xt - x) / norm(x)             % relative change of the solution
    cond(A) * norm(bt - b) / norm(b)   % bound of the theorem
    ```

    For $A = mat(2, 1; 1, 1)$ we get $x^* = (0, 1)^T$, a relative
    change of the solution of about $2.2 dot 10^(-6)$, and
    $kappa(A) approx 6.85$, so the bound is about $4.8 dot 10^(-6)$:
    only a factor of two above the actual change. The matrix is well
    conditioned, and a change of order $10^(-6)$ in the data gives a
    change of the same order in the solution.

    Now take $A = mat(1, 1; 1, 1 + 10^(-5))$, whose columns are
    almost parallel, and run the same code. The exact solutions are
    $x^* = (1, 0)^T$ and $tilde(x)^* = (0.9, 0.1)^T$: subtracting the
    first equation from the second gives $10^(-5) tilde(x)_2 =
    10^(-6)$. The relative change of the solution is
    $norm((-0.1, 0.1)) \/ norm((1, 0)) approx 0.14$, five orders of
    magnitude larger than the change of $b$. Here
    $kappa(A) approx 4.0 dot 10^5$, and the bound is about $0.28$,
    again only a factor of two above the actual change.
  ] <ex:cs-bound-at-work>

  In the second case the algorithm is not to blame: backslash computes
  both solutions with a relative error of about $10^(-11)$, of the
  order of $kappa(A) u$ as expected. The large change comes from the
  problem itself, which turns a tiny change of the input into a large
  change of the output.

  #important-box[
    For an invertible $A$, the relative change of the solution of
    $A x = b$ is at most $kappa(A) = norm(A) norm(A^(-1)) =
    sigma_1 \/ sigma_n$ times the relative change of $b$ (exactly) or
    of $A$ (to first order). In floating point, expect a relative error
    of about $kappa(A) u$ from any algorithm, so roughly
    $log_10 kappa(A)$ of the sixteen digits are lost. A large
    $kappa(A)$ is a property of the problem, not a failure of the
    method.
  ]

  == Conditioning of Least Squares Problems <sec:cs-least-squares>

  We now ask the same question for the least squares problem of
  @def:least-squares: given $A in RR^(m times n)$ with $m >= n$ and
  full column rank, and $b in RR^m$, find
  $x^* = argmin_x norm(A x - b)_2$. Again the data are $A$ and $b$, and
  we want to know how much $x^*$ changes when they change a little.
  All norms in this section are 2-norms.

  For a rectangular matrix with full column rank we use the same
  condition number as for a square one,
  $ kappa(A) = (sigma_1 (A)) / (sigma_n (A)), $ <nonum-eq>
  the ratio between its largest and smallest singular value. Since
  $sigma_n > 0$ when $A$ has full column rank, $kappa(A)$ is finite,
  and for a square invertible matrix it is the condition number of
  @def:condition-number. It is large when the columns of $A$ are
  nearly linearly dependent, that is, when $A$ is close to a matrix of
  lower rank.

  One new ingredient appears. In a linear system, $b$ is always in the
  image of $A$; in a least squares problem it usually is not, and the
  sensitivity of $x^*$ depends on how far $b$ is from $Im(A)$. Recall
  from @prop:lsq-projection that $A x^*$ is the orthogonal projection
  of $b$ onto $Im(A)$ and that the residual $r^* = A x^* - b$ is
  orthogonal to $Im(A)$. We measure the distance of $b$ from $Im(A)$
  by the angle $theta in [0, pi \/ 2]$ between $b$ and its projection
  $A x^*$ (@fig:cs-lsq-angle):
  $ cos theta = norm(A x^*) / norm(b). $ <eq:cs-lsq-angle>
  By Pythagoras, part (iii) of @prop:lsq-projection with $z = 0$,
  $norm(b)^2 = norm(A x^*)^2 + norm(r^*)^2$, so also
  $sin theta = norm(r^*) \/ norm(b)$ and
  $tan theta = norm(r^*) \/ norm(A x^*)$.#extra The angle is $0$ when $b$ is
  in $Im(A)$ and the residual vanishes; it is close to $pi \/ 2$ when
  $b$ is almost orthogonal to $Im(A)$, so that its projection, and
  with it $x^*$, is tiny compared with $b$. We assume
  $theta < pi \/ 2$, that is, $A x^* != 0$; otherwise $x^* = 0$ and a
  relative change of $x^*$ makes no sense.

  #figure(diagram(length: 1.5cm, {
    import cetz.draw: *
    line((-0.6, 0), (3.6, 0), stroke: fig-colors.muted + 1pt)
    content((3.6, 0), text(fill: fig-colors.muted, $Im(A)$),
      anchor: "west")
    line((2.6, 0), (2.6, 1.3), stroke: (paint: fig-colors.tertiary,
      dash: "dashed", thickness: 1pt))
    content((2.6, 0.65), text(fill: fig-colors.tertiary, $r^*$),
      anchor: "west")
    line((2.45, 0), (2.45, 0.15), (2.6, 0.15),
      stroke: fig-colors.muted + 0.5pt)
    arc((0.8, 0), start: 0deg, stop: 26.57deg, radius: 0.8,
      stroke: fig-colors.muted + 0.6pt)
    content((1.05, 0.24), $theta$)
    fig-vector((0, 0), (2.6, 1.3), label: $b$,
      label-anchor: "south-east")
    fig-vector((0, 0), (2.6, 0), label: $A x^*$,
      color: fig-colors.secondary, label-anchor: "north")
  }), caption: [The angle $theta$ of a least squares problem. The
  vector $A x^*$ is the orthogonal projection of $b$ onto $Im(A)$
  (drawn as a line) and the residual $r^*$ is perpendicular to it.
  Then $cos theta = norm(A x^*) \/ norm(b)$ and
  $tan theta = norm(r^*) \/ norm(A x^*)$; $theta = 0$ means zero
  residual.]) <fig:cs-lsq-angle>

  The problem has two inputs, so it has two condition numbers: one for
  changes of $b$ with $A$ fixed, and one for changes of $A$ with $b$
  fixed. Both are relative condition numbers in the sense of
  @def:cs-relative-condition; for the input $A$ the size of a
  perturbation $E$ is measured by $norm(E) \/ norm(A)$, with the
  spectral norm.

  #theorem(title: "Conditioning of least squares")[
    Let $A in RR^(m times n)$, $m >= n$, have full column rank, let
    $b in RR^m$, let $x^*$ be the least squares solution and let
    $theta < pi \/ 2$ be defined by @eq:cs-lsq-angle. Then the relative
    condition numbers of the maps $b |-> x^*$ and $A |-> x^*$ satisfy
    $ kappa_(b -> x) <= kappa(A) / (cos theta), quad
      kappa_(A -> x) <= kappa(A) + kappa(A)^2 tan theta. $
    <eq:cs-lsq-conditioning>
  ] <thm:cs-lsq-conditioning>

  #proof(extra: true)[
    The idea is to write $x^*$ with the normal equations,
    $x^* = (A^T A)^(-1) A^T b$ (@thm:normal-equations), and to bound
    the change of this formula as in @sec:cs-linear-systems. We need
    three facts. With a thin SVD $A = U_0 Sigma_0 V^T$,
    $A^T A = V Sigma_0^2 V^T$, so
    $(A^T A)^(-1) A^T = V Sigma_0^(-1) U_0^T$ and
    $(A^T A)^(-1) = V Sigma_0^(-2) V^T$. Since $V$ is orthogonal and
    $U_0$ has orthonormal columns, the 2-norm of each of these matrices
    is the largest entry of its diagonal factor, so
    $norm((A^T A)^(-1) A^T) = 1 \/ sigma_n$ and
    $norm((A^T A)^(-1)) = 1 \/ sigma_n^2$ (@thm:spectral-norm). Finally,
    $norm(A x^*) <= sigma_1 norm(x^*)$ and @eq:cs-lsq-angle give the
    lower bound $norm(x^*) >= norm(b) cos theta \/ sigma_1$.

    _Changes of $b$._ The map $b |-> x^* = (A^T A)^(-1) A^T b$ is
    linear, with Jacobian $(A^T A)^(-1) A^T$. By
    @prop:cs-condition-jacobian and the facts above,
    $ kappa_(b -> x)
      = norm((A^T A)^(-1) A^T) norm(b) / norm(x^*)
      <= 1 / sigma_n dot (norm(b) sigma_1) / (norm(b) cos theta)
      = kappa(A) / (cos theta). $ <nonum-eq>

    _Changes of $A$._ Let $A + E$ be the perturbed matrix and
    $x^* + delta$ the perturbed solution. It satisfies the normal
    equations $(A + E)^T (A + E)(x^* + delta) = (A + E)^T b$. We expand
    both sides and drop the terms that contain two small factors
    ($E^T E$, $E delta$, $E^T delta$ and so on), which are of second
    order:
    $ A^T A x^* + A^T A delta + A^T E x^* + E^T A x^*
      approx A^T b + E^T b. $ <nonum-eq>
    Since $A^T A x^* = A^T b$, these two terms cancel, and
    $E^T A x^* - E^T b = E^T r^*$. What remains is
    $A^T A delta approx -A^T E x^* - E^T r^*$, that is,
    $ delta approx -(A^T A)^(-1) A^T E x^* - (A^T A)^(-1) E^T r^*. $
    <nonum-eq>
    By compatibility of the norms and the facts above,
    $ norm(delta) / norm(x^*)
      lt.tilde norm(E) / sigma_n
      + norm(E) / sigma_n^2 dot norm(r^*) / norm(x^*). $ <nonum-eq>
    In the first term, $norm(E) \/ sigma_n = kappa(A) norm(E) \/
    norm(A)$, because $norm(A) = sigma_1$. In the second term,
    $norm(r^*) \/ norm(x^*) <= sigma_1 norm(r^*) \/ norm(A x^*) =
    sigma_1 tan theta$, so the term is at most
    $kappa(A)^2 tan theta norm(E) \/ norm(A)$. The sum of the two
    coefficients bounds the factor that multiplies $norm(E) \/ norm(A)$
    for every small $E$, and therefore bounds $kappa_(A -> x)$.
  ]

  In words: as for linear systems, the sensitivity of a least squares
  problem is governed by the condition number $kappa(A)$, and the angle
  $theta$ corrects it. When the residual is zero ($theta = 0$), both
  bounds reduce to $kappa(A)$, exactly as for a square system; for
  $m = n$ we always have $b in Im(A)$ and we recover
  @thm:cs-perturb-rhs and @prop:cs-perturb-matrix. When the residual is
  small compared with $b$, $theta$ is small and $kappa(A)$ still
  dominates. When the residual is large, the term
  $kappa(A)^2 tan theta$ takes over: a perturbation of $A$ tilts the
  subspace $Im(A)$, the large residual vector $r^*$ "leaks" into the
  solution, and the sensitivity to $A$ can be as large as the square
  of the condition number. The factor $1 \/ cos theta$ grows only when
  $b$ is nearly orthogonal to $Im(A)$, so that $x^*$ itself is small.

  #important-box[
    The conditioning of a least squares problem with full column rank
    depends on $kappa(A) = sigma_1 \/ sigma_n$ and on the angle
    $theta$ between $b$ and $Im(A)$: the condition numbers are at most
    $kappa(A) \/ cos theta$ for changes of $b$ and
    $kappa(A) + kappa(A)^2 tan theta$ for changes of $A$. With a zero
    or small residual, the problem is about as sensitive as a linear
    system with condition number $kappa(A)$.
  ]

  === Three algorithms on an ill-conditioned problem

  @sec:lsq-normal-equations, @sec:lsq-qr and @sec:lsq-svd gave three
  ways to solve a least squares problem: the normal equations, the thin
  QR factorization and the thin SVD. In exact arithmetic they give the
  same $x^*$. In floating point they do
  not, and the theory of this chapter explains why.

  #example(title: "Nearly dependent columns")[
    Let
    $ A = mat(1, 1, 2; 1, 2, 3; 3, 1, 4; 1, 2, 3 + 10^(-8)), quad
      x^* = vec(3, 4, 5), quad b = A x^*. $ <nonum-eq>
    The third column of $A$ is the sum of the first two, except for
    the term $10^(-8)$ in the last entry. So $A$ has full column rank,
    and it has rank $3$ also in double precision (Octave's `rank`
    returns $3$), but it is close to a matrix of rank $2$. Its singular
    values are about $7.55$, $1.72$ and $4.23 dot 10^(-9)$, so
    $kappa(A) approx 1.8 dot 10^9$. Since $b = A x^*$, the residual is
    zero, $theta = 0$, and $x^* = (3, 4, 5)^T$ is the exact solution.

    What accuracy can we hope for? Storing $A$ and $b$ already
    perturbs them by relative errors of order $u$, and by
    @thm:cs-lsq-conditioning with $theta = 0$ this alone can change the
    solution by a relative amount of order
    $kappa(A) u approx 2 dot 10^(-7)$. So even a perfect algorithm
    can only be trusted for about $6$ or $7$ digits. The following
    Octave code solves the problem with the three methods.

    ```octave
    A = [1 1 2; 1 2 3; 3 1 4; 1 2 3+1e-8];
    xs = [3; 4; 5];  b = A * xs;           % exact solution, zero residual
    [Q, R] = qr(A, 0);                     % thin QR
    x1 = R \ (Q' * b);
    [U, S, V] = svd(A, 0);                 % thin SVD
    x2 = V * diag(1 ./ diag(S)) * U' * b;
    x3 = (A' * A) \ (A' * b);              % normal equations
    norm(x1 - xs) / norm(xs)               % same for x2, x3
    ```

    Typical results (the digits depend on the library) are relative
    errors between $10^(-8)$ and $2 dot 10^(-7)$ for the QR and the
    SVD solutions: both agree with $(3, 4, 5)^T$ to about $7$ digits,
    the best that the problem allows. The normal equations instead
    print the warning that the matrix is singular to machine precision
    and return a vector with relative error of order $1$, for instance
    about $(0.63, 1.63, 7.37)^T$ or $(8, 9, 0)^T$: not a single correct
    digit. Both vectors have the form $x^* + t (1, 1, -1)^T$, and
    $A (1, 1, -1)^T = (0, 0, 0, -10^(-8))^T$, so they differ from a
    solution only by $abs(t) dot 10^(-8)$ in the last entry: every
    vector of this form almost solves the problem.#extra This is what
    ill-conditioning means here.
  ] <ex:cs-lsq-three-methods>

  The QR and SVD solutions have errors of the size the problem itself
  forces: the algorithms are not to blame for the lost digits, the
  problem is. The normal equations, on the other hand, lose far more
  than the problem forces. The reason is the matrix $A^T A$.

  #proposition(title: "Condition number of the normal equations")[
    Let $A in RR^(m times n)$, $m >= n$, have full column rank and
    singular values $sigma_1 >= dots.c >= sigma_n > 0$. Then the
    singular values of $A^T A$ are $sigma_1^2, dots, sigma_n^2$, and
    $ kappa(A^T A) = kappa(A)^2. $ <eq:cs-normal-condition>
  ] <prop:cs-normal-condition>

  #proof[
    Start from a thin SVD $A = U_0 Sigma_0 V^T$, with $U_0$ of size
    $m times n$ with orthonormal columns, $Sigma_0 =
    diag(sigma_1, dots, sigma_n)$ and $V$ orthogonal. Then
    $ A^T A = V Sigma_0 U_0^T U_0 Sigma_0 V^T = V Sigma_0^2 V^T, $
    <nonum-eq>
    because $U_0^T U_0 = I_n$. This is already an SVD of $A^T A$: $V$
    is orthogonal and $Sigma_0^2$ is diagonal with entries
    $sigma_1^2 >= dots.c >= sigma_n^2 > 0$. So the singular values of
    $A^T A$ are the $sigma_i^2$ (compare @prop:svd-gram), and
    $kappa(A^T A) = sigma_1^2 \/ sigma_n^2 = kappa(A)^2$.
  ]

  Now the failure is clear. The least squares problem of
  @ex:cs-lsq-three-methods has condition number about $1.8 dot 10^9$.
  The normal equations replace it, as an intermediate step, by the
  linear system $A^T A x = A^T b$, whose condition number is
  $kappa(A)^2 approx 3.2 dot 10^18$. This is larger than
  $1 \/ u approx 10^16$, so in double precision $A^T A$ cannot be told
  apart from a singular matrix: Octave's `rank(A' * A)` returns $2$,
  although the exact $A^T A$ is SPD by @lem:lsq-full-rank-spd. By
  @sec:cs-linear-systems, solving this system can lose about
  $log_10 kappa(A)^2 approx 18$ digits, more than the $16$ we have.

  The effect is less dramatic, but still visible, when the problem is
  less ill-conditioned. If we replace $10^(-8)$ by $10^(-4)$ in $A$, we
  get $kappa(A) approx 1.8 dot 10^5$ and
  $kappa(A^T A) approx 3.2 dot 10^10$. Now $A^T A$ has numerical rank
  $3$, and all three methods return an answer. We expect a relative
  error of about $kappa(A) u approx 2 dot 10^(-11)$ from a good method
  and of about $kappa(A)^2 u approx 4 dot 10^(-6)$ from the normal
  equations, and this is what happens (@tab:cs-lsq-experiment).

  #figure(
    table(
      columns: 6,
      align: (left, right, right, right, right, right),
      table.header([Perturbation], [$kappa(A)$], [$kappa(A^T A)$],
        [QR], [SVD], [Normal eq.]),
      [$10^(-8)$], [$1.8 dot 10^9$], [$3.2 dot 10^18$],
      [$3 dot 10^(-8)$], [$9 dot 10^(-9)$], [$1.2$],
      [$10^(-4)$], [$1.8 dot 10^5$], [$3.2 dot 10^10$],
      [$9 dot 10^(-12)$], [$6 dot 10^(-13)$], [$1.5 dot 10^(-6)$],
    ),
    caption: [Relative errors $norm(hat(x) - x^*) \/ norm(x^*)$ of the
      three methods on the problem of @ex:cs-lsq-three-methods, for two
      sizes of the perturbation of the last entry. QR and the SVD lose
      about $log_10 kappa(A)$ digits, the normal equations about
      $log_10 kappa(A)^2$.],
  ) <tab:cs-lsq-experiment>

  #important-box[
    Forming $A^T A$ squares the condition number:
    $kappa(A^T A) = kappa(A)^2$. An algorithm can be inaccurate because
    one of its intermediate steps solves a problem that is much worse
    conditioned than the original one. The normal equations do exactly
    this, so they may lose twice as many digits as the problem
    justifies, and they fail completely when $kappa(A)$ is larger than
    about $1 \/ sqrt(u) approx 10^8$.
  ]

  === Choosing a least squares method

  @tab:cs-lsq-comparison collects what we know about the three methods.
  The costs are the leading terms for $A in RR^(m times n)$ with
  $m >= n$: about $m n^2 + 1/3 n^3$ flops for the normal equations
  (@prop:lsq-normal-cost), $2 m n^2 - 2/3 n^3$ for QR
  (@prop:lsq-qr-cost), and about $2 m n^2 + 11 n^3$ for the SVD with
  the standard algorithms (we do not derive this count).#extra All three are
  $O(m n^2)$; only the constants differ.

  #figure(
    table(
      columns: 4,
      align: (left, left, left, left),
      table.header([Method], [Cost, $m >> n$], [Cost, $m = n$],
        [Accuracy]),
      [Normal equations], [$m n^2$], [$4/3 n^3$],
      [error up to about $kappa(A)^2 u$; not backward stable],
      [Thin QR], [$2 m n^2$], [$4/3 n^3$], [backward stable],
      [Thin SVD], [$2 m n^2$], [$13 n^3$],
      [backward stable; also for rank-deficient $A$],
    ),
    caption: [Cost and accuracy of the methods for least squares
      problems with $A in RR^(m times n)$, $m >= n$. The costs are the
      leading terms of the flop counts.],
  ) <tab:cs-lsq-comparison>

  The normal equations are the fastest method, about twice as fast as
  QR when $m >> n$, and they rely on matrix--matrix products, which
  run fast on real computers. Their weakness is accuracy: they square
  the condition number. QR and the SVD are backward stable
  (@sec:cs-backward-qr): the computed solution is the exact solution of a
  problem with data perturbed by relative amounts of order $u$. By
  @prop:cs-backward-forward and @thm:cs-lsq-conditioning, their error
  is therefore of order $(kappa(A) + kappa(A)^2 tan theta) u$.#extra The SVD
  is the most expensive method when $m$ and $n$ are comparable, but it
  is the only one of the three that also handles a matrix without full
  column rank, through the minimum-norm solution (@thm:lsq-min-norm).

  The bound for backward stable methods contains $kappa(A)^2 tan theta$.
  So when the residual is large, even QR can lose about
  $log_10 kappa(A)^2$ digits, because the problem itself is that
  sensitive to changes of $A$; the advantage of QR over the normal
  equations is largest when the residual is small.#extra In practice: if
  $A$ is well conditioned, the normal equations are a fast and
  acceptable choice; otherwise use QR, and use the SVD when $A$ may be
  rank deficient or when its numerical rank must be detected.

  == Rounding Errors in Inner and Matrix Products <sec:cs-products>

  To show that an algorithm is stable, we must follow its rounding
  errors through every operation. We do this in full for the simplest
  computation of linear algebra, the inner product. It looks trivial,
  but every operation introduces an error, and the analysis already
  shows all the important ideas. Then we extend it to the matrix
  product.

  Let $a, b in RR^3$ and $y = a^T b = a_1 b_1 + a_2 b_2 + a_3 b_3$. We
  assume that the entries of $a$ and $b$ are already floating-point
  numbers, so that only the arithmetic causes errors. We compute the
  products and add them from left to right. By @eq:cs-fp-model each
  operation gives the exact result times a factor $1 + delta_i$ with
  $abs(delta_i) <= u$: $delta_1, delta_2, delta_3$ for the three
  multiplications and $delta_4, delta_5$ for the two additions. The
  computed result is
  $ hat(y) &= fl(fl(fl(a_1 b_1) + fl(a_2 b_2)) + fl(a_3 b_3)) \
      &= [(a_1 b_1 (1 + delta_1) + a_2 b_2 (1 + delta_2))(1 + delta_4)
        + a_3 b_3 (1 + delta_3)](1 + delta_5) \
      &= a_1 b_1 (1 + delta_1)(1 + delta_4)(1 + delta_5)
        + a_2 b_2 (1 + delta_2)(1 + delta_4)(1 + delta_5) \
      & quad + a_3 b_3 (1 + delta_3)(1 + delta_5). $
  <eq:cs-inner-product-exact>
  Each product of factors is $1$ plus the sum of the $delta_i$ plus
  products of two or more $delta_i$, which are of order
  $u^2 approx 10^(-32)$ and can be neglected; for example
  $(1 + delta_1)(1 + delta_4)(1 + delta_5) = 1 + delta_1 + delta_4 +
  delta_5 + O(u^2)$. Subtracting $y$ gives
  $ hat(y) - y = a_1 b_1 (delta_1 + delta_4 + delta_5)
    + a_2 b_2 (delta_2 + delta_4 + delta_5)
    + a_3 b_3 (delta_3 + delta_5) + O(u^2), $ <nonum-eq>
  and the triangle inequality, with $abs(delta_i) <= u$, gives
  $ abs(hat(y) - y) <= 3 u abs(a_1 b_1) + 3 u abs(a_2 b_2)
    + 2 u abs(a_3 b_3) + O(u^2)
    <= 3 u abs(a)^T abs(b) + O(u^2), $ <nonum-eq>
  where $abs(a)$ denotes the vector of the absolute values
  $abs(a_i)$. The same argument works for any length.

  #proposition(title: "Forward error of the inner product")[
    Let $a, b in RR^n$ have floating-point entries, and let $hat(y)$ be
    the value of $y = a^T b$ computed by summing the products from left
    to right. Then
    $ abs(hat(y) - y) <= n u abs(a)^T abs(b) + O(u^2). $
    <eq:cs-inner-product-forward>
  ] <prop:cs-inner-product-forward>

  #proof(extra: true)[
    As in the case $n = 3$, the term $a_k b_k$ is multiplied by one
    factor $1 + delta$ for its multiplication and by one for each
    addition it takes part in: $n - 1$ additions for $k = 1$ and
    $n - k + 1$ for $k >= 2$. So it carries at most $n$ factors, and
    expanding their product gives $a_k b_k (1 + epsilon_k)$, where
    $epsilon_k$ is a sum of at most $n$ of the $delta_i$ plus terms of
    order $u^2$. Then
    $abs(hat(y) - y) = abs(sum_(k=1)^n a_k b_k epsilon_k)
    <= sum_(k=1)^n abs(a_k b_k) (n u + O(u^2))$.
  ]

  The bound is a worst case: the $delta_i$ may have different signs
  and partly cancel, so the actual error is often smaller. But it
  gives the right order of magnitude, and some growth with $n$ cannot
  be avoided. The factor $n$ can be reduced: if the sum is split into
  two halves, each half is summed in the same way recursively, and the
  two partial sums are added, every term goes through only about
  $log_2 n$ additions. Numerical libraries use such tricks, and in any
  case a moderate factor depending on $n$ is hidden in the notation
  $O(u)$.

  The bound @eq:cs-inner-product-forward is absolute. Dividing by
  $abs(y) = abs(a^T b)$ gives the relative error
  $ abs(hat(y) - y) / abs(y)
    <= n u (abs(a)^T abs(b)) / abs(a^T b) + O(u^2). $ <nonum-eq>
  The ratio $abs(a)^T abs(b) \/ abs(a^T b)$ is at least $1$. It equals
  $1$ when all the products $a_k b_k$ have the same sign, for instance
  when $a$ and $b$ have positive entries: then the relative error is at
  most about $n u$, an excellent result. But when products of
  opposite signs cancel, $abs(a^T b)$ can be much smaller than
  $abs(a)^T abs(b)$, and the guarantee becomes weak.

  #example(title: "Cancellation in an inner product")[
    Let $a = (1, 1, -1)^T$ and $b = (10^6, 0.1, 10^6)^T$, so that
    $a^T b = 0.1$ while $abs(a)^T abs(b) = 2 dot 10^6 + 0.1$. The ratio
    is about $2 dot 10^7$, and the bound gives a relative error of at
    most $3 u dot 2 dot 10^7 approx 6.7 dot 10^(-9)$: we can only be
    sure of about $8$ digits. Computing from left to right in double
    precision, the first sum $10^6 + 0.1$ is rounded to a floating-point
    number near $10^6$, where consecutive floating-point numbers are
    $2^(-33) approx 1.2 dot 10^(-10)$ apart, so $0.1$ survives only
    with about $9$ correct digits. The final subtraction of $10^6$ is
    exact but exposes this error: the result is
    $0.09999999997671694$, with relative error about
    $2.3 dot 10^(-10)$, within the bound. If instead we first add
    $a_1 b_1$ and $a_3 b_3$, which cancel exactly, and then add
    $a_2 b_2$, the result is $0.1$ to full precision. Even for an inner
    product, the order of the operations matters.
  ] <ex:cs-inner-product>

  Is the algorithm to blame for the lost digits? Look again at
  @eq:cs-inner-product-exact. It is an exact identity, and it says
  that $hat(y)$ is the exact inner product of $a$ with a slightly
  different vector.

  #proposition(title: "Backward stability of the inner product")[
    Under the assumptions of @prop:cs-inner-product-forward,
    $hat(y) = a^T hat(b)$ exactly, for a vector $hat(b)$ with entries
    $hat(b)_k = b_k (1 + eta_k)$ and
    $abs(eta_k) <= (1 + u)^n - 1 = n u + O(u^2)$.#extra In particular,
    $ norm(hat(b) - b) / norm(b) <= n u + O(u^2), $ <nonum-eq>
    so the inner product computed in this way is backward stable.
  ] <prop:cs-inner-product-backward>

  #proof[
    For $n = 3$, define, following @eq:cs-inner-product-exact,
    $ hat(b) = vec(b_1 (1 + delta_1)(1 + delta_4)(1 + delta_5),
      b_2 (1 + delta_2)(1 + delta_4)(1 + delta_5),
      b_3 (1 + delta_3)(1 + delta_5)), $ <nonum-eq>
    and leave $a$ unchanged. Then $a^T hat(b) = hat(y)$ exactly, by
    @eq:cs-inner-product-exact. For general $n$, $hat(b)_k$ is $b_k$
    times the at most $n$ factors $1 + delta$ that multiply $a_k b_k$ in
    $hat(y)$. Each factor lies between $1 - u$ and $1 + u$, so their
    product $1 + eta_k$ satisfies
    $abs(eta_k) <= (1 + u)^n - 1 = n u + O(u^2)$. Finally,
    $norm(hat(b) - b)^2 = sum_k eta_k^2 b_k^2
    <= max_k eta_k^2 norm(b)^2$; take square roots.#extra (For $n = 3$ the
    sharper first-order count gives $norm(hat(b) - b)^2 <=
    9 u^2 (b_1^2 + b_2^2) + 4 u^2 b_3^2 <= 9 u^2 norm(b)^2$, that is,
    a relative perturbation of at most $3 u$.)
  ]

  So the computed inner product is the exact inner product of $a$ and
  of a vector $hat(b)$ that differs from $b$ by a relative error of
  order $u$ in each entry. The large error of @ex:cs-inner-product is
  not the algorithm's fault: changing each $b_k$ by a relative amount
  $epsilon$ can change $a^T b$ by up to $epsilon abs(a)^T abs(b)$, so
  the ratio $abs(a)^T abs(b) \/ abs(a^T b)$ plays the role of a
  condition number of the problem, just as for the subtraction of
  @ex:cs-subtraction. A backward stable algorithm applied to an
  ill-conditioned problem gives a large forward error, as
  @prop:cs-backward-forward predicts.

  === The matrix product

  Each entry of $C = A B$ is an inner product: $c_(i j) = r_i^T b_j$,
  where $r_i^T$ is the $i$-th row of $A$ and $b_j$ the $j$-th column of
  $B$. The error bounds for the inner product therefore carry over.

  #proposition(title: "Forward error of the matrix product")[
    Let $A in RR^(m times n)$ and $B in RR^(n times p)$ have
    floating-point entries, and let $hat(C)$ be $C = A B$ computed by
    inner products as in @prop:cs-inner-product-forward. Then
    $abs(hat(c)_(i j) - c_(i j)) <= n u abs(r_i)^T abs(b_j) + O(u^2)$
    for every entry, and
    $ norm(hat(C) - C)_F <= n u norm(A)_F norm(B)_F + O(u^2),
      quad norm(hat(C) - C)_2 <= n^2 u norm(A)_2 norm(B)_2 + O(u^2). $
    <eq:cs-matmul-forward>
  ] <prop:cs-matmul-forward>

  #proof(extra: true)[
    The entrywise bound is @eq:cs-inner-product-forward applied to
    $r_i^T b_j$. By the Cauchy--Schwarz inequality
    (@thm:cauchy-schwarz), $abs(r_i)^T abs(b_j) <= norm(r_i)
    norm(b_j)$, since taking absolute values does not change the norms.
    Squaring and summing over all entries,
    $ norm(hat(C) - C)_F^2 lt.tilde n^2 u^2 sum_(i, j) norm(r_i)^2
      norm(b_j)^2 = n^2 u^2 (sum_i norm(r_i)^2)(sum_j norm(b_j)^2)
      = n^2 u^2 norm(A)_F^2 norm(B)_F^2, $ <nonum-eq>
    which gives the Frobenius bound. For the spectral norm, use
    $norm(M)_2 <= norm(M)_F <= sqrt(rank(M)) norm(M)_2$
    (@eq:spectral-frobenius): $A$ and $B$ have rank at most $n$, so
    $norm(A)_F norm(B)_F <= n norm(A)_2 norm(B)_2$.
  ]

  In short, $norm(hat(C) - C) <= O(u) norm(A) norm(B)$: the error is
  small compared with the product of the norms. This is not the same
  as a small relative error, because $norm(A B)$ can be much smaller
  than $norm(A) norm(B)$, for the same reason that $abs(a^T b)$ can be
  much smaller than $abs(a)^T abs(b)$. When one factor is square and
  invertible, however, we can turn the bound into a backward error.

  #proposition(title: "Multiplication by an invertible matrix")[
    Let $A in RR^(n times n)$ be invertible and $B in RR^(n times p)$,
    and let $hat(C)$ be the computed product $A B$. Then
    $hat(C) = A hat(B)$ exactly, for a matrix $hat(B)$ with
    $ norm(hat(B) - B)_2 / norm(B)_2 <= kappa(A) dot O(u). $
    <eq:cs-matmul-backward>
    If $kappa(A)$ is small, multiplication by $A$ is backward stable.
  ] <prop:cs-matmul-backward>

  #proof[
    Let $F = hat(C) - A B$ be the error, so that
    $norm(F)_2 <= O(u) norm(A)_2 norm(B)_2$ by @eq:cs-matmul-forward.
    We want to write $hat(C)$ as $A$ times something. Since $A$ is
    invertible,
    $ hat(C) = A B + F = A (B + A^(-1) F), $ <nonum-eq>
    and we define $hat(B) = B + A^(-1) F$. Then, by compatibility of
    the norms,
    $ norm(hat(B) - B)_2 / norm(B)_2 = norm(A^(-1) F)_2 / norm(B)_2
      <= (norm(A^(-1))_2 norm(F)_2) / norm(B)_2
      <= norm(A^(-1))_2 norm(A)_2 dot O(u) = kappa(A) dot O(u). $
    <nonum-eq>
  ]

  The computed product is the exact product of $A$ with a perturbed
  $B$, and the perturbation is of relative size $kappa(A) O(u)$. It is
  of order $u$, as backward stability requires, when $kappa(A)$ is of
  moderate size. The most important case is that of an orthogonal
  matrix.

  #corollary(title: "Multiplication by an orthogonal matrix")[
    If $Q in RR^(n times n)$ is orthogonal, then $kappa(Q) = 1$, and the
    computed product of $Q$ and $B in RR^(n times p)$ is
    $Q (B + Delta B)$ with $norm(Delta B)_2 \/ norm(B)_2 = O(u)$:
    multiplication by an orthogonal matrix is backward stable.
  ] <cor:cs-orthogonal-backward>

  #proof[
    $Q = Q dot I dot I^T$ is an SVD of $Q$: the outer factors $Q$ and
    $I$ are orthogonal, and the middle factor $I$ is diagonal with
    nonnegative entries. So all singular values of $Q$ equal $1$ and
    $kappa(Q) = 1$. The rest is @prop:cs-matmul-backward.
  ]

  This is the basic reason why numerical linear algebra favors
  orthogonal transformations, such as the Householder reflectors of
  @alg:householder-qr and the Givens rotations of GMRES and of the QR
  algorithm: applying them never amplifies the errors already present
  in the data. The backward stability of the Householder QR
  factorization, and of the QR method for least squares, is built on
  this fact, as we see next.

  #important-box[
    Every floating-point operation has a relative error of at most $u$,
    and an analysis that follows these errors step by step shows that
    the inner product computed in the usual way is backward stable: it
    is the exact inner product of slightly perturbed data. Its relative
    error can still be large when terms cancel, because the problem is
    then ill conditioned. The computed product $A B$ has error
    $O(u) norm(A) norm(B)$; it is backward stable when $kappa(A)$ is
    small, and in particular when $A$ is orthogonal.
  ]

  == Backward Stability of QR and Least Squares#extra <sec:cs-backward-qr>

  @tab:cs-lsq-comparison claims that the QR method for least squares
  is backward stable. We now see why. The method has three steps:
  compute the QR factorization of $A$ with Householder reflectors,
  apply the reflectors to $b$, and solve a triangular system by
  backward substitution. We show that each step is backward stable,
  and then that backward stable steps of this kind combine into a
  backward stable method. Some proofs are only sketched: a complete
  analysis is long and adds little to the ideas. We write the
  triangular factor as $R$, because the letter $u$ is taken by the
  unit roundoff.

  === Triangular systems

  #theorem(title: "Backward stability of backward substitution")[
    Let $R in RR^(n times n)$ be upper triangular and invertible, with
    floating-point entries, and let $hat(x)$ be the solution of
    $R x = c$ computed by @alg:backward-substitution. Then $hat(x)$ is
    the exact solution of a nearby triangular system:
    $ (R + Delta R) hat(x) = c, quad abs(Delta r_(i j)) <= (n u + O(u^2))
      abs(r_(i j)) quad "for all" i, j. $ <eq:cs-triangular-backward>
  ] <thm:cs-triangular-backward>

  #proof[
    The idea is the one we used for the inner product
    (@prop:cs-inner-product-backward): follow the rounding errors of
    one step and move them onto the data. Step $i$ computes
    $hat(x)_i = (c_i - sum_(j > i) r_(i j) hat(x)_j) \/ r_(i i)$,
    using the components $hat(x)_j$, $j > i$, already computed. The
    sum in the numerator is an inner product of at most $n - i$
    products and one subtraction from $c_i$, so, as in
    @eq:cs-inner-product-exact, every term is multiplied by its own
    product of at most $n$ factors $(1 + delta)$ with
    $abs(delta) <= u$, and the division adds one more factor. We divide
    the resulting exact equation by the factor attached to $c_i$, so
    that $c_i$ stays unchanged. What remains is an equation
    $sum_(j >= i) r_(i j) (1 + eta_(i j)) hat(x)_j = c_i$ with
    $abs(eta_(i j)) <= n u + O(u^2)$. Setting
    $Delta r_(i j) = r_(i j) eta_(i j)$ for every row gives
    @eq:cs-triangular-backward.
  ]

  The perturbation is small entry by entry, relative to each entry of
  $R$, and it does not depend on the condition number of $R$. In
  particular $norm(Delta R)_2 <= O(u) norm(R)_2$. The forward error
  can still be large: by @prop:cs-perturb-matrix it is of order
  $kappa(R) n u$. Backward substitution is as accurate as the
  triangular problem allows. Forward substitution behaves in the same
  way.

  === The Householder QR factorization

  When @alg:householder-qr runs in floating-point arithmetic, it
  computes a triangular factor $hat(R)$ and, at step $k$, a vector
  $hat(v)_k$ that defines a reflector $tilde(H)_k$. Let
  $tilde(Q) = tilde(H)_1 tilde(H)_2 dots.c tilde(H)_n$ be the product
  of these reflectors, computed exactly. It is the matrix that the
  algorithm represents, and it is exactly orthogonal, because each
  $tilde(H)_k$ is a reflector (@prop:householder-properties). We never
  form it explicitly: we only use the vectors $hat(v)_k$.

  #theorem(title: "Backward stability of Householder QR")[
    Let $A in RR^(m times n)$, $m >= n$, and let $hat(R)$ and
    $tilde(Q)$ be as above. Then
    $ tilde(Q) mat(hat(R); 0) = A + Delta A, quad
      norm(Delta A)_2 / norm(A)_2 = O(u), $ <eq:cs-qr-backward>
    where the constant hidden in $O(u)$ grows only polynomially with
    $m$ and $n$.
  ] <thm:cs-qr-backward>

  #proof(title: [Sketch])[
    Step $k$ multiplies the current matrix $A_k$ by a reflector. By
    @cor:cs-orthogonal-backward, multiplication by an orthogonal
    matrix is backward stable: the computed result is the exact
    product of $tilde(H)_k$ with $A_k$ plus a perturbation of size
    $O(u) norm(A_k)_2$. (The computed vector $hat(v)_k$ differs from
    the exact one, but $tilde(H)_k$ is by definition the reflector of
    $hat(v)_k$; one checks that it still introduces zeros up to an
    error of order $u$.) Since reflectors are orthogonal, they do not
    change the 2-norm, so $norm(A_k)_2 approx norm(A)_2$ at every step.
    Moving the perturbation of step $k$ back to the beginning through
    the orthogonal matrices $tilde(H)_1, dots, tilde(H)_(k-1)$ does not
    change its norm either. The $n$ perturbations simply add up, and
    their sum $Delta A$ has norm $O(u) norm(A)_2$.
  ]

  The theorem says that the product $tilde(Q) hat(R)$ is very
  accurate. It does not say that $hat(R)$ is close to the exact $R$,
  and in general it is not. Here is a numerical experiment. We take a
  random orthogonal $Q in RR^(50 times 50)$ and the upper triangular
  part $R$ of a random matrix with normally distributed entries; such
  triangular matrices are extremely ill conditioned. We form $A = Q R$
  and compute its QR factorization with Householder reflectors,
  normalizing signs so that the computed factors can be compared with
  $Q$ and $R$. In five runs, $kappa(A)$ was between $10^12$ and
  $10^17$, the relative errors $norm(hat(R) - R)_2 \/ norm(R)_2$ were
  between $10^(-7)$ and $10^(-1)$, and the errors in $hat(Q)$ were of
  the same size or larger. Yet the residual
  $norm(A - hat(Q) hat(R))_2 \/ norm(A)_2$ was about $10^(-15)$ every
  time. The errors in the two factors are large, but they are
  correlated so that they cancel in the product. The ill-conditioned
  problem "find the factors" has a large forward error; the algorithm
  is still backward stable, and the backward error is what matters
  for the applications.

  === Linear systems and least squares by QR

  #theorem(title: "Solving a linear system by QR is backward stable")[
    Let $A in RR^(n times n)$ be invertible, and let $hat(x)$ be the
    solution of $A x = b$ computed as in @prop:ls-solve-qr: Householder
    QR of $A$, then $y = Q^T b$ by applying the reflectors to $b$,
    then backward substitution for $R x = y$. Then
    $ (A + Delta A) hat(x) = b + Delta b, quad
      norm(Delta A)_2 / norm(A)_2 = O(u), quad
      norm(Delta b)_2 / norm(b)_2 = O(u). $ <eq:cs-qr-solve-backward>
  ] <thm:cs-qr-solve-backward>

  #proof[
    The idea is to collect the backward errors of the three steps and
    to show that each becomes a small perturbation of $A$ or of $b$.
    By @thm:cs-qr-backward, $tilde(Q) hat(R) = A + delta A$ with
    $norm(delta A)_2 = O(u) norm(A)_2$. By @cor:cs-orthogonal-backward,
    the computed $hat(y)$ is $tilde(Q)^T (b + Delta b)$ with
    $norm(Delta b)_2 = O(u) norm(b)_2$, that is,
    $tilde(Q) hat(y) = b + Delta b$. By @thm:cs-triangular-backward,
    $(hat(R) + delta R) hat(x) = hat(y)$ with
    $norm(delta R)_2 = O(u) norm(hat(R))_2$. Multiplying the last
    equation by $tilde(Q)$,
    $ b + Delta b = tilde(Q) hat(y)
      = tilde(Q) (hat(R) + delta R) hat(x)
      = (A + delta A + tilde(Q) delta R) hat(x). $ <nonum-eq>
    So @eq:cs-qr-solve-backward holds with
    $Delta A = delta A + tilde(Q) delta R$. It remains to bound
    $tilde(Q) delta R$. Since $tilde(Q)$ is orthogonal,
    $norm(tilde(Q) delta R)_2 = norm(delta R)_2 = O(u)
    norm(hat(R))_2$, and
    $norm(hat(R))_2 = norm(tilde(Q)^T (A + delta A))_2
    <= norm(A)_2 + norm(delta A)_2 = (1 + O(u)) norm(A)_2$. Hence
    $norm(Delta A)_2 = O(u) norm(A)_2$.
  ]

  The last step of the proof is where orthogonality pays off: the
  triangular factor has the same norm as $A$, so a small error
  relative to $hat(R)$ is also small relative to $A$. Compare
  @prop:lu-backward-error for Gaussian elimination, where the backward
  error is bounded by $norm(tilde(L)) norm(tilde(U)) u$: the factors of
  LU can be much larger than $A$ (this is the growth factor that
  partial pivoting tries to control), while the factors of QR cannot.
  This is why QR is unconditionally backward stable for linear
  systems, at about twice the cost of LU.

  The same argument works for least squares problems with
  $A in RR^(m times n)$, $m >= n$, of full column rank, solved by
  @alg:lsq-qr. Apply the reflectors to $b$ to obtain
  $hat(y) = mat(hat(y)_0; hat(y)_1)$, and solve
  $hat(R)_0 x = hat(y)_0$ by backward substitution. The computed
  $hat(x)$ is the exact least squares solution for the matrix
  $tilde(Q) mat(hat(R)_0 + delta R; 0)$ and the vector
  $tilde(Q) hat(y)$, because for a matrix of the form
  $tilde(Q) mat(R'; 0)$ the least squares solution is
  $R'^(-1)$ applied to the first $n$ entries of $tilde(Q)^T b$
  (@thm:lsq-qr). Bounding the perturbations as in the proof above
  gives the following result.

  #theorem(title: "Least squares by QR is backward stable")[
    Let $A in RR^(m times n)$, $m >= n$, have full column rank, and let
    $hat(x)$ be computed by @alg:lsq-qr with Householder reflectors.
    Then $hat(x)$ is the exact solution of the least squares problem
    $ min_x norm((A + Delta A) x - (b + Delta b))_2, quad
      norm(Delta A)_2 / norm(A)_2 = O(u), quad
      norm(Delta b)_2 / norm(b)_2 = O(u). $ <eq:cs-lsq-qr-backward>
  ] <thm:cs-lsq-qr-backward>

  Combined with @prop:cs-backward-forward and
  @thm:cs-lsq-conditioning, this proves the accuracy claimed for QR in
  @tab:cs-lsq-comparison: the relative error of $hat(x)$ is of order
  $(kappa(A) + kappa(A)^2 tan theta) u$. The normal equations do not
  have this property. Forming $A^T A$ loses information that no
  backward stable Cholesky factorization can recover, so the method as
  a whole is not backward stable for the least squares problem, and
  its error is of order $kappa(A)^2 u$ even when the residual is
  zero. The SVD method is also backward stable; its analysis rests on
  the same principle, since it too is built from orthogonal
  transformations, and we omit it.

  #important-box[
    Householder QR is backward stable: the computed factors are the
    exact factors of $A + Delta A$ with
    $norm(Delta A) = O(u) norm(A)$, even when the factors themselves
    are inaccurate. Together with the backward stability of backward
    substitution, this makes QR backward stable for linear systems and
    for least squares problems. The key is orthogonality: it keeps
    every intermediate matrix as large as $A$ and no larger.
  ]
]
