#import "../lib.typ": *

#let chapter-abstract = [
  A computer stores real numbers with a fixed number of bits, so almost
  every number, and every result, carries a small relative error. This
  chapter asks when computed results can be trusted. We describe
  floating-point numbers and prove that rounding causes a relative
  error of at most the unit roundoff $u approx 10^(-16)$. We then
  separate two questions. The condition number of a problem measures
  how much the exact answer changes when the data change a little: it
  belongs to the problem, and no algorithm can improve it. Stability,
  forward and backward, says whether an algorithm adds more error than
  the problem itself forces. Finally we show that for a linear system
  the relative change of the solution is bounded by the condition
  number $kappa(A)$ times the relative change of the right-hand side or
  of the matrix, and we read this geometrically.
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
  as $0 \/ 0$. The smallest positive number of the form
  @eq:cs-double is $2^(-1022) approx 2.225 dot 10^(-308)$, and the
  largest is $(2 - 2^(-52)) dot 2^(1023) approx 1.798 dot 10^308$.

  Since the set is finite, every number has a next one. For instance,
  the number after $1$ is $1 + 2^(-52)$, obtained by setting the last
  fraction bit $f_52 = 1$. A number such as $1 + 10^(-5000)$, or even
  $1 + 10^(-20)$, cannot be stored: it is replaced by the nearest
  floating-point number, which is $1$. Between two consecutive powers
  of two, $2^p$ and $2^(p+1)$, the floating-point numbers are equally
  spaced, with spacing $2^(p - 52)$; the spacing doubles at each power
  of two. @fig:cs-fp-spacing shows the same structure for a toy format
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

  #proof[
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

  #example(title: "Decimal numbers are rounded")[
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
  ), caption: [IEEE floating-point formats. Each also has one sign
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
  whatever $x$ is.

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

  #proof[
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

  #example(title: "Subtraction of nearly equal numbers")[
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
  good as the data deserve. Backward stability is the stronger notion.

  #proposition(title: "Backward stability implies stability")[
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
  analysis of the algorithms of the previous chapters is the next step.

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
  equals $kappa(A)$ for the worst right-hand sides.

  #example(title: "An ill-conditioned system")[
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
  no more than the lines do.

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
  }), caption: [The system of @ex:cs-ill-conditioned. The solution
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
    norm(E) \/ norm(A)$.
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
    $norm(x^*)$ follows.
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
  changes nothing.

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
]
