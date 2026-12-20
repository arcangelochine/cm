# Notation and terminology

The book must use **one** notation throughout. Before introducing a symbol,
check it here; after introducing a new convention, record it here. When the
lecturer's notation differs from what is recorded, prefer the lecturer's only
if it is used consistently across lectures, and then update this file *and*
the chapters already written (note the change in `meta/ledger.md`).

## Initial conventions

| Object | Convention | Typst |
|--------|------------|-------|
| Scalars | lowercase Greek or Latin italic: $\alpha, x_i$ | `alpha`, `x_i` |
| Vectors | lowercase Latin, not bold, column by default: $x \in \mathbb{R}^n$ | `x in RR^n` |
| Matrices | uppercase Latin: $A \in \mathbb{R}^{m \times n}$ | `A in RR^(m times n)` |
| Entries | $a_{ij}$ or $A_{ij}$ | `a_(i j)` |
| Transpose / conj. transpose | $A^T$, $A^*$ | `A^T`, `A^*` |
| Identity | $I$ (or $I_n$) | `I_n` |
| Inner product | $x^T y$ (or $\langle x, y \rangle$ when abstract) | `x^T y`, `chevron.l x, y chevron.r` |
| Norms | $\lVert x \rVert$, $\lVert x \rVert_2$, $\lVert A \rVert_F$ | `norm(x)_2`, `norm(A)_F` |
| Iterates of an algorithm | $x_k$ (subscript); components then written $[x_k]_i$ | `x_k`, `[x_k]_i` |
| Objective function | $f : \mathbb{R}^n \to \mathbb{R}$ | `f: RR^n -> RR` |
| Gradient / Hessian | $\nabla f(x)$, $\nabla^2 f(x)$ | `nabla f(x)`, `nabla^2 f(x)` |
| Optimal point / value | $x^*$, $f^*$ | `x^*`, `f^*` |
| Machine precision | $u$ (unit roundoff) | `u` |
| Floating-point rounding | $\mathrm{fl}(x)$ | `fl(x)` (from `lib.typ`) |
| Condition number | $\kappa(A)$ | `kappa(A)` |

Operators defined in `book/lib.typ`: `argmin`, `argmax`, `rank`, `tr`, `diag`,
`span`, `cond`, `dom`, `fl`. Matrices and vectors render with square brackets.

## Terminology

Use standard English terms even if a transcript is in Italian (e.g. *fattorizzazione*
→ factorization, *condizionamento* → conditioning, *discesa del gradiente* →
gradient descent). Record any term whose choice is non-obvious below.

| Term used in the book | Avoid / synonyms | Notes |
|-----------------------|------------------|-------|
| American spelling (color, factorization, analyze) | British spelling | applies to the whole book |
