#import "lib.typ": *

#show: book-setup

#show: front-matter

#include "preface.typ"

#show: main-matter

#tableofcontents

// -----------------------------------------------------------------------------
// Book structure. Chapter files are named <N>-<slug>.typ, where N is the
// printed chapter number; keep the include order and the numbers in sync.
// Add a `#part(...)` only when its first chapter exists.
// -----------------------------------------------------------------------------

#part("Numerical Linear Algebra")
#include "chapters/1-linear-algebra-essentials.typ"
#include "chapters/2-orthogonality-and-eigenvalues.typ"
#include "chapters/3-the-singular-value-decomposition.typ"
#include "chapters/4-matrix-norms-and-low-rank-approximation.typ"
#include "chapters/5-the-qr-factorization.typ"
#include "chapters/6-direct-methods-for-linear-systems.typ"
#include "chapters/7-sparse-linear-systems.typ"
#include "chapters/8-linear-least-squares-problems.typ"
#include "chapters/9-krylov-subspace-methods.typ"
#include "chapters/10-the-conjugate-gradient-method.typ"
#include "chapters/11-eigenvalue-algorithms.typ"
#include "chapters/12-conditioning-and-stability.typ"

#part("Optimization")
#include "chapters/13-mathematical-models-and-optimization-problems.typ"
#include "chapters/14-linear-and-quadratic-functions.typ"
#include "chapters/15-the-gradient-method.typ"
#include "chapters/16-minimizing-functions-of-one-variable.typ"
#include "chapters/17-derivatives-and-optimality-conditions-in-several-variables.typ"
#include "chapters/18-line-search-methods.typ"
#include "chapters/19-newtons-method.typ"
#include "chapters/20-quasi-newton-methods.typ"
#include "chapters/21-nonlinear-conjugate-gradient-and-momentum-methods.typ"
#include "chapters/22-non-differentiable-convex-optimization.typ"
#include "chapters/23-optimality-conditions-for-constrained-optimization.typ"
#include "chapters/24-lagrangian-duality.typ"
#include "chapters/25-active-set-methods-for-quadratic-programs.typ"
#include "chapters/26-projected-gradient-and-frank-wolfe-methods.typ"
#include "chapters/27-dual-methods.typ"
#include "chapters/28-interior-point-methods.typ"

// Appendices (mathematical background the lectures take for granted).
// #show: appendix
// #include "appendices/<slug>.typ"
