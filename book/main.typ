#import "lib.typ": *

#show: book-setup

#show: front-matter

#include "preface.typ"

#show: main-matter

#tableofcontents

// -----------------------------------------------------------------------------
// Book structure. Chapter ORDER lives only here: chapter files are named by
// slug (no numeric prefix), so reordering never requires renaming files.
// Add a `#part(...)` only when its first chapter exists.
// -----------------------------------------------------------------------------

// #part("Numerical Linear Algebra")
// #include "chapters/<slug>.typ"

// #part("Optimization")
// #include "chapters/<slug>.typ"

// Appendices (mathematical background the lectures take for granted).
// #show: appendix
// #include "appendices/<slug>.typ"
