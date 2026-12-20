#import "lib.typ": *

#chapter-nonum[
  = Preface

  This book is an introduction to _#course.course.title;_. It is written to
  be read on its own: every idea is explained from the ground up, and no
  other material is needed to follow it. Each chapter develops one topic as
  a single, connected story, from the problem that motivates it to the
  methods that solve it.

  The reader is expected to have #course.course.prerequisites. No previous
  knowledge of numerical analysis or of continuous optimization is needed.
  When a chapter needs a tool that goes beyond this background, the tool is
  explained where it is used or, if it takes more space, in the appendices.

  The book has two main parts. The first part is about _numerical linear
  algebra_. It shows how matrices can be broken into simpler factors, how a
  computer solves linear systems and least squares problems when it can only
  store numbers with limited precision, and how much we can trust the
  results. The second part is about _continuous optimization_. It shows how
  to recognize the minimum points of a function, and how to build and study
  the iterative algorithms that find them. These algorithms are at the heart
  of modern machine learning.

  Formal statements are placed in colored boxes. Definitions, theorems,
  lemmas, propositions, corollaries, examples and algorithms share one
  counter in each chapter, so "Theorem 3.4" is always followed by
  "Example 3.5", never by another item numbered 3.4. Remarks contain
  observations that are not strictly needed to follow the main line of the
  text but are often useful in practice. Boxes marked _Important_ highlight
  the key points of each chapter: the results to remember and the mistakes
  to avoid.

  Some material goes beyond the core of the subject as it is usually
  taught: proofs of results that are often only stated, additional
  examples, and background that makes the book self-contained. It is
  flagged with a small infinity sign#extra after the title of the section
  or box, or at the end of the paragraph. It is there to deepen
  understanding, and can be skipped on a first reading.
]
