# AGENTS.md

Instructions for any coding agent (Claude Code, Codex, …) working on this
repository. Read this file fully before doing anything else. It overrides any
generic "lecture transcript → chapter" skill or habit you may have.

## What this repository is

A study book, written in **Typst**, for a university course. All
course-specific data — course title, degree, exam format, assumed
prerequisites, book language, the language for reporting to the owner — is in
**`course.toml`**: read it at the start of every task and never hard-code
those values elsewhere (Typst reads them via `course` from `book/lib.typ`).

The book is built **incrementally** from lecture transcripts that the owner
drops into `lectures/`. Its goal is to be **stand-alone**: a reader with the
prerequisites in `course.toml` must be able to learn the whole subject from
the book alone and pass the exam, without the recordings or slides. The book
is written in `book.language`, whatever the language of the transcripts.

```
course.toml          course data (single source of truth)
lectures/            raw transcripts (input, never edited by agents)
book/main.typ        entry point: part/chapter ORDER lives only here
book/lib.typ         the only template layer (bookly + environments + operators)
book/preface.typ     front matter
book/chapters/       one file per chapter, named <slug>.typ (no number prefix)
book/appendices/     background the lectures take for granted
book/figures/<slug>/ figure assets, one folder per chapter
meta/ledger.md       which lectures are already merged (resume point)
meta/book-map.md     compact index of the book's current content
meta/notation.md     notation and terminology decisions
meta/syllabus.md     tentative course outline (placement hint only)
```

Build: `make` (→ `build/<course.short>.pdf`), or
`typst compile --root . book/main.typ build/<short>.pdf` (the root must be the
repository, so that `book/lib.typ` can read `/course.toml`).

## The update procedure

Triggered when the owner says so (e.g. `/update-book`, "update the book" in
any language).
The update is **additive and iterative**, and must be **token-frugal**.

1. **Find pending lectures.** `ls lectures/` and compare with
   `meta/ledger.md`. Pending = not in the ledger (ignore `lectures/README.md`).
   If the owner named specific files, process only those. If none are pending,
   say so and stop.
2. **Load context cheaply.** Read `meta/book-map.md`, `meta/notation.md` and,
   only if placement is unclear, `meta/syllabus.md`. Do **not** read chapters
   wholesale.
3. **Process lectures one at a time, in chronological order** (file-name
   order), because later lectures build on earlier ones. For each lecture:
   1. Read the transcript **once, in full**. Transcripts are automatic and
      noisy: math terms, symbols and names are often mangled ("eigen values",
      "the norm two of x", mixed languages). Reconstruct the intended
      mathematics from context and standard knowledge.
   2. Make a coverage checklist (privately, not in a file): every definition,
      theorem, proof, algorithm, example, intuition, application and aside
      the lecturer spent time on. Oral exams probe any thread the lecturer
      pulled on: when in doubt, include it.
   3. Map each item to a place in the book using the book map: an existing
      section, a new section of an existing chapter, or a new chapter.
      Chapters are **per topic, not per lecture**: one lecture may extend
      several chapters, and a chapter usually spans several lectures.
   4. Open only what you must edit: locate headings with
      `grep -n '^ *==' book/chapters/<slug>.typ` and read just the relevant
      line ranges. Insert with targeted edits; never rewrite a whole chapter
      file that already exists.
   5. Write the new material following the house style below.
   6. Update the chapter's abstract if its scope changed.
   7. Append the lecture's row to `meta/ledger.md`, update the chapter
      entries in `meta/book-map.md` (sections, labels, concepts, open
      threads) and any new convention in `meta/notation.md`.
4. **Compile once at the end** (`make`) and fix every error and warning you
   introduced. Do not render pages to images unless a layout problem needs to
   be seen.
5. **Report briefly to the owner** (in `owner.language` from `course.toml`):
   lectures processed, chapters created or extended, anything uncertain
   (unintelligible passages, statements you corrected, placement choices
   worth reviewing).

### Additivity rules

- Existing text is **never deleted or reworded just for taste**. Change it only
  to fix a mistake, to integrate a new lecture that explains the same thing
  better (merge, don't duplicate), or to keep notation consistent.
- When a new lecture revisits a topic already covered, **merge** it into the
  existing section: add the new angle, example or proof where it fits
  logically, so the text still reads as one development.
- Structural changes (splitting, merging or moving chapters, introducing a
  part) are allowed when the material clearly calls for them; record each in
  the *Notes* of `meta/ledger.md`. Since order lives in `main.typ`, moving a
  chapter is a one-line change; never renumber or rename files for ordering.
- Never edit files in `lectures/`.
- Transcripts are **private**: never commit, push, quote at length or upload
  them anywhere (they are git-ignored; do not override that with `git add -f`).
  The book must not reproduce transcript passages verbatim beyond short
  phrases, nor contain names of students or other personal details heard in
  the recordings.
- `book/lib.typ` is the template layer: change it only to add an environment
  or operator needed by the content, and document it in `meta/notation.md`.

### Token discipline

- Meta files are your memory: keep them current and terse, and trust them
  instead of re-reading the book.
- Read each transcript once; read chapters only in the line ranges you edit.
- One compile per run (plus re-runs to fix errors).
- Do not paste chapter content back into the chat.
- Do not spawn sub-agents for a normal update: lectures must be processed
  sequentially and share context. Consider them only for a one-off, explicitly
  requested, book-wide task (e.g. a full consistency review).

## House style

The book must read as a real textbook, not as slides.

- **Flowing academic prose.** Explain in full paragraphs that motivate, define,
  derive and interpret. No bullet lists in the running text. Enumerations are
  acceptable only inside an `#algorithm` box (steps) or a table.
- **Self-contained.** Define every term at or before its first use. No
  references to "the professor", "the slide", "the lecture", "as we saw in
  class". Fill gaps the lecturer left implicit with correct standard
  material, seamlessly (no special marking). Background beyond the BSc
  baseline goes in place if short, otherwise in an appendix.
- **Mathematically rigorous and correct.** State hypotheses precisely. Give the
  proofs the lecturer gave, in full; for results stated without proof, add a
  proof or a proof sketch when it is short and illuminating, otherwise state
  the result and explain why it is plausible. Always explain the intuition
  and the computational meaning (cost in flops, stability, convergence rate,
  when to use what). If the lecturer said something wrong, write the correct
  version and record it in the ledger notes.
- **Code**: when the lectures show code snippets, keep the meaningful
  ones as `raw` blocks (```` ```matlab ````/```` ```python ````) with prose around them.
- **Emphasis**: `_italic_` for a key term at its definition; no bold in prose.
  Use `---` for em-dashes.
- **Abstract**: 100–150 words of prose per chapter, (re)written last.
- **Figures**: by default do not draw. Place a comment where a figure would
  help: `// FIGURE SUGGESTION: <what it should show>`. Tables are fine to
  write directly in Typst. Image assets go in `book/figures/<slug>/`.
- **Source formatting**: 2-space indentation inside `#chapter[...]`, lines
  wrapped at 80 columns, one blank line between paragraphs.

### Typst toolkit (from `book/lib.typ`)

Every chapter starts with `#import "../lib.typ": *` (never import bookly
directly). Available:

| Purpose | Call |
|---------|------|
| Numbered environments (shared counter, `<chapter>.<n>`) | `#definition`, `#theorem`, `#lemma`, `#proposition`, `#corollary`, `#example`, `#algorithm` — all take optional `title:` |
| Proof (unnumbered, ends with □) | `#proof[...]` |
| Remark / side note | `#remark[...]`, `#remark(title: "…")[...]`, bookly's `#info-box`, `#tip-box`, `#warning-box`, `#important-box` |
| Operators | `argmin`, `argmax`, `rank`, `tr`, `diag`, `span`, `cond`, `dom`, `fl` |
| Unnumbered display equation | `$ ... $ <nonum-eq>` |

**Labels** are global, so make them unique and descriptive with a type prefix:
`sec:`, `def:`, `thm:`, `lem:`, `prop:`, `cor:`, `ex:`, `alg:`, `eq:`, `fig:`,
`tab:` — e.g. `<thm:eckart-young>`, `<eq:normal-equations>`. Reference with
`@thm:eckart-young`. Record every new label in the book map.

Typst math pitfalls: multi-letter operators come from `lib.typ` (`rank(A)`,
not `"rank"(A)`) or `op("…")`; `A^(-1)`, `x_(k+1)`, `RR^(m times n)` need parentheses;
`norm(x)_2`, `abs(x)`, `angle.l x, y angle.r`; use `dot.op` / `times`; text
inside math needs quotes (`"if"`); never name a binding `range`.

### Chapter skeleton

```typst
#import "../lib.typ": *

#let abs = [
  // 100–150 words: what the chapter covers and why it matters.
]

#chapter(title: "Title in Title Case", abstract: abs, toc: true)[
  == First Section <sec:slug-first-section>

  Prose …

  #definition(title: "…")[…] <def:…>

  === Unnumbered subsection

  …
]
```

`==` sections are numbered and in the TOC; `===` are unnumbered and not in the
TOC. A new chapter file must also be `#include`d in
`book/main.typ` under the right `#part`, and get an entry in the book map.

## Template evolution

The owner plans to replace bookly with a personal template. All template
coupling is confined to `book/lib.typ`; chapters must use only the names it
exports plus plain Typst markup. Do not call bookly-specific functions from
chapters other than `chapter`, `part`, the boxes, `subfigure` and `minitoc`.
Known bookly 5.3.2 issue: `chapter(numbered: false)` fails; use
`#chapter-nonum[= Title ...]` for unnumbered chapters.
