# AGENTS.md

Instructions for any coding agent (Claude Code, Codex, …) working on this
repository. Read this file fully before doing anything else. It overrides any
generic "lecture transcript → chapter" skill or habit you may have. It is
meant to be complete: if you follow it, the owner should not need to steer
you. When a situation is genuinely not covered, choose the option that best
serves a student preparing the exam from this book alone, do it, and mention
the choice in your final report.

## What this repository is

A study book, written in **Typst**, for a university course. All
course-specific data — course title, assumed prerequisites, book
language, the language for reporting to the owner — is in
**`course.toml`**: read it at the start of every task and never hard-code
those values elsewhere (Typst reads them via `course` from `book/lib.typ`).

The book is built **incrementally** from lecture transcripts that the owner
drops into `lectures/`. Its goal is to be **stand-alone**: a reader with the
prerequisites in `course.toml` must be able to learn the whole subject from
the book alone and pass the exam, without the recordings or slides. The book
is written in `book.language`, whatever the language of the transcripts.

```
course.toml          course data (single source of truth)
lectures/            raw transcripts (input, private, never edited by agents)
lectures/digests/    cleaned digests of the transcripts (private, step 4)
book/main.typ        entry point: part/chapter ORDER lives only here
book/lib.typ         the only template layer (bookly + environments + operators)
book/preface.typ     front matter
book/chapters/       one file per chapter, named <N>-<slug>.typ (N = position)
book/appendices/     background the lectures take for granted
book/figures/<stem>/ figure assets, one folder per chapter (same file stem)
meta/ledger.md       which lectures are already merged (resume point)
meta/book-map.md     compact index of the book's current content
meta/notation.md     notation and terminology decisions
meta/syllabus.md     tentative course outline (placement hint only)
```

Build: `make` (→ `build/<course.short>.pdf`), or
`typst compile --root . book/main.typ build/<short>.pdf` (the root must be the
repository, so that `book/lib.typ` can read `/course.toml`).

Never read `build/`, `.git/` or the PDF: they cost tokens and tell you nothing
the sources and the compiler output do not.

## The update procedure

Triggered when the owner says so (e.g. `/update-book`, "update the book" in
any language). The update is **additive and iterative**, and must be
**token-frugal**.

### 1. Find pending lectures

`ls lectures/` and compare with `meta/ledger.md`. Pending = not in the ledger
(ignore `lectures/README.md` and the `lectures/digests/` folder). If the owner
named specific files, process only those. If none are pending, say so and stop.
Process pending lectures in **natural file-name order** (`ls lectures |
sort -V`, so that `x-2` comes before `x-10`), which is the chronological
order, one at a time, because later lectures build on earlier ones.

### 2. Choose how to run the batch

- **1–2 pending lectures:** process them yourself, one after the other.
- **3 or more:** keep your own context small. If you can launch sub-agents,
  launch **one fresh sub-agent per lecture, strictly sequentially** (wait for
  each to finish before launching the next; never in parallel, since each
  depends on the meta files the previous one updated). Give each this prompt:
  *"Read AGENTS.md and course.toml, then run steps 3–5 of the update procedure
  for `lectures/<file>` only. Do not compile and do not commit. End with a
  report of at most 10 lines: chapters/sections touched, labels added,
  doubts."* After each sub-agent finishes, run step 6 yourself (compile and
  commit) before launching the next one; after the last one, run step 7.
  Without sub-agents, process them yourself and, if
  your context is getting long, stop after a completed lecture and tell the
  owner how many remain (the ledger makes resuming free).

### 3. Load context cheaply

Read `course.toml`, `meta/book-map.md`, `meta/notation.md`, and the *Notes* of
`meta/ledger.md`. Read `meta/syllabus.md` only if placement is unclear. Do
**not** read chapters wholesale: the book map tells you what exists and where.

### 4. Clean the transcript into a digest

Raw transcripts are produced by speech-to-text from recordings of uneven
quality. Before anything is written into the book, each transcript is
**cleaned into a digest**: `lectures/digests/<file stem>.md`. The digest is
the only input of step 5, and it is private like the transcripts (the whole
`lectures/` folder is git-ignored).

**If a complete digest already exists** (it ends with
`<!-- digest complete -->`), use it and skip this step: do not re-read the
transcript. If an incomplete one exists (a run was interrupted), resume
reading right after its last `<!-- read up to line N -->` marker.

1. **Measure first:** `wc -lw lectures/<file>`. Automatic transcripts are often
   a handful of enormous lines, which cannot be read in pieces. If any line is
   longer than ~500 characters, read through
   `fold -s -w 120 lectures/<file> | sed -n '<a>,<b>p'`; otherwise use your
   file-reading tool with offset/limit. Read in chunks of about 6 000 words,
   **once, in full**, never re-reading a chunk. Write the digest
   incrementally: after each chunk, append its cleaned content followed by
   `<!-- read up to line N -->` (N = last line read, in the same numbering
   you read with), then move on. After the last chunk, append the
   *Uncertain* and *Logistics* sections and `<!-- digest complete -->`.
2. **Clean the noise.** Expect, and repair:
   - *Mangled terms and names*: "eigen values", "house holder" (Householder),
     "creel of" (Krylov), "lip sheets" (Lipschitz), "hassian" (Hessian),
     "ortho normal", "big O of n cubed". Use the course topic, the
     surrounding sentences and standard terminology to find the intended word.
   - *Formulas read aloud*: "a transpose a x equals a transpose b",
     "the norm two of x squared", "lambda max over lambda min". Rebuild the
     full, correct formula in Typst math syntax; spoken formulas are often
     incomplete or ambiguous (where does the square root end?), so check them
     against the derivation and against standard results.
   - *Board references*: "this term here", "if I put this here", "as you see".
     Infer what was written on the board from the flow of the argument; if it
     cannot be inferred, mark it `[?]`.
   - *Self-corrections and false starts*: "it's A, no wait, A transpose" —
     keep only the final, correct version.
   - *Speech artifacts*: filler words, repetitions, timestamps, speaker
     labels, `[inaudible]`, overlapping voices, mixed languages. Remove them;
     keep the content.
   - *Lecturer mistakes*: a wrong sign, index or claim that the lecturer did
     not notice. Write the correct version and mark it `[corrected: …]`.
3. **Triage the content.** Keep: definitions, theorems, proofs, derivations,
   algorithms, costs, examples, intuitions, applications, warnings about
   common mistakes, and the substance of students' questions when the answer
   clarifies something (never students' names). Drop: technical glitches,
   jokes, repetitions. Course logistics (exam dates, rooms, project rules,
   grading, schedules, office hours) go only in the digest's *Logistics*
   section (private); they never enter the book nor the `meta/` files.
4. **Digest format.** Terse notes, not prose, typically 15–25% of the
   transcript's length; bullets and fragments are fine here. Structure:

   ```markdown
   # <file name> — digest
   ## Topics
   <one line: the topics in order>
   ## Content
   <appended chunk by chunk; cleaned content grouped by topic: definitions,
   statements, proof steps, algorithms, costs, examples (with their numbers),
   intuitions. Formulas in Typst math. Mark what the lecturer stressed `[!]`>
   ## Uncertain
   <each passage that could not be reconstructed with confidence, with a
   short quote (≤ 15 words) and your best interpretation>
   ## Logistics
   <course logistics heard in the lecture, if any>
   <!-- digest complete -->
   ```

   Markers: `[!]` stressed by the lecturer (said important, repeated, "typical
   question") — it deserves prominence in the book (see House style); `[?]`
   uncertain; `[corrected: …]` lecturer error fixed; `[fixed: "heard" → term]`
   only for non-obvious repairs a reviewer might want to check.
5. **Confidence rule.** Never present a guess as something the lecture said.
   If a passage stays uncertain but the topic is clear, the book uses the
   correct standard treatment of that topic; if even the topic is unclear,
   leave it out of the book. List every `[?]` in your final report.

The digest doubles as the coverage checklist for step 5: every item in
*Content* must end up in the book.

### 5. Write

Work from the digest. Do not re-read the raw transcript; if one digest item
is too thin to write from, find that passage with `grep -n` on a keyword and
read only those few lines.

1. **Place each item** using the book map: an existing section, a new section
   of an existing chapter, or a new chapter. Chapters are **per topic, not per
   lecture**: one lecture may extend several chapters, and a chapter usually
   spans several lectures. Open a **new chapter** when the topic is a distinct
   item of the syllabus and will plausibly need three or more sections;
   otherwise extend the closest chapter. A lecture that only introduces a
   topic still gets its chapter: it will grow.
2. **Open only what you edit.** Locate headings with
   `grep -n '^ *==' book/chapters/<file>.typ` and read only the line ranges
   around the insertion point (enough to match the surrounding notation and
   flow). Do not re-read text after editing it.
3. **Edit efficiently.** A new chapter is created with one file write. In an
   existing chapter, insert each new block with one targeted edit anchored on
   a nearby unique line; never rewrite a whole existing chapter file. Write
   each passage in its final form at the first attempt: think, then write.
4. **Meet the quality bar** below for everything you write.
5. **Update the abstract** if the chapter's scope changed; write it last.
6. **Register a new chapter** in `book/main.typ` (under the right `#part`,
   adding the part if it is the first chapter of that half) and create
   `book/figures/<stem>/` only when it holds a file. **File names** are
   `<N>-<slug>.typ`: `N` is the chapter's position in the book (1, 2, 3, …,
   counted across parts, matching the printed chapter number) and `slug` is
   the kebab-case title (e.g. `1-linear-algebra-essentials.typ`). Appendices
   are `<letter>-<slug>.typ` (`A-…`, `B-…`). If a new chapter goes anywhere
   but at the end, shift the numbers of all following chapters with
   `git mv` (highest number first), and update `book/main.typ`, the figure
   folders and `meta/book-map.md` accordingly.
7. **Update the meta files now, before the next lecture:** append the
   lecture's row to `meta/ledger.md`; update the chapter entries in
   `meta/book-map.md` (sections, labels, concepts, open threads); record new
   conventions in `meta/notation.md`. If the first lectures reveal the
   lecturer's notation, adopt it in `meta/notation.md` at once.

### 6. Compile and commit (after every lecture)

Run `make`. Fix every error and every warning your text caused, reading only
the reported lines; re-run until clean. Do not render pages to images,
except for the one-time check of each new figure (see *Figures*).

Then commit, so that history has **one commit per chapter touched by the
lecture**: for each chapter file changed, `git add` that file (plus its
figure folder and any `main.typ` change it needs) and commit it with the
message `Ch. <N> <Title>: <add|extend> from <lecture stem>` followed by a
short body listing the sections added or extended, and the attribution
trailer required by your harness, if any. Add the meta files (`meta/`) and
any other change (e.g. `lib.typ`, appendices) to the last commit of that
lecture. Never stage anything under `lectures/`. Commit chapters in book
order; if two chapters reference each other's new labels, an intermediate
commit may not compile on its own — that is acceptable, the last one must. If a lecture changed no
chapter, make one commit `Meta: <lecture stem>`.

### 7. Report

Report to the owner in `owner.language` from `course.toml`, in at most ~15
lines: lectures processed; chapters created or extended (with section
titles); anything uncertain (every `[?]` of the digests, every
`[corrected: …]`, placement choices worth reviewing); course logistics you
noted; the commits made. Do not paste book content in the chat. Never push.

## Rules

### Additivity

- Existing text is **never deleted or reworded just for taste**. Change it only
  to fix a mistake, to integrate a new lecture that explains the same thing
  better (merge, don't duplicate), or to keep notation consistent.
- When a new lecture revisits a topic already covered, **merge** it into the
  existing section: add the new angle, example or proof where it fits
  logically, so the text still reads as one development, not as a sequence of
  lecture-sized patches.
- Structural changes (splitting, merging or moving chapters, introducing a
  part) are allowed when the material clearly calls for them; record each in
  the *Notes* of `meta/ledger.md`. Moving a chapter means renumbering the
  affected files with `git mv` (see step 5.6) and updating `main.typ`, so that
  file numbers always equal printed chapter numbers.
- `book/lib.typ` is the template layer: change it only to add an environment
  or operator needed by the content, and document it in `meta/notation.md`
  and in the toolkit table below.

### Privacy

- Never edit the transcripts in `lectures/`; the only files agents create
  there are the digests in `lectures/digests/`.
- Transcripts and digests are **private**: never commit, push, quote at length
  or upload them anywhere (they are git-ignored; never override that
  with `git add -f`). The book must not reproduce transcript passages verbatim beyond
  short phrases, nor contain names of students or other personal details heard
  in the recordings.

### Token discipline (summary)

Meta files are your memory: keep them current and terse, and trust them
instead of re-reading the book. Read each transcript once, digest it, and
write from the digest; reuse an existing digest; read chapters only
in the ranges you edit; never read `build/` or the PDF; one compile per
lecture (plus fixes); no content pasted in chat; sub-agents only as described in
step 2.

## House style

The book must read as a real textbook, not as slides and not as a lecture
replay. It must be **correct to academic standards and, at the same time,
crystal clear** to a reader who is not a native speaker of the book's
language and who does not yet master the subject. When rigor and clarity
seem to conflict, keep the content rigorous and make the *wording* simpler.

### Extra content: the ∞ marker

The reader must always be able to tell what was taught in the lectures from
what the book adds. Everything whose substance was **not presented in the
lectures** is flagged with a superscript ∞:

- proofs or proof steps not given in class (including a full proof where the
  lecture only gave a special case or a sketch);
- definitions, results, remarks, costs or constants not stated in class;
- examples, numerical experiments and code invented for the book (not
  reconstructions of ones shown in class);
- whole sections or subsections not covered in class; background material.

**Not extra:** the lecture's own content, even when reconstructed from a
noisy transcript, corrected, reordered, rephrased or completed with obvious
steps; numbers changed only to fix a mistake; connecting sentences,
motivation and "in other words" explanations of lectured material;
figures that illustrate lectured material. The digest is the reference:
what cannot be traced to a digest is extra.

**How to mark**, at the smallest unit that is entirely extra:

| Extra unit | Markup |
|------------|--------|
| A whole section / subsection | `== Title#extra <sec:…>` (no space before `#extra`) |
| An environment | `#theorem(title: "…", extra: true)[…]`; also `#definition`, `#lemma`, `#proposition`, `#corollary`, `#example`, `#algorithm`, `#proof`, `#remark` |
| A paragraph or sentence | `#extra` right after its last word or final punctuation (`… is $O(n^3)$.#extra`) |
| Other boxes (`#important-box`, …) | `#extra` after the first sentence inside the box |

Do not mark a unit inside one that is already marked (an extra section does
not need marked paragraphs). When a later lecture covers something marked as
extra, remove the marker (and merge the lecture's version, see Additivity).

### Clarity first (Feynman-style explanation)

Write as if explaining the topic to a smart friend from another field, then
make it precise. The test of every paragraph: could the reader re-explain it
in their own words after one careful reading?

- **Idea before formalism.** Introduce each concept with the problem it
  solves and a plain-language description of the idea, ideally with a small
  concrete case; only then give the formal definition or theorem. After a
  formula or a theorem, say in words what it means ("In other words, …").
- **Plain, international language.** Short and medium-length sentences, one
  idea per sentence, active voice, common words. Prefer "use" to "utilize",
  "show" to "evince", "so" to "hence/thus/whence" when it reads better. No
  idioms, rare words, Latin abbreviations beyond "e.g." and "i.e.", or
  ornamental phrasing ("it is worth noting that", "a seemingly
  irreconcilable tension"). Technical terms are fine, and are always defined.
- **Formalism only where it earns its place.** Use symbols when they make a
  statement shorter *and* clearer, or when the exam requires the exact
  statement. Do not stack quantifiers, nested subscripts or abstract
  generality that the course does not use: state results in the concrete
  setting of the course (e.g. real matrices, $RR^n$) unless the general case
  is needed. Never let notation replace an explanation.
- **Small steps.** In derivations and proofs, do one step at a time and say
  why each step is allowed ("we multiply both sides by $A^T$ because …").
  Begin each proof with one sentence on its strategy ("The idea is to …").
- **Concrete anchors.** Use small numerical examples, geometric pictures
  (described in words and drawn as a figure), and analogies when they are
  accurate. Point out where intuition fails.
- **Name the key point.** End each important passage or section with a short
  sentence that summarizes what to remember and why it matters.
- **Consistent words.** Once a term is chosen, always use the same one (record
  it in `meta/notation.md`); never vary terms for elegance.

### Form

- **Flowing prose.** Explain in full paragraphs that motivate,
  define, derive and interpret. No bullet lists in the running text.
  Enumerations are acceptable only inside an `#algorithm` box (steps) or a
  table.
- **Self-contained.** Define every term at or before its first use. No
  references to "the professor", "the slides", "the lecture", "in class",
  "last time". Fill gaps the lecturer left implicit with correct standard
  material, and flag it as *extra content* (see below). Background beyond the
  prerequisites goes in place if it takes a paragraph or two, otherwise in an
  appendix (`book/appendices/<letter>-<slug>.typ`, included after
  `#show: appendix`).
- **Order by logic, not by chronology.** The lecturer may backtrack or answer
  questions out of order; the book presents motivation → definitions →
  results → algorithms → analysis → examples → applications.
- **Cross-reference instead of repeating.** Refer to earlier results with
  `@label`; restate a result only when the reader needs it in front of them.
- **Emphasis**: `_italic_` for a key term at its definition; no bold in prose.
  Use `---` for em-dashes.
- **What the course stresses** goes in an `#important-box[...]` (a result to
  know by heart, a question that tests real understanding, a frequent
  mistake), phrased on its own merits ("This result is central to …"),
  never "the professor said" and never "this is asked at the exam".
- **No course logistics in the book.** The book is about the subject, not
  about the course: it never mentions the exam or how it is graded, the
  project, dates, schedules, rooms, deadlines, office hours, the lecturer, the
  university or the degree programme. Such information may be useful to the
  owner: put it only in the digest's *Logistics* section and in your
  report, never in `book/` or `meta/`.
- **Code**: keep meaningful code shown in the lectures as raw blocks with
  prose explaining it, written in `book.code-language` from `course.toml`
  and tagged with it (e.g. ```` ```octave ````). If the lecture uses another
  language, translate the code, checking that every function exists in the
  target language; in prose name the target language (say "Octave", not
  "MATLAB"; a one-time remark that the code also runs in MATLAB is fine).
  Never invent code the lecturer did not show; a minimal reconstruction of
  code that was shown but not fully dictated is allowed and is reported.
  If the target language is installed (`octave --version`), run non-trivial
  snippets to check them.
- **Abstract**: 100–150 words of prose per chapter, written last.
- **Figures**: draw them, with cetz, in the single house style (see
  *Figures* below). Tables are written directly in Typst and get the
  house style (booktabs rules, bold header, faint banding) from `lib.typ`:
  put the header in `table.header(…)`, and never set `stroke` or `fill`
  locally, except a `table.vline(…)` that separates a header column or a
  `fill` that highlights the cells the text talks about.
- **Source formatting**: 2-space indentation inside `#chapter[...]`, lines
  wrapped at 80 columns, one blank line between paragraphs.

### Quality bar

Before moving on from a section you wrote, check it against this list, on the
text already in your context and without re-reading files. Clarity counts as
much as correctness.

1. **Motivation**: does the reader know why this concept or method exists and
   what problem it solves, before the formal statement?
2. **Precision**: are definitions and theorems stated with all hypotheses
   (dimensions, field, assumptions such as full rank, convexity,
   differentiability, Lipschitz constants)?
3. **Proofs**: every proof given in the lectures is reproduced in full, each
   step justified (no "it is easy to see" hiding a real step). Results stated
   without proof get a proof or a sketch when it is short and illuminating;
   otherwise the text says the proof is omitted and explains why the result
   is plausible.
4. **Computation**: for every algorithm, its cost (flops with the leading
   constant, e.g. $2/3 n^3$, or per-iteration cost), memory, numerical
   stability and, for iterative methods, convergence rate and stopping
   criteria.
5. **Intuition**: geometric or practical interpretation of each main result,
   and when to prefer one method over another.
6. **Figures**: is there a place where the reader must imagine a picture?
   Then there is a figure (see *Figures*).
7. **Examples**: at least one worked example per major concept, small enough
   to follow by hand. Verify any non-trivial numbers with a quick throwaway
   computation (e.g. `python3 -c` with numpy, if available) — never print
   unchecked arithmetic.
8. **Correctness**: if the lecturer misspoke or made a mistake, the book has
   the correct version and the ledger notes record the correction. Is every
   piece of extra content flagged with ∞, and nothing lectured flagged?
9. **Clarity**: is every sentence easy to parse for a non-native reader? Is
   every formula followed by its meaning in words? Is any formalism there only
   for show (remove it or explain it)? Would a student new to the topic
   follow each step without guessing?
10. **Exam readiness**: could a student answer "define…", "state and prove…",
   "compare…", "what is the cost of…", "why does … fail when …" from this
   text alone?

### Figures

A good figure makes an idea click at a glance: use one wherever the text
asks the reader to imagine something — vectors and their geometry, unit
balls, linear maps acting on a shape, projections and reflections, the SVD
ellipse, sparsity patterns, convergence plots, the steps of an algorithm.
Typically 1–4 per chapter; never decorative.

- **One style, always.** Draw only with `diagram` (a cetz canvas preset with
  the house style), the helpers `fig-axes`, `fig-vector`, `fig-point`, and
  plots with `plot.plot(..fig-plot-style, …)` inside `diagram`. Colors only
  from `fig-colors`, by role: `primary` the main object, `secondary` the
  object it is compared with or transformed into, `tertiary`/`quaternary`
  further objects, `muted` axes and construction lines; area fills only via
  `fig-fill(color)`. Labels are math (`$v$`, `$A x$`), colored like their
  object; no titles or captions inside the drawing. Do not import other
  drawing packages and do not change sizes, fonts or stroke widths locally
  unless the figure is unreadable otherwise.
- **Correct, not sketched.** Coordinates come from the actual example in the
  text (e.g. the exact vectors and matrix of the nearby `#example`); plotted
  data are computed (Typst `calc` in the figure, or numbers checked with
  numpy). Keep figures small and uncluttered: at most ~5 labelled objects.
- **Caption explains.** A full sentence or two saying what to look at and
  what it shows, in the clarity-first style. Label `<fig:…>`, referenced
  from the text (`@fig:…`), recorded in the book map.
- **Code placement.** Inline in the chapter, right after the paragraph that
  needs it; if the code exceeds ~40 lines, define it in
  `book/figures/<stem>/<name>.typ` and import it.
- **Check it once visually.** Rendering pages is normally avoided, but every
  new figure is checked once: copy the `#figure(...)` into a throwaway file
  `_fig.typ` in the repository root (git-ignored) containing `#import "book/lib.typ": *`,
  `#show: book-setup`, `#show: main-matter`, `#chapter(title: "T")[...]`;
  run `typst compile --root . <file> <scratch>/fig-{p}.png --ppi 100`, look
  only at the page with the figure, fix overlaps, then delete the file.
- **When not to draw.** If a figure needs real-world data or images (e.g. a
  photo compressed with the SVD) or would be too complex to be correct,
  leave `// FIGURE SUGGESTION: <what it should show>` instead.

The usage pattern:

```typst
#figure(diagram({
  import cetz.draw: *
  fig-axes((-2, -2), (2, 2))
  fig-vector((0, 0), (1, 2), label: $v$)
  fig-vector((0, 0), (2, -1), label: $A v$, color: fig-colors.secondary)
}), caption: [The matrix $A$ maps $v$ to …]) <fig:…>

#figure(diagram(plot.plot(..fig-plot-style, x-label: $k$, y-label: $sigma_k$, {
  plot.add(range(1, 11).map(k => (k, calc.pow(0.5, k))), mark: "o")
})), caption: […]) <fig:…>
```

Pitfalls: inside `import cetz.draw: *` the names `anchor`, `line`, `rect`,
`circle`, `content`, `scale`, `rotate`, `translate`, `group` are cetz
functions, so never use them as variable names there; the helpers take
`label-anchor:` for label placement; points are arrays `(x, y)`.

### Typst toolkit (from `book/lib.typ`)

Every chapter starts with `#import "../lib.typ": *` (never import bookly
directly). Available:

| Purpose | Call |
|---------|------|
| Numbered environments (shared counter, `<chapter>.<n>`) | `#definition`, `#theorem`, `#lemma`, `#proposition`, `#corollary`, `#example`, `#algorithm` — all take optional `title:` |
| Proof (unnumbered, ends with □) | `#proof[...]`, `#proof(title: [of @thm:x])[...]` |
| Remark / side note | `#remark[...]`, `#remark(title: "…")[...]`, `#info-box`, `#tip-box`, `#warning-box` |
| Extra-content marker | `#extra`, `extra: true` (see *Extra content*) |
| Key-point highlight (no exam mentions) | `#important-box[...]` |
| Operators | `argmin`, `argmax`, `rank`, `tr`, `diag`, `span`, `cond`, `dom`, `fl`, `Im` (image; kernel: built-in `ker`), `sign` |
| Course data | `course.course.title`, `course.course.prerequisites` (the only fields the book may print) |
| Code blocks | ```` ```octave ```` is highlighted as MATLAB by `lib.typ` |
| Figures | `diagram`, `fig-axes`, `fig-vector`, `fig-point`, `fig-colors`, `fig-fill`, `plot`, `fig-plot-style`, `cetz` |
| Unnumbered display equation | `$ ... $ <nonum-eq>` |

**Labels** are global, so make them unique and descriptive with a type prefix:
`sec:`, `def:`, `thm:`, `lem:`, `prop:`, `cor:`, `ex:`, `alg:`, `eq:`, `fig:`,
`tab:` — e.g. `<thm:eckart-young>`, `<eq:normal-equations>`. Attach a label
right after the closing bracket: `#theorem(title: "…")[…] <thm:x>`. Reference
with `@thm:x`. Check the book map before inventing a label; record every new
label there.

**Typst pitfalls** (they cost compile cycles):

- In text, `*` toggles bold, `_` italic, `@` starts a reference, `$` math,
  `#` code, `<…>` a label: escape literal ones (`\*`, `\_`, `\@`, `\$`, `\#`,
  `\<`). A lone `_` in identifiers like `x_k` belongs in math.
- Multi-letter operators come from `lib.typ` (`rank(A)`) or `op("…")`; text
  inside math needs quotes (`"subject to"`, `"if"`). A single letter followed
  by letters is a variable name in math: write `a b` (product), not `ab`.
- Grouping needs parentheses: `A^(-1)`, `x_(k+1)`, `RR^(m times n)`,
  `e^(i theta)`; `x^T`, `x^*` work as is.
- Useful forms: `norm(x)_2`, `abs(x)`, `chevron.l x, y chevron.r`, `dot.op`,
  `times`, `dots.c`, `sum_(i=1)^n`, `hat(x)`, `tilde(x)`, `bold(e)_1`,
  `mat(a, b; c, d)`, `vec(x_1, dots.v, x_n)`, `cases(…)`,
  `lr(( … ))`, `ceil(x)`, `floor(x)`, `<=`, `>=`, `!=`, `->`, `=>`, `approx`.
- Multi-line display math: separate lines with `\`, align with `&`.
- `#algorithm` steps: one `+` item per line, math inline; never join steps
  with `\` inside a list item.
- Never name a binding `range` (it shadows the built-in), and never name a
  binding after a math symbol (`phi`, `alpha`, `psi`, …): `$phi(alpha)$`
  in a nearby label would then call it. Use names like `tomo`, `fun`.

### Chapter skeleton

```typst
#import "../lib.typ": *

#let chapter-abstract = [
  // 100–150 words: what the chapter covers and why it matters.
]

#chapter(title: "Title in Title Case", abstract: chapter-abstract, toc: true)[
  == First Section <sec:slug-first-section>

  Prose …

  #definition(title: "…")[…] <def:…>

  === Unnumbered subsection

  …
]
```

`==` sections are numbered and in the TOC; `===` are unnumbered and not in the
TOC. A new chapter file must also be `#include`d in `book/main.typ` under the
right `#part`, and get an entry in the book map.

## Template evolution

The owner plans to replace bookly with a personal template. All template
coupling is confined to `book/lib.typ`; chapters must use only the names it
exports plus plain Typst markup. Do not call bookly-specific functions from
chapters other than `chapter`, `part`, the boxes, `subfigure` and `minitoc`.
Known bookly 5.3.2 issue: `chapter(numbered: false)` fails; use
`#chapter-nonum[= Title ...]` for unnumbered chapters.
