// =============================================================================
// lib.typ — the ONLY template layer of the book.
//
// Every chapter imports this file (never bookly directly). To switch to a
// personal template one day, rewrite this file keeping the exported names
// (`book-setup`, `chapter`, `part`, the environments below, the boxes) and
// nothing else in the book needs to change.
// =============================================================================

#import "@preview/bookly:5.3.2": *

// Course data: the single source of truth is /course.toml.
#let course = toml("/course.toml")

// --- Palette -----------------------------------------------------------------

#let primary-color = rgb(course.book.primary-color)
#let thm-color = rgb(170, 55, 75)
#let example-color = rgb(0, 140, 90)
#let algo-color = rgb(120, 80, 170)

// --- Book setup --------------------------------------------------------------

#let book-setup(body) = {
  show: bookly.with(
    title: course.course.title,
    author: course.book.author,
    lang: course.book.language,
    theme: orly,
    colors: (primary: primary-color),
    title-page: book-title-page(
      series: emph(course.book.series),
      subtitle: none,
      institution: none,
      edition: course.book.edition,
    ),
  )

  // Third-level headings: unnumbered, not in the TOC.
  show heading.where(level: 3): set heading(numbering: none, outlined: false)

  // Theorem-like environments: one shared counter, reset at every chapter.
  show heading.where(level: 1): it => {
    counter(figure.where(kind: "thm")).update(0)
    it
  }
  show figure.where(kind: "thm"): set align(left)
  show figure.where(kind: "thm"): set block(breakable: true, width: 100%)

  set ref(supplement: auto)

  // Octave code: Typst has no Octave grammar, so highlight it as MATLAB
  // (compatible syntax) while sources keep the honest `octave` tag.
  show raw.where(lang: "octave"): it => raw(it.text, lang: "matlab", block: it.block)
  set math.mat(delim: "[")
  set math.vec(delim: "[")

  body
}

// --- Theorem-like environments -----------------------------------------------
//
// Usage:   #theorem(title: "Eckart–Young")[ ... ] <thm:eckart-young>
// Refer:   @thm:eckart-young   →  "Theorem 3.2"
//
// All numbered environments share one counter, numbered <chapter>.<n>.

#let _thm-numbering(..n) = {
  let ch = counter(heading).get().first()
  numbering("1.1", ch, ..n.pos())
}

#let _env(supplement, color, icon) = (title: none, body) => figure(
  kind: "thm",
  supplement: supplement,
  numbering: _thm-numbering,
  outlined: false,
  custom-box(
    title: context {
      let n = counter(figure.where(kind: "thm")).get()
      [#supplement #_thm-numbering(..n)]
      if title != none [ (#title)]
    },
    icon: icon,
    color: color,
  )[#set align(left); #body],
)

#let definition = _env("Definition", primary-color, "info")
#let theorem = _env("Theorem", thm-color, "stop")
#let lemma = _env("Lemma", thm-color, "stop")
#let proposition = _env("Proposition", thm-color, "stop")
#let corollary = _env("Corollary", thm-color, "stop")
#let example = _env("Example", example-color, "tip")
#let algorithm = _env("Algorithm", algo-color, "code")

// Unnumbered proof, closed by a square.
#let proof(title: none, body) = custom-box(
  title: if title == none [Proof] else [Proof (#title)],
  icon: "report",
  color: eastern,
)[#body #h(1fr) $square.stroked$]

// Unnumbered remark (same look as bookly's `info-box`, custom title).
#let remark(title: "Remark", body) = custom-box(title: title)[#body]

// --- Math operators missing from Typst ---------------------------------------
// (Do not name anything `range`: it would shadow Typst's built-in function.)

#let argmin = math.op("arg min", limits: true)
#let argmax = math.op("arg max", limits: true)
#let rank = math.op("rank")
#let tr = math.op("tr")
#let diag = math.op("diag")
#let span = math.op("span")
#let cond = math.op("cond")
#let dom = math.op("dom")
#let fl = math.op("fl")
// Image (range) of a matrix; the kernel uses Typst's built-in `ker`.
#let Im = math.op("Im")
// Sign of a real number (Householder vectors use sign(0) = 1).
#let sign = math.op("sign")
