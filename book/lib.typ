// =============================================================================
// lib.typ — the ONLY template layer of the book.
//
// Every chapter imports this file (never bookly directly). To switch to a
// personal template one day, rewrite this file keeping the exported names
// (`book-setup`, `chapter`, `part`, the environments below, the boxes) and
// nothing else in the book needs to change.
// =============================================================================

#import "@preview/bookly:5.3.2": *
#import "@preview/cetz:0.5.2"
#import "@preview/cetz-plot:0.1.4": plot, chart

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
      // A release build passes `--input version=X.Y.Z` (see the workflow).
      edition: "Version " + sys.inputs.at("version", default: course.book.edition),
      // Fixed cover box: any image fits inside it, keeping its proportions.
      cover: image("assets/roe-deer.jpeg", width: 12cm, height: 11cm, fit: "contain"),
      logo: image("assets/sula-logo.svg"),
      version-usage: [This work is licensed under the Creative Commons
        Attribution-NonCommercial-ShareAlike 4.0 International License
        (CC BY-NC-SA 4.0): you may share and adapt it for non-commercial
        purposes, giving credit and using the same license.
        #link("https://creativecommons.org/licenses/by-nc-sa/4.0/")],
      copyright: [#sym.copyright #datetime.today().year()],
    ),
  )

  // Tables, in booktabs style: a heavy rule above and below the table, a thin
  // rule under the first row (the header), no vertical lines, a faint tint on
  // every other body row. A table may still add its own `table.vline`.
  show table.cell.where(y: 0): set text(weight: "bold", fill: primary-color)
  set table(
    stroke: (_, y) => if y == 1 { (top: 0.6pt + primary-color) },
    fill: (_, y) => if y > 0 and calc.even(y) { primary-color.lighten(93%) },
    inset: (x: 0.7em, y: 0.5em),
  )
  show table: it => block(
    stroke: (top: 1.2pt + primary-color, bottom: 1.2pt + primary-color),
    it,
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

// --- Extra-content marker ----------------------------------------------------
//
// Material that was NOT presented in the lectures (proofs not given in class,
// results, examples, sections or remarks added to make the book complete) is
// flagged with a superscript infinity: `#extra` after a heading, a sentence or
// a paragraph, or `extra: true` on an environment.

#let extra = text(fill: primary-color, super(typographic: false)[∞])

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

#let _env(supplement, color, icon) = (title: none, extra: false, body) => figure(
  kind: "thm",
  supplement: supplement,
  numbering: _thm-numbering,
  outlined: false,
  custom-box(
    title: context {
      let n = counter(figure.where(kind: "thm")).get()
      [#supplement #_thm-numbering(..n)]
      if title != none [ (#title)]
      if extra { super(typographic: false)[∞] }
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
#let proof(title: none, extra: false, body) = custom-box(
  title: {
    if title == none [Proof] else [Proof (#title)]
    if extra { super(typographic: false)[∞] }
  },
  icon: "report",
  color: eastern,
)[#body #h(1fr) $square.stroked$]

// Unnumbered remark (same look as bookly's `info-box`, custom title).
#let remark(title: "Remark", extra: false, body) = custom-box(
  title: { title; if extra { super(typographic: false)[∞] } },
)[#body]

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

// --- Figures (cetz) ------------------------------------------------------------
//
// Every figure uses the same look: draw with `diagram` (cetz canvas with the
// house style) and the `fig-*` helpers, colors from `fig-colors`. Usage:
//
//   #figure(diagram({
//     import cetz.draw: *
//     fig-axes((-2, -2), (2, 2))
//     fig-vector((0, 0), (1, 1), label: $v$)
//   }), caption: [ ... ]) <fig:...>

#let fig-colors = (
  primary: primary-color,     // main objects (vectors, curves)
  secondary: thm-color,       // the object being contrasted or transformed
  tertiary: example-color,    // a third object
  quaternary: algo-color,     // a fourth object
  muted: luma(150),           // axes, grids, construction lines
)
#let fig-fill(c) = c.transparentize(85%)

#let diagram(length: 1.5cm, body) = {
  set text(size: 9pt)
  align(center, cetz.canvas(length: length, {
    import cetz.draw: *
    set-style(
      stroke: (thickness: 0.8pt, cap: "round", join: "round"),
      mark: (fill: auto, scale: 0.7),
      content: (padding: 3pt),
    )
    body
  }))
}

// Cartesian axes from `lo` = (xmin, ymin) to `hi` = (xmax, ymax).
#let fig-axes(lo, hi, labels: ($x_1$, $x_2$), ticks: false) = {
  import cetz.draw: *
  let (x0, y0) = lo
  let (x1, y1) = hi
  let st = (stroke: (paint: fig-colors.muted, thickness: 0.5pt), mark: (end: "stealth"))
  line((x0, 0), (x1, 0), ..st)
  line((0, y0), (0, y1), ..st)
  content((x1, 0), labels.at(0), anchor: "west")
  content((0, y1), labels.at(1), anchor: "south")
  if ticks {
    for x in range(int(calc.ceil(x0)), int(calc.floor(x1)) + 1) {
      if x != 0 { line((x, -0.06), (x, 0.06), stroke: fig-colors.muted + 0.5pt) }
    }
    for y in range(int(calc.ceil(y0)), int(calc.floor(y1)) + 1) {
      if y != 0 { line((-0.06, y), (0.06, y), stroke: fig-colors.muted + 0.5pt) }
    }
  }
}

// An arrow from `a` to `b`, with an optional label near the tip.
#let fig-vector(a, b, label: none, color: fig-colors.primary, label-anchor: "south-west") = {
  import cetz.draw: *
  line(a, b, stroke: color + 1pt, mark: (end: "stealth", fill: color))
  if label != none { content(b, text(fill: color, label), anchor: label-anchor) }
}

// A dot with an optional label.
#let fig-point(p, label: none, color: black, label-anchor: "south-west") = {
  import cetz.draw: *
  circle(p, radius: 0.05, fill: color, stroke: none)
  if label != none { content(p, label, anchor: label-anchor) }
}

// Defaults for cetz-plot, used inside `diagram`:
//   #figure(diagram(plot.plot(..fig-plot-style, { plot.add(...) })), ...)
#let fig-plot-style = (
  size: (7, 4),
  axis-style: "scientific",
  x-tick-step: auto,
  y-tick-step: auto,
  legend: "inner-north-east",
)
