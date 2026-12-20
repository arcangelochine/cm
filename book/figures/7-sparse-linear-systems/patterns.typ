// Drawing helpers for sparsity patterns and graphs (chapter 7). Use them
// inside `diagram(length: 1cm, { ... })`.
#import "../../lib.typ": *

// Sparsity pattern of an n x n matrix with top-left corner at `origin`
// and entries of side `cell`. `shade`: positions (i, j) (1-based) filled
// lightly, e.g. an envelope; `layers`: pairs (color, positions) drawn as
// dots, e.g. the nonzeros of A and the fill-in. `label` goes below.
#let fig-spy(n, origin: (0, 0), cell: 0.35, shade: (), layers: (),
  label: none) = {
  import cetz.draw: *
  let (x0, y0) = origin
  let at(i, j) = (x0 + (j - 1) * cell, y0 - (i - 1) * cell)
  for (i, j) in shade {
    let (x, y) = at(i, j)
    rect((x, y), (x + cell, y - cell),
      fill: fig-fill(fig-colors.tertiary), stroke: none)
  }
  for (c, cells) in layers {
    for (i, j) in cells {
      let (x, y) = at(i, j)
      circle((x + cell / 2, y - cell / 2), radius: 0.3 * cell, fill: c,
        stroke: none)
    }
  }
  rect((x0, y0), (x0 + n * cell, y0 - n * cell),
    stroke: fig-colors.muted + 0.5pt)
  if label != none {
    content((x0 + n * cell / 2, y0 - n * cell), label, anchor: "north")
  }
}

// Lower triangle (diagonal included) of the symmetric pattern with
// diagonal size n and edge list `edges` (pairs of indices).
#let fig-lower(n, edges) = {
  let cells = array.range(1, n + 1).map(i => (i, i))
  for (i, j) in edges { cells.push((calc.max(i, j), calc.min(i, j))) }
  cells
}

// Full symmetric pattern (diagonal included).
#let fig-full(n, edges) = {
  let cells = array.range(1, n + 1).map(i => (i, i))
  for (i, j) in edges { cells.push((i, j)); cells.push((j, i)) }
  cells
}

// Envelope of a symmetric pattern: in each row, from the first nonzero to
// the diagonal.
#let fig-envelope(n, edges) = {
  let cells = ()
  for i in array.range(1, n + 1) {
    let first = i
    for (a, b) in edges {
      if a == i and b < first { first = b }
      if b == i and a < first { first = a }
    }
    for j in array.range(first, i + 1) { cells.push((i, j)) }
  }
  cells
}

// An undirected graph. `pos`: dictionary from vertex number (as a string)
// to position; `edges`, `new-edges`: pairs of vertex numbers. New edges
// are dashed in the secondary color; the vertex `active` (if any) is
// highlighted in the secondary color.
#let fig-graph(pos, edges, new-edges: (), active: none,
  origin: (0, 0)) = {
  import cetz.draw: *
  let (x0, y0) = origin
  let at(v) = {
    let p = pos.at(str(v))
    (x0 + p.at(0), y0 + p.at(1))
  }
  for (a, b) in edges {
    line(at(a), at(b), stroke: fig-colors.primary + 0.8pt)
  }
  for (a, b) in new-edges {
    line(at(a), at(b), stroke: (paint: fig-colors.secondary,
      thickness: 0.8pt, dash: "dashed"))
  }
  for v in pos.keys() {
    let on = active != none and v == str(active)
    let c = if on { fig-colors.secondary } else {
      fig-colors.primary
    }
    circle(at(v), radius: 0.2, fill: white, stroke: c + 0.8pt)
    content(at(v), text(fill: c, v), padding: 0pt)
  }
}
