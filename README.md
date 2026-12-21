# Computational Mathematics for Learning and Data Analysis

Study notes for the MSc course *Computational Mathematics for Learning and Data
Analysis*, written in [Typst](https://typst.app) with the
[bookly](https://typst.app/universe/package/bookly) template. The book aims to
be self-contained: starting from a bachelor's-level background in computer
science, it should be enough on its own to learn the subject and prepare the
exam.

It covers the two halves of the course: **numerical linear algebra**
(factorizations, least squares, conditioning and stability, iterative and
Krylov methods, eigenvalue problems) and **continuous optimization**
(optimality conditions, gradient-type, Newton-type and nonsmooth methods,
constrained optimization and duality).

## Building

Requires Typst (tested with 0.15.1); the bookly package is downloaded automatically on the
first compile.

```sh
make          # → build/<short>.pdf (short name from course.toml)
make watch    # recompile on every change
```

## Releases

The latest release of the book is published on GitHub Pages:
<https://arcangelochine.github.io/cm/>. Every tag of the form `vX.Y.Z`
pushed to GitHub triggers [the release workflow](.github/workflows/release.yml),
which compiles the book with that version on the title page and publishes
the PDF:

```sh
git tag v1.1.0 && git push origin v1.1.0
```

Keep `edition` in `course.toml` equal to the latest released version.

## How the book is written

The book grows from lecture transcripts, lecture by lecture:

1. Put new transcripts into [`lectures/`](lectures/), named with a sortable
   date prefix (see [`lectures/README.md`](lectures/README.md)).
2. Ask an agent to update the book: `/update-book` in Claude Code.
3. The agent merges each pending lecture into the right chapters, without
   rewriting what is already there, and records its work in [`meta/`](meta/).

The rules the agent follows (procedure, house style, Typst conventions) are in
[`AGENTS.md`](AGENTS.md).

## Layout

```
book/          Typst sources (main.typ, lib.typ, chapters/, appendices/, figures/)
lectures/      raw transcripts (local only, git-ignored for privacy)
meta/          agent memory: ledger, book map, notation, tentative syllabus
course.toml    course data (title, prerequisites, languages, look)
AGENTS.md      instructions for agents (CLAUDE.md just imports it)
```

`book/lib.typ` is the only file that knows about bookly: switching to a
personal template means rewriting that file alone.

## License

The book and its sources are released under the
[Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International
License](LICENSE) (CC BY-NC-SA 4.0).
