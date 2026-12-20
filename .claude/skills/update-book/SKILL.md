---
name: update-book
description: Merge the pending lecture transcripts in lectures/ into the Typst book, following the update procedure in AGENTS.md.
disable-model-invocation: true
argument-hint: "[lecture files to restrict to]"
---

Run the **update procedure** described in `AGENTS.md` (section "The update
procedure"), respecting its additivity rules, token discipline and house style.

If arguments are given, process only these lecture files: $ARGUMENTS
Otherwise process every lecture in `lectures/` that is not yet listed in
`meta/ledger.md`.

Finish with `make`, fix any error, and give the owner a short report in the
`owner.language` set in `course.toml`.
