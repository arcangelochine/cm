# Lectures

Raw lecture transcripts, the only input of the book. Agents read these files
but never modify them.

**Privacy.** Transcripts stay local: everything in this folder except this
README is ignored by git and must never be committed or pushed. Keep a
backup elsewhere if you need one.

**Naming.** Files are processed in file-name order, so start every name with
a sortable prefix, preferably the date:

```
2026-09-23_svd.txt
2026-09-25.md
```

The optional suffix after the date is free text. Plain text (`.txt`) or
Markdown (`.md`) work best; the transcript may be in English or Italian.

**Workflow.** Drop new files here, then ask the agent to update the book
(`/update-book` in Claude Code, or "aggiorna il libro"). Processed lectures are
tracked in `../meta/ledger.md`; to force a lecture to be processed again,
remove its row from there.
