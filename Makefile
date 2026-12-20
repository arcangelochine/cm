# Course data lives in course.toml; the PDF is named after its `short` key.
SHORT := $(shell sed -n 's/^short *= *"\([^"]*\)".*/\1/p' course.toml)
BOOK  := book/main.typ
OUT   := build/$(SHORT).pdf
TYPST := typst

.PHONY: pdf watch clean

pdf: $(OUT)

$(OUT): course.toml $(shell find book -type f)
	@mkdir -p build
	$(TYPST) compile --root . $(BOOK) $(OUT)

watch:
	@mkdir -p build
	$(TYPST) watch --root . $(BOOK) $(OUT)

clean:
	command rm -rf build
