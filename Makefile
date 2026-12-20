BOOK  := book/main.typ
OUT   := build/cmlda.pdf
TYPST := typst

.PHONY: pdf watch clean

pdf: $(OUT)

$(OUT): $(shell find book -type f)
	@mkdir -p build
	$(TYPST) compile --root book $(BOOK) $(OUT)

watch:
	@mkdir -p build
	$(TYPST) watch --root book $(BOOK) $(OUT)

clean:
	command rm -rf build
