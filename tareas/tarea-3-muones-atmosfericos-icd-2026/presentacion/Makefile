# ============================================================================
# Building the document.
#
#   make          Full build, with bibliography
#   make quick    A single pass, no bibliography (to eyeball a quick change).
#                 Leaves a degraded PDF behind: see the warning it prints.
#   make watch    Rebuilds on every save of the .tex
#   make clean    Removes the auxiliary files and KEEPS the PDF
#   make purge    Removes the auxiliary files and the PDF too
#
# 'all' delegates to latexmk instead of chaining the passes by hand: latexmk
# reads the auxiliary files as it produces them and repeats until they stop
# changing, which is what biblatex and cross-references need. A fixed sequence
# is sometimes too short and sometimes wasteful.
#
# The bibliography processor is not hardcoded either: latexmk inspects the
# auxiliary files and decides between biber and bibtex, which is not the same
# choice for every document.
# ============================================================================

MAIN  = Muones_Grupo_Argueta_Pena_Rivera
TEX   = pdflatex
FLAGS = -interaction=nonstopmode -halt-on-error

.PHONY: all quick clean purge watch check-tex check-latexmk

all: check-tex check-latexmk
	latexmk -pdf $(FLAGS) $(MAIN).tex

quick: check-tex
	$(TEX) $(FLAGS) $(MAIN).tex
	@echo
	@echo "WARNING: 'quick' is a single pass and leaves a degraded PDF on top of the good one."
	@echo "  Without the bibliography pass, citations and cross-references are not"
	@echo "  resolved, so the page count and the references cannot be trusted."
	@echo "  Rebuild with 'make' before handing in or committing the PDF."

watch: check-tex check-latexmk
	latexmk -pdf -pvc $(FLAGS) $(MAIN).tex

# The auxiliary files are listed one by one on purpose. The short form
# $(MAIN).{aux,bbl,...} is a bash brace expansion, and make runs its recipes
# with /bin/sh, which on Debian is dash and does not expand it: what arrives is
# a single literal name that does not exist, and the -f of rm silences the
# error. The result is a 'clean' that exits 0 without deleting anything.
clean:
	rm -f $(MAIN).aux $(MAIN).bbl $(MAIN).bcf $(MAIN).blg $(MAIN).fdb_latexmk \
	      $(MAIN).fls $(MAIN).lof $(MAIN).log $(MAIN).lot $(MAIN).nav \
	      $(MAIN).out $(MAIN).run.xml $(MAIN).snm $(MAIN).synctex.gz \
	      $(MAIN).toc $(MAIN).vrb

purge: clean
	rm -f $(MAIN).pdf

# Without these guards, on a machine with no TeX Live the failure surfaces as a
# 'command not found' for pdflatex and reads like a problem with the document.
# It is not: LaTeX is simply not installed.
check-tex:
	@command -v $(TEX) > /dev/null 2>&1 || { \
	  echo "Makefile: $(TEX) is not installed on this machine."; \
	  echo "  This is not a failure of $(MAIN).tex. Install TeX Live (or build"; \
	  echo "  the document in an online service such as Overleaf)."; \
	  exit 1; }

check-latexmk:
	@command -v latexmk > /dev/null 2>&1 || { \
	  echo "Makefile: latexmk is not installed. With pdflatex alone, 'make quick'"; \
	  echo "  builds a single pass without the bibliography."; \
	  exit 1; }
