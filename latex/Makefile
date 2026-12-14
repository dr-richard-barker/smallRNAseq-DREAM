.PHONY: all asgsr npj clean

all: asgsr npj

asgsr:
	cd asgsr && pdflatex -interaction=nonstopmode main.tex && bibtex main && pdflatex -interaction=nonstopmode main.tex && pdflatex -interaction=nonstopmode main.tex

npj:
	cd npj_microgravity && pdflatex -interaction=nonstopmode main.tex && bibtex main && pdflatex -interaction=nonstopmode main.tex && pdflatex -interaction=nonstopmode main.tex

clean:
	rm -f */*.aux */*.bbl */*.blg */*.log */*.out */*.toc
