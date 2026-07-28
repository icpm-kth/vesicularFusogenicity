.PHONY: all clean

all: supplement.pdf

clean:
	latexmk -C

supplement.pdf: supplement-mcmc.pdf $(wildcard StateVars*.pdf)
	pdftk $^ cat output $@

%.pdf: %.tex
	latexmk -pdf $<
