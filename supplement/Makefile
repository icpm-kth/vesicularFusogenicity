.PHONY: all clean

all: supplement.pdf $(addsuffic svg, $(addprefix StateVars,DuttaRoy Xue Basu)) README.md

clean:
	latexmk -C

supplement.pdf: supplement-mcmc.pdf $(wildcard StateVars*.pdf)
	pdftk $^ cat output $@

%.pdf: %.tex
	latexmk -pdf $<

%.svg: %.pdf
	pdftocairo -svg $< $@

%.md: %.tex
	pandoc -s -t gfm -o $@ $<

README.md: supplement-mcmc.md
	cat $< StateVarsSVG.md > $@
