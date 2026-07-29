.PHONY: all clean

PDF_FIGS = prof-ll.pdf product-distribution.pdf prior-linscale.pdf prior-logscale.pdf parallel-coordinates.pdf
PNG_FIGS = $(PDF_FIGS:.pdf=.png)


all: supplement.pdf $(addsuffix .svg, $(addprefix StateVars,DuttaRoy Xue Basu)) README.md

clean:
	latexmk -C

supplement.pdf: supplement-mcmc.pdf $(wildcard StateVars*.pdf)
	pdftk $^ cat output $@

%.pdf: %.tex
	latexmk -pdf $<

%.svg: %.pdf
	pdftocairo -svg $< $@
	sed -i 's/<svg[^>]*>/&\n<rect width="100%" height="100%" fill="white"\/>/' $@

%.md: %.tex
	sed -E -e 's/\bfigure[*]/figure/g' -e 's/\bsidewaysfigure\b/figure/g' $< | pandoc -s -f latex -t gfm -o $@
	sed -i 's/\.pdf/\.png/g' $@
	sed -E -i 's/<embed\b/<img/g' $@

%.png: %.pdf
	pdftoppm -png -r 300 -singlefile $< $*

README.md: supplement-mcmc.md StateVarsSVG.md $(PNG_FIGS)
	cat $< StateVarsSVG.md > $@

