CC = gcc
CFLAGS = -O2 -fPIC -Wfatal-errors -Wall `pkg-config --cflags gsl`
LIBS = `pkg-config --libs gsl`

.PHONY: all


all: vesicularFusogenicity.so


%.so: ../C/%_gvf.c
	$(CC) -shared $(CFLAGS) -o $@ $^ $(LIBS)

%.pdf: %.tex
	pdflatex $^
