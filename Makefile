.PHONY: all

model = vesicularFusogenicity

all: C/$(model)_gvf.c R/$(model).R $(model).tar.gz


R/%.R: %.tar.gz
	ode -R $^ > $@

C/%_gvf.c: %.tar.gz
	ode -C $^ > $@

vfgen/%.vf %.tar.gz %.zip: *.tsv
	sbtab_to_vfgen $^ && mv *.vf vfgen/ && mv *.mod neuron/


