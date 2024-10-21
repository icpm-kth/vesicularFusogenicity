#########################################################################
#     This file needs two symlinks (or hard links):
#
# 1) ln -s /path/to/SBtabVFGEN/sbtab_to_vfgen sbtab_to_vfgen
# 2) ln -s /path/to/RPN-derivative/sh/ode.sh ode
#
# These ls commands need to be run in a place, that is in your PATH:
#
# ${HOME}/.local/bin
#
# the could be one of those places, if not, add it like this:
# export PATH=${HOME}/.local/bin:$PATH
#
# If you don't want to do this, then define variables called ode and
# sbtab_to_vfgen here, in this file and write out the full path to the
# scipts as their values:
#
# ode = /full/path/to/sh/ode.sh
#
# and replace all following occurrences of ode with $(ode)
########################################################################

.PHONY: all

model = vesicularFusogenicity

all: C/$(model)_gvf.c R/$(model).R


R/%.R: %.tar.gz
	ode -R --maxima $^ > $@

C/%_gvf.c: %.tar.gz
	ode -C --maxima $^ > $@

vfgen/%.vf %.tar.gz %.zip: *.tsv
	sbtab_to_vfgen $^ && mv *.vf vfgen/ && mv *.mod neuron/ && [ -f "$(model).xml" ] && mv $(model).xml sbml/



