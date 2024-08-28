# Vesicular Fusogenicity
Model of presynaptic vesicular fusogenicity

- [ paper citation ]

## Tables

The tables in this repository (`tsv` files) describe a systems biology
model. Although the files themselves are not stored hierarchically,
they will be processed in a sequence usually starting with the
reactions or experiments. If a variable, or concept is not mentioned
in one of these two files, it will have no effect on the model.

The interpretation hierarchy is approximately this:

- Reaction
    + Constant
    + Parameter
    + Input
    + Compound
- Experiment
    + Data tables
    + Event sequences
        + Transformation functions
    + Output functions

So, a data set will have no effect if it isn't mentioned in the
Experiment table.

## Language specific files

Many of the files in sub-directories are derived from these tables and
can be re-made if deleted. The provided Makefile does this, but needs
symlinks to the scipts `sbtab_to_vfgen` and `ode.sh` to be in the
user's `PATH`. The scripts come from the packages
[icpm-kth/SBtabVFGEN] and [icpm-kth/RPN-derivative]. These files are
the results of these scripts:

- [C](./C) contains plain C files intended for solvers in the [GNU
  Scientific Library](https://www.gnu.org/software/gsl/)
    + we use custom error codes, not GSL provided macros, other than
      GSL_SUCCESS
- [R](./R) contains code for [R](https://www.r-project.org/)

Parsing the SBtab files requires R.

### Events

This model contains *scheduled events*. This concept is similar to
triggered events, but simpler. With triggered events, there is a
trigger like `Ca > 5` or a function `g(t,y)` that triggers the event
when `g(t,y) == 0` (the solver tries to find the `t` whenever `g` is
close to `0`).

A scheduled event is much simpler: the user supplies the times at
which events occur, and which model transformation to apply.

The solver is then paused, state transformed, then the solver is reset
to continue from the new state. Anyone can do this manually, but the
solver in [rgsl](https://github.com/icpm-kth/rgsl) has the C code for
this: stop, transform, reset, continue.

This is a wrapper around calls to the solver functions, so the events
are not really part of the model, but the transformation function can
be (it is in our case: `vesicularFusogenicity_events()` in
[vesicularFusogenicity_gvf.c](C/vesicularFusogenicity_gvf.c).

## Acknowledgements and Funding

Model (C) by Ranjita Dutta Roy 2018 - 2024
