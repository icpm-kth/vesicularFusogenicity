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

All files in sub-directories are derived from these tables and can be re-made if deleted.

- [C](./C) contains plain C files intended for solvers in the [GNU Scientific Library](https://www.gnu.org/software/gsl/).
- [R](./R) contains code for [R](https://www.r-project.org/)

## Acknowledgements and Funding

Model (C) by Ranjita Dutta Roy 2018 - 2024
