---
abstract: |
  For this manuscript we used the MCMC sampling technique extensively.
  Here we explain the MCMC results in more detail, as well as pointing
  out differences between some related concepts. For the remainder of
  this supplement, we refer to the data sets we used by the names of the
  authors; the names are consistent with the names used in the github
  repository for this model
  [`icpm-kth/vesicularFusogenicity`](https://github.com/icpm-kth/vesicularFusogenicity).
author:
- Andrei Kramer-Miehe \<andrei.kramer@scilifelab.se\>
bibliography:
- references.bib
subject: Supplement
title: Bayesian Methods and MCMC Specifics
---

<div class="multicols">

2

# Different Experiments

The three *data sets* we used for our Bayesian analysis will be referred
to by the main author’s name, e.g.: the *Xue et-al.* data set. The data
obtained for this study will be referred as the *Dutta Roy* data set.

The model we present in this manuscript is mechanistic, i.e.: the
components of the model are variables that correspond to constituents of
the real system, like concentrations of substances that are really
present in the system. The interactions between them are reactions that
are simplified mathematical representations of a process that really
does take place or are a hypothesis of what we think may be taking
place. The model does have a few parts that model inputs (e.g., Calcium)
in a non-mechanistic way. These non-mechanistic components serve as
*glue* that connects the model to experimental settings, protocols, and
measured data.

The goal is not to obtain a perfect fit to each set of data points (i.e.
curve fits), but rather:

1.  find a model (with parameters) representing a good *compromise*
    between

    - previous knowledge

    - hypotheses about how the real system works

    - data from various sources

2.  model all unknown or unmeasured components heuristically (with
    parameters that may not very well transfer to other models)

3.  retain as much predictive power as possible

The model we present has flaws, and some aspects remain unmodeled. Our
model estimates[^1] the total number of vesicles in the system from the
measured RRP values presented by the various data sources. Furthermore,
there is no mechanism in the model that could lead to different `PvRi`
values for the three different wild-type cell lines we are presented
with. For these reasons, we do not expect a perfect fit to all data
sets. However the model has enough degrees of freedom to fit most
scenarios regardless.

## Model Flexibility and Tension

The compromise between the different demands we put on the model creates
tension. To illustrate this, we have attached plots of the measurable
model outputs and state variables to the end of this document; we depict
the <span style="color: red">maximum likelihood</span> solution of the
Bayesian model fitting[^2] in all graphics alongside a trajectory that
fits the <span style="color: blue">single experiment data</span> shown
in the particular graphic[^3]. Neither line is a new analysis, it’s the
sample member with the highest overall likelihood (red), and that
experiment’s highest likelihood (ignoring the other experiments).

The figures in the backmatter of this document shows that the red
maximum-likelihood-estimate of the parameters (MLE[^4]) doesn’t fit the
data points of the Xue data-set as well as picking the best fit for the
Xue et-al. data-set alone.

This is also visible in a parallel coordinate plot of the posterior
sample, where we mark the highest likelihood line in red (all three data
sets) and lines that score highest for each data set individually.
Figure <a href="#fig:pcplot" data-reference-type="ref"
data-reference="fig:pcplot">4</a> shows two samples side-by-side, one
sample was taken using the data sets: Xue et al., Basu et al., and Pyott
et al.; the other used the Dutta Roy, and Pyott data sets. We can see
that the samples are fairly similar. Yet, the selected best-fitting
parameters for the individual data sets are very different.

<figure id="fig:prof-ll">
<embed src="prof-ll.png" style="width:105.0%" />
<figcaption>The (crudely) estimated profile of the likelihood function
(estimated by binning the range of parameters and calculating the
maximum in each bin). None of the parameters are identifiable, but
nevertheless, the combined information in the posterior (correlations,
prior, higher order dependencies) is non-zero, we still reject certein
parametrizations and obtain good overall fits.<span id="fig:prof-ll"
label="fig:prof-ll"></span></figcaption>
</figure>

Within the chosen prior the likelihood can be fairly flat.
Figure <a href="#fig:prof-ll" data-reference-type="ref"
data-reference="fig:prof-ll">1</a> shows the estimated profile of the
log-likelihood function[^5]. It is flat for many parameters within the
bounds of the prior, along the profile. This does not mean that the
experiments are completely uninformative, but it can explain why the
maximum likelihood estimate is volatile. The location of the best fit
(overall or per-experiment) can jump from one shallow, local optimum to
another (an *ill-posed* problem). The sample has correlations (min:
-0.63, max: 0.98), so the profile alone presents a very incomplete
picture. This is apparent in the parallel coordinate
plots <a href="#fig:pcplot" data-reference-type="ref"
data-reference="fig:pcplot">4</a> and in the classic pairs plot in
Figure <a href="#fig:pairs" data-reference-type="ref"
data-reference="fig:pairs">5</a>.

## Data from the Dutta Roy experiment

The data presented in this manuscript has been measured with yet another
cell line; our model does *not entirely* capture the differences between
the cell lines. The backmatter contains similar MLE (red) and single
experiment best (blue) curve for the data obtained for this study. It is
not a perfect fit; this is somewhat expected as it wasn’t part of the
Bayesian analysis (fitting). We see however that the sample does include
lines that are failry close to the data. So we can conclude that the new
data is not contradicting the information in the other data-sets
entirely.

## Standard Error and Bayesian Methods

A posterior sample is influenced by many things, some explicit, some
implicit, but the variability in the posterior sample describes our
current knowledge of the system’s permitted (true) behavior (given this
particular model), not the outcome of a hypothetical experiment (with
new noise).

The data that we use for inference is accompanied by standard errors,
that stem from the measurement noise. The sample represents all model
simulations that are compatible with these standard errors *in
aggregate*, across all data-sources.

If we were to predict a new measurement from a posterior sample, we
would add additional noise levels[^6] to these trajectories.

If the model is very wrong, then what we think is the permitted system
behavior may be very inaccurate.

The posterior sample, and thus the inferred probability density depends
on the data, but also on the model’s capabilities, the model’s flaws,
and the solver used to simulate the model. Each new data-point restricts
the variability *in the model*.

Comparing the sampled trajectories with a subset of the data may be
puzzling; the trajectories often vary less than the error-bounds would
allow. This is because the model’s behavior is further restricted by
other data-points. In this way the model is the connecting tissue
between all sources of information.

In our plots, we display both the standard errors of the data as
*error-bars* and the distribution propagated from the Bayesian sample
into the model’s output functions as *boxes and whiskers*. These are not
1-to-1 equivalent concepts[^7], but the aggregate of all the data (with
its standard-errors) and the statistical uncertainty in these model
simulations *is* directly related.

But, even without a complicated model, we can illustrate that combining
two sources of data, leads to a likelihood function that is more
restricted than either of the data sources, see
Figure <a href="#fig:illustration-of-fits" data-reference-type="ref"
data-reference="fig:illustration-of-fits">[fig:illustration-of-fits]</a>.

In this (fictional) case the same observable was measured by two
different labs, they arrive at two different (uncertain) mean values
$\bar x$ of the raw data $x$ (not shown), with some overlap in their
estimate distributions ($\bar{x}\pm\sigma_{\bar{x}}$). The product of
these Gaussians (the likelihood function) is centered on this overlap.
The shaded rectangles indicate the space within one $\sigma_{\bar{x}}$
(the scale, or spread, of the Gaussian distribution). In this case
$\sigma_{\bar{x}}$ is the standard error of the data, or the standard
deviation of the mean $\bar{x}$ (over repetitions of this experiment).
The product has a smaller scale than either of the original
single-source-distributions (no matter their position). This illustrates
that pooling data restricts the model (here the model is a constant
value) in its behavior overall, and comparisons with *individual data
sets* seem out of balance. This effect increases with more added data
sources. This explains why the Bayesian fits (posterior sample
trajectories) shown in this manuscript are often more constrained than
each individual data source suggests.

<div class="center">

<embed src="product-distribution.png" /> \[Information in Aggregate
restricts the model’s behavior.\]Illustration of adding information
(represented by Gaussian distributions, each with a mean and a scale)
from two different sources results in a narrower product distribution.
<span id="fig:illustration-of-fits"
label="fig:illustration-of-fits"></span>

</div>

## Simulators

Here we discuss the difference between *physical impossibility* and
*computational truncation*.

Formally, the posterior probability density $p(\theta|D,M,S)$ could be
said to depend on data-sets $D$, the model in question $M$, and also
*the simulator* $S$ for that model. We could investigate the posterior
density for a set of simulators: $\{S_1,S_2,S_3,\dots,S_n\}$. A model
$M$ by itself may be so complex as to be of no use without a simulator
$S$, so we should consider pairs of them $S(M,\theta)$ explicitly, or
implicitly.

In that case, we *need* to define what happens if the simulator aborts,
stops gracefully, or crashes. Assigning a hard $0$ may be the right way
to handle such cases, but we would need to distinguish two cases:

Physical Impossibility  
physics (chemistry) forbid a parameter set

Numerical Truncation  
the simulator forbids a parameter set (with the current settings)

Ideally, this applies to edge-cases, where nature and the simulator both
agree that the posterior probability is negligible.

Generally, with such a rule in place, changing the simulator $S$ may
cause some parameterizations to have different posterior values than
with a more robust simulator. So, posteriors are affected[^8] by several
factors some of which may not be very apparent.

However, following this train of thought: cosmic rays, power outages may
also crash a simulation and we don’t introduce those variables into
$p(\theta|D,M,S,\dots)$, so the simulator exists somewhere in-between a
*true dependence* and *numerical workarounds*.

# Prior

We have chosen a prior distribution based on the ranges for the
parameters in literature. For this model, we chose to sample in
logarithmic space, the MCMC variables are $\theta=\log_{10}(\rho)$,
where $\rho$ are the actual model parameters. This is beneficial as the
model parameters vary dramatically in scale and must all be positive.
When adding data after a successful MCMC run, the R package we used
([uqsa](https://icpm-kth.github.io/uqsa/)) offers copula-based density
estimation for follow-up sampling (Bayesian methods can be iterated).
The initial prior however is Gaussian, in logarithmic space.
Figure <a href="#fig:prior-densities" data-reference-type="ref"
data-reference="fig:prior-densities">2</a> shows the log-normal prior,
as density curves, and their relationship to the interval we found in
the literature.
Figure <a href="#fig:prior-logspace" data-reference-type="ref"
data-reference="fig:prior-logspace">[fig:prior-logspace]</a> shows the
same information, but in the actual sampling space, as normal
distributions.

The ranges and justifications for them can be found in the main
manuscript, Table 1. The ranges inform our prior, but there is no exact
relationship between the prior median and scale to these ranges. We
would use this range for a uniform prior (perhaps wider), if we opted
for that approach rather than log-normal priors. Because the parameters
have different units, and different scales, log-space is more
appropriate and numerically more stable than uniform sampling.

<figure id="fig:prior-densities">
<embed src="prior-linscale.png" />
<figcaption>The log-normal prior-density in the model’s parameter space,
for each of the parameters. Sampling was actually performed in
log-space. The horizontal error-bar above the curves indicates the
approximate range for that parameter in the literature, if a range could
be found. The red vertical line indicates the default
value.</figcaption>
</figure>

<figure id="fig:prior-logscale">
<embed src="prior-logscale.png" />
<figcaption>The normal prior-density in the sampling space, for each of
the parameters. The horizontal error-bar above the curves indicates the
approximate range for that parameter in the literature, if a range can
be found, otherwise it is our assumption of a reasonable range. The
prior distribution covers space outside the ranges. The red vertical
line indicates the starting position we chose for all Markov chains (the
default value).</figcaption>
</figure>

# State Variables

The rest of this document contains plots of all state variables
(alongside the outputs). Keep in mind that the plots may show lines for
ease of interpretation, but the actual input signal (Calcium, *global*
and *local*) has Spikes between each measurement time-point. We show
neither the spikes, nor the massive number of trajectories in the sample
(this would be an unreadable mess of curves). Instead we show
boxes-and-whiskers indicating quantiles of curves passing through the
measurement time-points. Measurements have occured at every time-point
that has such a box. We then draw a curve connecting specific values fo
a state variable or output to guide the eye (we don’t make this like
spike, which it does).
Figure <a href="#fig:Vph-dense" data-reference-type="ref"
data-reference="fig:Vph-dense">[fig:Vph-dense]</a> shows a more
accurate, but less legible representation of two of the state variables
(Vph/Vpl).

<div class="center">

<img src="Xue-Vph-dense.png" alt="image" />

</div>

</div>

<figure id="fig:pcplot">
<embed src="parallel-coordinates.png" />
<figcaption>The parallel coordinate plot for the posterior sample (given
different experiment subsets): (A) using all three data sets
(<em>top</em>): Xue et al., Basu et al., and Pyott et al.; and (B) Dutta
Roy, Pyott data set (<em>bottom</em>) – these two plots represent two
different samples taken. Within each plot, we mark the lines that result
in the best fit one data set at a time. Parameters, when simulated lead
to trajectories, the best fitting parameter vector is marked for each
data set, and overall (red). Parameters that fit one data set well, can
be quite far apart from parameters that fit a different data set well.
The sample taken with fewer data-points is wider, which makes sense as
it contains less information.<span id="fig:pcplot"
label="fig:pcplot"></span></figcaption>
</figure>

<figure id="fig:pairs">
<img src="xbp-pairs-sample.png" />
<figcaption>Pairwise posterior density plot, showing a posterior that
includes information from the Xue, Basu, and Pyott experiments. The
shading shows density, the contour lines show a distribution that is
very close to the prior (parallel tempering regime with very low <span
class="math inline"><em>β</em></span>). The green sub-region indicates
<span class="math inline"><em>x</em> &lt; <em>y</em></span> (below the
diagonal).<span id="fig:pairs" label="fig:pairs"></span></figcaption>
</figure>

[^1]: linearly

[^2]: usually in red

[^3]: usually in blue

[^4]: taking the Xue, Basu, and Pyott data into account

[^5]: in the obtained sample

[^6]: we would look up the approximate measurement noise of the proposed
    device or procedure

[^7]: there is a lot of *inference* and *model simulation* between these
    two concepts

[^8]: in some way
![State Variables Basu](./StateVarsBasu.svg)
![State Variables Xue](./StateVarsXue.svg)
![State Variables Dutta-Roy](./StateVarsDuttaRoy.svg)
