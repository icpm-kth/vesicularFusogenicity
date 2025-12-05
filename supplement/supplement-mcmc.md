---
abstract: |
  For this manuscript we used the MCMC sampling technique extensively.
  Here we explain the MCMC results in more detail. For the remainder of
  this supplement, we refer to the data sets we used by the names of the
  authors; the names are consistent with the names used in the github
  repository for this model
  [`icpm-kth/vesicularFusogenicity`](https://github.com/icpm-kth/vesicularFusogenicity).
author:
- Andrei Kramer-Miehe \<andrei.kramer@scilifelab.se\>
bibliography:
- references.bib
subject: Supplement
title: MCMC Specifics
---

<div class="multicols">

2

# Different Experiments

The model we present in this manuscript is mechanistic: the components
of the model are variables that correspond to constituents of the real
system, like concentrations of substances that are really present in the
system. The goal is not to obtain a perfect fit to data points (curve
fits), but rather:

1.  find a model (with parameters) representing a good *compromise*
    between

    - previous knowledge

    - hypotheses about how the real system works

    - data from various sources

2.  model all unknown or unmeasured components heuristically (with
    parameters that don’t transfer to other models)

3.  retain as much predictive power as possible

The model we present has flaws, and some aspects remain unmodeled. Our
model estimates[^1] the total number of vesicles in the system from the
measured RRP values presented by the various data sources. Furthermore,
there is no mechanism in the model that could lead to different `PvRi`
values for the three different wild type cell-lines we are presented
with. For these reasons, we do not expect a perfect fit to all data
sets. However the model has enough degrees of freedom to fit most
scenarios regardless.

## Model Flexibility and Tension

The compromise between the different demands we put on the model creates
tension. To illustrate this, we depict the maximum likelihood solution
of the model[^2] in all graphics alongside a solution that fits the data
shown in the particular graphic[^3]. We focus on three data sets: Xue,
Basu, and Pyott .
Figure <a href="#fig:xue-red-blue" data-reference-type="ref"
data-reference="fig:xue-red-blue">[fig:xue-red-blue]</a> shows that the
red maximum-likelihood-estimate[^4] (MLE) of the parameters doesn’t fit
the data points of the Xue data-set as well as picking the best fit for
the Xue et-al. data-set alone.

This is also visible in a parallel coordinate plot of the posterior
sample, where we mark the highest likelihood line in red (all thee data
sets) and lines that score highest for each data set individually.
Figure <a href="#fig:pcplot" data-reference-type="ref"
data-reference="fig:pcplot">[fig:pcplot]</a> shows two samples
side-by-side, one sample was taken using the data sets: Xue et al., Basu
et al., and Pyott et al.; the other used the Dutta Roy, and Pyott data
sets. We can see that the samples are fairly similar. Yet, the selected
best-fitting parameters for the individual data sets are very different.

<div class="figure*">

<img src="prof-ll.png" style="width:105.0%" alt="image" />

</div>

Within the chosen prior the likelihood can be fairly flat.
Figure <a href="#fig:prof-ll" data-reference-type="ref"
data-reference="fig:prof-ll">[fig:prof-ll]</a> shows the estimated
profile of the log-likelihood function[^5]. It is flat for many
parameters within the bounds of the prior, along the profile. This does
not mean that the experiments are uninformative, but it can explain why
the maximum likelihood estimate is volatile. The location of the best
fit (overall or per-experiment) can jump from one shallow, local optimum
to another (an *ill-posed* problem). The sample has correlations (min:
-0.63, max: 0.98), so the profile alone presents a very incomplete
picture. This is apparent in the parallel coordinate
plots <a href="#fig:pcplot" data-reference-type="ref"
data-reference="fig:pcplot">[fig:pcplot]</a> and in the classic pairs
plot in Figure <a href="#fig:pairs" data-reference-type="ref"
data-reference="fig:pairs">1</a>.

## Data from the Dutta Roy experiment

The data presented in this manuscript, has been measured with yet
another cell line, with not entirely captured differences (not captured
by the model). Yet, this data set can also be fitted by the same model,
yielding a similar posterior.
Figure <a href="#fig:drp-red-blue" data-reference-type="ref"
data-reference="fig:drp-red-blue">[fig:drp-red-blue]</a> shows a perfect
fit to the Dutta Roy data set.

# Prior

We have chosen a prior distribution based on the ranges for the
parameters in literature. For this model, we chose to sample in
logarithmic space, the MCMC variables are $\theta=\log(\rho)$, where
$\rho$ are the actual model parameters. This is benefitial as the model
parameters vary dramatically in scale and must all be positive. When
adding data after a sucessful MCMC run, the R package we used
([uqsa](https://icpm-kth.github.io/uqsa/)) offers copula based density
estimation for follow-up sampling. The initial prior however is
Gaussian, in logarithmic space.
Figure <a href="#fig:prior-densities" data-reference-type="ref"
data-reference="fig:prior-densities">[fig:prior-densities]</a> shows the
log-normal prior, as density curves, and their relationship to the
interval we found in the literature.

<div class="figure*">

<img src="prior-densities.png" alt="image" />

</div>

</div>

<div class="sidewaysfigure">

</div>

<div class="sidewaysfigure">

<embed src="xbp-main-StateVarsXue.pdf" />

</div>

<div class="sidewaysfigure">

<embed src="drp-main-StateVarsDuttaRoy.pdf" />

</div>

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
