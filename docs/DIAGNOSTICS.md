# Fit diagnostics

How to judge a mixture fit, from the numbers the workflow writes. Column and key names
are given as they appear in the output files; the config keys are described in
[`CONFIGURATION.md`](CONFIGURATION.md).

Contents: [What is fitted](#what-is-fitted) · [Estimates and uncertainty](#estimates-and-uncertainty) ·
[Residuals](#residuals) · [Sampler diagnostics](#sampler-diagnostics-bayesian-only) ·
[Source R flags](#source-r-flags) · [Target R risk](#target-r-risk) ·
[Residual diagnostic](#residual-diagnostic) · [Chromosome hold-out CV](#chromosome-hold-out-cv) ·
[Cluster-quality diagnostics](#cluster-quality-diagnostics) ·
[Common problems](#common-problems) · [Checklist](#checklist-for-a-run)

## What is fitted

Every individual has a palette: the total IBD (cM) it shares with each donor population.
For a target, the model finds non-negative weights `p` that sum to 1 so that the weighted
sum of the source palettes reproduces the target palette. How the palettes are scaled is
set by `mixture.palette_scale` (see [Palette scale](#palette-scale)), separately for each
estimator: with the default `raw`, the source palettes are mean per-individual palettes in
cM and the target palette is fitted up to a free overall scale; with `normalized`, every
palette is first divided by its own total. Both scales can be fitted for the same estimator,
in separate files whose names end in the scale. Two estimators are available:

- `nnls`: sum-to-one non-negative least squares. One point estimate per target, with a
  jackknife standard error.
- `bayesian`: a SOURCEFIND-style MCMC with a Dirichlet prior on the weights, an
  optional Poisson prior on the number of active sources (`mixture.mean_active_sources`),
  and a search over which sources are active. The search starts from each target's NNLS
  fit and picks at most `max_active_sources` sources for the sampler; swap-out moves can
  still replace them during sampling. Swap and ridge moves let the chains move between
  sources that can stand in for each other (see [Sampler diagnostics](#sampler-diagnostics-bayesian-only)).

Two things follow from this and matter for every number below.

1. On the `normalized` scale, `p` is a share of **IBD**, not of the
   genome. A source that emits more IBD into the panel per unit of ancestry (a higher R,
   see [Source R flags](#source-r-flags)) gets more weight than its ancestry alone
   justifies, and the reverse for a low-R source. This is a known bias; read the weights
   with it in mind. The `raw` scale (the default) removes the dependence on the total IBD of the
   sources, but not every offset: a source that is only a relative of the true source
   still shares less IBD with the target than with itself. Compare `p` between targets
   fitted with the same sources, and be careful comparing it across sources.
2. A palette can only be reproduced from the sources you supply. If an ancestry is
   missing from the source set, its signal is absorbed by the nearest available source.
   Most of the diagnostics below exist to make that visible.

Which file holds what:

| file | one row per | estimators |
|---|---|---|
| `tables/*.mixmodel_<method>_<scale>.tsv` | target and source | either |
| `tables/*.mixmodel_nnls_normalized.cv.tsv` | target and fold | NNLS in the workflow (normalized only); Bayesian by hand |
| `diagnostics/*.residual_diagnostic_<scale>.cluster_residuals.tsv` | target cluster | Bayesian |
| `diagnostics/*.residual_diagnostic_<scale>.source_sink_by_stratum.tsv` | stratum and source | Bayesian |
| `diagnostics/*.residual_diagnostic_<scale>.source_flags.tsv` | source | both (only for a scale fitted with both) |
| `diagnostics/*.source_R_flags.tsv` | source | none (uses profiles only; no scale) |
| `diagnostics/*.target_R_flags_<scale>.tsv` | target | Bayesian |
| `diagnostics/*.source_diagnostics.tsv` | source individual | none (distances and profiles only; off by default; one per mixture set, no scale) |

`<scale>` is `raw` or `normalized`; the diagnostics are written once for every scale with a Bayesian fit, and the
NNLS-vs-Bayesian `source_flags` only for a scale on which both estimators were fitted. The residual diagnostic takes the scale of the fit
it reads: on `normalized` it predicts the target palette as the weighted sum of the normalized source palettes; on `raw` it
uses the prediction of the raw fit (mean per-individual source palettes in cM, prediction rescaled to sum to 1, compared on the
proportion scale), so its residuals agree with `res_norm` of the model table.

## Palette scale

`mixture.palette_scale` (command line `--palette_scale`) has two settings, chosen per estimator (a string, or
`{nnls: [raw, normalized], bayesian: raw}`, see [`CONFIGURATION.md`](CONFIGURATION.md#palette-scale-per-estimator-mixturepalette_scale));
the default is `raw` for both. Each fitted scale has its own table, plots and diagnostics.

- `normalized`: every palette is divided by its own total before fitting. A
  mixture of normalized palettes weights a source by its ancestry share times its total
  IBD per individual, so a source that carries more total IBD is over-credited. The size
  of this effect depends on the ratio of the total IBD of the sources over the donor
  panel, and changes with the donor set. Report it as a possible bias of the weights.
- `raw` (default): each source is the mean per-individual palette of its source individuals, in cM.
  No donor-count correction is applied: the aggregation sums every individual's
  within-cluster entry over the n - 1 other cluster members and its between-cluster
  entries over a random subset of n - 1 of the n donors, so source individuals and
  targets are compared on the same number of donors. The target palette is fitted up to a
  free overall scale and the weights are normalized afterwards, so they are ancestry
  fractions. In the Bayesian model the prediction is rescaled to sum to 1 before the
  likelihood. `raw` does not support `--cv`: the workflow runs the chromosome hold-out CV on the NNLS
  `normalized` fit only and stops with a message if `mixture.cv` is set and that fit is not requested.

In the example (see [`example/README.md`](../example/README.md)), S1 emits 6% more total IBD than S2. The 12 admixed X
individuals have a realized S1 share of 0.600. `normalized` gives them 0.638 (Bayesian) and 0.626 (NNLS) from S1, and `raw`
gives 0.625 and 0.614.

**`raw` is the default, so check this first. Use it only with sources of comparable total sharing.** Because the scale is free, a source whose palette is far
smaller than the others (for example a single individual with little detected IBD, with a total below about 1% of the
panel median) adds almost nothing to the fitted palette whatever weight it gets. The fit cannot determine that weight, so
the source absorbs weight from any target that has ancestry no source carries. Check the total palette of each source
(mean cM per individual) before using `raw`, and leave out single, low-sharing sources.

## Estimates and uncertainty

| column | meaning |
|---|---|
| `p` | Weight of the source in the target. Sums to 1 over the sources of a target. |
| `p_median` | Bayesian only: posterior median of the weight of each source, renormalized to sum to 1 over the sources of a target. It differs from `p` (the posterior mean) when the posterior is wide and skewed, typically for sources the data barely support; with few, well-separated candidates the two agree. `p` stays the posterior mean. |
| `se` | NNLS: leave-one-chromosome-out jackknife, weighted by chromosome size. Bayesian: posterior standard deviation. By default it comes from a likelihood with a fixed 20000 observations and is narrower than the spread between individuals (in the example 0.006 for S1, against 0.053 between the X individuals). With `mixture.two_stage_se: true` (and `mixture.genome_length_cm` set to the genome length), a second fit on the same sources gives a wider posterior; the weights are unchanged. |
| `active_sources_median` | Bayesian: median number of sources with weight above `mixture.active_eps` (default 1e-4) per posterior draw. |
| `selected_sources_n` | Bayesian: number of sources passed to the continuous sampler after the active-source search. Equal to all sources when the search is off or `max_active_sources` covers them all. |

How to read them:

- A weight is only meaningful relative to its `se`. Treat `p / se` below about 3 as
  indistinguishable from zero for reporting purposes. Sources the Bayesian fit did not
  select keep a small `p / se` (the prior leaves them slightly above zero), while selected
  sources are at 3 or more. 
- Bayesian weights are sparse. A source with a tiny `p` and a tiny `se` is not a small
  contribution measured precisely; it is a source the sampler mostly switched off.
- NNLS weights are exactly 0 for sources the fit does not need, so its `se` for those is
  uninformative. It is more useful to look at the sources with non-zero `p` and check that
  their jackknife `se` is small relative to `p`.
- The two estimators can disagree when sources are similar to each other, because
  collinear sources trade weight. Compare the sum over a group of related sources
  instead of each member. See [Collinear sources](#common-problems).


## Residuals

The residual measures how well the fitted mixture reproduces the target palette. All
variants are root mean squared differences between the observed and predicted palette
fractions, so smaller is better and values are only comparable within a panel.

| column | meaning |
|---|---|
| `res_norm` | Bayesian: RMSE over all donors. NNLS: the plain L2 norm from the solver, larger than the RMSE by the square root of the number of donors. Not comparable between estimators. |
| `res_norm_rmse` | The same figure on the RMSE scale for both estimators. Use this to compare NNLS and Bayesian. |
| `res_norm_ex_self` | RMSE after dropping the target's own-cluster donor row and renormalizing both vectors. `NA` if the target's cluster is not a donor. |
| `self_share` | Fraction of the target's palette that lies in its own cluster row. |
| `self_is_source` | Whether the target's own cluster is also a source. |

Reading them:

- `res_norm` is dominated by the own-cluster row for large endogamous cohorts, which no
  source can reproduce. This makes big, tightly related groups look badly fitted.
  `res_norm_ex_self` removes that row and is the figure to compare across targets.
- `self_share` tells you how large that effect is for a given target. A high value with a
  low `res_norm_ex_self` means the fit is good and the target is inbred.
- If `self_is_source` is true, the model can fit the own-cluster column, so
  `res_norm_ex_self` measures the fit away from home. It does not measure the part of
  the palette no source can reach, which is what it means otherwise.
- A large `res_norm_ex_self` for a group of targets, with a structured leftover, points to a
  missing source. The [residual diagnostic](#residual-diagnostic) looks for it.
- Adding a source can only lower the in-sample NNLS residual, so a small improvement alone
  does not justify keeping a source. Use the hold-out CV to check whether it generalizes.

## Sampler diagnostics (Bayesian only)

These columns are `NA` for NNLS rows.

| column | meaning |
|---|---|
| `accept_rate`, `_min`, `_max` | Proposal acceptance rate, averaged over chains, and the lowest and highest chain. |
| `proposal_scale_final` | Dirichlet proposal concentration at the end (median over chains). Adapted during burn-in when `adapt_burnin_frac > 0`. |
| `ess_min`, `ess_median` | Effective sample size per source, summed over chains, then the minimum and median over sources. |
| `rhat_median`, `rhat_max` | Gelman-Rubin statistic per source across chains, then the median and maximum. Needs `mcmc_chains` of 2 or more; `NA` with one chain. |
| `n_keep`, `n_chains` | Posterior draws kept in total, and number of chains. |
| `swap_accept_rate` | Acceptance of swap moves (exchange the weights of an active and another selected source), averaged over chains. Only when `mcmc_swap_prob > 0`. |
| `swap_out_accept_rate`, `sources_visited_n` | Acceptance of swap-out moves (replace a selected source by one outside the search's pick), and the number of sources that ever held weight. Only when `mcmc_swap_out_prob > 0` and the search picked fewer than all sources. |
| `ridge_accept_rate` | Acceptance of ridge moves (steps along the directions in which source weights moved together during burn-in; the step size is tuned towards 0.234). Only when `mcmc_ridge_prob > 0`. Near 0 when no sources trade off, which costs nothing. |

The move types run in one chain: at each step a swap-out, swap or ridge move is tried with its probability,
otherwise a local pair move (`local_move_prob`) or a global Dirichlet move. `accept_rate` counts all of them.

Reading them:

- **Acceptance.** The workflow's default `adapt_target_accept` is low (0.01), because
  Dirichlet moves in a sparse simplex are mostly rejected. A low acceptance rate is
  expected and is not a problem in itself. A rate of exactly 0 in a chain, or a large gap
  between `accept_rate_min` and `accept_rate_max`, suggests a chain got stuck.
- **R-hat.** Judge convergence on `rhat_median`. Values close to 1 (below 1.1 is the usual
  working limit) mean the chains agree. `rhat_max` is dominated by sources sitting at the
  simplex corner, where the weight is near zero in every chain and the statistic
  becomes unstable without any real problem. It is `Inf` when chains are frozen at different
  values, which is a real failure (each chain stayed at its own starting solution).
- **ESS.** `ess_min` can be set by a near-zero source and is then pessimistic.
  Look at `ess_median` for the sources that matter, and at the sources with non-negligible
  `p`. As a general rule of thumb, a few hundred effective draws are enough for a stable
  posterior mean; this is a convention, not a threshold tuned for this pipeline.
  With `ess_max_lag: 0` (the default) the ESS follows the autocorrelation until it dies
  out. Fits with the earlier setting (`200` kept draws) cut it off early and could
  overstate the ESS of slowly moving chains many-fold, so ESS values from older fits are
  not comparable.
- **Ridges.** When two or three sources can stand in for each other (their mixture
  reproduces a third), the posterior is a long, flat ridge: the total over the group is
  well determined, the split is not. Signs are a large `se` on several sources at once, a
  low ESS and chains whose means differ along the ridge while `res_norm` is the same. The
  ridge move (`mcmc_ridge_prob`) speeds this up, but chains can still rest at a ridge end
  where one source is at zero, because the sparse prior favours exact zeros. Report the
  group total, or treat the split as uncertain.
- **What to do about poor sampling.** More iterations (`mcmc_iter`), more chains, a longer
  burn-in, or fewer sources. Persistent disagreement between chains with a well-fitted
  residual can mean several nearly equivalent source combinations.
- **Tracing a fit.** For a few targets, `mixmodel_ibd.R --trace_dir DIR` (not exposed in
  the workflow) writes per target: the active-search steps and the source it picked
  (`*.search_steps.tsv.gz`, `*.search_shares.tsv.gz`, `*.search_pick.tsv`), every chain's
  state every 100 steps including burn-in (`*.mcmc_trace.tsv.gz`: log posterior,
  log likelihood, number of active sources, proposal scale, all source weights),
  acceptance per move type per 1000 steps (`*.mcmc_blocks.tsv.gz`), accepted swaps that
  moved weight (`*.mcmc_events.tsv.gz`) and a per-source summary (`*.mcmc_summary.tsv`).
  The fit itself is the same with and without tracing.


## Source R flags

`diagnostics/<prefix>.source_R_flags.tsv`, one row per source.

R is the total IBD an individual emits into the donor panel, averaged over the members of
the source. Because `p` is an IBD share (roughly ancestry times R), a source with a much
lower R than the panel median has its weight deflated, and a much higher R inflated. The
flag is computed from the panel alone, before looking at any fit.

| column | meaning |
|---|---|
| `component`, `n` | Source and number of individuals in it. |
| `R_excl_self` | Mean IBD emitted per individual, excluding sharing inside the source itself (the reported statistic). |
| `R_genomewide` | The same including within-source sharing, for reference. |
| `fold_vs_median` | R divided by the panel median, or its inverse if lower, so always 1 or more. |
| `direction` | `underestimated` (low R, weight deflated) or `overestimated`; `-` if the source is `ok`. |
| `flag` | `ok`, `WARN` at `mixture.r_flag_warn` (2.5×) or more, `SEVERE` at `mixture.r_flag_severe` (10×) or more. |

Reading it:

- The tiers are relative to the panel. Adding donors of one ancestry changes every other
  source's tier without any change in those sources. Do not compare flags between panels.
- The flag gives the direction of a possible scale offset, not its size, and the offset for
  one flagged source can differ between targets. Do not rescale weights by R.
- A flag is not a statement about source quality. A source with the lowest R in a panel
  can still be the only proxy for its ancestry and receive well-supported weights. Its
  ranking of targets can be excellent while its scale is off. Never drop a source only
  because of its R.
- The main use is to know which comparisons are safe. Comparing one target's weight on a
  flagged source with another target's weight on the same source is reasonable. Comparing
  it with the weight on an unflagged source is not.

## Target R risk

`diagnostics/<prefix>.target_R_flags_<scale>.tsv`, one row per target, for every scale with a Bayesian fit; the tiers
below take the scale of the fit whose table is read.

Shows how much of each target's estimate rests on flagged sources. It uses the R-corrected
share `q = (p / R)`, renormalized over the sources, because tiering on the raw `p` would
miss the worst cases (a badly deflated source has a small `p`). Dividing by R over-corrects
as an estimator, so `q_flagged` is an upper bound on what the flagged sources could
contribute. It is a screen, not a corrected proportion.

| column | meaning |
|---|---|
| `p_severe`, `p_warn` | Raw weight on `SEVERE` and `WARN` sources. |
| `q_severe`, `q_warn`, `q_flagged` | The same after the R correction; `q_flagged` is their sum. |
| `top_flagged_source` | Flagged source with the largest corrected share, or `-`. |
| `risk` | `HIGH` if `q_severe >= r_target_high` (0.02); else `MODERATE` if `q_warn >= r_target_moderate` (0.05); else `LOW` if `q_flagged >= r_target_low` (0.01); else `none`. |

A source whose raw weight is below `r_target_pmin` (0.002) cannot raise the tier.

`res_ratio` is the target's `res_norm_ex_self` divided by the median over the targets of the table, and `poor_fit` is
`yes` at `mixture.r_fit_gate` (3) or more. In `target_R_flags_raw.tsv` the tiers change in two ways. The weights are
not divided by R again (`q = p`), and only sources at least `mixture.r_empty_fold` (100) times below the median R count
as flagged (`SEVERE`): under raw, a source with an almost empty palette adds almost nothing to the fitted palette
whatever its weight, so the data do not determine that weight. `HIGH` additionally needs `poor_fit = yes`; a target that
would be `HIGH` with a good fit is `MODERATE`. When the target is well fitted, a weight on such a source can be a real
contribution; when ancestry that no source carries is missing, the misfit lands on that source and the residual is large.
The fit gate separates the two only partly, so many such targets come out `MODERATE`.

Reading it: `HIGH` means a `SEVERE` source could plausibly carry a real contribution that
the raw weights hide, so treat that target's proportions on those sources as a direction only. `none` means the flagged sources do not matter for this target. Most targets
in a panel without extreme-R sources come out as `none`.

## Residual diagnostic

Post-hoc, no refit. It reconstructs the target and source palettes, works on target
**clusters** (using the mean Bayesian weights of each cluster), and asks whether the
unexplained part of the palette looks like a population that is not among the sources.
Its parameters are the `mixture.diag_*` keys.

It is run once per fit scale (`--palette_scale raw|normalized` of `mixmodel_residual_diagnostic.R`, set by the scale in the
file name). The reconstruction is the one of `mixmodel_ibd.R` for that scale: on `raw`, each source is its summed palette divided by
its number of source individuals (counted from the mixture file as the model does), and the prediction of a cluster is rescaled to
sum to 1. For each target the reconstructed residual equals the model's own `res_norm_rmse` (checked on the example to
within 1e-6, the same on the normalized scale). What depends on the scale is everything computed from the residual of the prediction: `res_norm`,
the leftover projected onto unused populations (`miss_pop`, `miss_score`), and from them the `coupling_p_res`, `absorber`,
`poor_fit` and sink columns. What does not depend on it: the strata, the endogamy, the distality and clade confinement of a source
(shape of its normalized profile), the weights themselves, and `disc` (difference of the NNLS and Bayesian weights of the same
scale). The flag thresholds (`miss_score` 0.30, `disc` 0.08, loaded weight 0.15) were set on normalized fits and are applied
unchanged to raw fits.

### `cluster_residuals.tsv`

| column | meaning |
|---|---|
| `pop_id` | Target cluster. |
| `res_norm` | RMSE of the leftover (observed minus predicted) over all donors, including the cluster's own row. Not the same as `res_norm_ex_self` in the model table. |
| `top_source`, `top_p` | Source with the largest mean weight, and that weight. |
| `miss_pop`, `miss_score` | The unused population whose palette correlates best (Pearson r) with the leftover, and that correlation. |
| `stratum` | Stratum the cluster was assigned to (see below). |
| `n_samples`, `endogamy` | Cluster size, and the excess of within-cluster IBD relative to its size (1 is the panel average, above 1 is more inbred). |

`miss_score` is the useful column. A high value (roughly 0.3 or more is where the flags
start to react) means the leftover is structured and resembles a specific unused
population: a candidate missing source. A low value with a large `res_norm` means noise or
drift without an obvious candidate. The `miss_pop` is a lead to check, not proof, because
populations related to the true one score similarly.

### `source_flags.tsv`

Written only when both estimators are run. One row per source.

| column | meaning |
|---|---|
| `distality`, `is_distal` | Mean TVD between the source and the target clusters (weighted by cluster size), and whether it reaches the `mixture.diag_distal_quantile` quantile (default 0.5) of all sources. |
| `n_loaded`, `mean_p_loaded` | Number of target clusters where the source has weight of 0.15 or more, and their mean weight. |
| `mean_res_loaded`, `mean_miss_score` | Mean residual and mean `miss_score` over the loaded clusters. |
| `coupling_p_res` | Correlation, across target clusters, between the source's weight and the cluster residual. |
| `modal_miss_pop` | The `miss_pop` that occurs most often among the loaded clusters. |
| `disc` | Mean absolute difference between the NNLS and Bayesian cluster weights for this source. |
| `sink_strata`, `sink_stratum`, `max_r_res`, `max_r_endog` | From the stratum test below. |
| `n_eff_strata`, `top_stratum`, `top_stratum_share` | Clade confinement, below. |
| `absorber`, `poor_fit`, `sink`, `flag_type` | The flags; `flag_type` is the first that applies in the order absorber, poor_fit, sink. |

`absorber` and `poor_fit` apply to distal sources loaded in at least 3 clusters:

- `absorber`: the residual is not worse where the source is loaded (`coupling_p_res <= 0.05`),
  and either the leftover there is structured (`mean_miss_score >= 0.30`) or the
  estimators disagree (`disc >= 0.08`). The source fits, but it is redundant or standing in
  for something else.
- `poor_fit`: the residual is worse where the source is loaded (`coupling_p_res > 0.05`),
  the leftover is structured (`mean_miss_score >= 0.30`), and the mean residual is above
  the typical cluster. A deep source forced onto ancestry it cannot span.
- `sink`: see the stratum test.

A flag is a prompt to inspect the source, not a verdict. Look at `modal_miss_pop` for what
it may be standing in for, and try adding that population as a source.

### Stratum test: `source_sink_by_stratum.tsv`

A source can be a real ancestry component or an unfitted intercept that absorbs drift,
and the two are indistinguishable across the whole panel: a sink is quiet wherever it
has competition and only acts where the panel has no close source. So the target clusters
are cut into strata (`mixture.diag_sink_strata`, default 12, from the palette geometry),
and within each stratum the source's weight is correlated with the cluster residual
(`r_res`) and with endogamy (`r_endog`).

A source is a `sink` in a stratum when its weight rises with the residual (`r_res` at
`mixture.diag_sink_min_r`, default 0.4), it has non-trivial weight there, the stratum has
enough targets, it is the only source over that bar, and it leads the runner-up by
`diag_sink_min_gap` (0.15). If several sources rise together the stratum contains a badly
fitted sub-block that pulls every distant source at once; that is reported as
`shared_gradient` for the stratum and is not a sink. Correlation with endogamy alone is
not enough (a close source legitimately takes more weight in the more inbred members of
its stratum); it only corroborates (`sink_via` says whether it was misfit alone or
misfit plus drift).

### Clade confinement

`n_eff_strata` is the effective number of strata a source's palette spreads over, with
`top_stratum` and `top_stratum_share`. A deep source that is genuinely ancestral to one
clade shares broadly inside that clade and little outside, giving a low `n_eff_strata`. An
unanchored profile is smeared across many. Low distality with few strata is a deep source
doing real work; many strata suggests an intercept.

## Chromosome hold-out CV

`mixmodel_nnls_normalized.cv.tsv` (`<out>.cv.tsv`), written when `mixture.cv` is set (NNLS fit on normalized palettes only). Fits use the training chromosomes and are
scored on the held-out ones, with source palettes rebuilt from the held-out chromosomes.
This guards against overfitting the weights.

| column | meaning |
|---|---|
| `fold`, `n_chr_train`, `n_chr_test` | Fold and chromosome counts. |
| `cm_test` | Held-out IBD (cM, excluding own cluster) the score rests on. |
| `ll_test` | Held-out multinomial log-likelihood per unit IBD, `sum(y * log(pred))`. Higher is better. The prediction is mixed with the mean training palette at weight 1e-3 so a zero-mass donor cannot give minus infinity. |
| `res_test_ex_self`, `res_train_ex_self` | RMSE on the held-out and training chromosomes. |
| `n_active`, `p_lost_test`, `n_src_zero_test` | Sources with weight above 1e-4; weight on sources with no held-out IBD; number of such sources. |

How to use it:

- Rank models on `ll_test`, as the paired per-target difference between two models on the
  **same folds**. The mean difference is in nats per unit IBD. A positive value favours the
  first model; look at the fraction of targets that improve as well as the mean.
- Do not compare `res_test_ex_self` with `res_train_ex_self` to measure overfitting. A
  held-out block is a small part of the genome and its palette is sparser and noisier, so
  the gap mostly reflects fold size.
- `p_lost_test` above zero means the model puts weight on sources that have no IBD in the
  held-out chromosomes, which happens with very small sources.
- Held-out chromosomes cannot reveal a source that is missing from every chromosome.
  Relatives among the sources share haplotypes across chromosomes, so targets with
  relatives in the source set score optimistically.

## Cluster-quality diagnostics

How well separated are the clusters (or populations) the mixture model works with, seen from two sides: the
clustering distance, and the IBD sharing profiles that become the palettes. Both are silhouettes. The tables sit
beside the cluster table, the TVD matrix and the mixture diagnostics. They are written on request of the config
(`clustering.silhouette`, `aggregation.tvd_silhouette` and `mixture.source_diagnostics`, see
[`CONFIGURATION.md`](CONFIGURATION.md)); nothing in the workflow reads them, and no cutoff is built in. Treat them as
a way of looking at a cluster, not as a filter.

For an individual `i` of group `X` (a cluster or a population), with a dissimilarity `d(i, G)` to a group `G`:

- `a` = `d(i, X)`, with `i` itself left out of `X`;
- `b` = the smallest `d(i, G)` over the groups `G` other than `X` (the *nearest other group*);
- `silhouette` = `(b - a) / max(a, b)`, between -1 and 1. Above 0 the individual is closer to its own group than to
  any other, below 0 it is closer to another group.

The two dissimilarities:

| silhouette | `d(i, G)` | group |
|---|---|---|
| clustering (`clusters_silhouette.tsv`) | mean of the cached clustering distance (`m_d`) from `i` to the members of `G` | cluster of `clusters.tsv` |
| TVD (`ibd_pop_tvd_silhouette.tsv`) | total variation distance between the normalized IBD sharing vector of `i` over the donor populations and the profile of `G`, built as in `tvd_matrix.py` (raw sharing of the members summed, then normalized) | population of the panel |

**Roles.** A `member` defines its group: it enters the group's mean or profile (and is left out of its own group's for
`a`). A `recipient` is scored against the members' groups but never enters any mean or profile, so adding or removing
recipients never changes a member's values. For the clustering silhouette the members are the `cluster_full`
individuals and the recipients the `cluster_min_dist` individuals (assigned to a cluster by the k-NN vote, not part of
its definition); individuals in `unassigned` have no cluster and are not scored. For the TVD silhouette the members are
the samples `tvd_matrix.py` keeps (`donor_recipient`, plus forced-in pops), and the recipients the remaining
`recipient` samples of the panel (the pops with the `_r` suffix in the mixmodel `sample_map`).

**Scorable.** A group with fewer than 3 members has no meaningful mean; its individuals get `NA` and the group is
flagged `not_scorable`. It is still a candidate nearest group for the individuals of other groups. All groups with at
least one member are candidates, whatever their size.

### `clusters_silhouette.tsv`

`<panel dir>/clustering/default.<prefix>.clusters_silhouette.tsv`, one row per individual with a cluster.

| column | meaning |
|---|---|
| `sample_id`, `cluster_label` | Individual and its cluster in `clusters.tsv`. |
| `n_members` | Members of that cluster. |
| `a`, `b` | Mean distance to the other members of the own cluster; smallest mean distance to the members of another cluster. `NA` if the cluster is not scorable. |
| `nearest_cluster` | The cluster that gives `b`. |
| `silhouette` | `(b - a) / max(a, b)`. |
| `role` | `member` or `recipient`. |

### `clusters_quality.tsv`

`<panel dir>/clustering/default.<prefix>.clusters_quality.tsv`, one row per cluster. Statistics over the members only.

| column | meaning |
|---|---|
| `cluster_label`, `n_members` | Cluster and number of members. |
| `n_scored` | Members with a silhouette (0 when not scorable). |
| `mean_silhouette`, `median_silhouette`, `frac_silhouette_gt0` | Mean and median silhouette of the members, and the fraction above 0. |
| `mean_a`, `mean_b` | Mean `a` and `b`. |
| `nearest_cluster_mode`, `frac_nearest_cluster_mode` | The most frequent nearest cluster among the members and the fraction of members that have it (ties: first in alphabetical order). |
| `flag` | `ok`, or `not_scorable` (fewer than 3 members). |
| `n_recipients`, `n_recipients_scored` | Recipients assigned to the cluster, and how many were scored. |
| `recipient_mean_silhouette`, `recipient_frac_silhouette_gt0` | The same statistics over the recipients. |

### `ibd_pop_tvd_silhouette.tsv` and `ibd_pop_tvd_silhouette_summary.tsv`

`<panel dir>/aggregation/tables/<prefix>.ibd_pop_tvd_silhouette.tsv` has one row per member or recipient of the panel,
with the columns of `clusters_silhouette.tsv` where `pop_id` replaces `cluster_label` and `nearest_pop` replaces
`nearest_cluster`; `a` is the TVD to the own population with the individual left out (all members for a recipient), `b`
the smallest TVD to another population. `..._summary.tsv` has one row per population with the columns of
`clusters_quality.tsv` (`pop_id`, `nearest_pop_mode`, `frac_nearest_pop_mode`). An individual that shares no IBD at all
cannot be normalized and is listed with `NA`.

`ibd_pop_indiv_cM.rds` in the same folder is the individual x donor-population sharing matrix (cM, summed over
chromosomes) the scores are built from. It is read by the source diagnostics.

### `ibd_pop_dist_silhouette.tsv` and `ibd_pop_dist_silhouette_summary.tsv`

`<panel dir>/aggregation/tables/<prefix>.ibd_pop_dist_silhouette.tsv` is the clustering-distance silhouette computed on the
**panel's own population labels** (`pop_id` of the panel file) instead of the cluster labels of `clusters.tsv`, for the
whole panel. A curated panel relabels individuals relative to `clusters.tsv` (for example an ancestry anchor split out
of a larger cluster), and this table scores those labels on the same distance matrix. Schema and summary are those of
`ibd_pop_tvd_silhouette.tsv` (`pop_id`, `n_members`, `a`, `b`, `nearest_pop`, `silhouette`, `role`; the summary with
the member and recipient columns and the `not_scorable` flag below 3 members), with `a` and `b` as mean clustering
distances as in `clusters_silhouette.tsv`.

Roles are those of the TVD silhouette: the same panel file and pop options (`include_pops`,
`include_recipient_only_pops`, `exclude_pops`), so the members are the samples that build the population profiles and
the `recipient` samples are scored against the members without entering any mean. An individual that is not in the
distance matrix keeps its row with `NA` (counted in the job log).

It is also written for the generated clustering panel, where `pop_id` is the cluster label, but the two tables can
differ there: `clusters_silhouette.tsv` leaves the `unassigned` individuals out, whereas in the panel file `unassigned`
is a population (a catch-all bin that is also a candidate nearest group) unless `exclude_pops` removes it, and the pop
options apply. For the same labels and options the values equal those of `clusters_silhouette.tsv`.

### `source_diagnostics.tsv`

`<mixture dir>/<set>/diagnostics/<prefix>.source_diagnostics.tsv`, one row per source individual of the mixture set
(`group == source` in `mixture_<set>.tsv`). Both silhouettes are recomputed with the comparison set restricted to the
**source populations** of the set (the populations of its source individuals). Every member of a source population
enters its mean or profile, as it does in the palette of that source; only the source individuals are listed and
scored. The values are therefore relative to the panel of sources and not comparable between mixture sets. A source
individual that is not a member of its population (a panel `recipient`) is scored with role `recipient`.

| column | meaning |
|---|---|
| `sample_id`, `source_pop`, `role` | Source individual, its population, `member` or `recipient`. |
| `n_members` | Members of the source population. |
| `dist_a`, `dist_b`, `dist_nearest`, `dist_silhouette` | Distance silhouette within the source populations (as `clusters_silhouette.tsv`; the population of the panel is the group). `NA` if the individual is not in the distance matrix. |
| `tvd_a`, `tvd_b`, `tvd_nearest`, `tvd_silhouette` | TVD silhouette within the source populations. |

`<prefix>.source_diagnostics_summary.tsv` has one row per source population: `n_members`, `n_source_individuals`,
`flag` (`not_scorable` below 3 members), and for each of `dist_` and `tvd_` the number scored, mean, median and
fraction above 0 of the silhouette, mean `a` and `b`, the most frequent nearest source and its fraction, and the
number and mean silhouette of the scored recipients. No source is selected or dropped on these values.

Reading them:

- A silhouette tells whether a cluster is separable from its neighbours **in this panel**. A low value for a source
  means another source (or cluster) is nearly as close as its own group, which is when the model can trade weight
  between them; it says nothing on its own about whether the source is a good proxy for a target.
- The two silhouettes see different things. The clustering silhouette uses the distance the tree was built on (all
  donor columns, rescaled); the TVD silhouette uses the normalized sharing profile that the palette model uses.
- The mean over a small cluster is noisy (3-5 members). Read `n_members` and `frac_silhouette_gt0` next to the mean.

## Common problems

| symptom | check | likely cause | what to do |
|---|---|---|---|
| Large weight on the most basal or oldest source, with a structured residual | `cluster_residuals` `miss_pop` and `miss_score` | A source is missing; its ancestry lands on the nearest, often the deepest, one | Add the suspected source and see if the residual falls. Judge on the residual, not on the proportion |
| High `res_norm` for big groups, low `res_norm_ex_self` | `self_share`, `endogamy` | Own-cluster row of an endogamous cohort | Compare on `res_norm_ex_self` |
| `rhat_max` very large, `rhat_median` near 1 | `p` of the offending sources | Sources at the simplex corner | Ignore; use `rhat_median` and `ess_median` |
| `rhat_max` is `Inf` | Trace of the chains | Chains frozen at different values | Rerun with more iterations or check the proposal scale |
| Weights differ between NNLS and Bayesian | `disc`, group sums | Collinear sources trading weight | Compare the total over the related group; remove or merge near-duplicate sources |
| A minor component follows sample quality | Correlation of its weight with a per-sample quality metric (coverage, genotype confidence) | Absorbed noise from low-quality samples | Do not report it as ancestry; exclude low-quality sources |
| Weight rises with residual inside a stratum | `source_sink_by_stratum` | Source acting as a sink for drift | Add a closer source for that stratum, or drop the sink |
| Deep source gets near-zero weight | Its palette against the targets | Too little shared IBD to convert into a proportion | Use closer proxies and treat the deep member as a hypothesis |
| `HIGH` in `target_R_flags` | `top_flagged_source` | Target relies on an extreme-R source | Report direction only |
| Proportion changes when a source is added or removed | Sum over related sources | Collinear alternatives | Report the summed component, not each member |

## Checklist for a run

1. Sampler: `rhat_median` near 1 and `ess_median` reasonable for the sources that matter
   (Bayesian).
2. Residuals: compare `res_norm_ex_self` within the panel; look for groups of targets with
   large, structured residuals.
3. Residual diagnostic: look at `miss_pop` for those groups, then at flagged sources and
   any `sink` strata.
4. Source R flags: note which sources are `WARN` or `SEVERE`, and check `target_R_flags` for
   the targets that rely on them.
5. Weights: read them with their `se`, and as sums over groups of related sources.
6. Optional: run the hold-out CV to rank alternative source sets.
7. Change the source set only for a reason you can name, then rerun and check that the
   residual and the flags moved as expected.
