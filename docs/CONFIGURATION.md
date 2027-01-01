# Configuration reference

Workflow configuration is defined in [`config/config.yml`](../config/config.yml) and is read by
[`workflow/Snakefile`](../workflow/Snakefile).
Values are validated at load time: an out-of-range enum or range raises a
`ValueError` before any job runs. The default column is the code fallback used
when a key is omitted, or `(required)`; the shipped `config/config.yml` overrides several of them.

For how to interpret the output columns and diagnostics, see [`DIAGNOSTICS.md`](DIAGNOSTICS.md).

Contents: [Top level](#top-level) · [`ref`](#ref) · [`input_data`](#input_data) ·
[`masking`](#masking) · [`clustering`](#clustering) ·
[`aggregation`](#aggregation) · [colour-map knobs](#colour-map-knobs) ·
[`mixture`](#mixture) · [per-panel model settings](#per-panel-model-settings-panelyml) ·
[auto source selection](#auto-source-selection) ·
[`ibd_window_peaks`](#ibd_window_peaks) · [Enable/disable & derived tags](#enabledisable-flags-and-derived-tags)

---

## Top level

| key | default | type / allowed | controls |
|-----|---------|----------------|----------|
| `prefix` | *(required)* | string | Dataset/run name used verbatim as `PREFIX` in **every** output filename. Keep it filesystem-safe. |
| `tmpdir` | unset | path | If set, every shell command runs with `TMPDIR` exported here (dir created first). Omit to use the system temp dir. |

## `ref`

| key | default | type | controls |
|-----|---------|------|----------|
| `ref.genome` | *(required)* | path | Chromosome-length file (`chrom  length`) passed to `bedtools genomecov` during masking. Must cover every chromosome in `ref.chromosomes`. |
| `ref.chromosomes` | *(required)* | path | Plain list of chromosomes (one per line) → `CHROMS`; fills the `{chrom}` wildcard everywhere. Empty file → error. |
| `ref.marker_file` | `config/n_markers.tsv` | path | Per-chromosome marker counts (`chrom  n`); used as block sizes for the weighted leave-one-chromosome-out jackknife SEs and to balance the folds of `mixture.cv: k<K>`. Fallback for `mixture.marker_file`. |

## `input_data`

| key | default | type | controls |
|-----|---------|------|----------|
| `input_data.ibd` | *(required)* | path template | Per-chromosome precomputed IBD segments; must keep the `{chrom}` wildcard. Column layout consumed: `$1,$2`=sample ids, `$3`=chrom, `$4,$5`=start,end (bp), `$6`=LOD, `$9`=length (cM). |
| `input_data.individuals` | *(required)* | path | Sample sheet (`sample_id, label, group`); also the sample set for the default clustering panel. |

## `masking`

Stage 1 (`ibd_mask.smk`): build a mask over regions of excess IBD coverage.

| key | default | type | controls |
|-----|---------|------|----------|
| `masking.ibd_params.min_l_cm` | `2` | number | Min segment length (cM) counted toward coverage. |
| `masking.ibd_params.max_l_cm` | `16` | number | Max segment length (cM). |
| `masking.ibd_params.min_lod` | `3` | number | Min LOD/score. |
| `masking.ibd_params.ibd_trim` | `0.05` | fraction | Fractional trim of the coverage distribution tails before computing the threshold. |
| `masking.ibd_params.ibd_sd` | `5` | number | Windows above `trimmed_mean + ibd_sd · SD` are flagged as masked. |

## `clustering`

Stage 3 (`cluster_ibd.smk`): hierarchical clustering of individuals. Disable with
`enabled: false` (prunes the whole default panel family).

| key | default | type / allowed | controls |
|-----|---------|----------------|----------|
| `clustering.enabled` | `true` | bool | Master switch for the default (auto-clustering) pipeline. |
| `clustering.clust_method` | `ward.D2` | hclust method | Agglomeration method; part of the output cache tag. |
| `clustering.dist_method` | `cosine` | distance metric | Distance on the IBD feature vectors; part of the cache tag. |
| `clustering.normalize_ibd_vectors` | `false` | bool | L2-normalize each sample's row vector before the distance. |
| `clustering.standardize_features` | `false` | bool | Z-score each feature (centre and scale). Keep this off with cosine distance: centring turns a low row total into a negative offset in every coordinate, so all low-sharing samples point the same way and cluster together regardless of ancestry. Mutually exclusive with `scale_features`. |
| `clustering.scale_features` | `true` (`false` if `standardize_features` is `true`) | bool | Divide each feature by its SD without centring. This up-weights low-variance donor columns, as the z-score does, but avoids the offset. Together with the two keys above it sets the transform tag (`raw`/`norm`/`scale`/`scalenorm`/`zscore`/`zscorenorm`). |
| `clustering.cl_size` | `3` | int | `dynamicTreeCut` minimum cluster size (`minClusterSize`; the package default is 20). Smaller values keep very small groups as clusters, larger values leave more samples unassigned. |
| `clustering.deep_split` | `3` | int (0–4) | `dynamicTreeCut` `deepSplit`: how readily a branch below the cut height is split into separate clusters. 0 splits only clearly bimodal branches, higher values also split off cohesive sub-branches, giving more and smaller clusters at the same height. The `dynamicTreeCut` package default is 1, which the example config uses; the code fallback when the key is omitted is 3. In the example, 1 gives the four populations as four clusters for any cut height from 0.5 to 1.2, while 3 needs a height of 1.5 or more (see [`example/README.md`](../example/README.md)). |
| `clustering.knn` | `7` | int | k for the k-NN majority vote that assigns `cluster_min_dist` samples to a cluster (`1` = single nearest neighbour). |
| `clustering.threads` | `24` | int | Threads for the matrix/distance/clustering rules. |
| `clustering.default_panel` | `default` (fallback) | string | Name of the default panel whose clusters seed aggregation. |
| `clustering.base_height` | *(required)* | number | Coarse (fallback) cut height of the default clustering panel. Required when `clustering.enabled` is true; the workflow raises an error at load time if this or `gate_height` is unset. |
| `clustering.gate_height` | *(required)* | number | Fine cut height, at or below `base_height`. If equal to `base_height` there is no gating and the panel is a plain cut at that height. If lower, the panel combines both cuts (`cluster_h{base}g{gate}_{tag}`): a coarse cluster keeps its `base_height` label unless its median per-sample genome-wide IBD reaches `min_sharing`, in which case its finer subdivision is used. Either way there is one panel, not one per height. |
| `clustering.min_sharing` | `250000` | cM ≥ 0 | Median per-sample genome-wide IBD a coarse cluster needs before its finer subdivision is used. This checks that there is enough data, not that the split is good. Unused when `gate_height == base_height`. |
| `clustering.silhouette` | `true` | bool | Write `clusters_silhouette.tsv` and `clusters_quality.tsv` next to every `clusters.tsv` (rule `cluster_silhouette`), and the same distance silhouette on the population labels of every panel, `ibd_pop_dist_silhouette.tsv` and `ibd_pop_dist_silhouette_summary.tsv` in `aggregation/tables/` (rule `dist_silhouette_default` / `dist_silhouette_custom`; [`DIAGNOSTICS.md`](DIAGNOSTICS.md#cluster-quality-diagnostics)). Both read the cached distance matrix; nothing is recomputed, and nothing downstream reads the tables. `false` removes the rules from the workflow. With `clustering.enabled: false` there is no distance matrix and none of them is scheduled. |

## `aggregation`

Stage 4 (`aggregate_ibd.smk`): per-population IBD sharing + TVD + colour map.

| key | default | type / allowed | controls |
|-----|---------|----------------|----------|
| `aggregation.max_concurrent_ibd_jobs` | unset (no cap); `8` in `config/config.yml` | int ≥ 1 | Cap on concurrent `aggregate_ibd` jobs within one Snakemake run (a Snakemake global resource, enforced with `--cores`). |
| `aggregation.seed` | unset | int | Seed of the random donor subset (`n - 1` of the `n` donors of each population) used for the between-population entries of the palettes. Unset: a new draw per chromosome and per run. Set it for reproducible palettes. |
| `aggregation.tvd_silhouette` | `true` | bool | Write `ibd_pop_tvd_silhouette.tsv` and `ibd_pop_tvd_silhouette_summary.tsv` beside the TVD matrix of every panel with aggregated tables (rule `tvd_silhouette_default` / `tvd_silhouette_custom`, [`DIAGNOSTICS.md`](DIAGNOSTICS.md#cluster-quality-diagnostics)). The rule also writes `ibd_pop_indiv_cM.rds`, the individual sharing matrix read by the source diagnostics. `false` removes the rule, unless `mixture.source_diagnostics` is `true`, which needs its sharing matrix. |
| `aggregation.ibd_params.min_l_cm` | `1` | number | Min segment length (cM) for the masked total-IBD pass (stage 2 `ibd_tot`). |
| `aggregation.ibd_params.max_l_cm` | `16` | number | Max segment length (cM). |
| `aggregation.ibd_params.min_lod` | `3` | number | Min LOD/score. |
| `aggregation.full_cluster_pop_overrides` | `{}` | mapping: panel name → options | Per-panel overrides, keyed by a custom panel's name under `config/panels/` or by `default` for the raw clustering panel. The same options can also be given in `config/panels/<panel>/panel.yml` instead (`config/panels/default/panel.yml` for the default clustering panel); if that file sets any of these options they replace the entry here, the two are not merged. A panel without settings gets none. Options are listed below the table. |
| `aggregation.panels` | `[]` | list of names | Custom panels; each must be a `config/panels/<name>/` directory. Drives custom aggregation, mixture, PCA, and peaks. Omit/empty to use only the default clustering panels. |

Options of `aggregation.full_cluster_pop_overrides` (per panel):

- `include_recipient_only_pops` (bool, default `false`): treat every pop_id with no `donor_recipient` sample as a full cluster. It stays in the TVD matrix (`tvd_matrix.py`), and its `_r` suffix is dropped in the mixmodel sample_map (`make_mix_sample_map.py`), so it appears under its own name in the TVD tree, PCA and mixture plots.
- `include_pops` (list of pop_ids, default `[]`): the same treatment, by name.
- `exclude_pops` (list of pop_ids, default `[]`): applied after the includes. In the TVD matrix these pops are dropped. In the sample_map they are only removed from the include set and their samples are kept (with `_r`), so a catch-all bin is never silently dropped from the mixture model.

The same pop_id can mean different things in different panels. For example, `unassigned` can be a deliberate catch-all of recipients in one curated panel and an ordinary, mostly `donor_recipient` terminal cluster of `cut_tree` in another.

### Colour-map knobs

Used by `make_color_map_mds.R` (`default_color_map` rule) to derive a
perceptually spread colour + shape map from a 3-D embedding of the TVD matrix.

| key | default | type / allowed | controls |
|-----|---------|----------------|----------|
| `aggregation.color_map_embedding` | `tsne3` | `tsne3` \| `mds3` | 3-D embedding of the TVD matrix. `tsne3` fails when there are too few clusters for its perplexity (the four-cluster example uses `mds3`). |
| `aggregation.color_map_mapping` | `radial` | `radial` \| `pca_axes` | How the embedding maps to hue. |
| `aggregation.color_map_shapes` | `[0..19]` | non-empty int list | Plotting shape ids cycled across populations. |
| `aggregation.color_tsne_chroma_min` | `20` | number | Min HCL chroma. |
| `aggregation.color_tsne_chroma_max` | `130` | number | Max HCL chroma (**must exceed** the min). |
| `aggregation.color_tsne_lum_min` | `15` | number | Min HCL luminance. |
| `aggregation.color_tsne_lum_max` | `95` | number | Max HCL luminance (**must exceed** the min). |
| `aggregation.color_tsne_gamma_c` | `0.7` | number > 0 | Chroma gamma. The shipped config uses `0.35`, tuned for `color_tsne_lc_spread: rank`. |
| `aggregation.color_tsne_gamma_l` | `0.8` | number > 0 | Luminance gamma. The shipped config uses `0.6`, tuned for `color_tsne_lc_spread: rank`. |
| `aggregation.color_tsne_hue_scale` | `1.15` | number | Hue scaling factor. |
| `aggregation.color_tsne_hue_rotate` | `25` | degrees | Hue rotation. |
| `aggregation.color_tsne_hue_spread` | `range` | `raw` \| `range` \| `rank` | Hue spreading mode. |
| `aggregation.color_tsne_lc_spread` | `raw` | `raw` \| `rank` | Chroma/luminance spreading mode. With `raw` (min-max), a skewed embedding axis bunches most clusters at the dark, desaturated end and the palette loses its reds and yellows to maroon and olive. |

## `mixture`

Stage 5 (`mixmodel_ibd.smk`): admixture / mixture modelling. Disable with
`enabled: false`. Requires a marker file (`mixture.marker_file` or `ref.marker_file`).

| key | default | type / allowed | controls |
|-----|---------|----------------|----------|
| `mixture.enabled` | `true` | bool | Master switch. |
| `mixture.method` | `nnls` | `nnls` \| `bayesian` \| `both` \| list | Which estimator(s) to run. `both` = NNLS + Bayesian. |
| `mixture.source_diagnostics` | `false` | bool | Write `diagnostics/<prefix>.source_diagnostics.tsv` and `..._summary.tsv` for every mixture set (rule `source_diagnostics_default` / `source_diagnostics_custom`): distance and TVD silhouette of the source individuals, with the comparison restricted to the set's source populations. Needs `clustering.enabled: true` (the cached distance matrix) and pulls in the TVD silhouette rule of the panel. Diagnostic only: no source is selected or dropped on these values. |
| `mixture.threads` | `12` | int | `future` workers per `run_models` job (parallel across targets). |
| `mixture.seed` | `-1` | int | RNG seed for both estimators (the hybrid slot search and the NNLS jackknife resampling are stochastic too). Negative = unseeded. |
| `mixture.r_flag_warn` | `2.5` | number > 1 | Source-level R scale QC. A source whose emitted IBD R differs from the panel median by at least this fold-change is flagged `WARN`. |
| `mixture.r_flag_severe` | `10.0` | number > `r_flag_warn` | Fold-change at which the flag becomes `SEVERE`. |
| `mixture.r_target_pmin` | `0.002` | [0, 1) | Per-target R risk: raw weight below which a flagged source cannot raise a target's tier. Stops a weight close to zero divided by a small R from producing a spurious share. |
| `mixture.r_target_high` | `0.02` | (0, 1] | R-corrected share on `SEVERE` sources at which a target is `HIGH` risk. |
| `mixture.r_target_moderate` | `0.05` | (0, 1] | R-corrected share on `WARN` sources at which a target is `MODERATE` risk. |
| `mixture.r_target_low` | `0.01` | (0, 1] | Total R-corrected share on flagged sources at which a target is `LOW` risk. |
| `mixture.r_fit_gate` | `3` | > 0 | Fit gate of `target_R_flags_<scale>.tsv`: `poor_fit` is `yes` when a target's `res_norm_ex_self` is this many times the median of the targets or more. On the raw scale a `HIGH` risk needs `poor_fit = yes`. |
| `mixture.r_empty_fold` | `100` | > 1 | Raw scale only: a source whose R is this many times below the panel median or more counts as having an almost empty palette and is the only kind flagged in `target_R_flags_raw.tsv` (as `SEVERE`). |
| `mixture.cv` | `none` | `none` \| `evenodd` \| `loco` \| `k<K>` \| `test:<chroms>` | Chromosome hold-out CV for the NNLS fit on normalized palettes only (the config stops with an error if `cv` is set and `nnls` with `normalized` is not among the fits, see `mixture.palette_scale`): `evenodd` fits even and scores odd chromosomes and the reverse, `loco` holds out each chromosome in turn, `k<K>` uses K marker-balanced blocks, `test:1,3-5` holds out the listed chromosomes. Writes `<out>.cv.tsv`; the main table is unchanged. Not applied to Bayesian fits or to the raw NNLS fit; run Bayesian by hand with `--cv evenodd --cv_only 1`. See "Chromosome hold-out CV" below. |
| `mixture.marker_file` | (falls back to `ref.marker_file`) | path | Per-chromosome marker counts (jackknife block sizes, CV fold balancing). |

### Palette scale per estimator (`mixture.palette_scale`)

Each estimator is fitted on `raw` palettes (sources are mean per-individual palettes in cM, the target is fitted up to a free
scale, weights are normalized afterwards), on `normalized` palettes (every palette divided by its total), or on both; see
[`DIAGNOSTICS.md`](DIAGNOSTICS.md#palette-scale). The default is `raw` for both. The key takes two forms:

```yaml
mixture:
  palette_scale: raw                 # a string: every method that is run uses it (here raw; normalized the same way)
```

```yaml
mixture:
  method: both
  palette_scale:                     # a mapping: each value is a string or a list of one or two scales
    nnls: [raw, normalized]          # both scales are fitted
    bayesian: raw
```

A method missing from the mapping gets the default, `raw`. A mapping key for a method that `mixture.method` does not run is
ignored. Every (method, scale) pair is a separate fit with its own files, and the scale is always in the file name:

| per fit | name |
|---|---|
| table | `tables/<prefix>.mixmodel_<method>_<scale>.tsv` (and `.mixmodel_nnls_normalized.cv.tsv` with `cv`) |
| plots | `plots/<prefix>.mixmodel_<method>_<scale>.pdf`, `..._<scale>_grid.pdf`, `..._<scale>.source_legend.pdf` |
| Bayesian diagnostics | `diagnostics/<prefix>.residual_diagnostic_<scale>.cluster_residuals.tsv`, `...source_sink_by_stratum.tsv`, `target_R_flags_<scale>.tsv` |
| both estimators | `diagnostics/<prefix>.residual_diagnostic_<scale>.source_flags.tsv`, only for a scale on which `nnls` and `bayesian` are both fitted |

`diagnostics/<prefix>.source_R_flags.tsv` is not tied to a fit (it uses the palette profiles only) and has no scale. The
default targets (`snakemake` with no target) ask for exactly the configured fits and their diagnostics. `mixture.cv` is
implemented for the NNLS fit on normalized palettes only: with `cv` set, `nnls` must list `normalized` (and `nnls` must be in
`mixture.method`), otherwise the config stops with an error instead of adding or dropping a fit; the raw NNLS fit and the Bayesian
fits ignore `cv`.

**Changed default.** Before this key took a mapping, the default was `normalized` and the files had no scale in the name. To
keep the old estimates set `palette_scale: normalized`; to adopt finished results without refitting see
[Adopting older results](#adopting-results-made-before-the-scale-was-in-the-file-names) below.

### Per-panel model settings (`panel.yml`)

The settings that control how a model is fitted can differ between panels. Put them in a `mixture:` block of
`config/panels/<panel>/panel.yml` (`config/panels/default/panel.yml` for the generated clustering panel); they apply to
every mixture set of that panel and are merged over the global `mixture.*` values key by key, so a panel only lists what
differs:

```yaml
# config/panels/my_panel/panel.yml
mixture:
  palette_scale: {nnls: [raw, normalized], bayesian: raw}   # or a string; replaces the global value as a whole
  mean_active_sources: 3
```

Allowed keys: `palette_scale`, `seed`, `cv`, `two_stage_se`, `genome_length_cm`, the Bayesian sampler settings (`mcmc_iter`,
`burnin`, `thin`, `proposal_scale`, `mcmc_chains`, `adapt_burnin_frac`, `adapt_interval`, `adapt_target_accept`,
`local_move_prob`, `mcmc_swap_prob`, `mcmc_swap_out_prob`, `mcmc_ridge_prob`, `ess_max_lag`) and the active-source settings (`mean_active_sources`, `active_eps`, `hybrid_active_search`,
`max_active_sources`, `active_search_slots`, `active_search_iter`, `active_search_burnin`, `active_search_thin`,
`active_search_jump_prob`, `active_search_init`, `active_search_init_min`). The other `mixture.*` keys (`method`, `threads`, `marker_file`, the R-flag and diagnostic
thresholds, `auto_*`) decide which outputs exist or how they are summarized and stay global; `panel.yml` rejects them.
A panel's `palette_scale` (string or mapping, as above) replaces the global value as a whole: a method missing from the
panel's mapping gets the default `raw`, not the global setting. The target R flags of each fit use the scale of that fit. The same rules apply as for the global keys (for
example `cv` needs `nnls` with `normalized`). The same file also holds the pop options of
`aggregation.full_cluster_pop_overrides`.

### Mixture output tables

`mixmodel/<set>/tables/*.tsv` has one row per target x source. Columns that are not obvious:

| column | meaning |
|---|---|
| `p`, `se` | Mixture weight and its standard error (NNLS: per-chromosome block jackknife; Bayesian: posterior). |
| `res_norm` | Fit residual. **Not comparable between estimators**: Bayesian is an RMSE, NNLS is a plain L2 norm (larger by sqrt of the number of donors). |
| `res_norm_rmse` | The same figure on the RMSE scale for both estimators. |
| `res_norm_ex_self` | RMSE after dropping the target's own-cluster donor row and renormalizing both vectors. Use it to compare fits across targets: a large endogamous cohort has a dominant own-cluster row that inflates `res_norm`. `NA` if the target's cluster is not a donor. |
| `self_share` | Fraction of the target's palette in its own cluster row. |
| `self_is_source` | Whether that cluster is itself a source. If TRUE the model can fit the own-cluster column, so `res_norm_ex_self` measures the fit away from home instead of the part of the palette no source can reach. |
| `rhat_median`, `rhat_max` | Chain convergence. Judge it on `rhat_median` and `ess_*`. `rhat_max` becomes large for sources at the simplex corner (near-zero weight) without indicating a problem, and is `Inf` when chains are frozen at different values. `NA` for NNLS rows. |
| `accept_rate*`, `ess_*`, `active_sources_median`, `selected_sources_n` | Bayesian sampler diagnostics (`NA` for NNLS). |
| `swap_accept_rate`, `swap_out_accept_rate`, `sources_visited_n`, `ridge_accept_rate` | Acceptance of the swap, swap-out and ridge moves, and the number of sources that ever held weight; present when the move is on (see [DIAGNOSTICS.md](DIAGNOSTICS.md#sampler-diagnostics-bayesian-only)). |

**Source R flags** (`diagnostics/<prefix>.source_R_flags.tsv`, one per mixture set, not per fit) mark sources whose total emitted IBD R is far from the panel median. A low R deflates a source's proportions and a high R inflates them. The flag is relative to the panel, is computed before any fit, and is never a reason to drop a source. It gives the direction of a possible scale offset but not its size. See `workflow/scripts/awk/mixmodel_source_r_flags.awk`.

**Target R risk** (`diagnostics/<prefix>.target_R_flags_<scale>.tsv`, one per Bayesian scale) shows, for each target, how much of its estimate rests on sources flagged in `source_R_flags.tsv`. It is computed from the Bayesian table and the source flags, with no extra IBD pass. The tier uses the R-corrected share `q = (p / R)`, renormalized over the sources. It uses this share because a source with a low R has a deflated raw `p`, so tiering on `p` would miss the worst cases. Dividing by R over-corrects as an estimator, so `q_flagged` is an upper bound on what the flagged sources could contribute. It is not a corrected proportion.

| column | meaning |
|---|---|
| `p_severe`, `p_warn` | Raw weight on `SEVERE` and `WARN` sources. |
| `q_severe`, `q_warn`, `q_flagged` | The same after the R correction (`q_flagged` is their sum). |
| `top_flagged_source` | The flagged source with the largest corrected share (`-` if none). |
| `risk` | `HIGH` if `q_severe >= r_target_high`; else `MODERATE` if `q_warn >= r_target_moderate`; else `LOW` if `q_flagged >= r_target_low`; else `none`. |
| `res_ratio`, `poor_fit` | `res_norm_ex_self` over the median of the targets, and `yes` at `mixture.r_fit_gate` or more (`NA` if the table has no residual). |

### Adopting results made before the scale was in the file names

Result directories from earlier versions hold one fit per method without a scale in the name (`...mixmodel_nnls.tsv`), made with the
`palette_scale` of that run (`normalized` unless it was set to `raw`). `workflow/scripts/python/rename_mixmodel_results.py` renames
them to the new names without refitting. It prints the `mv old new` lines and changes nothing unless `--apply` is given; it never
deletes or overwrites a file:

```bash
python3 workflow/scripts/python/rename_mixmodel_results.py results --scale normalized              # dry run
python3 workflow/scripts/python/rename_mixmodel_results.py results --scale normalized --apply      # rename
python3 workflow/scripts/python/rename_mixmodel_results.py results --scale normalized --panel my_panel=raw --apply   # one panel used raw
```

Give the scale the old run used (`--panel NAME=SCALE` for a panel whose `panel.yml` set another one); it cannot be read from the
files. Afterwards set `mixture.palette_scale` to the scale of the renamed fits (for old defaults, `palette_scale: normalized`),
otherwise the workflow requests the default `raw` fits and runs them. Check with `snakemake -n` that no fit is scheduled
that you meant to keep.

### Chromosome hold-out CV (`mixture.cv`)

With `cv` set, the NNLS run (normalized palettes) also writes `<out>.cv.tsv` next to the main table (`--cv_out` overrides the path), with one row per target and fold. Weights are fitted on the training chromosomes and the target's palette is predicted on the held-out chromosomes, using source palettes rebuilt from those chromosomes.

| column | meaning |
|---|---|
| `fold`, `n_chr_train`, `n_chr_test` | Fold name and chromosome counts. |
| `cm_test` | Held-out IBD (cM, excluding own cluster) the score is based on. |
| `ll_test` | **Ranking statistic.** Held-out multinomial log-likelihood per unit IBD (`sum(y * log(pred))`); higher is better. The prediction is mixed with the mean training palette at weight 1e-3 so a zero-mass donor cannot give -Inf. |
| `res_test_ex_self`, `res_train_ex_self` | RMSE on the held-out / training chromosomes. `res_test - res_train` measures fold size, not overfitting. |
| `n_active`, `p_lost_test`, `n_src_zero_test` | Active sources; weight on sources with no held-out IBD; number of such sources. |

Compare models on the same folds, as a paired per-target difference in `ll_test`. Held-out chromosomes cannot reveal a source that is missing from every chromosome. Relatives among the sources share haplotypes on the held-out chromosomes, so targets with such relatives score optimistically.

**Bayesian MCMC** (only used when `method` includes `bayesian`):

| key | default | type | controls |
|-----|---------|------|----------|
| `mixture.mcmc_iter` | `200000` | int | Total MCMC iterations. |
| `mixture.burnin` | `20000` | int | Burn-in iterations. |
| `mixture.thin` | `5` | int | Thinning interval. |
| `mixture.proposal_scale` | `200` | number | Dirichlet proposal concentration. |
| `mixture.n_copies` | `20000` | number | Number of observations the likelihood is multiplied by (`log-likelihood = n_copies * sum(y * log q)`). Fewer copies give a wider posterior and more pull towards the prior; more make the data dominate. Also used by the active-source search. The two-stage SE has its own value (`mixture.genome_length_cm`). |
| `mixture.alpha_prior` | `0.05` | number | Concentration of the symmetric Dirichlet prior on the source weights. Below 1 favours sparse mixtures; `1` is flat; `0.5` was the default before and spreads small weights over many sources (with 30 sources about 19 above 1%, against about 6 at `0.05`). Posterior SDs and convergence (`rhat`) are somewhat worse at the sparse setting; see DIAGNOSTICS.md. |
| `mixture.mcmc_chains` | `1` | int | Number of chains. |
| `mixture.adapt_burnin_frac` | `0.0` | fraction | Fraction of burn-in used for proposal adaptation. |
| `mixture.adapt_interval` | `200` | int | Adaptation update interval. |
| `mixture.adapt_target_accept` | `0.01` | fraction | Target acceptance rate for adaptation. |
| `mixture.local_move_prob` | `1.0` | prob | Probability of a local (vs global) move. |
| `mixture.mcmc_swap_prob` | `0.1` | prob | Share of MCMC steps that exchange the weights of an active source and another selected source (jumps between near-substitutable sources). `0` reproduces fits made before 2026-12-30. |
| `mixture.mcmc_swap_out_prob` | `0.1` | prob | Share of MCMC steps that replace a selected source by one outside the `max_active_sources` picked by the active search, so the selected set is sampled too (with a set-count correction that keeps the prior on the active sources as with a fixed set); only used when a mixture has more sources than that. With it, ESS / R-hat cover every source that was active at some kept sample, and the output gains `swap_out_accept_rate` and `sources_visited_n`. `0` = fixed set. |
| `mixture.mcmc_ridge_prob` | `0.2` | prob | Share of MCMC steps along the directions in which source weights trade off, learned by each chain from the covariance of its weights over burn-in steps 50-75%; the step size adapts to 23.4% acceptance until the end of burn-in and is then fixed. Speeds up chains on ridges of near-substitutable sources; the output gains `ridge_accept_rate`. `0` reproduces fits made before 2027-01-01. |
| `mixture.ess_max_lag` | `0` | int | Autocorrelation lags (kept samples) used for the Bayesian ESS; `0` = all, until the autocorrelation dies out. The earlier `200` overstated the ESS of slowly moving chains. |
| `mixture.mean_active_sources` | `6.0` | number | Prior mean number of active sources. |
| `mixture.two_stage_se` | `false` | bool | Bayesian two-stage SE. `false`: `se` is the posterior SD of the single fit, whose likelihood has a fixed 20000 observations; it is too narrow. `true`: a second fit on the same sources, with `mixture.genome_length_cm` observations, gives the `se`; the weights stay those of the fixed fit. Doubles the Bayesian run time. |
| `mixture.genome_length_cm` | `3500` | number | Length of the genome covered by the IBD data in cM (about 3500 for human autosomes; set it for other species or partial genomes). Used only when `mixture.two_stage_se` is true; it is the number of trials of the likelihood behind the SE, as in SOURCEFIND. |
| `mixture.palette_scale` | `raw` | `raw`, `normalized`, or a mapping `{nnls: ..., bayesian: ...}` of one scale or a list of both | How palettes are scaled before fitting, per estimator; see "Palette scale per estimator" above and the palette scale section of DIAGNOSTICS.md. `raw` is not suitable with single, low-sharing sources. `mixture.cv` needs the NNLS `normalized` fit. |
| `mixture.active_eps` | `1e-4` | number | Threshold below which a source counts as inactive. |
| `mixture.hybrid_active_search` | `1` | 0/1 | Toggle the hybrid active-source search. |
| `mixture.max_active_sources` | `0` | int | Cap on simultaneously active sources (`0` = unlimited). |
| `mixture.active_search_slots` | `200` | int | Candidate slots in the active search. |
| `mixture.active_search_iter` | `10000` | int | Active-search iterations. |
| `mixture.active_search_burnin` | `500` | int | Active-search burn-in. |
| `mixture.active_search_thin` | `10` | int | Active-search thinning. |
| `mixture.active_search_jump_prob` | `0.1` | prob | Active-search jump probability. |
| `mixture.active_search_init` | `nnls` | `random`/`nnls` | Start of the active search: a random set, or each target's full-palette NNLS fit (computed in the Bayesian run), whose sources at or above `active_search_init_min` are always kept. |
| `mixture.active_search_init_min` | `0.01` | number | NNLS weight from which `active_search_init: nnls` keeps a source. |

### Auto source selection

Used when a mixture set is `auto` (`make_default_mixture_from_tvd.R`): pick source
populations from the TVD / neighbour-joining tree.

| key | default | type / allowed | controls |
|-----|---------|----------------|----------|
| `mixture.auto_k_min` | `2` | int ≥ 2 | Min number of source clusters. |
| `mixture.auto_k_max` | `10` | int ≥ `auto_k_min` | Max number of source clusters (`2 ≤ min ≤ max` enforced). |
| `mixture.auto_source_pick_method` | `tree_spread` | `tree_spread` \| `farthest` \| `cluster_medoids` \| `differentiated` \| `differentiated_spread` \| `differentiated_unadmixed` | Source-picking strategy. `differentiated_unadmixed` screens out populations that look like a mixture of other candidates (triangle-inequality slack + greedy convex-mixture residual), then ranks survivors by drift. |
| `mixture.auto_source_broad_k` | `0` | int | Number of broad clades to partition into (`0` = auto). |
| `mixture.auto_source_max_per_broad_clade` | `1` | int ≥ 1 | Max sources per broad clade. |
| `mixture.auto_source_min_tree_dist_quantile` | `0.0` | [0, 1] | Min pairwise tree-distance quantile between chosen sources. |
| `mixture.auto_source_label_prefix_parts` | `0` | int ≥ 0 | Label prefix parts used for dedup. |
| `mixture.auto_source_max_per_label_prefix` | `0` | int ≥ 0 | Max sources sharing a label prefix. |
| `mixture.auto_source_min_cluster_size` | `1` | int ≥ 1 | (differentiated methods) drop tips below this size. |
| `mixture.auto_source_relative_pendant` | `false` | bool | Score pendant length relative to root-to-tip depth. |
| `mixture.auto_source_admix_slack_quantile` | `0.5` | [0, 1] | (`differentiated_unadmixed`) triangle-slack quantile; lower is stricter about calling a population admixed. |
| `mixture.auto_source_drift_weight` | `0.5` | number ≥ 0 | (`differentiated_unadmixed`) weight of drift vs differentiation when ranking survivors. |

### Residual diagnostic

Post-hoc, no re-fit. Runs for every mixture panel whenever `bayesian` is in `mixture.method`, once for each scale with a Bayesian fit (the scale is in the file name, `<prefix>.residual_diagnostic_<scale>.*`), and writes:

- `*.cluster_residuals.tsv`: per target cluster, the leftover after the Bayesian fit and the unused population it most resembles. Bayesian fit only.
- `*.source_sink_by_stratum.tsv`: the per-stratum sink test. Bayesian fit only.
- `*.source_flags.tsv`: per-source flags (`absorber`, `poor_fit`, `sink`). Written only for a scale on which `nnls` and `bayesian` are both fitted, because it reports the NNLS/Bayesian discordance `disc`, which feeds the `absorber` flag.

The source R flags (`*.source_R_flags.tsv`) are scheduled under the same condition (`bayesian` enabled) because they share the profile step, although they use no model output.

| key | default | type | meaning |
|---|---|---|---|
| `mixture.diag_distal_quantile` | `0.5` | [0, 1] | A source must reach this quantile of the distality distribution (mean TVD from the target mass) before the `absorber` / `poor_fit` flags apply. |
| `mixture.diag_sink_strata` | `12` | int ≥ 1 | Number of strata the target clusters are cut into (ward.D2 on the TVD between palette profiles; no metadata region column is used). With too few, a large stratum becomes a catch-all whose foreign sub-blocks misattribute the flag. With too many, each stratum's dominant source starts tracking its internal gradient. |
| `mixture.diag_sink_min_r` | `0.4` | (0, 1] | Correlation with `res_norm`, within a stratum, at which a source counts as a sink: weight that buys down misfit instead of describing ancestry. |
| `mixture.diag_sink_min_n` | `15` | int ≥ 3 | Minimum targets in a stratum before its correlations are trusted. |
| `mixture.diag_sink_min_p` | `0.01` | [0, 1] | Minimum mean weight in the stratum; below this a source has no material influence there. |
| `mixture.diag_sink_min_gap` | `0.15` | [0, 2] | A sink must be the only source over `diag_sink_min_r` in its stratum and lead the runner-up by this margin. Ties mean the stratum contains a badly fitted sub-block that pulls every distant source at once; these are reported as `shared_gradient`. |

Endogamy coupling (`r_endog`, weight against within-cluster IBD enrichment) is reported but is never sufficient alone: a proximate source can legitimately take more weight in the more inbred, less admixed members of its own stratum.

## `ibd_window_peaks`

Stage 7 (`ibd_window_peaks.smk`): genome-window scan for population-specific IBD
peaks. **Disabled by default.**

| key | default | type / allowed | controls |
|-----|---------|----------------|----------|
| `ibd_window_peaks.enabled` | `false` | bool | Master switch. |
| `ibd_window_peaks.window_size` | `100000` | int (bp) | Scan window size; also names outputs (`<kb>kb_<norm_mode>`). |
| `ibd_window_peaks.norm_mode` | `pop_size` | `none` \| `pop_size` | Per-window normalization. |
| `ibd_window_peaks.methods` | `[kl, jsd, chi2, max_mad_z]` | list | Divergence scores for outlier detection. |
| `ibd_window_peaks.tail_prob` | `0.01` | prob | Tail probability for the outlier threshold. |
| `ibd_window_peaks.threshold_scope` | `genome` | string | Scope over which the threshold is computed. |
| `ibd_window_peaks.min_window_total` | `0` | number | Min per-window total to consider. |
| `ibd_window_peaks.min_cluster_n` | `6` | int | Min cluster size to include. |
| `ibd_window_peaks.contrib_top_n` | `5` | int | Top-N contributing populations reported. |
| `ibd_window_peaks.point_size` | `0.8` | number | Plot point size. |
| `ibd_window_peaks.max_concurrent_coverage_jobs` | unset (no cap); `2` in `config/config.yml` | int ≥ 1 | Cap on concurrent coverage jobs within one Snakemake run (a Snakemake global resource, enforced with `--cores`). |
| `ibd_window_peaks.panels` | (falls back to `aggregation.panels`) | list | Custom panels to scan. |
| `ibd_window_peaks.default_panels` | `true` | bool | Also scan the generated clustering panel (when `clustering.enabled` is true). |
| `ibd_window_peaks.min_l_cm` / `min_lod` | (fall back to `aggregation.ibd_params`) | number | Segment filters for the scan. |

---

## Enable/disable flags and derived tags

- Setting `clustering.enabled: false` prunes the entire default panel family;
  only custom panels are built. When `clustering.enabled` is true,
  `base_height` and `gate_height` must both be set (equal = no gating): there
  is exactly one default panel, never zero and never more than one.
- `clustering.silhouette: false` and `aggregation.tvd_silhouette: false` remove the silhouette rules (`cluster_silhouette`, `dist_silhouette_*`, `tvd_silhouette_*`); with both off (and `mixture.source_diagnostics` off) the job list is that of a workflow without these diagnostics.
- `mixture.enabled: false` prunes all mixture outputs; `ibd_window_peaks.enabled:
  false` prunes the peak scan.
- Clustering intermediates are cached under
  `results/cluster_cache/<tag>/`, where the tag is
  `d<dist_method>_n<transform>_m<clust_method>` (e.g.
  `dcosine_nscale_mward_D2`). Changing `dist_method`, the feature transforms,
  or `clust_method` writes to a **new** cache directory instead of overwriting,
  and the generated panel is likewise named `cluster_h<base_height>_<tag>`
  (plain) or `cluster_h<base_height>g<gate_height>_<tag>` (gated).

### Validated enums / ranges (raise `ValueError` at load)

- `mixture.source_diagnostics: true` needs `clustering.enabled: true`
- `aggregation.color_map_embedding` ∈ {`tsne3`, `mds3`}
- `aggregation.color_map_mapping` ∈ {`radial`, `pca_axes`}
- `aggregation.color_tsne_hue_spread` ∈ {`raw`, `range`, `rank`}; `aggregation.color_tsne_lc_spread` ∈ {`raw`, `rank`}
- `aggregation.color_tsne_chroma_max` > `..._chroma_min`; `..._lum_max` > `..._lum_min`
- `aggregation.color_tsne_gamma_c` > 0 and `..._gamma_l` > 0
- `aggregation.color_map_shapes`: non-empty list of integers
- `mixture.method` ∈ {`nnls`, `bayesian`, `both`} (or a list of `nnls`/`bayesian`)
- `mixture.auto_source_pick_method` ∈ {`tree_spread`, `farthest`, `cluster_medoids`, `differentiated`, `differentiated_spread`, `differentiated_unadmixed`}
- `2 ≤ mixture.auto_k_min ≤ mixture.auto_k_max`
- `mixture.auto_source_min_tree_dist_quantile` ∈ [0, 1]
- `mixture.auto_source_max_per_broad_clade` ≥ 1; `..._min_cluster_size` ≥ 1
- `clustering.standardize_features` and `clustering.scale_features` are mutually exclusive
- `mixture.palette_scale`: `raw`, `normalized`, or a mapping whose keys are `nnls`/`bayesian` and whose values are `raw`, `normalized` or a list of one or two distinct such scales; `mixture.cv` needs `normalized` in the `nnls` list (and `nnls` in `mixture.method`); `mixture.genome_length_cm` > 0 when `mixture.two_stage_se` is true
- `clustering.base_height`/`gate_height`: both required whenever `clustering.enabled` is true; both numeric; `gate_height` ≤ `base_height`; `min_sharing` ≥ 0 (checked only when they differ)
- `aggregation.full_cluster_pop_overrides.<panel>` and `config/panels/<panel>/panel.yml`: only the keys `include_recipient_only_pops`, `include_pops`, `exclude_pops` (plus `mixture:` in `panel.yml`); the two lists contain no commas or quotes
- `config/panels/<panel>/panel.yml` `mixture:`: only the per-panel keys listed under "Per-panel model settings"; `palette_scale` as above; `cv` needs `normalized` in the `nnls` list
- `mixture.diag_sink_strata` ≥ 1; `diag_sink_min_r` ∈ (0, 1]; `diag_sink_min_n` ≥ 3; `diag_sink_min_p` ∈ [0, 1]; `diag_sink_min_gap` ∈ [0, 2]
- `ibd_window_peaks.norm_mode` ∈ {`none`, `pop_size`}
