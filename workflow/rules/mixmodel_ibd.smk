def mix_group_file_default(mix_panel, height):
    if mix_panel == "auto":
        return f"{cluster_mix_dir(height)}/panels/mixture_auto.tsv"
    return f"{PANELS_CFG_DIR}/default/mixture_{mix_panel}.tsv"


def cluster_mix_dir(height):
    return f"{PANELS_DIR}/{cluster_panel_name(height)}/mixmodel"

def cluster_agg_dir(height):
    return f"{PANELS_DIR}/{cluster_panel_name(height)}/aggregation"


def panel_mix_dir(panel):
    return f"{PANELS_DIR}/{panel}/mixmodel"


def custom_mix_file(panel, mix_panel):
    return f"{PANELS_CFG_DIR}/{panel}/mixture_{mix_panel}.tsv"


# custom_color_file is defined in pca_ibd.smk (included before this file)


# Every fit is one (method, scale) pair and has its own files: the scale is always part of the
# name (mixmodel_nnls_raw, mixmodel_nnls_normalized, mixmodel_bayesian_raw, ...). Which pairs a
# panel runs comes from mixture.palette_scale (a panel's panel.yml can override it), see mix_fit().
MIX_METHOD_RE = "nnls|bayesian"
MIX_SCALE_RE = "raw|normalized"


def mixmodel_tag(method, scale):
    return f"mixmodel_{method}_{scale}"


def mix_fit_tags(panel):
    """The (method, scale) fits of `panel` ("default" or a custom panel's name), method by method."""
    ps = mix_fit(panel)["palette_scale"]
    return [(m, s) for m in dict.fromkeys(MIX_METHODS) for s in ps[m]]


def mix_diag_scales(panel):
    """Scales with a Bayesian fit: the residual diagnostic and the target R flags run on each."""
    return mix_fit(panel)["palette_scale"].get("bayesian", [])


def mix_both_scales(panel):
    """Scales fitted with both estimators: the NNLS-vs-Bayesian source flags exist only there."""
    ps = mix_fit(panel)["palette_scale"]
    return [s for s in ps.get("bayesian", []) if s in ps.get("nnls", [])]


# Residual diagnostic. cluster_residuals, source_sink_by_stratum and the target R flags use the
# Bayesian fit only, so they are wired for every scale with a Bayesian fit. The source flags
# also report the NNLS/Bayesian discordance, so they are wired only for the scales on which
# both estimators are fitted.
MIX_DIAG_ENABLED = (
    MIX_ENABLED and bool(MIX_MARKER_FILE) and "bayesian" in set(MIX_METHODS)
)


def mix_diag_prefix(mix_dir, mix_panel, scale):
    return f"{mix_dir}/{mix_panel}/diagnostics/{PREFIX}.residual_diagnostic_{scale}"


def mixmodel_extra_args(method, scale, panel):
    """mixmodel_ibd.R options for the fit `method` on palette scale `scale` on `panel`
    ("default" or a custom panel's name)."""
    f = mix_fit(panel)
    args = f"--method {method}"
    args += f" --palette_scale {scale}"
    if f["seed"] >= 0:
        args += f" --seed {f['seed']}"
    # chromosome hold-out CV exists for the NNLS fit on normalized palettes only
    if method == "nnls" and scale == "normalized" and f["cv"] != "none":
        args += f" --cv {f['cv']}"
    if method == "bayesian":
        args += (
            f" --mcmc_iter {f['mcmc_iter']}"
            f" --burnin {f['burnin']}"
            f" --thin {f['thin']}"
            f" --proposal_scale {f['proposal_scale']}"
            f" --alpha_prior {f['alpha_prior']}"
            f" --n_copies {f['n_copies']}"
            f" --mcmc_chains {f['mcmc_chains']}"
            f" --adapt_burnin_frac {f['adapt_burnin_frac']}"
            f" --adapt_interval {f['adapt_interval']}"
            f" --adapt_target_accept {f['adapt_target_accept']}"
            f" --local_move_prob {f['local_move_prob']}"
            f" --mcmc_swap_prob {f['mcmc_swap_prob']}"
            f" --mcmc_swap_out_prob {f['mcmc_swap_out_prob']}"
            f" --mcmc_ridge_prob {f['mcmc_ridge_prob']}"
            f" --ess_max_lag {f['ess_max_lag']}"
            f" --mean_active_sources {f['mean_active_sources']}"
            f" --active_eps {f['active_eps']}"
            f" --hybrid_active_search {f['hybrid_active_search']}"
            f" --se_genome_length_cm {f['se_genome_length_cm']}"
            f" --max_active_sources {f['max_active_sources']}"
            f" --active_search_slots {f['active_search_slots']}"
            f" --active_search_iter {f['active_search_iter']}"
            f" --active_search_init {f['active_search_init']}"
            f" --active_search_init_min {f['active_search_init_min']}"
            f" --active_search_burnin {f['active_search_burnin']}"
            f" --active_search_thin {f['active_search_thin']}"
            f" --active_search_jump_prob {f['active_search_jump_prob']}"
        )
    return args


MIXMODEL_OUTPUTS = []
if MIX_ENABLED and MIX_MARKER_FILE:
    MIX_SAMPLE_MAPS = []
    if ENABLE_DEFAULT_PIPELINE:
        MIX_SAMPLE_MAPS += expand(
            f"{cluster_mix_dir('{height}')}/sample_map.tsv",
            height=CLUSTER_HEIGHTS,
        )
    for _panel in CUSTOM_PANELS:
        MIX_SAMPLE_MAPS.append(
            f"{panel_mix_dir(_panel)}/sample_map.tsv"
        )

    # (mix dir, mix set, panel whose settings apply) of every set that gets fitted
    _MIX_RUNS = []
    if ENABLE_DEFAULT_PIPELINE and DEFAULT_MIX_PANELS:
        _MIX_RUNS += [
            (cluster_mix_dir(h), mp, "default")
            for h in CLUSTER_HEIGHTS
            for mp in DEFAULT_MIX_PANELS
        ]
    _MIX_RUNS_CUSTOM = [
        (panel_mix_dir(_panel), _mix, _panel)
        for _panel, _sets in CUSTOM_MIX_PANELS.items()
        for _mix in _sets
    ]

    MIXMODEL_TABLES = [
        f"{d}/{mp}/tables/{PREFIX}.{mixmodel_tag(m, s)}.tsv"
        for d, mp, panel in _MIX_RUNS + _MIX_RUNS_CUSTOM
        for m, s in mix_fit_tags(panel)
    ]

    MIXMODEL_PLOTS = [
        f"{d}/{mp}/plots/{PREFIX}.{mixmodel_tag(m, s)}{suffix}.pdf"
        for d, mp, panel in _MIX_RUNS
        + [r for r in _MIX_RUNS_CUSTOM if r[2] in CUSTOM_PANELS_WITH_COLOR]
        for m, s in mix_fit_tags(panel)
        for suffix in ("", "_grid", ".source_legend")
    ]

    MIXMODEL_DIAG = []
    if MIX_DIAG_ENABLED:
        for d, mp, panel in _MIX_RUNS + _MIX_RUNS_CUSTOM:
            _dd = f"{d}/{mp}/diagnostics"
            for s in mix_diag_scales(panel):
                for k in ("cluster_residuals", "source_sink_by_stratum"):
                    MIXMODEL_DIAG.append(f"{_dd}/{PREFIX}.residual_diagnostic_{s}.{k}.tsv")
                # per-target risk tiers from the source flags and the Bayesian table
                MIXMODEL_DIAG.append(f"{_dd}/{PREFIX}.target_R_flags_{s}.tsv")
            for s in mix_both_scales(panel):
                MIXMODEL_DIAG.append(f"{_dd}/{PREFIX}.residual_diagnostic_{s}.source_flags.tsv")
            # source-level R scale flag: derived from the profiles alone (no fit, so no scale)
            MIXMODEL_DIAG.append(f"{_dd}/{PREFIX}.source_R_flags.tsv")

    # panel-relative source diagnostics (mixture.source_diagnostics, off by default)
    MIXMODEL_SOURCE_DIAG = []
    if SOURCE_DIAGNOSTICS:
        _sd = ("source_diagnostics", "source_diagnostics_summary")
        if ENABLE_DEFAULT_PIPELINE and DEFAULT_MIX_PANELS:
            for _s in _sd:
                MIXMODEL_SOURCE_DIAG += expand(
                    f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/{PREFIX}.{_s}.tsv",
                    height=CLUSTER_HEIGHTS,
                    mix_panel=DEFAULT_MIX_PANELS,
                )
        for _panel, _sets in CUSTOM_MIX_PANELS.items():
            for _mix in _sets:
                for _s in _sd:
                    MIXMODEL_SOURCE_DIAG.append(
                        f"{panel_mix_dir(_panel)}/{_mix}/diagnostics/{PREFIX}.{_s}.tsv"
                    )

    MIXMODEL_OUTPUTS = (
        MIX_SAMPLE_MAPS + MIXMODEL_TABLES + MIXMODEL_PLOTS + MIXMODEL_DIAG
        + MIXMODEL_SOURCE_DIAG
    )


if MIX_MARKER_FILE and ENABLE_DEFAULT_PIPELINE:
    rule make_mix_sample_map_default:
        input:
            panel=f"{cluster_agg_dir('{height}')}/panels/default.tsv"
        output:
            f"{cluster_mix_dir('{height}')}/sample_map.tsv"
        params:
            # "default": see the note above full_cluster_pop_flags() in the Snakefile --
            # the raw clustering panel is a different pop_id namespace from any
            # custom panel and must not share its overrides.
            pop_flags=full_cluster_pop_flags("default"),
        priority:
            70
        shell:
            """
            mkdir -p $(dirname {output})
            python3 workflow/scripts/python/make_mix_sample_map.py \
            -i {input.panel} {params.pop_flags} -o {output}
            """

if MIX_MARKER_FILE and CUSTOM_PANELS:
    rule make_mix_sample_map_custom:
        wildcard_constraints:
            agg_panel="|".join(CUSTOM_PANELS)
        input:
            panel=lambda wc: f"{PANELS_CFG_DIR}/{wc.agg_panel}/aggregate.tsv",
        output:
            f"{panel_mix_dir('{agg_panel}')}/sample_map.tsv"
        params:
            pop_flags=lambda wc: full_cluster_pop_flags(wc.agg_panel),
        priority:
            70
        shell:
            """
            mkdir -p {PANELS_DIR}/{wildcards.agg_panel}/mixmodel
            python3 workflow/scripts/python/make_mix_sample_map.py \
            -i {input.panel} {params.pop_flags} -o {output}
            """

if MIX_ENABLED and MIX_MARKER_FILE and ENABLE_DEFAULT_PIPELINE:
    rule run_models_default:
        wildcard_constraints:
            mix_method=MIX_METHOD_RE,
            mix_scale=MIX_SCALE_RE,
        input:
            ibd_files=lambda wc: expand(
                f"{cluster_agg_dir('{height}')}/tables/{{chrom}}.{PREFIX}.ibd_pop.tsv.gz",
                height=wc.height,
                chrom=CHROMS,
            ),
            sample_file=f"{cluster_mix_dir('{height}')}/sample_map.tsv",
            individuals=INDIVIDUALS,
            marker_file=MIX_MARKER_FILE,
            group_file=lambda wc: mix_group_file_default(wc.mix_panel, wc.height),
        output:
            f"{cluster_mix_dir('{height}')}/{{mix_panel}}/tables/{PREFIX}.mixmodel_{{mix_method}}_{{mix_scale}}.tsv"
        threads:
            MIX_THREADS
        priority:
            90
        params:
            extra_args=lambda wc: mixmodel_extra_args(wc.mix_method, wc.mix_scale, "default")
        shell:
            """
            mkdir -p $(dirname {output})
            Rscript workflow/scripts/r/mixmodel_ibd.R -g {input.group_file} -s {input.sample_file} -i {input.individuals} -l {input.marker_file} -o {output} -t {threads} {params.extra_args} {input.ibd_files}
            """

if MIX_ENABLED and MIX_MARKER_FILE and CUSTOM_PANELS:
    rule run_models_custom:
        wildcard_constraints:
            agg_panel="|".join(CUSTOM_PANELS),
            mix_panel="|".join(CUSTOM_MIX_ALL) if CUSTOM_MIX_ALL else ".*",
            mix_method=MIX_METHOD_RE,
            mix_scale=MIX_SCALE_RE,
        input:
            ibd_files=lambda wc: expand(
                f"{PANELS_DIR}/{{agg_panel}}/aggregation/tables/{{chrom}}.{PREFIX}.ibd_pop.tsv.gz",
                agg_panel=wc.agg_panel,
                chrom=CHROMS,
            ),
            sample_file=f"{panel_mix_dir('{agg_panel}')}/sample_map.tsv",
            individuals=INDIVIDUALS,
            marker_file=MIX_MARKER_FILE,
            group_file=lambda wc: custom_mix_file(wc.agg_panel, wc.mix_panel),
        output:
            f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/tables/{PREFIX}.mixmodel_{{mix_method}}_{{mix_scale}}.tsv"
        threads:
            MIX_THREADS
        ## Memory has to be set here rather than in profiles/slurm because it
        ## depends on mix_method, and --set-resources expressions are evaluated
        ## with only {input, attempt, threads} in scope (snakemake/resources.py
        ## :530) -- a `wildcards` reference there raises NameError, which that
        ## code SWALLOWS, silently assigning the expression string as the value.
        ##
        ## nnls needs more memory than bayesian: the jackknife resamples over one
        ## leave-one-chromosome-out matrix per chromosome and holds them alongside
        ## the genome-wide ones. The peak is the IBD read at startup, which is
        ## single-threaded and does not shrink with `threads`. The figures below
        ## are for panels with thousands of targets; a small panel needs far less.
        ## They are multiplied by the attempt number on retry.
        resources:
            mem_mb=lambda wc, attempt: (144000 if wc.mix_method == "nnls" else 80000) * attempt,
            ## Walltime (minutes) per attempt; retries multiply it by the attempt number.
            runtime=lambda wc, attempt: 1800 * attempt,
        priority:
            90
        params:
            extra_args=lambda wc: mixmodel_extra_args(wc.mix_method, wc.mix_scale, wc.agg_panel)
        shell:
            """
            mkdir -p {PANELS_DIR}/{wildcards.agg_panel}/mixmodel/{wildcards.mix_panel}/tables
            Rscript workflow/scripts/r/mixmodel_ibd.R -g {input.group_file} -s {input.sample_file} -i {input.individuals} -l {input.marker_file} -o {output} -t {threads} {params.extra_args} {input.ibd_files}
            """

if MIX_ENABLED and MIX_MARKER_FILE and ENABLE_DEFAULT_PIPELINE:
    rule make_default_mixture_auto:
        input:
            tvd=f"{cluster_agg_dir('{height}')}/tables/{PREFIX}.ibd_pop_tvd.tsv",
            sample_file=f"{cluster_mix_dir('{height}')}/sample_map.tsv",
        output:
            mix=f"{cluster_mix_dir('{height}')}/panels/mixture_auto.tsv",
        params:
            k_min=MIX_AUTO_K_MIN,
            k_max=MIX_AUTO_K_MAX,
            source_pick_method=MIX_AUTO_SOURCE_PICK_METHOD,
            source_broad_k=MIX_AUTO_SOURCE_BROAD_K,
            source_max_per_broad_clade=MIX_AUTO_SOURCE_MAX_PER_BROAD_CLADE,
            source_min_tree_dist_quantile=MIX_AUTO_SOURCE_MIN_TREE_DIST_QUANTILE,
            source_label_prefix_parts=MIX_AUTO_SOURCE_LABEL_PREFIX_PARTS,
            source_max_per_label_prefix=MIX_AUTO_SOURCE_MAX_PER_LABEL_PREFIX,
            source_min_cluster_size=MIX_AUTO_SOURCE_MIN_CLUSTER_SIZE,
            source_relative_pendant=MIX_AUTO_SOURCE_RELATIVE_PENDANT,
            source_admix_slack_quantile=MIX_AUTO_SOURCE_ADMIX_SLACK_QUANTILE,
            source_drift_weight=MIX_AUTO_SOURCE_DRIFT_WEIGHT,
        priority:
            85
        shell:
            """
            mkdir -p $(dirname {output.mix})
            Rscript workflow/scripts/r/make_default_mixture_from_tvd.R -i {input.tvd} -s {input.sample_file} \
              --k_min {params.k_min} --k_max {params.k_max} --source_pick_method {params.source_pick_method} \
              --source_broad_k {params.source_broad_k} --source_max_per_broad_clade {params.source_max_per_broad_clade} \
              --source_min_tree_dist_quantile {params.source_min_tree_dist_quantile} \
              --source_label_prefix_parts {params.source_label_prefix_parts} --source_max_per_label_prefix {params.source_max_per_label_prefix} \
              --source_min_cluster_size {params.source_min_cluster_size} {params.source_relative_pendant} \
              --source_admix_slack_quantile {params.source_admix_slack_quantile} \
              --source_drift_weight {params.source_drift_weight} \
              -o {output.mix}
            """

if MIX_ENABLED and MIX_MARKER_FILE and ENABLE_DEFAULT_PIPELINE:
    rule plot_models_default:
        wildcard_constraints:
            mix_method=MIX_METHOD_RE,
            mix_scale=MIX_SCALE_RE,
        input:
            model=(
                f"{cluster_mix_dir('{height}')}/{{mix_panel}}/tables/{PREFIX}.mixmodel_{{mix_method}}_{{mix_scale}}.tsv"
            ),
            sample_file=f"{cluster_mix_dir('{height}')}/sample_map.tsv",
            color_file=(
                f"{cluster_agg_dir('{height}')}/panels/default_color_map.tsv"
            ),
        output:
            f"{cluster_mix_dir('{height}')}/{{mix_panel}}/plots/{PREFIX}.mixmodel_{{mix_method}}_{{mix_scale}}.pdf"
        priority:
            60
        shell:
            """
            mkdir -p $(dirname {output})
            Rscript workflow/scripts/r/plot_mixmodel.R -i {input.model} -s {input.sample_file} -c {input.color_file} -o {output}
            """

if MIX_ENABLED and MIX_MARKER_FILE and ENABLE_DEFAULT_PIPELINE:
    rule plot_models_grid_default:
        wildcard_constraints:
            mix_method=MIX_METHOD_RE,
            mix_scale=MIX_SCALE_RE,
        input:
            model=(
                f"{cluster_mix_dir('{height}')}/{{mix_panel}}/tables/{PREFIX}.mixmodel_{{mix_method}}_{{mix_scale}}.tsv"
            ),
            sample_file=f"{cluster_mix_dir('{height}')}/sample_map.tsv",
            color_file=(
                f"{cluster_agg_dir('{height}')}/panels/default_color_map.tsv"
            ),
        output:
            f"{cluster_mix_dir('{height}')}/{{mix_panel}}/plots/{PREFIX}.mixmodel_{{mix_method}}_{{mix_scale}}_grid.pdf"
        priority:
            60
        shell:
            """
            mkdir -p $(dirname {output})
            Rscript workflow/scripts/r/plot_mixmodel.R -i {input.model} -s {input.sample_file} -c {input.color_file} -o {output} --source_grid
            """

if MIX_ENABLED and MIX_MARKER_FILE and ENABLE_DEFAULT_PIPELINE:
    rule plot_source_legend_default:
        wildcard_constraints:
            mix_method=MIX_METHOD_RE,
            mix_scale=MIX_SCALE_RE,
        input:
            model=(
                f"{cluster_mix_dir('{height}')}/{{mix_panel}}/tables/{PREFIX}.mixmodel_{{mix_method}}_{{mix_scale}}.tsv"
            ),
            color_file=(
                f"{cluster_agg_dir('{height}')}/panels/default_color_map.tsv"
            ),
        output:
            f"{cluster_mix_dir('{height}')}/{{mix_panel}}/plots/{PREFIX}.mixmodel_{{mix_method}}_{{mix_scale}}.source_legend.pdf"
        priority:
            60
        shell:
            """
            mkdir -p $(dirname {output})
            Rscript workflow/scripts/r/plot_source_legend.R -i {input.model} -c {input.color_file} -o {output}
            """

if MIX_ENABLED and MIX_MARKER_FILE and CUSTOM_PANELS_WITH_COLOR:
    rule plot_models_custom:
        wildcard_constraints:
            agg_panel="|".join(CUSTOM_PANELS_WITH_COLOR),
            mix_panel="|".join(CUSTOM_MIX_ALL) if CUSTOM_MIX_ALL else ".*",
            mix_method=MIX_METHOD_RE,
            mix_scale=MIX_SCALE_RE,
        input:
            model=(
                f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/tables/{PREFIX}.mixmodel_{{mix_method}}_{{mix_scale}}.tsv"
            ),
            sample_file=f"{panel_mix_dir('{agg_panel}')}/sample_map.tsv",
            color_file=lambda wc: custom_color_file(wc.agg_panel),
        output:
            f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/plots/{PREFIX}.mixmodel_{{mix_method}}_{{mix_scale}}.pdf"
        priority:
            60
        shell:
            """
            mkdir -p {PANELS_DIR}/{wildcards.agg_panel}/mixmodel/{wildcards.mix_panel}/plots
            Rscript workflow/scripts/r/plot_mixmodel.R -i {input.model} -s {input.sample_file} -c {input.color_file} -o {output}
            """

    rule plot_models_grid_custom:
        wildcard_constraints:
            agg_panel="|".join(CUSTOM_PANELS_WITH_COLOR),
            mix_panel="|".join(CUSTOM_MIX_ALL) if CUSTOM_MIX_ALL else ".*",
            mix_method=MIX_METHOD_RE,
            mix_scale=MIX_SCALE_RE,
        input:
            model=(
                f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/tables/{PREFIX}.mixmodel_{{mix_method}}_{{mix_scale}}.tsv"
            ),
            sample_file=f"{panel_mix_dir('{agg_panel}')}/sample_map.tsv",
            color_file=lambda wc: custom_color_file(wc.agg_panel),
        output:
            f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/plots/{PREFIX}.mixmodel_{{mix_method}}_{{mix_scale}}_grid.pdf"
        priority:
            60
        shell:
            """
            mkdir -p {PANELS_DIR}/{wildcards.agg_panel}/mixmodel/{wildcards.mix_panel}/plots
            Rscript workflow/scripts/r/plot_mixmodel.R -i {input.model} -s {input.sample_file} -c {input.color_file} -o {output} --source_grid
            """

    rule plot_source_legend_custom:
        wildcard_constraints:
            agg_panel="|".join(CUSTOM_PANELS_WITH_COLOR),
            mix_panel="|".join(CUSTOM_MIX_ALL) if CUSTOM_MIX_ALL else ".*",
            mix_method=MIX_METHOD_RE,
            mix_scale=MIX_SCALE_RE,
        input:
            model=(
                f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/tables/{PREFIX}.mixmodel_{{mix_method}}_{{mix_scale}}.tsv"
            ),
            color_file=lambda wc: custom_color_file(wc.agg_panel),
        output:
            f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/plots/{PREFIX}.mixmodel_{{mix_method}}_{{mix_scale}}.source_legend.pdf"
        priority:
            60
        shell:
            """
            mkdir -p {PANELS_DIR}/{wildcards.agg_panel}/mixmodel/{wildcards.mix_panel}/plots
            Rscript workflow/scripts/r/plot_source_legend.R -i {input.model} -c {input.color_file} -o {output}
            """


## ==========================================================================
## residual diagnostic: flag deep sources behaving as bad proxies (absorber /
## poor_fit) and name the population each is standing in for. Post-hoc on the
## existing nnls + bayesian model outputs; no model re-fit. A streaming awk pass
## over the panel's ibd_pop tables builds the genome-total palette / source /
## validation profiles, then the R script reconstructs residuals and projects
## the unexplained sharing onto every unused population.

if MIX_DIAG_ENABLED and CUSTOM_PANELS:
    rule mixmodel_residual_profiles_custom:
        wildcard_constraints:
            agg_panel="|".join(CUSTOM_PANELS),
            mix_panel="|".join(CUSTOM_MIX_ALL) if CUSTOM_MIX_ALL else ".*",
        input:
            ibd_files=lambda wc: expand(
                f"{PANELS_DIR}/{{agg_panel}}/aggregation/tables/{{chrom}}.{PREFIX}.ibd_pop.tsv.gz",
                agg_panel=wc.agg_panel,
                chrom=CHROMS,
            ),
            group_file=lambda wc: custom_mix_file(wc.agg_panel, wc.mix_panel),
        output:
            palette=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/pop_prof.tsv",
            src=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/src_prof.tsv",
            val=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/val_prof.tsv",
            valids=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/val.ids",
            srcn=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/src_n.tsv",
        priority:
            55
        shell:
            """
            d=$(dirname {output.palette})
            mkdir -p "$d"
            awk -F'\\t' 'NR>1 && $2=="source"{{print $1}}' {input.group_file} > "$d/src.ids"
            awk -F'\\t' 'NR>1 && $2=="target"{{print $1}}' {input.group_file} | head -3 > {output.valids}
            zcat {input.ibd_files} | gawk -v SRCF="$d/src.ids" -v VALF={output.valids} \
              -v POPF={output.palette} -v SRCPF={output.src} -v VALPF={output.val} \
              -v SRCNF={output.srcn} \
              -f workflow/scripts/awk/ibd_residual_profiles.awk
            """

    rule mixmodel_source_r_flags_custom:
        # Source-level R QC flag. Reads only the profiles written by
        # mixmodel_residual_profiles_custom, so it costs no IBD pass and cannot
        # affect any fit. See workflow/scripts/awk/mixmodel_source_r_flags.awk for
        # what a tier does and does not mean.
        wildcard_constraints:
            agg_panel="|".join(CUSTOM_PANELS),
            mix_panel="|".join(CUSTOM_MIX_ALL) if CUSTOM_MIX_ALL else ".*",
        input:
            src=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/src_prof.tsv",
            srcn=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/src_n.tsv",
        output:
            flags=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/{PREFIX}.source_R_flags.tsv",
        params:
            panel=lambda wc: f"{wc.agg_panel}/{wc.mix_panel}",
            warn=MIX_R_FLAG_WARN,
            severe=MIX_R_FLAG_SEVERE,
        priority:
            55
        shell:
            """
            gawk -v NF_FILE={input.srcn} -v PANEL={params.panel} \
              -v WARN={params.warn} -v SEVERE={params.severe} \
              -f workflow/scripts/awk/mixmodel_source_r_flags.awk {input.src} > {output.flags}
            """

    rule mixmodel_target_r_flags_custom:
        # Per-target risk tiers: how much of each target's estimate rests on sources
        # flagged by mixmodel_source_r_flags_custom. Reads two finished tables, no IBD pass.
        # One table per Bayesian scale: the raw tiers differ from the normalized ones.
        wildcard_constraints:
            agg_panel="|".join(CUSTOM_PANELS),
            mix_panel="|".join(CUSTOM_MIX_ALL) if CUSTOM_MIX_ALL else ".*",
            mix_scale=MIX_SCALE_RE,
        input:
            flags=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/{PREFIX}.source_R_flags.tsv",
            bayesian=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/tables/{PREFIX}.mixmodel_bayesian_{{mix_scale}}.tsv",
        output:
            risk=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/{PREFIX}.target_R_flags_{{mix_scale}}.tsv",
        params:
            pscale=lambda wc: wc.mix_scale,
            gate=MIX_R_FIT_GATE,
            empty=MIX_R_EMPTY_FOLD,
            pmin=MIX_R_TARGET_PMIN,
            high=MIX_R_TARGET_HIGH,
            moderate=MIX_R_TARGET_MODERATE,
            low=MIX_R_TARGET_LOW,
        priority:
            55
        shell:
            """
            gawk -v fQC={input.flags} -v PSCALE={params.pscale} -v GATE={params.gate} -v EMPTY={params.empty} -v PMIN={params.pmin} -v HIGH={params.high} \
              -v MODERATE={params.moderate} -v LOW={params.low} \
              -f workflow/scripts/awk/mixmodel_target_r_flags.awk {input.flags} {input.bayesian} > {output.risk}
            """

    rule mixmodel_residual_diagnostic_custom:
        # Bayesian-only outputs, one set per Bayesian scale.
        wildcard_constraints:
            agg_panel="|".join(CUSTOM_PANELS),
            mix_panel="|".join(CUSTOM_MIX_ALL) if CUSTOM_MIX_ALL else ".*",
            mix_scale=MIX_SCALE_RE,
        input:
            palette=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/pop_prof.tsv",
            src=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/src_prof.tsv",
            val=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/val_prof.tsv",
            valids=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/val.ids",
            sample_file=f"{panel_mix_dir('{agg_panel}')}/sample_map.tsv",
            group_file=lambda wc: custom_mix_file(wc.agg_panel, wc.mix_panel),
            bayesian=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/tables/{PREFIX}.mixmodel_bayesian_{{mix_scale}}.tsv",
        output:
            resid=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/{PREFIX}.residual_diagnostic_{{mix_scale}}.cluster_residuals.tsv",
            sink=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/{PREFIX}.residual_diagnostic_{{mix_scale}}.source_sink_by_stratum.tsv",
        params:
            prefix=lambda wc: mix_diag_prefix(panel_mix_dir(wc.agg_panel), wc.mix_panel, wc.mix_scale),
            distal_q=MIX_DIAG_DISTAL_QUANTILE,
            sink_strata=MIX_DIAG_SINK_STRATA,
            sink_min_r=MIX_DIAG_SINK_MIN_R,
            sink_min_n=MIX_DIAG_SINK_MIN_N,
            sink_min_p=MIX_DIAG_SINK_MIN_P,
            sink_min_gap=MIX_DIAG_SINK_MIN_GAP,
        priority:
            55
        shell:
            """
            Rscript workflow/scripts/r/mixmodel_residual_diagnostic.R \
              {input.palette} {input.src} {input.val} {input.sample_file} \
              - {input.bayesian} {input.valids} {params.prefix} {params.distal_q} \
              {params.sink_strata} {params.sink_min_r} {params.sink_min_n} \
              {params.sink_min_p} {params.sink_min_gap} \
              --palette_scale {wildcards.mix_scale} --group_file {input.group_file}
            """

    rule mixmodel_source_flags_custom:
        # NNLS-vs-Bayesian source flags: only for a scale fitted with both estimators. The
        # diagnostic script writes them together with its other tables when it is given the
        # NNLS table, so it is run into a scratch prefix and only the flags are kept; the
        # other two tables come from mixmodel_residual_diagnostic_custom (same Bayesian input).
        wildcard_constraints:
            agg_panel="|".join(CUSTOM_PANELS),
            mix_panel="|".join(CUSTOM_MIX_ALL) if CUSTOM_MIX_ALL else ".*",
            mix_scale=MIX_SCALE_RE,
        input:
            palette=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/pop_prof.tsv",
            src=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/src_prof.tsv",
            val=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/val_prof.tsv",
            valids=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/val.ids",
            sample_file=f"{panel_mix_dir('{agg_panel}')}/sample_map.tsv",
            group_file=lambda wc: custom_mix_file(wc.agg_panel, wc.mix_panel),
            bayesian=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/tables/{PREFIX}.mixmodel_bayesian_{{mix_scale}}.tsv",
            nnls=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/tables/{PREFIX}.mixmodel_nnls_{{mix_scale}}.tsv",
        output:
            flags=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/{PREFIX}.residual_diagnostic_{{mix_scale}}.source_flags.tsv",
        params:
            distal_q=MIX_DIAG_DISTAL_QUANTILE,
            sink_strata=MIX_DIAG_SINK_STRATA,
            sink_min_r=MIX_DIAG_SINK_MIN_R,
            sink_min_n=MIX_DIAG_SINK_MIN_N,
            sink_min_p=MIX_DIAG_SINK_MIN_P,
            sink_min_gap=MIX_DIAG_SINK_MIN_GAP,
        priority:
            55
        shell:
            """
            tmp=$(mktemp -d "$(dirname {output.flags})/.source_flags_XXXXXX")
            trap 'rm -rf "$tmp"' EXIT
            Rscript workflow/scripts/r/mixmodel_residual_diagnostic.R \
              {input.palette} {input.src} {input.val} {input.sample_file} \
              {input.nnls} {input.bayesian} {input.valids} "$tmp/rd" {params.distal_q} \
              {params.sink_strata} {params.sink_min_r} {params.sink_min_n} \
              {params.sink_min_p} {params.sink_min_gap} \
              --palette_scale {wildcards.mix_scale} --group_file {input.group_file}
            mv "$tmp/rd.source_flags.tsv" {output.flags}
            """


if MIX_DIAG_ENABLED and ENABLE_DEFAULT_PIPELINE and DEFAULT_MIX_PANELS:
    rule mixmodel_residual_profiles_default:
        wildcard_constraints:
            mix_panel="|".join(DEFAULT_MIX_PANELS),
        input:
            ibd_files=lambda wc: expand(
                f"{cluster_agg_dir('{height}')}/tables/{{chrom}}.{PREFIX}.ibd_pop.tsv.gz",
                height=wc.height,
                chrom=CHROMS,
            ),
            group_file=lambda wc: mix_group_file_default(wc.mix_panel, wc.height),
        output:
            palette=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/pop_prof.tsv",
            src=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/src_prof.tsv",
            val=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/val_prof.tsv",
            valids=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/val.ids",
            srcn=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/src_n.tsv",
        priority:
            55
        shell:
            """
            d=$(dirname {output.palette})
            mkdir -p "$d"
            awk -F'\\t' 'NR>1 && $2=="source"{{print $1}}' {input.group_file} > "$d/src.ids"
            awk -F'\\t' 'NR>1 && $2=="target"{{print $1}}' {input.group_file} | head -3 > {output.valids}
            zcat {input.ibd_files} | gawk -v SRCF="$d/src.ids" -v VALF={output.valids} \
              -v POPF={output.palette} -v SRCPF={output.src} -v VALPF={output.val} \
              -v SRCNF={output.srcn} \
              -f workflow/scripts/awk/ibd_residual_profiles.awk
            """

    rule mixmodel_source_r_flags_default:
        # Default-panel twin of mixmodel_source_r_flags_custom.
        wildcard_constraints:
            mix_panel="|".join(DEFAULT_MIX_PANELS),
        input:
            src=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/src_prof.tsv",
            srcn=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/src_n.tsv",
        output:
            flags=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/{PREFIX}.source_R_flags.tsv",
        params:
            panel=lambda wc: f"h{wc.height}/{wc.mix_panel}",
            warn=MIX_R_FLAG_WARN,
            severe=MIX_R_FLAG_SEVERE,
        priority:
            55
        shell:
            """
            gawk -v NF_FILE={input.srcn} -v PANEL={params.panel} \
              -v WARN={params.warn} -v SEVERE={params.severe} \
              -f workflow/scripts/awk/mixmodel_source_r_flags.awk {input.src} > {output.flags}
            """

    rule mixmodel_target_r_flags_default:
        # Per-target risk tiers: how much of each target's estimate rests on sources
        # flagged by mixmodel_source_r_flags_default. Reads two finished tables, no IBD pass.
        # One table per Bayesian scale: the raw tiers differ from the normalized ones.
        wildcard_constraints:
            mix_panel="|".join(DEFAULT_MIX_PANELS),
            mix_scale=MIX_SCALE_RE,
        input:
            flags=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/{PREFIX}.source_R_flags.tsv",
            bayesian=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/tables/{PREFIX}.mixmodel_bayesian_{{mix_scale}}.tsv",
        output:
            risk=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/{PREFIX}.target_R_flags_{{mix_scale}}.tsv",
        params:
            pscale=lambda wc: wc.mix_scale,
            gate=MIX_R_FIT_GATE,
            empty=MIX_R_EMPTY_FOLD,
            pmin=MIX_R_TARGET_PMIN,
            high=MIX_R_TARGET_HIGH,
            moderate=MIX_R_TARGET_MODERATE,
            low=MIX_R_TARGET_LOW,
        priority:
            55
        shell:
            """
            gawk -v fQC={input.flags} -v PSCALE={params.pscale} -v GATE={params.gate} -v EMPTY={params.empty} -v PMIN={params.pmin} -v HIGH={params.high} \
              -v MODERATE={params.moderate} -v LOW={params.low} \
              -f workflow/scripts/awk/mixmodel_target_r_flags.awk {input.flags} {input.bayesian} > {output.risk}
            """

    rule mixmodel_residual_diagnostic_default:
        # Bayesian-only outputs, one set per Bayesian scale.
        wildcard_constraints:
            mix_panel="|".join(DEFAULT_MIX_PANELS),
            mix_scale=MIX_SCALE_RE,
        input:
            palette=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/pop_prof.tsv",
            src=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/src_prof.tsv",
            val=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/val_prof.tsv",
            valids=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/val.ids",
            sample_file=f"{cluster_mix_dir('{height}')}/sample_map.tsv",
            group_file=lambda wc: mix_group_file_default(wc.mix_panel, wc.height),
            bayesian=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/tables/{PREFIX}.mixmodel_bayesian_{{mix_scale}}.tsv",
        output:
            resid=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/{PREFIX}.residual_diagnostic_{{mix_scale}}.cluster_residuals.tsv",
            sink=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/{PREFIX}.residual_diagnostic_{{mix_scale}}.source_sink_by_stratum.tsv",
        params:
            prefix=lambda wc: mix_diag_prefix(cluster_mix_dir(wc.height), wc.mix_panel, wc.mix_scale),
            distal_q=MIX_DIAG_DISTAL_QUANTILE,
            sink_strata=MIX_DIAG_SINK_STRATA,
            sink_min_r=MIX_DIAG_SINK_MIN_R,
            sink_min_n=MIX_DIAG_SINK_MIN_N,
            sink_min_p=MIX_DIAG_SINK_MIN_P,
            sink_min_gap=MIX_DIAG_SINK_MIN_GAP,
        priority:
            55
        shell:
            """
            Rscript workflow/scripts/r/mixmodel_residual_diagnostic.R \
              {input.palette} {input.src} {input.val} {input.sample_file} \
              - {input.bayesian} {input.valids} {params.prefix} {params.distal_q} \
              {params.sink_strata} {params.sink_min_r} {params.sink_min_n} \
              {params.sink_min_p} {params.sink_min_gap} \
              --palette_scale {wildcards.mix_scale} --group_file {input.group_file}
            """

    rule mixmodel_source_flags_default:
        # NNLS-vs-Bayesian source flags: only for a scale fitted with both estimators. The
        # diagnostic script writes them together with its other tables when it is given the
        # NNLS table, so it is run into a scratch prefix and only the flags are kept; the
        # other two tables come from mixmodel_residual_diagnostic_default (same Bayesian input).
        wildcard_constraints:
            mix_panel="|".join(DEFAULT_MIX_PANELS),
            mix_scale=MIX_SCALE_RE,
        input:
            palette=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/pop_prof.tsv",
            src=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/src_prof.tsv",
            val=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/val_prof.tsv",
            valids=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/val.ids",
            sample_file=f"{cluster_mix_dir('{height}')}/sample_map.tsv",
            group_file=lambda wc: mix_group_file_default(wc.mix_panel, wc.height),
            bayesian=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/tables/{PREFIX}.mixmodel_bayesian_{{mix_scale}}.tsv",
            nnls=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/tables/{PREFIX}.mixmodel_nnls_{{mix_scale}}.tsv",
        output:
            flags=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/{PREFIX}.residual_diagnostic_{{mix_scale}}.source_flags.tsv",
        params:
            distal_q=MIX_DIAG_DISTAL_QUANTILE,
            sink_strata=MIX_DIAG_SINK_STRATA,
            sink_min_r=MIX_DIAG_SINK_MIN_R,
            sink_min_n=MIX_DIAG_SINK_MIN_N,
            sink_min_p=MIX_DIAG_SINK_MIN_P,
            sink_min_gap=MIX_DIAG_SINK_MIN_GAP,
        priority:
            55
        shell:
            """
            tmp=$(mktemp -d "$(dirname {output.flags})/.source_flags_XXXXXX")
            trap 'rm -rf "$tmp"' EXIT
            Rscript workflow/scripts/r/mixmodel_residual_diagnostic.R \
              {input.palette} {input.src} {input.val} {input.sample_file} \
              {input.nnls} {input.bayesian} {input.valids} "$tmp/rd" {params.distal_q} \
              {params.sink_strata} {params.sink_min_r} {params.sink_min_n} \
              {params.sink_min_p} {params.sink_min_gap} \
              --palette_scale {wildcards.mix_scale} --group_file {input.group_file}
            mv "$tmp/rd.source_flags.tsv" {output.flags}
            """


# Panel-relative source diagnostics: distance silhouette and TVD silhouette of the
# source individuals of one mixture set, with the comparison restricted to the
# set's source populations (source_diagnostics.R). Reads the cached clustering
# distance matrix and the individual sharing matrix of the TVD silhouette rule.
# Nothing downstream reads these tables; no selection is made on them.
if MIX_ENABLED and MIX_MARKER_FILE and SOURCE_DIAGNOSTICS and ENABLE_DEFAULT_PIPELINE and DEFAULT_MIX_PANELS:
    rule source_diagnostics_default:
        input:
            group_file=lambda wc: mix_group_file_default(wc.mix_panel, wc.height),
            sample_file=lambda wc: agg_sample_file("default", wc.height),
            dist=CLUSTER_MD_RDS,
            palette=f"{cluster_agg_dir('{height}')}/tables/{PREFIX}.ibd_pop_indiv_cM.rds",
        output:
            ind=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/{PREFIX}.source_diagnostics.tsv",
            src=f"{cluster_mix_dir('{height}')}/{{mix_panel}}/diagnostics/{PREFIX}.source_diagnostics_summary.tsv",
        params:
            pop_flags=full_cluster_pop_flags("default"),
        resources:
            mem_mb=12000,
            runtime=60,
        shell:
            """
            mkdir -p $(dirname {output.ind})
            Rscript workflow/scripts/r/source_diagnostics.R -g {input.group_file} -s {input.sample_file} \
            {params.pop_flags} --dist {input.dist} --palette {input.palette} \
            --out_ind {output.ind} --out_source {output.src}
            """

if MIX_ENABLED and MIX_MARKER_FILE and SOURCE_DIAGNOSTICS and CUSTOM_PANELS:
    rule source_diagnostics_custom:
        wildcard_constraints:
            agg_panel="|".join(CUSTOM_PANELS),
            mix_panel="|".join(CUSTOM_MIX_ALL) if CUSTOM_MIX_ALL else ".*",
        input:
            group_file=lambda wc: custom_mix_file(wc.agg_panel, wc.mix_panel),
            sample_file=lambda wc: agg_sample_file(wc.agg_panel, "custom"),
            dist=CLUSTER_MD_RDS,
            palette=f"{panel_agg_dir('{agg_panel}')}/tables/{PREFIX}.ibd_pop_indiv_cM.rds",
        output:
            ind=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/{PREFIX}.source_diagnostics.tsv",
            src=f"{panel_mix_dir('{agg_panel}')}/{{mix_panel}}/diagnostics/{PREFIX}.source_diagnostics_summary.tsv",
        params:
            pop_flags=lambda wc: full_cluster_pop_flags(wc.agg_panel),
        resources:
            mem_mb=12000,
            runtime=60,
        shell:
            """
            mkdir -p $(dirname {output.ind})
            Rscript workflow/scripts/r/source_diagnostics.R -g {input.group_file} -s {input.sample_file} \
            {params.pop_flags} --dist {input.dist} --palette {input.palette} \
            --out_ind {output.ind} --out_source {output.src}
            """
