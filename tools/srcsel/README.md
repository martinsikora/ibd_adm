# srcsel: source selection for IBD mixture models

`srcsel` searches a large set of candidate sources for a small set that explains a group of
target individuals well. The selection is best-subset (L0): the model of each size is optimized by
exact additions and swaps, and the size is chosen with a standard-error rule on a held-out score.
The tool works on the palettes of the `ibd_adm` workflow. It runs outside the Snakemake workflow and
is meant for exploring source panels before they go into a `mixture_<set>.tsv`.

```
python tools/srcsel/srcsel.py palettes  ...   # palettes from the aggregation tables
python tools/srcsel/srcsel.py members   ...   # optional: curate source members
python tools/srcsel/srcsel.py run       ...   # select sources, summarise the path
python tools/srcsel/srcsel.py plot      ...   # barplots of the chosen models
```

Needs numpy, scipy, pandas and matplotlib (and Snakemake for the slice [Snakefile](#slices-with-snakemake)). Tests: `python -m pytest tools/srcsel/tests`.

## Inputs

**Palettes** (`srcsel.py palettes`): a palette is the total IBD (cM) an individual shares with each
donor population. The selection fits on one half of the chromosomes and scores on the other
(odd/even autosomes, as the `evenodd` folds of `mixmodel_cv.R`), so palettes are summed per half
from the panel's aggregation tables, `aggregation/tables/{chrom}.{prefix}.ibd_pop.tsv.gz`:

```
srcsel.py palettes --tables-dir results/panels/PANEL/aggregation/tables --prefix PREFIX --out palettes.npz
```

The file also holds each individual's population (`pop_id1`). A target's own donor column (left out
of the held-out score, as in `mixmodel_ibd.R`) is its population, or its population without the
recipient-only suffix (`--recipient-suffix`, default `_r`); targets whose population is not a donor
are fitted but not scored.

**Targets** (`--targets`, tsv): `sample_id`, and optionally
- `key`: the scoring unit; each key counts once in the score, as the mean over its targets
  (default: the sample);
- `age`: years before present, needed by the time rule;
- `block`: jackknife unit for the standard errors, e.g. the site (default: the key).

Other columns are kept and can be used by `plot`.

**Sources** (`--sources`, tsv): `sample_id`, `source` (any grouping: a cluster, a cluster in a time
window, a curated set), and optionally `age`, `latitude`, `longitude` (for the time rule and
`members`) and `label` (description). A source needs at least `--min-n` (3) eligible members to be
used by a target. An individual may be a target and a source member; it is never part of its own
source palette.

## Model and score

The model is that of `workflow/scripts/r/mixmodel_ibd.R` on the raw palette scale:
- a source's palette for a target is the mean raw palette of the source members eligible for that
  target;
- the target's palette is fitted by non-negative least squares, own donor column included;
- weights are the coefficients normalised to sum to one.

The score is the held-out multinomial log-likelihood of `mixmodel_cv.R` (`ll_test`): the
weights fitted on one chromosome half predict the other half from the sources' palettes of that
half, the target's own donor column is left out, and the prediction is mixed with the mean
training palette of the targets at weight 1e-3. Both halves are averaged; the model score is the
sum over keys of the mean over the key's targets. One deviation: `mixmodel_cv.R` fits
column-normalised sources in its folds, `srcsel` the same raw-scale fit as the main model.

**Time rule** (off by default): with `--gap G` a target may use only members at least G years
older than itself, with `--cap C` only members at most C years older; either can be given alone. For
ancient targets, `--gap 300 --cap 3300` keeps sources older than the target but not too remote. In
slice mode the floor already bounds how old the sources are, so a cap is usually left out there and
every target is modelled at every floor. Targets are binned by age (`--bin`, 25 years) for speed,
never loosening the rule. Without the rule every member is eligible for every target.

## Search

For each model size K from `--kmin` (5) to `--kmax` (30):
1. add the source that improves the score most (exact, over all candidates);
2. swap search: for each selected source, rank the candidates by how well their palette matches the
   targets' residual with that source taken out, evaluate the best `--screen` (25) exactly, take the
   best improving swap, and repeat until none improves.

A wider pass (`--screen-confirm`, 100 candidates) runs at the final K, and every `--confirm-every`
sizes if set. The path stops early when no addition improves the score.

**Model choice**: best = the size with the highest score. The m-SE model is the smallest size whose
score is within m standard errors of the best (SE of the difference to the best, leave-one-block-out
jackknife). `levels.tsv` lists best, 1- to 4-SE (`--levels`) and any sizes in `--fixed-k`.

## Modes

- **Selection** (default): as above.
- **Fixed set** (`--fixed A,B,C` or `--fixed @file`): fit and score the given sources only, with the
  same outputs, so a curated set can be compared to selected ones on the same score.
- **Always included** (`--include A,B`): these sources are in every model and never swapped out.
- **Source-age slices** (`--slices 5000,4500,4000,...`): one independent selection per floor, using
  only source members at least that old (on top of the time rule, if one is given). Run from old to young floors,
  the chosen sources show how the targets' ancestry moves from distal to proximate sources as
  younger sources become available. Each floor goes to `<out>/floor_<age>/`; `slices_levels.tsv`
  and `slices_block_means.tsv` collect the chosen models. `srcsel.py progression --run <out> --by <targets column>`
  draws them: one panel per target group, one bar per floor (old to young) with the group's mean weights in the
  floor's 2-SE model (`--rule`), over the targets that have a usable source at that floor. With `--per-target` it draws instead one figure per
  target group with the per-target barplots and mean bar of every floor (one row per floor, old to young).
  `--floor <age>` runs a single floor; `srcsel.py collect --run <out>` rebuilds the two tables from all finished
  `floor_<age>/` folders in `<out>`, so floors can also run as separate jobs (next section).

## Slices with Snakemake

The floors are independent, so [`Snakefile`](Snakefile) runs each as its own job (on a cluster through a
Snakemake profile), keeps finished floors on a rerun, then collects them and optionally draws the figures:

```
snakemake -s tools/srcsel/Snakefile --configfile slices.yaml --profile <profile>   # or --cores N
```

```yaml
out: runs/slices_a                 # floors go to <out>/floor_<age>/, job logs to <out>/logs/
palettes: palettes.npz
targets: targets.tsv
sources: sources.tsv
floors: [5000, 4750, 4500]
run: {gap: 300, kmax: 30, fixed_k: 12}   # other `srcsel.py run` options (no --out/--slices/--floor/--threads)
threads: 8                         # per floor job
mem_mb: 8000                       # per floor job; memory and time scale with the attempt on retries
runtime: 240                       # minutes per floor job
python: python                     # optional, the interpreter for srcsel.py
plots:                             # optional: `srcsel.py progression` options, both figure kinds
  by: group                        #   (order: per-target only; block_order, ncols: summary only)
  order: age:desc
  colors: color_map.tsv
```

Partition, account and other cluster settings come from the profile (or `--default-resources`). `collect`
reads every finished floor in `<out>`, also any not in `floors`. The figures go to `<out>/figures/`:
`progression.png`/`.tsv` and `slices_<group>.png`.

## Member curation

`srcsel.py members` keeps sources coherent before selection, per source:
1. **time** (`--max-age-dev`): members within this many years of the source's median age; with
   `--mode split` the older and younger remainders become their own sources;
2. **space** (`--max-km`): members within this distance of the source's median location;
3. **palette** (`--mad-k`): members whose palette is far from the rest of the source. The distance is
   the total variation distance between the member's normalised palette (all donor columns) and the
   mean of the other members, minus half the distance between its own odd and even palettes
   (sampling noise). Members above the source's median + k MAD are dropped. The check is applied only
   to sources with at least `--mad-min-n` (5) members left after steps 1-2: with three or four members
   the MAD rests on one or two gaps and drops members for small, ordinary differences.

It writes the curated sources table and a report with every member's status.

## Outputs of `run`

| File | Content |
|---|---|
| `path.tsv` | per step: K, score, swaps, sources |
| `ll.npy` | held-out ll per step x target x half |
| `weights.npz` | per step: normalised weights, targets x sources |
| `path_se.tsv`, `levels.tsv` | standard errors along the path; the chosen models |
| `weights_step<k>.tsv` | per-target weights of each chosen model |
| `block_means.tsv` | mean weights per block of each chosen model |
| `targets.tsv`, `sources_used.tsv`, `sources_input.tsv`, `run.json`, `log.txt` | inputs and settings as used |

`srcsel.py plot --run DIR --blocks COL --order COL --groups groups.tsv` draws the chosen models as
per-target barplots, one row per model, in blocks of targets with a mean bar each (`--block-order age:desc`
orders the blocks by their mean age, oldest first). `groups.tsv`
(`source`, `group`, optional `color`) colours sources by group; `--colors` takes fixed colours instead, such as
the panel's `config/panels/<panel>/color_map.tsv`.

## Speed

Each target's fit is solved through precomputed Gram matrices (the same least-squares problem,
solved exactly), and only targets that can use a changed source are refitted. For example, a path to
K = 30 for 642 targets and 328 candidate sources took about 15 minutes on 10 cores.
