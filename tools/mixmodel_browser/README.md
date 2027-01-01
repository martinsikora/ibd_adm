# mixmodel_browser: interactive barplots of mixmodel fits

`make_mixmodel_browser.py` turns one or more mixmodel tables into an interactive barplot browser. Each table is one
track; tracks stack on a shared sample axis, so fits of the same targets (NNLS and Bayesian, two scales, the floors of a
srcsel chain) can be compared sample by sample. It runs outside the workflow and needs Python with numpy and pandas.

## Inputs

- `--run LABEL TABLE` (repeat for more tracks): a table in mixmodel_ibd.R's long format, one row per sample and source.
  `sample_id`, `source_pop` and `p` are required; `label`, `pop_id`, `group`, `se` and the fit statistics are used if
  present. Workflow tables (`mixmodel/<set>/tables/*.mixmodel_<method>_<scale>.tsv`) and srcsel chain tables
  (`floor_<F>/mixmodel_<rule>.tsv.gz`, see [../srcsel/README.md](../srcsel/README.md#mixmodel-format-tables-chains))
  both work.
- `--color-file`: the panel colour map (`pop_id`, `color`, `fill`). It sets the facet order and the source colours.
- `--sample-map`: `sample_id`, `pop_id`; the order of samples within a facet.
- `--meta` (optional): sample metadata, for grouping, sorting and the hover. `--id-col` names its sample column and
  `--meta-cols` limits the columns. `--flag-col`, `--pass-flag`, `--risky-flags`, `--gp-col`, `--gp-min`,
  `--modern-col` and `--modern-value` set how sample quality and present-day samples are marked.
- `--min-p`: draw SE bars only for components at or above this share.

By default samples are laid out as in `plot_mixmodel.R`: one block per `pop_id` facet, facets in colour-map order with
each `<cluster>_r` facet after its parent. In the page, samples can be grouped, sub-grouped and sorted by any metadata
column; tracks can be switched on and off (the Fits chips), and the difference of two fits can be shown as its own
track.

## Output

- `--out FILE.html`: one self-contained file with the data inline; opens from disk.
- `--out-dir DIR`: `index.html`, `browser.js`, `browser.css` and `data.json`, for hosting.

## Example

    python tools/mixmodel_browser/make_mixmodel_browser.py \
        --run "wb3 NNLS" results/panels/PANEL/mixmodel/SET/tables/P.mixmodel_nnls_raw.tsv \
        --run "wb3 Bayesian" results/panels/PANEL/mixmodel/SET/tables/P.mixmodel_bayesian_raw.tsv \
        --color-file config/panels/PANEL/color_map.tsv \
        --sample-map results/panels/PANEL/mixmodel/sample_map.tsv \
        --meta P.sample_info.tsv --title "SET raw" --out browser.html

The page is built from `template.html`, `browser.js` and `browser.css` next to the script.
