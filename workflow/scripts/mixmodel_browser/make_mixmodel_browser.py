#!/usr/bin/env python3
"""Write an interactive barplot browser for one or more mixmodel fits.

Each --run is one mixmodel table (as written by mixmodel_ibd.R: one row per
sample and source, with p, se and fit statistics). The runs become tracks
stacked vertically on a shared sample axis. By default samples are laid out
as in plot_mixmodel.R: one block per pop_id facet, facets in colour-map order
with each "<cluster>_r" facet after its parent, samples within a facet in
sample-map order.

Output is one self-contained HTML file (--out; opens from disk, data
inline) and/or a folder with index.html, browser.js, browser.css and data.json
(--out-dir; for hosting).

Example:
  make_mixmodel_browser.py \
    --run "wb3 NNLS" tables/P.mixmodel_nnls_raw.tsv \
    --run "wb3 Bayesian" tables/P.mixmodel_bayesian_raw.tsv \
    --color-file config/panels/PANEL/color_map.tsv \
    --sample-map results/panels/PANEL/mixmodel/sample_map.tsv \
    --meta P.sample_info.tsv --title "world_base_3 raw" --out browser.html
"""

import argparse
import datetime
import html
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent

DEFAULT_META = [
    "group_label", "site", "country", "subregion", "region", "group_age", "age_average",
    "latitude", "longitude", "data_source", "capture", "sex",
    "dp_avg_target", "gp_avg_all", "gp_avg_target", "flag", "flag_detail",
    "cluster_alias_tier1", "cluster_alias_tier2", "cluster_alias_tier3",
    "cluster_assignment", "hg_mt", "hg_y_major",
    "linguistic_family", "linguistic_macrogroup", "linguistic_branch",
    "ecoregion", "biome", "realm",
]

LABELS = {
    "group_label": "Group label", "site": "Site", "country": "Country",
    "subregion": "Subregion", "region": "Region", "group_age": "Ancient / modern", "age_average": "Age (BP)",
    "latitude": "Latitude", "longitude": "Longitude", "data_source": "Publication",
    "capture": "Capture", "sex": "Sex", "dp_avg_target": "Depth (target sites)",
    "gp_avg_all": "GP (all sites)", "gp_avg_target": "GP (target sites)",
    "flag": "Flag", "flag_detail": "Flag detail",
    "cluster_alias_tier1": "Cluster tier 1", "cluster_alias_tier2": "Cluster tier 2",
    "cluster_alias_tier3": "Cluster tier 3", "cluster_assignment": "Cluster assignment",
    "hg_mt": "mtDNA", "hg_y_major": "Y haplogroup", "quality": "Quality",
    "linguistic_family": "Language family", "linguistic_macrogroup": "Language macrogroup",
    "linguistic_branch": "Language branch", "ecoregion": "Ecoregion", "biome": "Biome",
    "realm": "Biogeographic realm",
}

# decimals kept for numeric columns (default 4)
DECIMALS = {"age_average": 0, "latitude": 2, "longitude": 2, "dp_avg_target": 3}

STATS = {"res_norm": 5, "rhat_max": 3, "ess_min": 0}

QUALITY_LEVELS = ["high", "low GP", "risky flag"]


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", nargs=2, action="append", required=True,
                    metavar=("LABEL", "TABLE"),
                    help="Track label and mixmodel table; repeat for more tracks")
    ap.add_argument("--color-file", required=True,
                    help="Panel colour map (pop_id, color, fill): facet order and source colours")
    ap.add_argument("--sample-map", required=True,
                    help="Mixmodel sample map (sample_id, pop_id): order within facets")
    ap.add_argument("--meta", help="Sample metadata TSV (optional)")
    ap.add_argument("--id-col", default="sample_id", help="Sample id column in --meta")
    ap.add_argument("--meta-cols", default=",".join(DEFAULT_META),
                    help="Comma-separated metadata columns to include (missing ones are skipped)")
    ap.add_argument("--gp-col", default="gp_avg_all")
    ap.add_argument("--gp-min", type=float, default=0.985,
                    help="Flagged samples above this GP count as high quality")
    ap.add_argument("--flag-col", default="flag")
    ap.add_argument("--pass-flag", default="pass")
    ap.add_argument("--risky-flags", default="contamination,damage,questionable,critical",
                    help="Flags (substrings) that make a sample 'risky flag'")
    ap.add_argument("--modern-col", default="group_age")
    ap.add_argument("--modern-value", default="modern")
    ap.add_argument("--min-p", type=float, default=0.01,
                    help="SE bars are drawn only for components at or above this share")
    ap.add_argument("--title", default="Mixture model barplots")
    ap.add_argument("--out", help="Self-contained HTML file")
    ap.add_argument("--out-dir", help="Folder for index.html, browser.js, browser.css, data.json")
    a = ap.parse_args()
    if not (a.out or a.out_dir):
        ap.error("give --out, --out-dir or both")
    return a


def log(*a):
    print("[mixmodel_browser]", *a, file=sys.stderr, flush=True)


def rnd(x, d):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return None
    if d == 0:
        return int(round(x))
    return round(float(x), d)


def read_run(path, stat_cols):
    want = {"sample_id", "label", "pop_id", "group", "source_pop", "p", "se", *stat_cols}
    d = pd.read_csv(path, sep="\t", usecols=lambda c: c in want, low_memory=False)
    for c in ("sample_id", "source_pop", "p"):
        if c not in d.columns:
            sys.exit(f"{path}: missing column {c}")
    if "se" not in d.columns:
        d["se"] = np.nan
    return d


def main():
    a = parse_args()

    cm = pd.read_csv(a.color_file, sep="\t", dtype=str)
    if "fill" not in cm.columns:
        cm["fill"] = cm["color"]
    color_rank = {p: i for i, p in enumerate(cm.pop_id)}
    fill = dict(zip(cm.pop_id, cm.fill))
    facet_levels = []
    for p in cm.pop_id:
        facet_levels += [p, p + "_r"]
    facet_rank = {p: i for i, p in enumerate(facet_levels)}

    smap = pd.read_csv(a.sample_map, sep="\t", dtype=str)
    smap_rank = {s: i for i, s in enumerate(smap.sample_id)}

    # ---- runs
    runs = []
    for label, path in a.run:
        log("reading", label, path)
        d = read_run(path, STATS)
        stats = [c for c in STATS if c in d.columns and d[c].notna().any()]
        srcs = sorted(d.source_pop.unique(), key=lambda s: (color_rank.get(s, 1e9), s))
        P = d.pivot_table(index="sample_id", columns="source_pop", values="p",
                          aggfunc="first").reindex(columns=srcs)
        SE = d.pivot_table(index="sample_id", columns="source_pop", values="se",
                           aggfunc="first").reindex(index=P.index, columns=srcs)
        info_cols = [c for c in ("label", "pop_id", "group", *stats) if c in d.columns]
        info = d.groupby("sample_id", sort=False)[info_cols].first().reindex(P.index)
        runs.append(dict(label=label, path=str(path), srcs=srcs, P=P, SE=SE, info=info, stats=stats))
        log(f"  {len(P)} samples, {len(srcs)} sources, stats: {', '.join(stats) or 'none'}")

    # ---- global source list in colour-map order
    all_srcs = sorted({s for r in runs for s in r["srcs"]},
                      key=lambda s: (color_rank.get(s, 1e9), s))
    src_idx = {s: i for i, s in enumerate(all_srcs)}
    sources = []
    for s in all_srcs:
        sid, _, name = s.partition(":")
        sources.append(dict(id=s, name=name or s, cluster=sid if name else "",
                            color=fill.get(s, "#888888")))

    # ---- union of samples, first run wins for label / facet / group
    info = pd.concat([r["info"][[c for c in ("label", "pop_id", "group") if c in r["info"]]]
                      for r in runs])
    info = info[~info.index.duplicated()]
    if "pop_id" not in info:
        info["pop_id"] = "all"
    if "label" not in info:
        info["label"] = ""
    if "group" not in info:
        info["group"] = "target"
    extra_facets = sorted(set(info.pop_id.dropna()) - set(facet_rank))
    for p in extra_facets:
        facet_rank[p] = len(facet_rank)
    info["_f"] = info.pop_id.map(facet_rank).fillna(1e9)
    info["_s"] = [smap_rank.get(s, 1e9) for s in info.index]
    info = info.sort_values(["_f", "_s"], kind="stable")
    ids = list(info.index)
    used_facets = [p for p in sorted(set(info.pop_id.dropna()), key=lambda p: facet_rank[p])]
    facet_idx = {p: i for i, p in enumerate(used_facets)}
    log(f"{len(ids)} samples in {len(used_facets)} facets")

    # ---- metadata
    cols, roles = [], {}
    meta = pd.DataFrame(index=ids)
    if a.meta:
        m = pd.read_csv(a.meta, sep="\t", low_memory=False)
        m = m.drop_duplicates(a.id_col).set_index(a.id_col)
        want = [c for c in a.meta_cols.split(",") if c and c in m.columns]
        meta = m.reindex(ids)[want].copy()
        miss = meta.isna().all(axis=1).sum()
        if miss:
            log(f"warning: {miss} samples not found in metadata")
        # quality class
        if a.flag_col in m.columns:
            mm = m.reindex(ids)
            flag = mm[a.flag_col].fillna("").astype(str)
            pat = "|".join(x for x in a.risky_flags.split(",") if x)
            risky = flag.str.contains(pat) if pat else pd.Series(False, index=ids)
            gp = mm[a.gp_col] if a.gp_col in mm else pd.Series(np.nan, index=ids)
            modern = (mm[a.modern_col] == a.modern_value) if a.modern_col in mm else pd.Series(False, index=ids)
            hq = (~risky) & ((flag == a.pass_flag) | (gp > a.gp_min) | (gp.isna() & modern))
            q = np.where(risky, "risky flag", np.where(hq, "high", "low GP"))
            q = pd.Series(q, index=ids)
            q[~pd.Index(ids).isin(m.index)] = np.nan  # not in metadata: unknown
            meta["quality"] = q
            roles["quality"] = "quality"
            log("quality:", q.value_counts(dropna=False).to_dict())
        for k, c in (("age", "age_average"), ("lat", "latitude"), ("lon", "longitude"),
                     ("label", "group_label"), ("modern", a.modern_col)):
            if c in meta.columns:
                roles[k] = c
        if "modern" in roles:
            roles["modernValue"] = a.modern_value

    enc = []  # per column: function value -> json
    for c in meta.columns:
        s = meta[c]
        if pd.api.types.is_numeric_dtype(s) and not pd.api.types.is_bool_dtype(s):
            dd = DECIMALS.get(c, 4)
            cols.append(dict(key=c, label=LABELS.get(c, c), type="num"))
            enc.append([rnd(v, dd) for v in s.tolist()])
        else:
            s = s.astype("string")
            if c == "quality":
                levels = [x for x in QUALITY_LEVELS if x in set(s.dropna())]
            else:
                levels = sorted(set(s.dropna()))
            li = {v: i for i, v in enumerate(levels)}
            cols.append(dict(key=c, label=LABELS.get(c, c), type="cat", levels=levels))
            enc.append([None if pd.isna(v) else li[v] for v in s.tolist()])

    # ---- per-run arrays aligned to ids
    hruns, run_rows = [], []
    for r in runs:
        P = r["P"].reindex(ids)
        SE = r["SE"].reindex(ids)
        present = P.notna().any(axis=1).to_numpy()
        pv = np.rint(P.fillna(0).to_numpy() * 1000).astype(int)
        sv = SE.fillna(0).to_numpy()
        sv = np.where(P.fillna(0).to_numpy() >= a.min_p, np.rint(sv * 1000), 0).astype(int)
        st = r["info"].reindex(ids)
        rows = []
        for i in range(len(ids)):
            if not present[i]:
                rows.append(0)
                continue
            stv = [rnd(st[c].iat[i], STATS[c]) for c in r["stats"]]
            # sparse: flat [k, value, k, value, ...] for non-zero entries only
            kp, ks = np.flatnonzero(pv[i]), np.flatnonzero(sv[i])
            rows.append([np.column_stack([kp, pv[i][kp]]).ravel().tolist(),
                         np.column_stack([ks, sv[i][ks]]).ravel().tolist(), stv])
        run_rows.append(rows)
        hruns.append(dict(label=r["label"], sources=[src_idx[s] for s in r["srcs"]],
                          stats=r["stats"], n=int(present.sum())))

    header = dict(
        title=a.title,
        generated=datetime.date.today().isoformat(),
        runs=hruns, sources=sources, facets=used_facets, cols=cols, roles=roles,
        minP=a.min_p,
        enc="sparse",
        quality=(f"high = flag '{a.pass_flag}', or {a.gp_col} > {a.gp_min} "
                 f"(present-day samples without GP count as high); "
                 f"risky flag = flag contains {a.risky_flags.replace(',', ', ')}; "
                 f"low GP = the rest") if "quality" in roles else "",
        files=[Path(r["path"]).name for r in runs],
    )

    lines = [json.dumps(header, separators=(",", ":"))]
    labels = info.label.fillna("").tolist()
    facets = [facet_idx.get(p, -1) for p in info.pop_id.tolist()]
    # source flag per fit: 0/1 when a sample has the same role in every fit it is in,
    # otherwise the list of fit indices where it is a fitted source
    grp = pd.DataFrame({ri: (r["info"]["group"].reindex(ids) if "group" in r["info"]
                             else pd.Series(np.nan, index=ids))
                        for ri, r in enumerate(runs)})
    src_m, has_m = (grp == "source").to_numpy(), grp.notna().to_numpy()
    is_src = []
    for i in range(len(ids)):
        k = np.flatnonzero(src_m[i])
        is_src.append(0 if not len(k) else 1 if len(k) == has_m[i].sum() else k.tolist())
    nvar = sum(isinstance(x, list) for x in is_src)
    if nvar:
        log(f"{nvar} samples are fitted sources in some fits only")
    for i, sid in enumerate(ids):
        row = [sid, labels[i], facets[i], is_src[i], [e[i] for e in enc],
               [rr[i] for rr in run_rows]]
        lines.append(json.dumps(row, separators=(",", ":")))
    data = "[" + ",\n".join(lines) + "]\n"
    log(f"data: {len(data) / 1e6:.1f} MB")

    tpl = (HERE / "template.html").read_text()
    tpl = tpl.replace("{{TITLE}}", html.escape(a.title))
    js = (HERE / "browser.js").read_text()
    css = (HERE / "browser.css").read_text()
    if a.out:
        out = tpl.replace('<link rel="stylesheet" href="browser.css">', "<style>\n" + css + "</style>")
        out = out.replace('<script src="browser.js"></script>',
                          '<script type="application/json" id="mmb-data">'
                          + data.replace("</", "<\\/") + "</script>\n<script>\n" + js + "</script>")
        Path(a.out).write_text(out)
        log("wrote", a.out, f"{Path(a.out).stat().st_size / 1e6:.1f} MB")
    if a.out_dir:
        od = Path(a.out_dir)
        od.mkdir(parents=True, exist_ok=True)
        (od / "index.html").write_text(tpl)
        (od / "browser.js").write_text(js)
        (od / "browser.css").write_text(css)
        (od / "data.json").write_text(data)
        log("wrote", od)


if __name__ == "__main__":
    main()
