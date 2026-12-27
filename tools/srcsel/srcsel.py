#!/usr/bin/env python3
"""srcsel: best-subset (L0) selection of mixture sources on IBD palettes.

Subcommands
  palettes   build odd/even chromosome palettes from the workflow's aggregation tables
  members    curate source members (time, space, palette outliers)
  run        select sources (or fit a fixed set) and summarise the path
  summarise  redo the model choice of a run with other levels
  collect    tables of a slice run from its finished floors
  plot       barplots of a run's chosen models
  progression  source-age slices: mean weights per floor and target group

See tools/srcsel/README.md for inputs, model and outputs.
"""
import argparse
import json
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")  # --threads worker processes; one BLAS thread each unless set otherwise

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import members as M  # noqa: E402
import model  # noqa: E402
import palettes as P  # noqa: E402
import plot  # noqa: E402
import summarise as SU  # noqa: E402
from search import Search  # noqa: E402


def _read(path):
    return pd.read_csv(path, sep="\t", keep_default_na=False, na_values=[""])


def _names(arg):
    """comma-separated names, or @file with one name per line"""
    if not arg:
        return []
    if arg.startswith("@"):
        return [x.strip() for x in open(arg[1:]) if x.strip()]
    return [x.strip() for x in arg.split(",") if x.strip()]


def _ints(arg):
    return [int(x) for x in arg.split(",") if x.strip()] if arg else []


class Log:
    def __init__(self, path):
        self.f = open(path, "w")

    def __call__(self, *x):
        s = " ".join(str(v) for v in x)
        print(s, flush=True)
        self.f.write(s + "\n")
        self.f.flush()


# ---------------------------------------------------------------------------- run
def run_one(pal, T, S, rule, a, out):
    os.makedirs(out, exist_ok=True)
    say = Log(os.path.join(out, "log.txt"))
    t0 = time.time()
    pb = model.Problem(pal, T, S, rule, a.recipient_suffix)
    say(f"{pb.n} targets ({pb.scored.sum()} scored) in {len(set(pb.KEY))} keys; {pb.NS} sources with >= {rule.min_n} "
        f"members; {len(pb.CNT)} eligibility patterns; {len(pb.CORR)} targets are eligible source members; "
        f"precompute {time.time() - t0:.0f}s")
    pos = {s: k for k, s in enumerate(pb.SRC)}
    for nm in ("fixed", "include"):
        bad = [s for s in _names(getattr(a, nm)) if s not in pos]
        if bad:
            raise SystemExit(f"--{nm}: unknown or too small source(s) {bad[:5]}")
    T2 = pb.T.assign(scored=pb.scored, own_donor=[pal.donors[o] if o is not None else "" for o in pb.OWN])
    T2.to_csv(os.path.join(out, "targets.tsv"), sep="\t", index=False)
    info = pb.S.groupby("source").agg(n_members=("sample_id", "size"))
    if "age" in pb.S:
        info["age_min"], info["age_max"] = pb.S.groupby("source").age.min(), pb.S.groupby("source").age.max()
    if "label" in pb.S:
        info["labels"] = pb.S.groupby("source").label.agg(lambda x: "; ".join(f"{k}({v})" for k, v in x.value_counts().head(4).items()))
    info["n_users"] = [len(pb.USERS[pos[s]]) for s in info.index]
    info.to_csv(os.path.join(out, "sources_used.tsv"), sep="\t")
    S.to_csv(os.path.join(out, "sources_input.tsv"), sep="\t", index=False)
    json.dump({k: v for k, v in vars(a).items() if k != "func"} | {"floor": rule.floor}, open(os.path.join(out, "run.json"), "w"), indent=1)

    rows, LLS, WS = [], [], {}

    def record(K, Sel, LL, CO, nsw, replace):
        if replace:
            rows.pop()
            LLS.pop()
        step = len(rows)
        sm = CO.sum(1, keepdims=True)
        WS[f"w{step}"] = np.where(sm > 0, CO / np.where(sm > 0, sm, 1), 0)
        rows.append(dict(step=step, K=K, score=pb.score(LL), swaps=nsw, sources=";".join(pb.SRC[c] for c in Sel)))
        LLS.append(LL.copy())
        pd.DataFrame(rows).to_csv(os.path.join(out, "path.tsv"), sep="\t", index=False)
        np.save(os.path.join(out, "ll.npy"), np.array(LLS))
        np.savez_compressed(os.path.join(out, "weights.npz"), **WS)

    se = Search(pb, threads=a.threads, kmin=a.kmin, kmax=a.kmax, screen=a.screen, screen_confirm=a.screen_confirm,
                confirm_every=a.confirm_every, max_swaps=a.max_swaps, include=[pos[s] for s in _names(a.include)], say=say)
    try:
        if a.fixed:
            Sel = [pos[s] for s in _names(a.fixed)]
            LL, CO = se.full_fit(Sel)
            record(len(Sel), Sel, LL, CO, 0, False)
            say(f"fixed set of {len(Sel)} sources: score {pb.score(LL):.4f}")
        else:
            se.run(record)
    finally:
        se.close()
    L = SU.summarise(out, _ints(a.levels), _ints(a.fixed_k))
    say(L.to_string(index=False))
    say(f"finished {time.time() - t0:.0f}s")
    return L


def cmd_run(a):
    pal = P.Palettes(a.palettes)
    T, S = _read(a.targets), _read(a.sources)
    rule = dict(gap=a.gap, cap=a.cap, bin=a.bin, min_n=a.min_n)
    if a.slices and a.floor is not None:
        raise SystemExit("give --slices or --floor, not both")
    if not a.slices:
        run_one(pal, T, S, model.Rule(floor=a.floor, **rule), a, a.out)
        return
    for c in _ints(a.slices):
        print(f"== source-age floor {c}", flush=True)
        run_one(pal, T, S, model.Rule(floor=c, **rule), a, os.path.join(a.out, f"floor_{c}"))
    SU.collect(a.out)


# ---------------------------------------------------------------------------- other commands
def cmd_palettes(a):
    samples = _names(a.samples) if a.samples else None
    print(json.dumps(P.build(a.tables_dir, a.prefix, a.out, samples, a.threads), indent=1))


def cmd_members(a):
    S = _read(a.sources)
    pal = P.Palettes(a.palettes) if a.mad_k is not None else None
    cur, rep = M.curate(S, pal, a.max_age_dev, a.max_km, a.mad_k, a.mode, a.min_n, a.mad_min_n)
    cur.to_csv(a.out, sep="\t", index=False)
    rep.to_csv(a.report, sep="\t", index=False)
    print(rep.status.value_counts().to_string())
    print(f"{S.source.nunique()} sources in, {cur.source.nunique()} out; {len(cur)} of {len(S)} members kept")


def cmd_summarise(a):
    print(SU.summarise(a.run, _ints(a.levels), _ints(a.fixed_k)).to_string(index=False))


def cmd_collect(a):
    L = SU.collect(a.run)
    print(f"{L.floor.nunique()} floors: {', '.join(map(str, L.floor.unique()))}")


def cmd_plot(a):
    plot.barplot(a.run, a.out or os.path.join(a.run, "barplot.png"), a.blocks, _names(a.order), a.groups,
                 tuple(_names(a.rules)), a.title, a.max_width, block_order=a.block_order, color_map=a.colors)


def cmd_progression(a):
    if a.per_target:
        for o in plot.slice_barplots(a.run, a.out or os.path.join(a.run, "slices_"), a.by, _names(a.order), a.rule,
                                     a.groups, a.title, color_map=a.colors):
            print(o)
    else:
        plot.progression(a.run, a.out or os.path.join(a.run, "progression.png"), a.by, a.rule, a.groups, a.title,
                         a.block_order, a.ncols, color_map=a.colors)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(required=True)

    p = sub.add_parser("palettes", help="build palettes from aggregation tables")
    p.add_argument("--tables-dir", required=True, help="panel aggregation/tables folder")
    p.add_argument("--prefix", required=True, help="dataset prefix of the table names")
    p.add_argument("--out", required=True, help="output .npz")
    p.add_argument("--samples", help="restrict rows to these samples (comma list or @file)")
    p.add_argument("--threads", type=int, default=4)
    p.set_defaults(func=cmd_palettes)

    p = sub.add_parser("members", help="curate source members")
    p.add_argument("--sources", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--report", required=True)
    p.add_argument("--palettes", help="needed for --mad-k")
    p.add_argument("--max-age-dev", type=float, help="years from the source's median age")
    p.add_argument("--max-km", type=float, help="km from the source's median location")
    p.add_argument("--mad-k", type=float, help="palette outlier threshold in MADs")
    p.add_argument("--mad-min-n", type=int, default=5,
                   help="apply the palette check only to sources with at least this many members left (default 5)")
    p.add_argument("--mode", choices=["trim", "split"], default="trim")
    p.add_argument("--min-n", type=int, default=3)
    p.set_defaults(func=cmd_members)

    p = sub.add_parser("run", help="select sources")
    p.add_argument("--palettes", required=True)
    p.add_argument("--targets", required=True, help="sample_id [, key, age, block, ...]")
    p.add_argument("--sources", required=True, help="sample_id, source [, age, label, ...]")
    p.add_argument("--out", required=True)
    p.add_argument("--threads", type=int, default=8)
    g = p.add_argument_group("time rule (off unless --gap or --cap is given)")
    g.add_argument("--gap", type=float, help="members at least this much older than the target (default 0 with --cap)")
    g.add_argument("--cap", type=float, help="members at most this much older than the target (default no limit)")
    g.add_argument("--bin", type=float, default=25, help="target age bin (years)")
    g.add_argument("--min-n", type=int, default=3, help="eligible members a source needs")
    g.add_argument("--recipient-suffix", default="_r", help="suffix of recipient-only populations")
    g = p.add_argument_group("models")
    g.add_argument("--fixed", help="fit this source set only (comma list or @file), no search")
    g.add_argument("--include", help="sources in every model (comma list or @file)")
    g.add_argument("--slices", help="source-age floors, e.g. 5000,4500,4000: one independent run per floor, "
                   "into <out>/floor_<age>/, then collect")
    g.add_argument("--floor", type=int, help="one source-age floor: only members at least this old (as one floor "
                   "of --slices; the Snakefile runs each floor this way)")
    g = p.add_argument_group("search")
    g.add_argument("--kmin", type=int, default=5)
    g.add_argument("--kmax", type=int, default=30)
    g.add_argument("--screen", type=int, default=25)
    g.add_argument("--screen-confirm", type=int, default=100)
    g.add_argument("--confirm-every", type=int, default=0, help="0 = wide swap pass at the final K only")
    g.add_argument("--max-swaps", type=int, default=50)
    g = p.add_argument_group("summary")
    g.add_argument("--levels", default="1,2,3,4", help="m of the m-SE rules")
    g.add_argument("--fixed-k", default="", help="also report these model sizes")
    p.set_defaults(func=cmd_run)

    p = sub.add_parser("summarise", help="model choice of a run")
    p.add_argument("--run", required=True)
    p.add_argument("--levels", default="1,2,3,4")
    p.add_argument("--fixed-k", default="")
    p.set_defaults(func=cmd_summarise)

    p = sub.add_parser("collect", help="tables of a slice run from its finished floors")
    p.add_argument("--run", required=True, help="output folder of a slice run (floor_<age>/ folders)")
    p.set_defaults(func=cmd_collect)

    p = sub.add_parser("plot", help="barplots of a run")
    p.add_argument("--run", required=True)
    p.add_argument("--out")
    p.add_argument("--blocks", help="targets.tsv column for blocks")
    p.add_argument("--order", help="targets.tsv columns ordering targets in a block (comma list; 'col:desc' descending)")
    p.add_argument("--block-order", help="order blocks by their mean of this targets.tsv column ('col:desc' descending); default size")
    p.add_argument("--groups", help="table: source, group [, color]")
    p.add_argument("--colors", help="fixed source colours, e.g. the panel's color_map.tsv (pop_id, fill or color)")
    p.add_argument("--rules", default="best,1-SE,2-SE,4-SE", help="levels to show (fixed sizes K=.. always)")
    p.add_argument("--title", default="")
    p.add_argument("--max-width", type=int, default=230)
    p.set_defaults(func=cmd_plot)

    p = sub.add_parser("progression", help="source-age slices: mean weights per floor and target group")
    p.add_argument("--run", required=True, help="output folder of a run with --slices")
    p.add_argument("--out")
    p.add_argument("--by", help="targets.tsv column grouping the targets into panels")
    p.add_argument("--rule", default="2-SE", help="model of each floor (a levels.tsv rule)")
    p.add_argument("--groups", help="table: source, group [, color]")
    p.add_argument("--colors", help="fixed source colours, e.g. the panel's color_map.tsv (pop_id, fill or color)")
    p.add_argument("--block-order", help="order panels by their mean of this targets.tsv column ('col:desc' descending)")
    p.add_argument("--ncols", type=int, default=2)
    p.add_argument("--title", default="")
    p.add_argument("--per-target", action="store_true",
                   help="per-target barplots instead: one figure per group (--by), one row per floor; --out is a file prefix")
    p.add_argument("--order", help="with --per-target: targets.tsv columns ordering the targets ('col:desc' descending)")
    p.set_defaults(func=cmd_progression)

    a = ap.parse_args()
    a.func(a)


if __name__ == "__main__":
    main()
