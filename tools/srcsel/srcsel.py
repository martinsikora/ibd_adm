#!/usr/bin/env python3
"""srcsel: best-subset (L0) selection of mixture sources on IBD palettes.

Subcommands
  palettes   build odd/even chromosome palettes from the workflow's aggregation tables
  members    curate source members (time, space, palette outliers)
  run        select sources (or fit a fixed set) and summarise the path
  chain      sequential source-age chain: a growing pool of fixed sources, all targets refitted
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
def run_one(pal, T, S, rule, a, out, selects=None):
    """selects: optional boolean mask over T; only these targets score the models (chain floors)"""
    os.makedirs(out, exist_ok=True)
    say = Log(os.path.join(out, "log.txt"))
    t0 = time.time()
    pb = model.Problem(pal, T, S, rule, a.recipient_suffix)
    if selects is not None:
        pb.set_selecting(selects)
        say(f"{pb.selects.sum()} of {pb.n} targets select (score) models; all are fitted")
    say(f"{pb.n} targets ({pb.scored.sum()} scored) in {len(set(pb.KEY))} keys; {pb.NS} sources with >= {rule.min_n} "
        f"members; {len(pb.CNT)} eligibility patterns; {len(pb.CORR)} targets are eligible source members; "
        f"precompute {time.time() - t0:.0f}s")
    pos = {s: k for k, s in enumerate(pb.SRC)}
    for nm in ("fixed", "include"):
        bad = [s for s in _names(getattr(a, nm)) if s not in pos]
        if bad:
            raise SystemExit(f"--{nm}: unknown or too small source(s) {bad[:5]}")
    T2 = pb.T.assign(scored=pb.scored, selects=pb.selects, own_donor=[pal.donors[o] if o is not None else "" for o in pb.OWN])
    T2.to_csv(os.path.join(out, "targets.tsv"), sep="\t", index=False)
    info = pb.S.groupby("source").agg(n_members=("sample_id", "size"))
    if "age" in pb.S:
        info["age_min"], info["age_max"] = pb.S.groupby("source").age.min(), pb.S.groupby("source").age.max()
    if "label" in pb.S:
        info["labels"] = pb.S.groupby("source").label.agg(lambda x: "; ".join(f"{k}({v})" for k, v in x.value_counts().head(4).items()))
    info["n_users"] = [len(pb.USERS[pos[s]]) for s in info.index]
    info.to_csv(os.path.join(out, "sources_used.tsv"), sep="\t")
    S.to_csv(os.path.join(out, "sources_input.tsv"), sep="\t", index=False)
    json.dump({k: v for k, v in vars(a).items() if k != "func"} | {"floor": rule.floor if rule.floor is not None else getattr(a, "floor", None)}, open(os.path.join(out, "run.json"), "w"), indent=1)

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

    grp = pd.Series([s.rsplit(SUBTAG, 1)[0] for s in pb.SRC]).factorize()[0]
    nalt = int(len(pb.SRC) - len(set(grp)))
    if nalt:
        say(f"{len(pb.SRC)} sources in {len(set(grp))} groups: age subgroups ({SUBTAG}N) are alternatives, one per model")
    inc = [pos[s] for s in _names(a.include)]
    if len({grp[k] for k in inc}) < len(inc) or (a.fixed and len({grp[pos[s]] for s in _names(a.fixed)}) < len(_names(a.fixed))):
        raise SystemExit("--include/--fixed: two age subgroups of one cluster")
    se = Search(pb, threads=a.threads, kmin=a.kmin, kmax=a.kmax, screen=a.screen, screen_confirm=a.screen_confirm,
                confirm_every=a.confirm_every, max_swaps=a.max_swaps, include=inc, say=say, group=grp)
    try:
        if a.fixed or (selects is not None and not pb.selects.any()):
            Sel = [pos[s] for s in _names(a.fixed or a.include)]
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


SUBTAG = "@sub"


def subgroup_sources(S):
    """`sub` column (age subgroups): clusters with 2+ subgroups become sources <cluster>@sub<N>, alternatives to each
    other in the search (at most one per model); single-subgroup clusters keep their name"""
    if "sub" not in S:
        return S
    S = S.copy()
    multi = S.groupby("source")["sub"].transform("nunique") > 1
    S.loc[multi, "source"] = S.source[multi] + SUBTAG + S["sub"][multi].astype(int).astype(str)
    return S


def cmd_run(a):
    pal = P.Palettes(a.palettes)
    T, S = _read(a.targets), _read(a.sources)
    if not a.merge_subgroups:
        S = subgroup_sources(S)
    rule = dict(gap=a.gap, cap=a.cap, bin=a.bin, min_n=a.min_n, whole=a.whole_sources)
    if a.slices and a.floor is not None:
        raise SystemExit("give --slices or --floor, not both")
    if not a.slices:
        run_one(pal, T, S, model.Rule(floor=a.floor, **rule), a, a.out)
        return
    for c in _ints(a.slices):
        print(f"== source-age floor {c}", flush=True)
        run_one(pal, T, S, model.Rule(floor=c, **rule), a, os.path.join(a.out, f"floor_{c}"))
    SU.collect(a.out)


# ---------------------------------------------------------------------------- chain
def cmd_chain(a):
    """Sequential source-age chain. Floors run old to young. At each floor the pool so far is in every model and
    never dropped; candidates are the clusters not yet in the pool with >= min_n members at least the floor old;
    the search adds up to --add-max of them (swaps only among those added at this floor) and --rule picks how many,
    scored only on targets at least --gap younger than the floor (binned as the time rule). Every target, of any
    age, is fitted with the whole pool, no age rule (a target is left out of its own cluster's mean).
    --membership fixed: a cluster keeps the members it had when it entered (those at least its entry floor old);
    grow: at every floor a pool cluster is all its members at least that floor old.
    Each floor also writes mixmodel_<rule>.tsv.gz (mixmodel_ibd.R long format, source members as p = 1 source rows),
    and the chain root sample_map.tsv and runs.tsv, so ibd_adm's make_mixmodel_browser.py can read the chain directly.
    Age subgroups (optional `sub` column in --sources, integers, 0 = oldest): a cluster is one source at any time,
    made of one subgroup. It enters with its oldest subgroup that has >= min_n members at least the floor old. Fixed
    keeps that subgroup. Grow, at each floor before the additions, offers each pool cluster its youngest qualifying
    subgroup if younger than the current one, and switches only if that raises the score of the selecting targets
    (greedy, best gain first; switches.tsv). Without a `sub` column every cluster is one subgroup.
    Each floor writes source_members.tsv: every member of every pool source (current subgroup and members).
    --source-members skip: targets that are such members are not fitted at that floor (zero weights, NaN ll,
    targets.tsv column source_member); fit (default): they are fitted, left out of their own source.
    --block-by: target column used as jackknife block (default: the block column).
    --min-keys N: a floor adds no sources (and grow switches nothing) when its selecting targets span < N keys.
    --switch-se m: grow switches a subgroup only if the gain exceeds m jackknife SE (default 0: any gain).
    --include: sources in every model from the first floor on (e.g. always-on deep proxies); they must qualify there."""
    pal = P.Palettes(a.palettes)
    T, S = _read(a.targets), _read(a.sources)
    if "age" not in T or "age" not in S:
        raise SystemExit("chain needs an age column in targets and sources")
    S["sub"] = S["sub"].astype(int) if "sub" in S else 0
    if a.block_by:
        T["block"] = T[a.block_by]
    F = sorted(_ints(a.floors), reverse=True)
    lim = (np.floor(T.age.values.astype(float) / a.bin) + 1) * a.bin + a.gap
    pool, cur = {}, {}                                             # source -> entry floor / current subgroup
    always = _names(a.include)
    bad = sorted(set(always) - set(S.source))
    if bad:
        raise SystemExit(f"--include: unknown source(s) {bad[:5]}")

    def qualifying(f):
        """source -> qualifying subgroups at floor f, oldest first"""
        c = S[S.age >= f].groupby(["source", "sub"]).size()
        c = c[c >= a.min_n].reset_index()
        return c.groupby("source")["sub"].apply(lambda x: sorted(x)).to_dict()

    def members(f, src, sub, entry):
        lo = entry if a.membership == "fixed" else f
        return S[(S.source == src) & (S["sub"] == sub) & (S.age >= lo)]

    for f in F:
        out = os.path.join(a.out, f"floor_{f}")
        pf = os.path.join(out, "pool.tsv")
        if os.path.exists(os.path.join(out, "levels.tsv")) and os.path.exists(pf):
            P0 = pd.read_csv(pf, sep="\t")
            pool = dict(zip(P0.source, P0.entry_floor))
            cur = dict(zip(P0.source, P0["sub"])) if "sub" in P0 else {k: 0 for k in pool}
            print(f"== floor {f}: done, pool {len(pool)}", flush=True)
            continue
        print(f"== floor {f}: pool {len(pool)}", flush=True)
        os.makedirs(out, exist_ok=True)
        Q = qualifying(f)
        sel = lim <= f
        nk = T.key[sel].nunique() if "key" in T else int(sel.sum())
        if pool and a.min_keys and nk < a.min_keys:
            print(f"   {nk} selecting keys < --min-keys {a.min_keys}: no additions or switches at this floor", flush=True)
            sel = np.zeros(len(T), bool)
        if a.membership == "grow" and pool and sel.any():
            offer = {s: Q[s][-1] for s in pool if s in Q and Q[s][-1] > cur[s]}
            if offer:
                _switch(a, pal, T, sel, f, pool, cur, offer, members, out)
        base = [members(f, s, cur[s], pool[s]) for s in pool]
        new = [S[(S.source == s) & (S["sub"] == q[0]) & (S.age >= f)] for s, q in Q.items() if s not in pool]
        Sf = pd.concat(base + new) if base + new else S.iloc[:0]
        inc = os.path.join(out, "pool_in.txt")
        keep = list(pool) + [s for s in always if s not in pool]
        open(inc, "w").write("".join(s + "\n" for s in keep))
        b = argparse.Namespace(**vars(a))
        b.include, b.fixed, b.floor = ("@" + inc) if keep else None, None, f
        b.kmin, b.kmax = (max(a.kmin, len(keep)), a.kmax) if not pool else (len(pool), len(pool) + a.add_max)
        L = run_one(pal, T, Sf, model.Rule(min_n=a.min_n), b, out, selects=sel)
        path = pd.read_csv(os.path.join(out, "path.tsv"), sep="\t")
        chosen = path.sources[int(L.step[L.rule == a.rule].iloc[0])].split(";")
        for s in chosen:
            if s not in pool:
                pool[s], cur[s] = f, Q[s][0]
        M = pd.concat([members(f, s, cur[s], pool[s]).assign(source=s) for s in pool])
        M = M.assign(is_target=M.sample_id.isin(T.sample_id))
        if a.source_members == "skip":
            _skip_members(out, dict(zip(M.sample_id[M.is_target], M.source[M.is_target])), a)
        M.to_csv(os.path.join(out, "source_members.tsv"), sep="\t", index=False)
        SU.mixmodel_table(out, pal, a.rule)
        g = pd.concat([members(f, s, cur[s], pool[s]) for s in pool]).groupby("source").age
        nsub = S.groupby("source")["sub"].nunique()
        pd.DataFrame(dict(source=list(pool), entry_floor=list(pool.values()), sub=[cur[s] for s in pool])).assign(
            n_members=lambda d: d.source.map(g.size()), age_min=lambda d: d.source.map(g.min()),
            age_max=lambda d: d.source.map(g.max()), n_total=lambda d: d.source.map(S.groupby("source").size()),
            n_subs=lambda d: d.source.map(nsub), new=lambda d: d.entry_floor == f).to_csv(pf, sep="\t", index=False)
    SU.collect(a.out)
    SU.chain_tables(a.out, pal, a.rule)


def _skip_members(out, mem, a):
    """source members are sources, not targets, at this floor: zero weights, NaN ll, then re-summarise"""
    T = pd.read_csv(os.path.join(out, "targets.tsv"), sep="\t", keep_default_na=False, na_values=[""])
    T["source_member"] = T.sample_id.map(mem).fillna("")
    if (T.selects.astype(bool) & (T.source_member != "")).any():
        raise SystemExit("a selecting target is a source member")
    T.to_csv(os.path.join(out, "targets.tsv"), sep="\t", index=False)
    rows = np.nonzero((T.source_member != "").values)[0]
    W = dict(np.load(os.path.join(out, "weights.npz")))
    for k in W:
        W[k][rows] = 0
    np.savez_compressed(os.path.join(out, "weights.npz"), **W)
    LL = np.load(os.path.join(out, "ll.npy"))
    LL[:, rows] = np.nan
    np.save(os.path.join(out, "ll.npy"), LL)
    SU.summarise(out, _ints(a.levels), _ints(a.fixed_k))


def _gain_se(pb, LA, LB):
    """score gain of LB over LA on the selecting targets and its leave-one-block-out jackknife SE"""
    s = pb.scored & (pb.wkey > 0)
    d, key = (LB.mean(1) - LA.mean(1))[s], pb.KEY[s]
    block = pb.T.block.astype(str).values[s]
    g, bl = SU._key_sum(d, key), np.unique(block)
    if len(bl) < 2:
        return g, np.nan
    jk = np.array([SU._key_sum(d[block != b], key[block != b]) for b in bl])
    return g, float(np.sqrt((len(bl) - 1) / len(bl) * ((jk - jk.mean()) ** 2).sum()))


def _switch(a, pal, T, sel, f, pool, cur, offer, members, out):
    """grow mode: switch pool clusters to a younger age subgroup when that raises the selecting targets' score"""
    alias = {s: f"{s}@sub{y}" for s, y in offer.items()}
    Sx = pd.concat([members(f, s, cur[s], pool[s]) for s in pool]
                   + [members(f, s, y, pool[s]).assign(source=alias[s]) for s, y in offer.items()])
    pb = model.Problem(pal, T, Sx, model.Rule(min_n=a.min_n), a.recipient_suffix)
    pb.set_selecting(sel)
    pos = {s: k for k, s in enumerate(pb.SRC)}
    se = Search(pb, threads=a.threads)
    cols = {s: pos[s] for s in pool}
    fit = lambda c: se.full_fit(list(c.values()))[0]
    L0, rows, left, rnd = fit(cols), [], {s: y for s, y in offer.items() if alias[s] in pos}, 0
    while left:
        GS = {s: _gain_se(pb, L0, fit(cols | {s: pos[alias[s]]})) for s in left}
        ok = {s: g for s, (g, e) in GS.items() if g > 0 and g > a.switch_se * (e if np.isfinite(e) else np.inf)}
        best = max(ok, key=ok.get) if ok else None
        rows += [dict(round=rnd, source=s, from_sub=cur[s], to_sub=left[s], gain=g, se=e, applied=bool(s == best))
                 for s, (g, e) in GS.items()]
        if best is None:
            break
        print(f"   switch {best}: subgroup {cur[best]} -> {left[best]} (gain {GS[best][0]:.4g}, se {GS[best][1]:.3g})", flush=True)
        cols[best], cur[best] = pos[alias[best]], left.pop(best)
        L0 = fit(cols)
        rnd += 1
    se.close()
    pd.DataFrame(rows).to_csv(os.path.join(out, "switches.tsv"), sep="\t", index=False)


# ---------------------------------------------------------------------------- other commands
def cmd_tables(a):
    runs = SU.chain_tables(a.chain, P.Palettes(a.palettes), a.rule)
    print(f"{len(runs)} floor tables; {a.chain}/runs.tsv, {a.chain}/sample_map.tsv")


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

    p = sub.add_parser("tables", help="mixmodel-format tables of a finished chain (for make_mixmodel_browser.py)")
    p.add_argument("--chain", required=True)
    p.add_argument("--palettes", required=True)
    p.add_argument("--rule", default="2-SE")
    p.set_defaults(func=cmd_tables)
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
    g.add_argument("--whole-sources", action="store_true", help="a target may use a source only if all its members (at the floor) are eligible, never a subset: each source is the same individuals for every target")
    g.add_argument("--recipient-suffix", default="_r", help="suffix of recipient-only populations")
    g.add_argument("--merge-subgroups", action="store_true",
                   help="ignore a `sub` column (age subgroups) and treat each cluster as one source; by default its "
                        "subgroups are alternative sources <cluster>@sub<N>, at most one per model")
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

    p = sub.add_parser("chain", help="sequential source-age chain: a growing source pool, all targets refitted")
    p.add_argument("--palettes", required=True)
    p.add_argument("--targets", required=True, help="sample_id, age [, key, block, ...]")
    p.add_argument("--sources", required=True, help="sample_id, source, age [, label, ...]")
    p.add_argument("--out", required=True)
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--floors", required=True, help="source-age floors, e.g. 5000,4750,4500 (run old to young)")
    p.add_argument("--membership", choices=["fixed", "grow"], required=True,
                   help="fixed: a cluster keeps its members from the floor it entered; grow: all members at least the floor old")
    p.add_argument("--gap", type=float, default=300, help="targets at least this much younger than a floor select its additions")
    p.add_argument("--bin", type=float, default=25, help="target age bin (years) for --gap")
    p.add_argument("--add-max", type=int, default=10, help="most sources a floor can add")
    p.add_argument("--rule", default="2-SE", help="level (levels.tsv rule) that picks a floor's additions")
    p.add_argument("--min-n", type=int, default=3)
    p.add_argument("--recipient-suffix", default="_r")
    p.add_argument("--source-members", choices=["fit", "skip"], default="fit",
                   help="skip: targets that are members of a pool source are not fitted at that floor")
    p.add_argument("--block-by", help="target column to use as jackknife block (default: block)")
    p.add_argument("--min-keys", type=int, default=0, help="no additions/switches when selecting targets span fewer keys")
    p.add_argument("--switch-se", type=float, default=0.0, help="grow: switch only if gain > this many jackknife SE")
    p.add_argument("--include", help="sources always in the pool from the first floor on (comma list or @file)")
    g = p.add_argument_group("search (first floor: kmin..kmax; later floors: pool .. pool + add-max)")
    g.add_argument("--kmin", type=int, default=5)
    g.add_argument("--kmax", type=int, default=30)
    g.add_argument("--screen", type=int, default=25)
    g.add_argument("--screen-confirm", type=int, default=100)
    g.add_argument("--confirm-every", type=int, default=0)
    g.add_argument("--max-swaps", type=int, default=50)
    g.add_argument("--levels", default="1,2,3,4")
    g.add_argument("--fixed-k", default="")
    p.set_defaults(func=cmd_chain)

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
