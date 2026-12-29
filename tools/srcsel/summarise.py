"""Model choice along a selection path, and per-target weights of the chosen models.

Score of step k = sum over keys of the key-mean held-out ll; best = the step with the highest score.
SE_k = leave-one-block-out jackknife SE of (score_k - score_best) over the targets (blocks from the
targets' block column). The m-SE model is the smallest step with score_k >= score_best - m * SE_k.
"""
import os

import numpy as np
import pandas as pd


def _key_sum(d, key):
    return float(pd.Series(d).groupby(key).mean().sum())


def se_path(path, LL, targets, scored, levels=(1, 2, 3, 4)):
    key = targets.key.astype(str).values[scored]
    block = targets.block.astype(str).values[scored]
    m = LL.mean(2)[:, scored]                        # steps x scored targets
    sc = np.array([_key_sum(x, key) for x in m])
    kb = int(np.argmax(sc))
    blocks = np.unique(block)
    rows = []
    for k in range(len(m)):
        d = m[k] - m[kb]
        diff = _key_sum(d, key)
        if len(blocks) > 1:
            jk = np.array([_key_sum(d[block != b], key[block != b]) for b in blocks])
            se = float(np.sqrt((len(blocks) - 1) / len(blocks) * ((jk - jk.mean()) ** 2).sum()))
        else:
            se = np.nan
        r = dict(step=k, K=int(path.K.iloc[k]), score=sc[k], diff_best=diff, se=se)
        r.update({f"within_{x}se": diff >= -x * se for x in levels})
        rows.append(r)
    return pd.DataFrame(rows), kb


def choose(R, kb, levels=(1, 2, 3, 4), fixed=()):
    out = [dict(rule="best", step=kb)]
    for x in levels:
        ok = R[R[f"within_{x}se"]]
        out.append(dict(rule=f"{x}-SE", step=int(ok.step.min()) if len(ok) else kb))
    for K in fixed:
        s = R.step[R.K == K]
        if len(s):
            out.append(dict(rule=f"K={K}", step=int(s.iloc[0])))
    return pd.DataFrame(out).merge(R[["step", "K", "score", "diff_best", "se"]], on="step")


def weights(run_dir, step, path):
    W = np.load(os.path.join(run_dir, "weights.npz"))[f"w{step}"]
    return pd.DataFrame(W, columns=path.sources.iloc[step].split(";"))


def summarise(run_dir, levels=(1, 2, 3, 4), fixed=()):
    """writes path_se.tsv, weights_step<k>.tsv, block_means.tsv and, last, levels.tsv (so a levels.tsv marks a
    finished run); returns the levels"""
    path = pd.read_csv(os.path.join(run_dir, "path.tsv"), sep="\t")
    LL = np.load(os.path.join(run_dir, "ll.npy"))
    T = pd.read_csv(os.path.join(run_dir, "targets.tsv"), sep="\t", keep_default_na=False, na_values=[""])
    scored = T.scored.values.astype(bool)
    if "selects" in T:                               # chain floors: only the selecting targets choose the model
        scored &= T.selects.values.astype(bool)
    R, kb = se_path(path, LL, T, scored, levels)
    R.to_csv(os.path.join(run_dir, "path_se.tsv"), sep="\t", index=False)
    L = choose(R, kb, levels, fixed)
    means = []
    for r in L.drop_duplicates("step").itertuples():
        W = weights(run_dir, r.step, path)
        W.insert(0, "key", T.key.values)
        W.insert(0, "sample_id", T.sample_id.values)
        W.to_csv(os.path.join(run_dir, f"weights_step{r.step}.tsv"), sep="\t", index=False)
        m = W.drop(columns=["sample_id", "key"]).groupby(T.block.astype(str).values).mean()
        m = m.stack().rename("w").reset_index().rename(columns={"level_0": "block", "level_1": "source"})
        m.insert(0, "K", r.K)
        m.insert(0, "step", r.step)
        means.append(m[m.w > 0])
    pd.concat(means).to_csv(os.path.join(run_dir, "block_means.tsv"), sep="\t", index=False)
    L.to_csv(os.path.join(run_dir, "levels.tsv"), sep="\t", index=False)
    return L


# ---------------------------------------------------------------------------- source-age slices
def floors(run_dir):
    """finished floors of a slice run (folders floor_<age> with a levels.tsv), old to young"""
    return sorted((int(d.split("_", 1)[1]) for d in os.listdir(run_dir)
                   if d.startswith("floor_") and d.split("_", 1)[1].isdigit()
                   and os.path.exists(os.path.join(run_dir, d, "levels.tsv"))), reverse=True)


def collect(run_dir):
    """writes slices_levels.tsv and slices_block_means.tsv of a slice run from all its finished floors;
    returns the levels"""
    F = floors(run_dir)
    if not F:
        raise SystemExit(f"{run_dir}: no finished floor_<age> folders")
    L, M = [], []
    for c in F:
        d = os.path.join(run_dir, f"floor_{c}")
        L.append(pd.read_csv(os.path.join(d, "levels.tsv"), sep="\t").assign(floor=c))
        M.append(pd.read_csv(os.path.join(d, "block_means.tsv"), sep="\t").assign(floor=c))
    L = pd.concat(L)
    L.to_csv(os.path.join(run_dir, "slices_levels.tsv"), sep="\t", index=False)
    pd.concat(M).to_csv(os.path.join(run_dir, "slices_block_means.tsv"), sep="\t", index=False)
    return L


# ---------------------------------------------------------------------------- mixmodel-format tables (chains)
MIX_COLS = ["sample_id", "label", "pop_id", "group", "source_pop", "p"]


def mixmodel_table(floor_dir, pal, rule="2-SE"):
    """floor_<F>/mixmodel_<rule>.tsv.gz in mixmodel_ibd.R's long format (sample_id, label, pop_id, group, source_pop, p),
    readable by ibd_adm's make_mixmodel_browser.py: one row per target and source with p > 0 under `rule` (group
    target), and, when the floor has source_members.tsv, one row of p = 1 per member of every pool source (group
    source, source_pop = its source). A target that is a source member and was not fitted (targets.tsv
    source_member) is shown as a source; a fitted one keeps its fit. pop_id is each individual's palette population."""
    L = pd.read_csv(os.path.join(floor_dir, "levels.tsv"), sep="\t")
    step = int(L.step[L.rule == rule].iloc[0])
    T = pd.read_csv(os.path.join(floor_dir, "targets.tsv"), sep="\t", keep_default_na=False, na_values=[""])
    W = pd.read_csv(os.path.join(floor_dir, f"weights_step{step}.tsv"), sep="\t").drop(columns="key")
    lab = next(c for c in ("label", "group_label", "key") if c in T)
    pop = lambda ids: [pal.pop[pal.row[s]] for s in ids]
    out = W.melt(id_vars="sample_id", var_name="source_pop", value_name="p")
    out = out[out.p > 0].merge(T[["sample_id", lab]].rename(columns={lab: "label"}), on="sample_id")
    out["group"] = "target"
    mf = os.path.join(floor_dir, "source_members.tsv")
    if os.path.exists(mf):
        M = pd.read_csv(mf, sep="\t", keep_default_na=False, na_values=[""])
        fitted = set(T.sample_id) - (set(T.sample_id[T.source_member != ""]) if "source_member" in T else set())
        M = M[~M.sample_id.isin(fitted)]
        out = pd.concat([out[~out.sample_id.isin(M.sample_id)],
                         pd.DataFrame(dict(sample_id=M.sample_id, label=M.label if "label" in M else M.source,
                                           group="source", source_pop=M.source, p=1.0))])
    out["pop_id"] = pop(out.sample_id)
    out = out[MIX_COLS].sort_values(["group", "sample_id", "p"], ascending=[False, True, False])
    out.to_csv(os.path.join(floor_dir, f"mixmodel_{rule}.tsv.gz"), sep="\t", index=False)
    return out


def chain_tables(chain_dir, pal, rule="2-SE"):
    """mixmodel tables of every finished floor of a chain, and at the chain root sample_map.tsv (sample_id, pop_id;
    all individuals of all tables, oldest first) and runs.tsv (label, table: one --run per floor, old to young) for
    make_mixmodel_browser.py"""
    runs, age, pops = [], {}, {}
    for f in floors(chain_dir):
        d = os.path.join(chain_dir, f"floor_{f}")
        X = mixmodel_table(d, pal, rule)
        P = pd.read_csv(os.path.join(d, "pool.tsv"), sep="\t")
        T = pd.read_csv(os.path.join(d, "targets.tsv"), sep="\t", keep_default_na=False, na_values=[""])
        if "age" in T:
            age.update(zip(T.sample_id, T.age))
        mf = os.path.join(d, "source_members.tsv")
        if os.path.exists(mf):
            M = pd.read_csv(mf, sep="\t")
            age.update({s: a for s, a in zip(M.sample_id, M.age) if s not in age})
        pops.update(zip(X.sample_id, X.pop_id))
        n = int(P.new.sum()) if "new" in P else 0
        runs.append((f"{f} BP · {len(P)} sources ({'+' + str(n) if n else 'none'} new)",
                     os.path.abspath(os.path.join(d, f"mixmodel_{rule}.tsv.gz"))))
    sm = pd.DataFrame(dict(sample_id=list(pops), pop_id=list(pops.values())))
    sm["age"] = sm.sample_id.map(age)
    sm.sort_values(["age", "sample_id"], ascending=[False, True])[["sample_id", "pop_id"]].to_csv(
        os.path.join(chain_dir, "sample_map.tsv"), sep="\t", index=False)
    pd.DataFrame(runs, columns=["label", "table"]).to_csv(os.path.join(chain_dir, "runs.tsv"), sep="\t", index=False)
    return runs
