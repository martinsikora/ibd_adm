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
    """writes path_se.tsv, levels.tsv, weights_<rule>.tsv and block_means.tsv; returns the levels"""
    path = pd.read_csv(os.path.join(run_dir, "path.tsv"), sep="\t")
    LL = np.load(os.path.join(run_dir, "ll.npy"))
    T = pd.read_csv(os.path.join(run_dir, "targets.tsv"), sep="\t", keep_default_na=False, na_values=[""])
    scored = T.scored.values.astype(bool)
    R, kb = se_path(path, LL, T, scored, levels)
    R.to_csv(os.path.join(run_dir, "path_se.tsv"), sep="\t", index=False)
    L = choose(R, kb, levels, fixed)
    L.to_csv(os.path.join(run_dir, "levels.tsv"), sep="\t", index=False)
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
    return L
