"""Per-individual IBD palettes split into two chromosome halves.

A palette is the total IBD (cM) an individual shares with each donor population. The selection
scores models on held-out chromosomes (fit on one half, predict the other), so palettes are kept
per half: odd and even autosomes, as the `evenodd` folds of mixmodel_cv.R.

File format (npz): samples (n), pop (n; each individual's population, pop_id1), donors (d),
X (2 x n x d, float32; X[0] = odd, X[1] = even chromosomes).
"""
import glob
import os
import re
from multiprocessing import Pool

import numpy as np
import pandas as pd


class Palettes:
    def __init__(self, path):
        z = np.load(path, allow_pickle=True)
        if "X" in z.files:
            X = z["X"]
            pop = z["pop"]
        else:  # earlier layout: X_odd, X_even, pop_id1
            X = np.stack([z["X_odd"], z["X_even"]])
            pop = z["pop_id1"]
        self.samples = z["samples"].astype(str)
        self.pop = pop.astype(str)
        self.donors = z["donors"].astype(str)
        self.X = X.astype(np.float64)
        self.row = {s: i for i, s in enumerate(self.samples)}
        self.col = {d: j for j, d in enumerate(self.donors)}

    def own_donor(self, sample, recipient_suffix="_r"):
        """donor column of the individual's own population (its pop, or the pop without the
        recipient-only suffix); None if that population is not a donor"""
        p = self.pop[self.row[sample]]
        if p in self.col:
            return self.col[p]
        if recipient_suffix and p.endswith(recipient_suffix):
            return self.col.get(p[: -len(recipient_suffix)])
        return None


def _read_chrom(args):
    path, chrom, samples = args
    d = pd.read_csv(path, sep="\t", usecols=["sample1", "pop_id1", "pop_id2", "ibd"], dtype=str)
    d = d[d.sample1 != "sample1"]  # tables concatenated per job can repeat the header line
    d["ibd"] = d.ibd.astype(float)
    if samples is not None:
        d = d[d.sample1.isin(samples)]
    return chrom, d


def build(tables_dir, prefix, out, samples=None, threads=4):
    """Sum the workflow's per-chromosome aggregation tables ({chrom}.{prefix}.ibd_pop.tsv.gz:
    one row per sample1 x donor population pop_id2 x chromosome) into odd/even palettes."""
    pat = re.compile(r"^(?:chr)?(\d+)\." + re.escape(prefix) + r"\.ibd_pop\.tsv\.gz$")
    files = {}
    for p in glob.glob(os.path.join(tables_dir, f"*.{prefix}.ibd_pop.tsv.gz")):
        m = pat.match(os.path.basename(p))
        if m:
            files[int(m.group(1))] = p
    if not files:
        raise SystemExit(f"no numbered {{chrom}}.{prefix}.ibd_pop.tsv.gz tables in {tables_dir}")
    keep = set(samples) if samples is not None else None
    with Pool(threads) as pool:
        parts = pool.map(_read_chrom, [(p, c, keep) for c, p in sorted(files.items())])
    smp = sorted(set().union(*[set(d.sample1) for _, d in parts]))
    don = sorted(set().union(*[set(d.pop_id2) for _, d in parts]))
    si, di = pd.Index(smp), pd.Index(don)
    X = np.zeros((2, len(smp), len(don)))
    pop = {}
    for chrom, d in parts:
        np.add.at(X[0 if chrom % 2 else 1], (si.get_indexer(d.sample1), di.get_indexer(d.pop_id2)), d.ibd.values)
        pop.update(zip(d.sample1, d.pop_id1))
    np.savez_compressed(out, samples=np.array(smp), pop=np.array([pop[s] for s in smp]), donors=np.array(don),
                        X=X.astype(np.float32))
    return dict(chromosomes=sorted(files), samples=len(smp), donors=len(don), total_cM=float(X.sum()))
