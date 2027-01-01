"""Synthetic checks for srcsel: run with  python -m pytest tools/srcsel/tests

Donor populations have random IBD profiles; source groups are noisy samples of a few of them;
targets are known mixtures of three sources. The selection must recover the three sources and the
fixed-set fit must equal a direct NNLS.
"""
import os
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
import yaml
from scipy.optimize import nnls

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, "..", "srcsel.py")
sys.path.insert(0, os.path.join(HERE, ".."))
import members  # noqa: E402
import model  # noqa: E402
import palettes  # noqa: E402

rng = np.random.default_rng(1)
ND, NSRC, NMEM, NT = 60, 12, 8, 40
TRUE = [0, 4, 9]


def _palette(mu, total=4000.0):
    """odd/even palettes drawn around a donor profile"""
    return np.stack([rng.poisson(mu * total / 2) for _ in (0, 1)]).astype(float)


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    d = tmp_path_factory.mktemp("srcsel")
    prof = rng.dirichlet(np.full(ND, 0.4), size=NSRC)
    samples, pops, X, src, tgt = [], [], [], [], []
    for k in range(NSRC):
        for m in range(NMEM):
            s = f"s{k}_{m}"
            samples.append(s)
            pops.append(f"D{k % ND}")
            X.append(_palette(prof[k]))
            src.append(dict(sample_id=s, source=f"src{k}", age=2000 + 10 * m, latitude=50.0, longitude=10.0))
    w = rng.dirichlet(np.ones(len(TRUE)), size=NT)
    for t in range(NT):
        s = f"t{t}"
        samples.append(s)
        pops.append(f"D{t % 5}")
        X.append(_palette(w[t] @ prof[TRUE]))
        tgt.append(dict(sample_id=s, key=f"k{t % 10}", age=1000, block=f"b{t % 8}"))
    X = np.stack(X, axis=1)
    np.savez(d / "pal.npz", samples=np.array(samples), pop=np.array(pops), donors=np.array([f"D{j}" for j in range(ND)]),
             X=X.astype(np.float32))
    pd.DataFrame(src).to_csv(d / "sources.tsv", sep="\t", index=False)
    pd.DataFrame(tgt).to_csv(d / "targets.tsv", sep="\t", index=False)
    return d


def test_selection_recovers_true_sources(data):
    out = data / "run"
    subprocess.run([sys.executable, TOOL, "run", "--palettes", str(data / "pal.npz"), "--targets", str(data / "targets.tsv"),
                    "--sources", str(data / "sources.tsv"), "--out", str(out), "--threads", "2", "--kmin", "1",
                    "--kmax", "6"], check=True, capture_output=True)
    path = pd.read_csv(out / "path.tsv", sep="\t")
    L = pd.read_csv(out / "levels.tsv", sep="\t")
    k = int(L.step[L.rule == "2-SE"].iloc[0])
    chosen = set(path.sources[k].split(";"))
    assert {f"src{j}" for j in TRUE} <= chosen
    assert len(chosen) <= 4
    W = pd.read_csv(out / f"weights_step{k}.tsv", sep="\t")
    assert np.allclose(W.drop(columns=["sample_id", "key"]).sum(1), 1)


def test_fixed_set_equals_direct_nnls(data):
    pal = palettes.Palettes(str(data / "pal.npz"))
    T = pd.read_csv(data / "targets.tsv", sep="\t")
    S = pd.read_csv(data / "sources.tsv", sep="\t")
    pb = model.Problem(pal, T, S, model.Rule(gap=300, cap=3300))
    pos = {s: k for k, s in enumerate(pb.SRC)}
    sel = [pos[f"src{j}"] for j in (0, 4, 9, 2)]
    for i in range(5):
        ll, coef = pb.fit_full(i, sel)
        A = np.column_stack([pal.X[:, [pal.row[s] for s in S.sample_id[S.source == pb.SRC[k]]]].sum(0).mean(0) for k in sel])
        y = pal.X[:, pal.row[T.sample_id[i]]].sum(0)
        c, _ = nnls(A, y / y.sum())
        assert np.allclose(coef, c, atol=1e-8)
        assert np.all(np.isfinite(ll))


def test_members_drops_outlier(data):
    pal = palettes.Palettes(str(data / "pal.npz"))
    S = pd.read_csv(data / "sources.tsv", sep="\t")
    S.loc[S.sample_id == "s0_0", "sample_id"] = "s5_0"     # a member of another source planted in src0
    S = S.drop_duplicates("sample_id", keep="first")
    cur, rep = members.curate(S, pal, max_age_dev=1000, max_km=500, mad_k=3, mode="trim")
    assert rep.status[rep.sample_id == "s5_0"].iloc[0].startswith("palette")
    assert (rep.status == "kept").sum() >= len(S) - 3


def _run(data, out, *extra):
    subprocess.run([sys.executable, TOOL, "run", "--palettes", str(data / "pal.npz"), "--targets", str(data / "targets.tsv"),
                    "--sources", str(data / "sources.tsv"), "--out", str(out), "--threads", "2", "--kmin", "1",
                    "--kmax", "5", *extra], check=True, capture_output=True)


def test_include_is_kept(data):
    out = data / "run_include"
    _run(data, out, "--include", "src7")
    path = pd.read_csv(out / "path.tsv", sep="\t")
    assert all("src7" in s.split(";") for s in path.sources)


def test_slices_floor_limits_members(data):
    out = data / "run_slices"
    _run(data, out, "--slices", "2050,2000")
    L = pd.read_csv(out / "slices_levels.tsv", sep="\t")
    assert set(L.floor) == {2050, 2000}
    # members are aged 2000-2070: a floor of 2050 leaves 3 of 8 eligible per source
    pal = palettes.Palettes(str(data / "pal.npz"))
    T = pd.read_csv(data / "targets.tsv", sep="\t")
    S = pd.read_csv(data / "sources.tsv", sep="\t")
    assert model.Problem(pal, T, S, model.Rule(floor=2050)).CNT.max() == 3
    assert model.Problem(pal, T, S, model.Rule(floor=2000)).CNT.max() == NMEM


def test_floor_runs_collect_like_slices(data):
    # the same floors as test_slices_floor_limits_members, run one by one into the slice layout, then collected
    out = data / "run_floors"
    for c in ("2050", "2000"):
        _run(data, out / f"floor_{c}", "--floor", c)
    subprocess.run([sys.executable, TOOL, "collect", "--run", str(out)], check=True, capture_output=True)
    if not (data / "run_slices" / "slices_levels.tsv").exists():
        _run(data, data / "run_slices", "--slices", "2050,2000")
    for f in ("slices_levels.tsv", "slices_block_means.tsv"):
        a = pd.read_csv(out / f, sep="\t")
        b = pd.read_csv(data / "run_slices" / f, sep="\t")
        pd.testing.assert_frame_equal(a, b)


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="snakemake not on PATH")
def test_snakefile_runs_floors(data):
    out = data / "run_smk"
    cfg = data / "slices.yaml"
    cfg.write_text(yaml.safe_dump(dict(
        python=sys.executable, out=str(out), palettes=str(data / "pal.npz"), targets=str(data / "targets.tsv"),
        sources=str(data / "sources.tsv"), floors=[2050, 2000], threads=2,
        run=dict(kmin=1, kmax=5), plots=dict(by="block", rule="2-SE"))))
    subprocess.run(["snakemake", "-s", os.path.join(HERE, "..", "Snakefile"), "--configfile", str(cfg), "--cores", "2",
                    "--directory", str(data), "--quiet"], check=True, capture_output=True)
    L = pd.read_csv(out / "slices_levels.tsv", sep="\t")
    assert set(L.floor) == {2050, 2000}
    assert (out / "figures" / "progression.png").exists()
    ref = pd.read_csv(data / "run_floors" / "slices_levels.tsv", sep="\t") if (data / "run_floors").exists() else None
    if ref is not None:
        pd.testing.assert_frame_equal(L, ref)


def test_age_rule_is_opt_in(data):
    pal = palettes.Palettes(str(data / "pal.npz"))
    T = pd.read_csv(data / "targets.tsv", sep="\t")
    S = pd.read_csv(data / "sources.tsv", sep="\t")
    # targets are 1000 years old, members 2000-2070
    assert model.Problem(pal, T, S, model.Rule()).CNT.min() == NMEM                  # no rule: all eligible
    assert model.Problem(pal, T, S, model.Rule(gap=300, cap=3300)).CNT.min() == NMEM
    assert model.Problem(pal, T, S, model.Rule(cap=500)).CNT.max() == 0               # all too old
    assert model.Problem(pal, T, S, model.Rule(gap=1025)).CNT.max() == 3              # bin edge 1025 + gap: members >= 2050


def test_whole_sources(data):
    pal = palettes.Palettes(str(data / "pal.npz"))
    T = pd.read_csv(data / "targets.tsv", sep="\t")
    S = pd.read_csv(data / "sources.tsv", sep="\t")
    # targets 1000 years old, members 2000-2070: gap 1025 leaves 3 of NMEM members eligible
    pb = model.Problem(pal, T, S, model.Rule(gap=1025))
    assert pb.AV.all() and pb.CNT.max() == 3
    pb = model.Problem(pal, T, S, model.Rule(gap=1025, whole=True))
    assert not pb.AV.any() and (pb.P == 0).all()                                    # subsets refused
    assert model.Problem(pal, T, S, model.Rule(gap=1025, floor=2050, whole=True)).AV.all()   # floor: all of what is left
    assert model.Problem(pal, T, S, model.Rule(gap=300, whole=True)).AV.all()

@pytest.mark.parametrize("membership", ["fixed", "grow"])
def test_chain_pool_and_membership(data, membership):
    out = data / f"chain_{membership}"
    subprocess.run([sys.executable, TOOL, "chain", "--palettes", str(data / "pal.npz"), "--targets", str(data / "targets.tsv"),
                    "--sources", str(data / "sources.tsv"), "--out", str(out), "--threads", "2", "--kmin", "1", "--kmax", "5",
                    "--floors", "2050,2000", "--membership", membership, "--add-max", "3"], check=True, capture_output=True)
    P1 = pd.read_csv(out / "floor_2050" / "pool.tsv", sep="\t")
    P2 = pd.read_csv(out / "floor_2000" / "pool.tsv", sep="\t")
    assert set(P1.source) <= set(P2.source)                                    # the pool only grows
    path = pd.read_csv(out / "floor_2000" / "path.tsv", sep="\t")
    assert all(set(P1.source) <= set(s.split(";")) for s in path.sources)      # and is in every model
    old = P2[P2.entry_floor == 2050]
    # members aged 2000-2070: 3 at least 2050 old, NMEM at least 2000 old
    assert (old.n_members == (3 if membership == "fixed" else NMEM)).all()
    W = pd.read_csv(out / "floor_2000" / "levels.tsv", sep="\t")
    assert (W.K >= len(P1)).all()

def test_members_palette_check_skips_small_sources(data):
    pal = palettes.Palettes(str(data / "pal.npz"))
    S = pd.read_csv(data / "sources.tsv", sep="\t")
    S.loc[S.sample_id == "s0_0", "sample_id"] = "s5_0"     # planted outlier, as in test_members_drops_outlier
    S = S.drop_duplicates("sample_id", keep="first")
    keep = ["s5_0"] + list(S.sample_id[(S.source == S.source[S.sample_id == "s5_0"].iloc[0]) & (S.sample_id != "s5_0")][:3])
    small = S[S.sample_id.isin(keep)]                          # a 4-member source holding the outlier
    cur, rep = members.curate(small, pal, mad_k=3)              # default mad_min_n=5: no palette check
    assert (rep.status == "kept").all() and len(cur) == 4
    cur, rep = members.curate(small, pal, mad_k=3, mad_min_n=3)
    assert not (rep.status == "kept").all()


@pytest.mark.parametrize("membership", ["fixed", "grow"])
def test_chain_age_subgroups(data, membership):
    """two age subgroups per cluster (4 members at 2300-2330 = sub 0, 4 at 2040-2070 = sub 1): a cluster enters with
    its oldest qualifying subgroup; fixed keeps it, grow switches only where switches.tsv applied a gain > 0"""
    S = pd.read_csv(data / "sources.tsv", sep="\t")
    m = S.sample_id.str.split("_").str[1].astype(int)
    S["sub"] = (m >= 4).astype(int)
    S["age"] = np.where(m < 4, 2300 + 10 * m, 2000 + 10 * m)
    S.to_csv(data / "sources_sub.tsv", sep="\t", index=False)
    out = data / f"chain_sub_{membership}"
    subprocess.run([sys.executable, TOOL, "chain", "--palettes", str(data / "pal.npz"), "--targets", str(data / "targets.tsv"),
                    "--sources", str(data / "sources_sub.tsv"), "--out", str(out), "--threads", "2", "--kmin", "1", "--kmax", "5",
                    "--floors", "2300,2000", "--membership", membership, "--add-max", "3"], check=True, capture_output=True)
    P1 = pd.read_csv(out / "floor_2300" / "pool.tsv", sep="\t")
    P2 = pd.read_csv(out / "floor_2000" / "pool.tsv", sep="\t").set_index("source")
    assert (P1["sub"] == 0).all() and (P1.age_min >= 2300).all()                # entered with the oldest subgroup
    old = P2.loc[P1.source]
    if membership == "fixed":
        assert (old["sub"] == 0).all() and (old.n_members == 4).all()
        assert not (out / "floor_2000" / "switches.tsv").exists()
    else:
        W = pd.read_csv(out / "floor_2000" / "switches.tsv", sep="\t")
        done = set(W.source[W.applied])
        assert set(W.source) == set(P1.source)                                   # every old cluster was offered sub 1
        assert (W.gain[W.applied] > 0).all()
        assert all(old.loc[s, "sub"] == (1 if s in done else 0) for s in old.index)
        assert all(old.loc[s, "age_max"] < 2300 for s in done)                   # switched: younger members only
    used = pd.read_csv(out / "floor_2000" / "sources_input.tsv", sep="\t")
    assert used.groupby("source")["sub"].nunique().max() == 1                    # one subgroup per cluster at a time


def test_run_subgroups_are_alternatives(data):
    """age subgroups (`sub`) become <cluster>@sub<N> sources; every model holds at most one per cluster, and the true
    clusters are still found (through one of their subgroups)"""
    S = pd.read_csv(data / "sources.tsv", sep="\t")
    m = S.sample_id.str.split("_").str[1].astype(int)
    S["sub"] = (m >= 4).astype(int)
    S.to_csv(data / "sources_sub_run.tsv", sep="\t", index=False)
    out = data / "run_sub"
    subprocess.run([sys.executable, TOOL, "run", "--palettes", str(data / "pal.npz"), "--targets", str(data / "targets.tsv"),
                    "--sources", str(data / "sources_sub_run.tsv"), "--out", str(out), "--threads", "2", "--kmin", "1",
                    "--kmax", "8"], check=True, capture_output=True)
    path = pd.read_csv(out / "path.tsv", sep="\t")
    for s in path.sources:
        cl = [x.split("@sub")[0] for x in s.split(";")]
        assert len(cl) == len(set(cl)) and all("@sub" in x for x in s.split(";"))
    L = pd.read_csv(out / "levels.tsv", sep="\t")
    chosen = {x.split("@sub")[0] for x in path.sources[int(L.step[L.rule == "2-SE"].iloc[0])].split(";")}
    assert {f"src{j}" for j in TRUE} <= chosen
    r = subprocess.run([sys.executable, TOOL, "run", "--palettes", str(data / "pal.npz"), "--targets", str(data / "targets.tsv"),
                        "--sources", str(data / "sources_sub_run.tsv"), "--out", str(data / "run_sub_bad"), "--threads", "2",
                        "--fixed", "src0@sub0,src0@sub1"], capture_output=True, text=True)
    assert r.returncode != 0 and "two age subgroups" in r.stderr


def test_chain_source_members_skipped(data):
    """--source-members skip: targets that are members of a pool source are not fitted (zero weights, NaN ll) and are
    listed in source_members.tsv; --min-keys stops additions; --switch-se stops switches"""
    S = pd.read_csv(data / "sources_sub.tsv", sep="\t")
    T = pd.read_csv(data / "targets.tsv", sep="\t")
    T.loc[:3, "age"] = 2400                                              # t0..t3: old targets, also members of src0
    S = pd.concat([S, pd.DataFrame(dict(sample_id=T.sample_id[:4], source="src0", age=2400.0, sub=0,
                                        latitude=50.0, longitude=10.0))])
    S.to_csv(data / "sources_mem.tsv", sep="\t", index=False)
    T.to_csv(data / "targets_mem.tsv", sep="\t", index=False)
    out = data / "chain_mem"
    subprocess.run([sys.executable, TOOL, "chain", "--palettes", str(data / "pal.npz"), "--targets", str(data / "targets_mem.tsv"),
                    "--sources", str(data / "sources_mem.tsv"), "--out", str(out), "--threads", "2", "--kmin", "1", "--kmax", "5",
                    "--floors", "2300,2000", "--membership", "grow", "--add-max", "3", "--source-members", "skip",
                    "--block-by", "key", "--min-keys", "50", "--switch-se", "1000"], check=True, capture_output=True)
    for f in (2300, 2000):
        d = out / f"floor_{f}"
        M = pd.read_csv(d / "source_members.tsv", sep="\t")
        P = pd.read_csv(d / "pool.tsv", sep="\t")
        assert set(M.source) == set(P.source)
        Tt = pd.read_csv(d / "targets.tsv", sep="\t", keep_default_na=False)
        mem = set(M.sample_id[M.is_target])
        assert set(Tt.sample_id[Tt.source_member != ""]) == mem
        L = pd.read_csv(d / "levels.tsv", sep="\t")
        W = pd.read_csv(d / f"weights_step{int(L.step[L.rule == '2-SE'].iloc[0])}.tsv", sep="\t").set_index("sample_id")
        assert (W.loc[list(mem)].drop(columns="key").values == 0).all()
        assert (W.drop(index=list(mem)).drop(columns="key").sum(1) > 0.99).all()
    if "src0" in set(pd.read_csv(out / "floor_2300" / "pool.tsv", sep="\t").source):
        assert {"t0", "t1", "t2", "t3"} <= set(pd.read_csv(out / "floor_2300" / "source_members.tsv", sep="\t").sample_id)
    P1 = pd.read_csv(out / "floor_2300" / "pool.tsv", sep="\t")
    P2 = pd.read_csv(out / "floor_2000" / "pool.tsv", sep="\t")
    assert set(P1.source) == set(P2.source)                              # min-keys: nothing added at 2000
    assert not (out / "floor_2000" / "switches.tsv").exists()              # nor switched


def test_chain_mixmodel_tables(data):
    """chain floors write mixmodel-format tables: fitted targets sum to 1, every pool-source member is one p = 1 source
    row (skipped targets included); runs.tsv and sample_map.tsv cover every floor and individual"""
    out = data / "chain_mem"                                    # from test_chain_source_members_skipped
    R = pd.read_csv(out / "runs.tsv", sep="\t")
    assert len(R) == 2
    sm = pd.read_csv(out / "sample_map.tsv", sep="\t")
    for f in (2300, 2000):
        X = pd.read_csv(out / f"floor_{f}" / "mixmodel_2-SE.tsv.gz", sep="\t")
        assert list(X.columns) == ["sample_id", "label", "pop_id", "group", "source_pop", "p"]
        assert np.allclose(X.groupby("sample_id").p.sum(), 1)
        M = pd.read_csv(out / f"floor_{f}" / "source_members.tsv", sep="\t")
        src = X[X.group == "source"]
        assert set(src.sample_id) == set(M.sample_id) and (src.p == 1).all()
        assert set(zip(src.sample_id, src.source_pop)) == set(zip(M.sample_id, M.source))
        assert not set(X.sample_id[X.group == "target"]) & set(M.sample_id)
        assert set(X.sample_id) <= set(sm.sample_id)
    r = subprocess.run([sys.executable, TOOL, "tables", "--chain", str(out), "--palettes", str(data / "pal.npz")],
                       capture_output=True, text=True)
    assert r.returncode == 0 and "2 floor tables" in r.stdout


def test_chain_include_always_on(data):
    """chain --include: the named sources are in the pool from the first floor on, even if the search would not add them"""
    out = data / "chain_inc"
    subprocess.run([sys.executable, TOOL, "chain", "--palettes", str(data / "pal.npz"), "--targets", str(data / "targets.tsv"),
                    "--sources", str(data / "sources.tsv"), "--out", str(out), "--threads", "2", "--kmin", "1", "--kmax", "6",
                    "--floors", "2000", "--membership", "fixed", "--add-max", "3", "--include", "src2,src7"],
                   check=True, capture_output=True)
    P = pd.read_csv(out / "floor_2000" / "pool.tsv", sep="\t")
    assert {"src2", "src7"} <= set(P.source)
    assert {f"src{k}" for k in TRUE} <= set(P.source)
