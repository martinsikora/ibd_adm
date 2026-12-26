"""Per-target barplots of a selection run at its chosen model sizes.

Rows: the chosen levels (levels.tsv; identical models shown once). Blocks: a targets.tsv column,
each with a mean bar, in order of size or of their mean of a column (block_order, 'col[:desc]'); blocks wrap into bands of at most `max_width` bars. Order within a block: one
or more targets.tsv columns ('col:desc' for descending). Colours: with a groups table (source,
group[, color]) each group gets a sequential colour map and its sources shades of it, ordered by
weight; without one, sources get a categorical palette in order of their largest mean weight.
The same source has the same colour in every row.
"""
import os
import textwrap

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, to_rgb  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

GROUP_MAPS = ["Greens", "Oranges", "Purples", "Blues", "brown", "Reds", "Greys", "YlOrBr"]
INK, INK2 = "#191919", "#666666"


def _cmap(name):
    if name == "brown":
        return LinearSegmentedColormap.from_list("brown", ["#f2e6da", "#3d2817"])
    if name.startswith("#"):
        r, g, b = to_rgb(name)
        return LinearSegmentedColormap.from_list(name, [(1 - 0.85 * (1 - r), 1 - 0.85 * (1 - g), 1 - 0.85 * (1 - b)), (r * 0.45, g * 0.45, b * 0.45)])
    return plt.get_cmap(name)


def colours(w_max, groups=None):
    """source -> colour, sources in legend order, group legend handles. w_max: source -> largest mean weight"""
    src = pd.DataFrame({"source": list(w_max)})
    src["w_max"] = src.source.map(w_max)
    if groups is None:
        src = src.sort_values(["w_max", "source"], ascending=[False, True])
        cyc = list(plt.get_cmap("tab20").colors) + list(plt.get_cmap("tab20b").colors)
        return {s: (cyc[i] if i < len(cyc) else (0.75, 0.75, 0.75)) for i, s in enumerate(src.source)}, list(src.source), []
    G = pd.read_csv(groups, sep="\t")
    src = src.merge(G, on="source", how="left")
    src["group"] = src.group.fillna("other")
    glist = list(dict.fromkeys(list(G.group.drop_duplicates()) + ["other"]))
    gcol = dict(zip(G.group, G.color)) if "color" in G else {}
    cmaps = {g: _cmap(gcol.get(g, GROUP_MAPS[i % len(GROUP_MAPS)])) for i, g in enumerate(glist)}
    src["gi"] = src.group.map(glist.index)
    src = src.sort_values(["gi", "w_max", "source"], ascending=[True, False, True])
    COL = {}
    for g, d in src.groupby("group", sort=False):
        for s, sh in zip(d.source, np.linspace(0.9, 0.3, len(d)) if len(d) > 1 else [0.7]):
            COL[s] = cmaps[g](sh)
    return COL, list(src.source), [Patch(color=cmaps[g](0.65), label=g) for g in glist if g in set(src.group)]


def barplot(run_dir, out, blocks=None, order=None, groups=None, rules=("best", "1-SE", "2-SE", "4-SE"),
            title="", max_width=230, legend_min=0.005, block_order=None):
    L = pd.read_csv(os.path.join(run_dir, "levels.tsv"), sep="\t")
    L = L[L.rule.isin(rules) | L.rule.str.startswith("K=")]
    L = L.assign(o=L.rule.map({r: i for i, r in enumerate(rules)}).fillna(len(rules))).sort_values(["o", "K"]).drop_duplicates("step")
    T = pd.read_csv(os.path.join(run_dir, "targets.tsv"), sep="\t", keep_default_na=False, na_values=[""])
    LEV = [(f"{r.rule}\n{r.K} sources", int(r.step)) for r in L.itertuples()]
    WM = {}
    for name, k in LEV:
        W = pd.read_csv(os.path.join(run_dir, f"weights_step{k}.tsv"), sep="\t").set_index("sample_id").drop(columns="key")
        WM[name] = W.reindex(T.sample_id)

    COL, order_src, fam = colours({s: max(W[s].mean() if s in W else 0 for W in WM.values())
                                   for s in set().union(*[set(W.columns) for W in WM.values()])}, groups)
    src = pd.DataFrame({"source": order_src})
    src["w_max"] = [max(W[s].mean() if s in W else 0 for W in WM.values()) for s in order_src]

    # blocks and order
    blk = T[blocks].astype(str) if blocks else pd.Series("all targets", index=T.index)
    T = T.assign(_blk=blk.values)
    keys = [c.split(":")[0] for c in (order or [])] or ["sample_id"]
    asc = [not c.endswith(":desc") for c in (order or [])] or [True]
    if block_order:                                   # blocks by their mean of a column, else by size
        c = block_order.split(":")[0]
        GRPS = list(T.groupby("_blk")[c].mean().sort_values(ascending=not block_order.endswith(":desc")).index)
    else:
        GRPS = list(T._blk.value_counts().index)
    GAP = 6
    wid = {g: max(int((T._blk == g).sum()) + 5, int(len(f"{g}  (n {(T._blk == g).sum()})") * 0.95)) + GAP for g in GRPS}
    bands, cur = [], []
    for g in GRPS:
        if cur and sum(wid[x] for x in cur) + wid[g] > max_width:
            bands.append(cur)
            cur = []
        cur.append(g)
    bands.append(cur)
    XW = max(sum(wid[x] for x in b) for b in bands) - GAP + 1
    NL = len(LEV)
    leg = src[src.w_max >= legend_min]
    ncol = 3 if len(leg) > 12 else 2
    HEAD, ROW, BGAP, LEGH = 1.5, 1.45, 0.55, 0.9 + 0.16 * np.ceil(len(leg) / ncol)
    FW = max(14, XW * 0.075 + 2.2)
    FH = HEAD + len(bands) * (NL * ROW + BGAP) + LEGH
    plt.rcParams.update({"font.size": 8.5, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(FW, FH))
    left, right = 1.6 / FW, 1 - 0.2 / FW
    y = FH - HEAD
    for band in bands:
        for li, (lev, _) in enumerate(LEV):
            y -= ROW
            ax = fig.add_axes([left, (y + 0.25) / FH, right - left, (ROW - 0.35) / FH])
            X = WM[lev]
            cols = [s for s in order_src if s in X.columns]
            x0 = 0
            for g in band:
                ids = T[T._blk == g].sort_values(keys, ascending=asc).sample_id
                Y = X.reindex(ids).fillna(0)
                mean, bt, bot = Y.mean(), 0.0, np.zeros(len(ids))
                xs = x0 + 4.5 + np.arange(len(ids))
                for s in cols:
                    if mean[s] > 0:
                        ax.bar(x0 + 1.5, mean[s], width=3, bottom=bt, color=COL[s], lw=0)
                        bt += mean[s]
                    ax.bar(xs, Y[s].values, width=0.92, bottom=bot, color=COL[s], lw=0)
                    bot += Y[s].values
                if li == 0:
                    ax.text(x0, 1.04, f"{g}  (n {len(ids)})", fontsize=9.5, color=INK, va="bottom")
                if li == NL - 1:
                    ax.text(x0 + 1.5, -0.03, "mean", fontsize=7, color=INK2, ha="center", va="top")
                x0 += wid[g]
            ax.set_xlim(-1, XW)
            ax.set_ylim(0, 1)
            ax.set_xticks([])
            ax.set_yticks([0, 1])
            ax.spines["bottom"].set_visible(False)
            ax.set_ylabel(lev, fontsize=9, color=INK, rotation=0, ha="right", va="center", labelpad=8)
        y -= BGAP
    lax = fig.add_axes([left, 0.1 / FH, right - left, (LEGH - 0.3) / FH])
    lax.axis("off")

    def fmt(v):
        return "  · " if pd.isna(v) or v == 0 else f"{v:.2f}"
    rows = []
    for s in leg.source:
        vals = " ".join(fmt(WM[n][s].mean() if s in WM[n] else np.nan) for n, _ in LEV)
        rows.append(Patch(color=COL[s], label=f"{s[:44]:<45s} {vals}"))
    lax.legend(handles=rows, loc="upper left", bbox_to_anchor=(-0.06, 1), ncol=ncol, frameon=False, handlelength=1.2,
               columnspacing=1.5, prop={"family": "DejaVu Sans Mono", "size": 7.4}, alignment="left", title_fontsize=9,
               title="sources (mean weight over all targets per level: " + " | ".join(n.replace("\n", " ") for n, _ in LEV)
                     + ";  · = not in that model)")
    if fam:
        fig.legend(handles=fam, loc="upper left", bbox_to_anchor=(0.01, 1 - 0.45 / FH), ncol=len(fam), frameon=False, fontsize=9.5)
    srt = ", ".join(order) if order else "sample_id"
    fig.suptitle((title + ". " if title else "") + f"Selected models at decreasing size; targets ordered by {srt}.",
                 x=0.01, ha="left", fontsize=11, color=INK, y=1 - 0.12 / FH)
    fig.savefig(out, dpi=130)
    plt.close(fig)


def progression(run_dir, out, by=None, rule="2-SE", groups=None, title="", block_order=None, ncols=2, legend_min=0.02):
    """Source-age slices: one panel per target group (`by`, a targets.tsv column), one bar per floor from old to
    young: the group's mean weights in the floor's `rule` model, over its targets with a usable source at that floor.
    Writes the numbers next to the figure (<out stem>.tsv)."""
    floors = sorted((int(d.split("_")[1]) for d in os.listdir(run_dir)          # finished floors
                     if d.startswith("floor_") and os.path.exists(os.path.join(run_dir, d, "levels.tsv"))), reverse=True)
    T = pd.read_csv(os.path.join(run_dir, f"floor_{floors[0]}", "targets.tsv"), sep="\t", keep_default_na=False, na_values=[""])
    T["_blk"] = T[by].astype(str) if by else "all targets"
    if block_order:
        c = block_order.split(":")[0]
        GRPS = list(T.groupby("_blk")[c].mean().sort_values(ascending=not block_order.endswith(":desc")).index)
    else:
        GRPS = list(T._blk.value_counts().index)
    rows, KS = [], {}
    for f in floors:
        d = os.path.join(run_dir, f"floor_{f}")
        L = pd.read_csv(os.path.join(d, "levels.tsv"), sep="\t")
        r = L[L.rule == rule].iloc[0]
        KS[f] = int(r.K)
        W = pd.read_csv(os.path.join(d, f"weights_step{int(r.step)}.tsv"), sep="\t").set_index("sample_id").drop(columns="key")
        W = W.reindex(T.sample_id).fillna(0)
        cov = W.sum(1).values > 0
        for g in GRPS:
            m = (T._blk == g).values
            n_cov = int((m & cov).sum())
            mean = W[m & cov].mean() if n_cov else W.iloc[:0].sum()
            for s, w in mean.items():
                if w > 0:
                    rows.append(dict(floor=f, K=int(r.K), rule=rule, block=g, n_targets=int(m.sum()), n_covered=n_cov, source=s, weight=w))
    R = pd.DataFrame(rows)
    R.to_csv(os.path.splitext(out)[0] + ".tsv", sep="\t", index=False)
    wmax = R.groupby("source").weight.max().to_dict()
    COL, order_src, fam = colours(wmax, groups)
    nr = int(np.ceil(len(GRPS) / ncols))
    leg = [s for s in order_src if wmax[s] >= legend_min]
    PW, PH = max(4.5, 0.32 * len(floors) + 1), 2.4
    FW = ncols * PW + 1.2
    lcol = max(2, int(FW / 4.3))
    LEGH = 0.8 + 0.17 * np.ceil(len(leg) / lcol)
    FH = 1.1 + nr * PH + LEGH
    plt.rcParams.update({"font.size": 8.5, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(FW, FH))
    x = np.arange(len(floors))
    for i, g in enumerate(GRPS):
        rr, cc = divmod(i, ncols)
        ax = fig.add_axes([(0.8 + cc * PW) / FW, (FH - 1.1 - (rr + 1) * PH + 0.55) / FH, (PW - 0.6) / FW, (PH - 0.95) / FH])
        D = R[R.block == g]
        bot = np.zeros(len(floors))
        for s in order_src:
            v = D[D.source == s].set_index("floor").weight.reindex(floors).fillna(0).values
            if v.any():
                ax.bar(x, v, bottom=bot, width=0.82, color=COL[s], lw=0)
                bot += v
        cov = D.groupby("floor").n_covered.first().reindex(floors).fillna(0).astype(int)
        n = int((T._blk == g).sum())
        for xi, c in zip(x, cov):
            if c < n:
                ax.text(xi, 1.02, str(c), ha="center", va="bottom", fontsize=6, color=INK2)
        ax.set_title(f"{g}  (n {n})", loc="left", fontsize=9.5, color=INK, pad=11)
        ax.set_xlim(-0.6, len(floors) - 0.4)
        ax.set_ylim(0, 1)
        ax.set_yticks([0, 1])
        ax.set_xticks(x)
        ax.set_xticklabels([f"{f}\n{KS[f]}" for f in floors], fontsize=6.5)
    lax = fig.add_axes([0.8 / FW, 0.05 / FH, 1 - 1.0 / FW, (LEGH - 0.25) / FH])
    lax.axis("off")
    lax.legend(handles=[Patch(color=COL[s], label=s[:48]) for s in leg], loc="upper left", ncol=lcol, frameon=False,
               handlelength=1.2, columnspacing=1.5, prop={"family": "DejaVu Sans Mono", "size": 7},
               title=f"sources with a group mean weight >= {legend_min} at some floor", title_fontsize=8.5, alignment="left")
    if fam:
        fig.legend(handles=fam, loc="upper left", bbox_to_anchor=(0.01, 1 - 0.5 / FH), ncol=len(fam), frameon=False, fontsize=9.5)
    head = (title + ". " if title else "") + (f"Mean weights of the {rule} model per source-age floor (x: floor in BP, and model "
                                             "size); small numbers: targets with a usable source, where fewer than all.")
    fig.suptitle("\n".join(textwrap.wrap(head, int(FW * 11))), x=0.01, ha="left", fontsize=10.5, color=INK, y=1 - 0.08 / FH)
    fig.savefig(out, dpi=130)
    plt.close(fig)
    return R
