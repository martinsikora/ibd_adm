"""Curation of source members: keep each source temporally, spatially and genetically coherent.

Per source, in order (each step optional):
  1. time:    members within max_age_dev years of the source's median age. mode 'trim' drops the
              others; mode 'split' turns the older and the younger remainder into their own
              sources (<source>@older, <source>@younger), each curated in turn.
  2. space:   members within max_km of the median location (lat/lon) of the source.
  3. palette: members whose palette is far from the rest of the source: TVD between the member's
              normalised full palette (all donor columns, the own population's included) and the
              mean normalised palette of the other members, minus half the TVD between the member's
              own odd- and even-chromosome palettes (its sampling noise); dropped when this excess
              exceeds the source's median + mad_k * MAD (MAD scaled to a normal SD). Applied only to
              sources with at least mad_min_n members left after steps 1-2 (default 5): with fewer, the
              MAD rests on one or two gaps and flags small, ordinary differences.
Sources left with fewer than min_n members are dropped. Returns the curated sources table and a
per-member report (kept or the reason for dropping).
"""
import numpy as np
import pandas as pd


def km(lat1, lon1, lat2, lon2):
    lat1, lon1, lat2, lon2 = map(np.radians, (lat1, lon1, lat2, lon2))
    a = np.sin((lat2 - lat1) / 2) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin((lon2 - lon1) / 2) ** 2
    return 6371 * 2 * np.arcsin(np.sqrt(np.minimum(1.0, a)))


def _norm(x):
    s = x.sum(-1, keepdims=True)
    return np.where(s > 0, x / np.where(s > 0, s, 1), 0)


def palette_excess(pal, ids):
    """per member: leave-one-out TVD to the other members minus half its odd/even TVD"""
    r = [pal.row[s] for s in ids]
    full = _norm(pal.X[0][r] + pal.X[1][r])
    loo = (full.sum(0) - full) / (len(r) - 1)
    tvd = 0.5 * np.abs(full - loo).sum(1)
    noise = 0.5 * np.abs(_norm(pal.X[0][r]) - _norm(pal.X[1][r])).sum(1)
    return tvd - 0.5 * noise


def curate(sources, pal=None, max_age_dev=None, max_km=None, mad_k=None, mode="trim", min_n=3, mad_min_n=5):
    need = {"age": max_age_dev, "latitude": max_km, "longitude": max_km}
    miss = [c for c, v in need.items() if v is not None and c not in sources]
    if miss:
        raise SystemExit(f"sources table lacks column(s) {miss} needed by the chosen filters")
    if mad_k is not None and pal is None:
        raise SystemExit("the palette filter needs the palettes")
    report, units = [], []

    def drop(g, why):
        for s in g.sample_id:
            report.append(dict(sample_id=s, source=g.source.iloc[0], unit="", status=why))

    for src, g in sources.groupby("source", sort=False):
        parts = [(src, g)]
        if max_age_dev is not None:
            med = g.age.median()
            dev = g.age - med
            parts = [(src, g[dev.abs() <= max_age_dev])]
            rest = [(f"{src}@older", g[dev > max_age_dev]), (f"{src}@younger", g[dev < -max_age_dev])]
            if mode == "split":
                parts += rest
            else:
                for _, r in rest:
                    drop(r, f"age > {max_age_dev} from median")
        for name, u in parts:
            u = u.copy()
            u["unit"] = name
            if max_km is not None and len(u):
                d = km(u.latitude.median(), u.longitude.median(), u.latitude, u.longitude)
                far = ~(d <= max_km)  # missing coordinates count as far
                drop(u[far], f"> {max_km} km from median location")
                u = u[~far]
            if mad_k is not None and len(u) >= max(min_n, 3, mad_min_n):
                ex = palette_excess(pal, u.sample_id.values)
                mad = 1.4826 * np.median(np.abs(ex - np.median(ex)))
                out = ex > np.median(ex) + mad_k * mad if mad > 0 else np.zeros(len(u), bool)
                drop(u[out], f"palette excess > median + {mad_k} MAD")
                u = u[~out]
            if len(u) < min_n:
                drop(u, f"source left with < {min_n} members")
                continue
            for s in u.sample_id:
                report.append(dict(sample_id=s, source=src, unit=name, status="kept"))
            units.append(u)
    cur = pd.concat(units, ignore_index=True) if units else sources.iloc[:0].copy()
    cur["source"] = cur.pop("unit") if len(cur) else cur.source
    return cur, pd.DataFrame(report)
