"""Mixture model and held-out score for source selection.

Mirrors workflow/scripts/r/mixmodel_ibd.R (raw palette scale) and mixmodel_cv.R (evenodd folds):
  * a source is a group of individuals; its palette for a target is the mean raw palette of the
    members eligible for that target (the target itself left out);
  * each target is fitted by NNLS on the raw scale, own-population donor column kept in the fit;
  * held-out score: fit on one chromosome half, predict the other from the sources' palettes of that
    half, multinomial log-likelihood per unit IBD with the target's own-population donor column left
    out and the prediction mixed at EPS with q (mean normalised training palette of the targets).
    Deviation: mixmodel_cv.R fits column-normalised sources in its folds; here the folds use the
    same raw-scale fit as the main model. Targets whose population is not a donor are not scored
    (NA in production).
  * model score = sum over keys of the mean held-out log-likelihood of the key's targets.

NNLS is solved in Gram form (Cholesky of S'S, then NNLS on L'), the same least-squares problem as
NNLS on S; Gram matrices and target projections are precomputed per eligibility pattern. Direct
NNLS is used when the Cholesky fails or is ill-conditioned, and for targets that are themselves
eligible members of a source.
"""
import numpy as np
import pandas as pd
from scipy.linalg import LinAlgError, cholesky, solve_triangular
from scipy.optimize import nnls

EPS = 1e-3          # weight of q in the held-out prediction (CV_LL_EPS in mixmodel_cv.R)
EMPTY_LL = -50.0    # held-out ll of a scored target with no usable source (far below any fit)
DIAG_TOL = 1e-7     # Cholesky accepted when min/max of diag(L) exceeds this


class Rule:
    """Which members of a source a target may use.

    gap, cap: members must be gap..cap years older than the target; the age rule is off when both
    are None, a missing gap is 0 and a missing cap no limit. Targets are binned by age (bin years;
    the bin's upper edge sets the lower bound, its lower edge the cap, so the rule is never looser
    than per target). floor: only members at least this old (source-age slices). min_n: a source
    needs at least min_n eligible members to be usable by a target. whole: a source is usable by a target only if
    all its members (all at least floor old, with a floor) are eligible, so a source is the same individuals for
    every target that uses it; otherwise a target uses the eligible subset."""

    def __init__(self, gap=None, cap=None, bin=25, floor=None, min_n=3, whole=False):
        self.gap, self.cap, self.bin, self.floor, self.min_n, self.whole = gap, cap, bin, floor, min_n, whole

    def base(self, member_age):
        """members a source has at all (those at least floor old)"""
        return np.ones(len(member_age), bool) if self.floor is None else member_age >= self.floor

    @property
    def on(self):
        return self.gap is not None or self.cap is not None

    def patterns(self, target_age, member_age):
        """eligibility patterns (patterns x members) and each target's pattern index"""
        n, m = len(target_age), len(member_age)
        base = self.base(member_age)
        if not self.on:
            return base[None, :], np.zeros(n, int)
        tb = np.floor(target_age / self.bin).astype(int)
        bins = np.unique(tb)
        gap = 0 if self.gap is None else self.gap
        cap = np.inf if self.cap is None else self.cap
        E = np.array([base & (member_age >= (b + 1) * self.bin + gap) & (member_age <= b * self.bin + cap) for b in bins])
        pats, inv = np.unique(E, axis=0, return_inverse=True)
        return pats, inv.ravel()[np.searchsorted(bins, tb)]


class Problem:
    """Targets, candidate sources and everything precomputed for fast fits."""

    def __init__(self, pal, targets, sources, rule, recipient_suffix="_r"):
        min_n = rule.min_n
        T = targets.reset_index(drop=True).copy()
        if "key" not in T:
            T["key"] = T.sample_id
        if "block" not in T:
            T["block"] = T.key
        miss = sorted(set(T.sample_id[~T.sample_id.isin(pal.row)]) | set(sources.sample_id[~sources.sample_id.isin(pal.row)]))
        if miss:
            raise SystemExit(f"{len(miss)} individuals are not in the palettes, e.g. {miss[:5]}")
        if rule.on and ("age" not in T or "age" not in sources):
            raise SystemExit("the age rule (--gap/--cap) needs an age column in targets and sources")
        if rule.floor is not None and "age" not in sources:
            raise SystemExit("source-age floors need an age column in sources")
        self.T, self.rule, self.n = T, rule, len(T)
        self.KEY = T.key.astype(str).values
        rows = [pal.row[s] for s in T.sample_id]
        self.Y = [pal.X[h][rows] for h in (0, 1)]                        # raw target palettes per half
        self.OWN = [pal.own_donor(s, recipient_suffix) for s in T.sample_id]
        self.scored = np.array([o is not None for o in self.OWN])
        ksize = pd.Series(self.KEY[self.scored]).value_counts()
        self.wkey = np.where(self.scored, 1.0 / ksize.reindex(self.KEY).fillna(1).values, 0.0)
        self.selects = self.scored.copy()
        self.Q = [np.mean(self.Y[h] / self.Y[h].sum(1, keepdims=True), axis=0) for h in (0, 1)]

        # sources: groups with >= min_n members, largest first
        cnt = sources.source.value_counts()
        names = sorted([s for s in cnt.index if cnt[s] >= min_n], key=lambda s: (-cnt[s], s))
        S = sources[sources.source.isin(names)].reset_index(drop=True)
        self.SRC, self.NS, self.S = names, len(names), S
        spos = {s: k for k, s in enumerate(names)}
        msrc = S.source.map(spos).values
        mrow = np.array([pal.row[s] for s in S.sample_id], int)
        self.SMEM = [np.nonzero(msrc == k)[0] for k in range(self.NS)]

        tage = T.age.values.astype(float) if "age" in T else np.zeros(self.n)
        mage = S.age.values.astype(float) if "age" in S else np.zeros(len(S))
        pats, self.PAT = rule.patterns(tage, mage)
        NP, ND = len(pats), pal.X.shape[2]

        # per pattern: eligible member count and mean palette per half
        # with rule.whole a source counts as usable only when every member it has (at the floor) is eligible
        base = rule.base(mage)
        self.NBASE = np.array([base[mm].sum() for mm in self.SMEM], int)
        self.CNT = np.zeros((NP, self.NS), int)
        self.P = np.zeros((2, NP, self.NS, ND))
        for p in range(NP):
            for k, mm in enumerate(self.SMEM):
                e = mm[pats[p, mm]]
                self.CNT[p, k] = len(e)
                if len(e) >= min_n and (not rule.whole or len(e) == self.NBASE[k]):
                    self.P[:, p, k] = pal.X[:, mrow[e]].mean(1)
        self.AV = self.CNT >= min_n
        if rule.whole:
            self.AV &= self.CNT == self.NBASE[None, :]
        PF = self.P[0] + self.P[1]
        self.G = np.einsum("hpkd,hpld->hpkl", self.P, self.P, optimize=True)
        self.GF = np.einsum("pkd,pld->pkl", PF, PF, optimize=True)
        self.PF = PF

        # target projections and normalised palettes
        self.YN = [y / y.sum(1, keepdims=True) for y in self.Y]
        yF = self.Y[0] + self.Y[1]
        self.YFN = yF / yF.sum(1, keepdims=True)
        self.B = np.zeros((2, self.n, self.NS))
        self.BF = np.zeros((self.n, self.NS))
        for p in range(NP):
            ii = np.nonzero(self.PAT == p)[0]
            for h in (0, 1):
                self.B[h, ii] = self.YN[h][ii] @ self.P[h, p].T
            self.BF[ii] = self.YFN[ii] @ PF[p].T

        # screening: unit-length full palettes and their products with the sources
        nr = np.linalg.norm(PF, axis=2, keepdims=True)
        PN = np.where(nr > 0, PF / np.where(nr > 0, nr, 1), 0)
        self.CS = np.einsum("pkd,pld->pkl", PN, PF, optimize=True)
        self.PNY = np.zeros((self.n, self.NS))
        for p in range(NP):
            ii = np.nonzero(self.PAT == p)[0]
            self.PNY[ii] = self.YFN[ii] @ PN[p].T

        # held-out pieces: kept donor columns and normalised held-out palettes
        self.KEEP, self.YK, self._qk = [], [], {}
        for i, o in enumerate(self.OWN):
            if o is None:
                self.KEEP.append(None)
                self.YK.append(None)
                continue
            kp = np.ones(ND, bool)
            kp[o] = False
            self.KEEP.append(kp)
            self.YK.append([y[i][kp] / y[i][kp].sum() if y[i][kp].sum() > 0 else None for y in self.Y])

        # targets that are eligible members of a source: corrected source rows, direct fits
        self.CORR = {}
        tid = {s: i for i, s in enumerate(T.sample_id)}
        for r, s in enumerate(S.sample_id):
            i = tid.get(s)
            if i is None or not pats[self.PAT[i], r]:
                continue
            k = msrc[r]
            e = self.SMEM[k][pats[self.PAT[i], self.SMEM[k]]]
            e = e[e != r]
            self.CORR.setdefault(i, {})[k] = pal.X[:, mrow[e]].mean(1) if len(e) >= min_n else None
        self.USERS = [np.nonzero(self.AV[self.PAT, k])[0] for k in range(self.NS)]

    def set_selecting(self, mask):
        """only these targets score models (weights for the search, score and model choice); all are still fitted"""
        self.selects = self.scored & np.asarray(mask, bool)
        ksize = pd.Series(self.KEY[self.selects]).value_counts()
        self.wkey = np.where(self.selects, 1.0 / ksize.reindex(self.KEY).fillna(1).values, 0.0)

    # ------------------------------------------------------------------ fits
    def usable(self, i, S):
        """positions in S of the sources target i can use"""
        av, cr = self.AV[self.PAT[i]], self.CORR.get(i, {})
        return [j for j, k in enumerate(S) if av[k] and cr.get(k, 0) is not None]

    def _rows(self, i, h, Sa):
        R = (self.PF if h == "F" else self.P[h])[self.PAT[i]][Sa].copy()
        for j, k in enumerate(Sa):
            c = self.CORR.get(i, {}).get(k)
            if c is not None:
                R[j] = c[0] + c[1] if h == "F" else c[h]
        return R

    def _solve(self, i, h, Sa):
        """raw NNLS coefficients of target i on sources Sa, half h (0, 1) or full genome ('F')"""
        if i not in self.CORR:
            p = self.PAT[i]
            G = (self.GF[p] if h == "F" else self.G[h, p])[np.ix_(Sa, Sa)]
            b = (self.BF[i] if h == "F" else self.B[h, i])[Sa]
            try:
                L = cholesky(G, lower=True, check_finite=False)
                d = np.diag(L)
                if d.min() > DIAG_TOL * d.max():
                    return nnls(L.T, solve_triangular(L, b, lower=True, check_finite=False))[0]
            except LinAlgError:
                pass
        y = self.YFN[i] if h == "F" else self.YN[h][i]
        return nnls(self._rows(i, h, Sa).T, y)[0]

    def _ll(self, i, tr, te, Sa, c):
        """held-out ll on half te of the fit c on half tr (mixmodel_cv.R ll_test, own column out)"""
        pred = c @ (self._rows(i, te, Sa) if i in self.CORR else self.P[te, self.PAT[i]][Sa])
        yk, kp = self.YK[i][te], self.KEEP[i]
        p = pred[kp]
        if yk is None or p.sum() <= 0:
            return np.nan
        key = (self.OWN[i], tr)
        if key not in self._qk:
            q = self.Q[tr][kp]
            self._qk[key] = EPS * q / q.sum()
        return float(yk @ np.log(np.maximum((1 - EPS) * p / p.sum() + self._qk[key], 1e-12)))

    def fit_ll(self, i, S):
        """mean held-out ll of target i with sources S (EMPTY_LL if none usable, NaN if unscored)"""
        if not self.scored[i]:
            return np.nan
        Sa = [S[j] for j in self.usable(i, S)]
        if not Sa:
            return EMPTY_LL
        return float(np.mean([self._ll(i, tr, te, Sa, self._solve(i, tr, Sa)) for tr, te in ((1, 0), (0, 1))]))

    def fit_full(self, i, S):
        """held-out ll per half and raw full-genome NNLS coefficients over S (0 where unusable)"""
        pos = self.usable(i, S)
        Sa = [S[j] for j in pos]
        coef = np.zeros(len(S))
        if not Sa:
            e = EMPTY_LL if self.scored[i] else np.nan
            return [e, e], coef
        ll = [self._ll(i, tr, te, Sa, self._solve(i, tr, Sa)) if self.scored[i] else np.nan for tr, te in ((1, 0), (0, 1))]
        coef[pos] = self._solve(i, "F", Sa)
        return ll, coef

    def score(self, LL):
        s = self.scored & (self.wkey > 0)
        return float(pd.Series(LL.mean(1)[s], index=self.KEY[s]).groupby(level=0).mean().sum())
