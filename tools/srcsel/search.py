"""Best-subset (L0) search over the candidate sources of a Problem.

Path over model size K: forward selection up to kmin (best exact addition, repeated); then for each
K the best exact addition over all candidates, followed by swap local search. For each selected
source s, candidates are ranked by the key-weighted positive correlation of their normalised
palette with the targets' residual after s's contribution is put back; the top `screen` are
evaluated exactly (refitting the targets that can use s or the candidate) and the best improving
swap is taken, until none improves. A wider pass (`screen_confirm` candidates) runs at the final K
and, optionally, every `confirm_every` K. Sources in `include` are part of every model and never
swapped out. The path stops at kmax or when no addition improves the score.
Alternatives (`group`, one id per source): sources sharing a group id (age subgroups of one panel cluster) are
alternatives; a model holds at most one of them, and a swap may replace one with another.
"""
import multiprocessing as mp
import time

import numpy as np

from model import EMPTY_LL

PB = None  # the Problem, shared with forked workers
MIN_GAIN = 1e-9  # smaller score changes are rounding error: no addition or swap


def _w_full(args):
    ii, S = args
    return [(i,) + tuple(PB.fit_full(i, S)) for i in ii]


def _w_eval(args):
    """jobs [(tag, S, targets)] -> key-weighted ll change over the targets (-inf if a fit fails)"""
    jobs, LLm = args
    out = []
    for tag, S, tt in jobs:
        g = 0.0
        for i in tt:
            if not PB.scored[i] or PB.wkey[i] == 0:
                continue
            v = PB.fit_ll(i, S)
            if np.isnan(v):
                g = -np.inf
                break
            g += (v - LLm[i]) * PB.wkey[i]
        out.append((tag, g))
    return out


class Search:
    def __init__(self, pb, threads=4, kmin=5, kmax=30, screen=25, screen_confirm=100, confirm_every=0,
                 max_swaps=50, include=(), say=print, group=None):
        global PB
        PB = pb
        self.pb, self.threads, self.say = pb, threads, say
        self.kmin, self.kmax = max(kmin, len(include)), kmax
        self.screen, self.screen_confirm, self.confirm_every, self.max_swaps = screen, screen_confirm, confirm_every, max_swaps
        self.include = list(include)
        self.group = np.arange(pb.NS) if group is None else np.asarray(group)
        self.pool = mp.get_context("fork").Pool(threads)
        self.t0 = time.time()

    def close(self):
        self.pool.close()
        self.pool.join()

    def _t(self):
        return f"[{time.time() - self.t0:.0f}s]"

    # ------------------------------------------------------------------ fitting in parallel
    def full_fit(self, S):
        pb = self.pb
        LL = np.full((pb.n, 2), np.nan)
        CO = np.zeros((pb.n, len(S)))
        chunks = [(ii, S) for ii in np.array_split(np.arange(pb.n), self.threads * 4)]
        for part in self.pool.map(_w_full, chunks):
            for i, ll, co in part:
                LL[i], CO[i] = ll, co
        return LL, CO

    def run_jobs(self, jobs, LLm):
        if not jobs:
            return {}
        nch = min(len(jobs), self.threads * 8)
        order = np.argsort([-len(j[2]) for j in jobs])  # spread large jobs over chunks
        chunks = [([jobs[k] for k in order[c::nch]], LLm) for c in range(nch)]
        R = {}
        for part in self.pool.imap_unordered(_w_eval, chunks):
            R.update(part)
        return R

    # ------------------------------------------------------------------ moves
    def taken(self, S, skip=None):
        """group ids held by the sources of S (but position skip)"""
        return {self.group[s] for sp, s in enumerate(S) if sp != skip}

    def add_best(self, S, LL):
        tk = self.taken(S)
        jobs = [(c, S + [c], self.pb.USERS[c]) for c in range(self.pb.NS) if self.group[c] not in tk]
        R = self.run_jobs(jobs, LL.mean(1))
        if not R:
            return None, -np.inf
        c = max(R, key=R.get)
        return c, R[c]

    def screen_swaps(self, S, CO, top):
        """for each swappable position: candidates ranked by residual correlation (top `top`, score > 0)"""
        pb = self.pb
        pi = pb.PAT
        w = np.where((pb.wkey > 0) & pb.AV[pi][:, S].any(1), pb.wkey, 0.0)
        CSs = pb.CS[:, :, S]
        base = pb.PNY - np.einsum("ijk,ik->ij", CSs[pi], CO, optimize=True)
        out = {}
        for sp, s in enumerate(S):
            if s in self.include:
                continue
            add = np.where(CO[:, sp] > 0, CO[:, sp], 0.0)[:, None] * CSs[pi, :, sp]
            sc = w @ np.maximum(base + add, 0)
            sc[list(S)] = -1
            sc[np.isin(self.group, list(self.taken(S, sp)))] = -1          # one source per group
            out[sp] = [c for c in np.argsort(-sc, kind="stable")[:top] if sc[c] > 0]
        return out

    def swap_search(self, S, LL, CO, confirm):
        pb, n_sw = self.pb, 0
        while n_sw < self.max_swaps:
            for top in ((self.screen, self.screen_confirm) if confirm else (self.screen,)):
                jobs = [((sp, c), S[:sp] + [c] + S[sp + 1:], np.union1d(pb.USERS[S[sp]], pb.USERS[c]))
                        for sp, cands in self.screen_swaps(S, CO, top).items() for c in cands]
                R = self.run_jobs(jobs, LL.mean(1))
                best = max(R, key=R.get) if R else None
                if best is not None and R[best] > MIN_GAIN:
                    break
            else:
                return S, LL, CO, n_sw
            sp, c = best
            old = S[sp]
            S = S[:sp] + [c] + S[sp + 1:]
            LL, CO = self.full_fit(S)
            n_sw += 1
            self.say(f"   swap {pb.SRC[old]} -> {pb.SRC[c]}: gain {R[best]:.4g} (screen {top}), "
                     f"score {pb.score(LL):.4f} {self._t()}")
        return S, LL, CO, n_sw

    # ------------------------------------------------------------------ path
    def run(self, record):
        """record(K, S, LL, CO, n_swaps, replace) is called once per model size"""
        pb = self.pb
        S = list(self.include)
        if S:
            LL, CO = self.full_fit(S)
        else:
            LL, CO = np.full((pb.n, 2), EMPTY_LL), np.zeros((pb.n, 0))
        while len(S) < self.kmin:
            c, g = self.add_best(S, LL)
            if c is None or g <= MIN_GAIN:
                break
            S = S + [c]
            LL, CO = self.full_fit(S)
            self.say(f"forward K {len(S)}: + {pb.SRC[c]} (gain {g:.4g}) {self._t()}")
        K = len(S)
        while True:
            conf = K >= self.kmax or (self.confirm_every > 0 and K % self.confirm_every == 0)
            S, LL, CO, nsw = self.swap_search(S, LL, CO, conf)
            record(K, S, LL, CO, nsw, False)
            self.say(f"K {K}: score {pb.score(LL):.4f}, {nsw} swaps {self._t()}")
            if K >= self.kmax:
                break
            c, g = self.add_best(S, LL)
            if c is None or g <= MIN_GAIN:
                self.say(f"K {K + 1}: best addition gain {g:.3g} <= {MIN_GAIN}, stop")
                if not conf:  # the final model gets the wide pass
                    S, LL, CO, nsw2 = self.swap_search(S, LL, CO, True)
                    record(K, S, LL, CO, nsw + nsw2, True)
                break
            S = S + [c]
            LL, CO = self.full_fit(S)
            K += 1
            self.say(f"K {K}: + {pb.SRC[c]} (gain {g:.4g})")
        return S
