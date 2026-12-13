"""Match statistic (FREEZE.md section 5), resonance offsets, and null draws (section 6)."""
import json
import math
from fractions import Fraction

import numpy as np
from numba import njit, prange

# ----------------------------------------------------------------------------- dictionary windows


def load_dictionary(path):
    with open(path) as f:
        return json.load(f)


class Windows:
    """All windows of length m: U[i] = ln s_(j+k) - ln s_j (k = 0..m-1), sorted by span U[i, m-1]."""

    def __init__(self, entries, m):
        rows, meta = [], []
        for e_idx, e in enumerate(entries):
            t = e["terms"]
            for j in range(len(t) - m + 1):
                w = t[j:j + m]
                if w[0] > 0 and all(w[i + 1] > w[i] for i in range(m - 1)):
                    l0 = math.log(w[0])
                    rows.append([math.log(x) - l0 for x in w])
                    meta.append((e_idx, j))
        U = np.array(rows, dtype=np.float64).reshape(-1, m)
        order = np.argsort(U[:, m - 1], kind="stable")
        self.U = np.ascontiguousarray(U[order])
        self.span = np.ascontiguousarray(self.U[:, m - 1])
        self.meta = [meta[i] for i in order]
        self.m = m
        self.entries = entries
        self._pairs = {}

    def pair_index(self, a, b):
        if (a, b) not in self._pairs:
            k = self.U[:, b] - self.U[:, a]
            perm = np.argsort(k, kind="stable")
            self._pairs[(a, b)] = (np.ascontiguousarray(k[perm]), perm.astype(np.int64))
        return self._pairs[(a, b)]

    def describe(self, idx):
        e_idx, j = self.meta[idx]
        e = self.entries[e_idx]
        return e["id"], j, e["terms"][j:j + self.m]


_WCACHE = {}


def windows_for(entries, m):
    key = (id(entries), m)
    if key not in _WCACHE:
        _WCACHE[key] = Windows(entries, m)
    return _WCACHE[key]


# ----------------------------------------------------------------------------- statistic


@njit(cache=True)
def _z_one(l, w, U, i):
    """Z for one window i: max over pairs of |(l_a-l_b)-(u_a-u_b)|/(w_a+w_b)."""
    m = l.shape[0]
    z = 0.0
    for a in range(m):
        for b in range(a + 1, m):
            v = abs((l[b] - l[a]) - (U[i, b] - U[i, a])) / (w[a] + w[b])
            if v > z:
                z = v
    return z


@njit(cache=True)
def _z_one_bounded(l, w, U, i, best):
    """Like _z_one but returns as soon as the running max reaches best (the window cannot win)."""
    m = l.shape[0]
    z = 0.0
    for a in range(m):
        for b in range(a + 1, m):
            v = abs((l[b] - l[a]) - (U[i, b] - U[i, a])) / (w[a] + w[b])
            if v > z:
                z = v
                if z >= best:
                    return z
    return z


@njit(cache=True)
def zmin_pruned(l, w, U, span):
    """Exact Z_min, pruned on the (0, m-1) span (windows sorted by span). Kept for tests/compat."""
    return zmin_pair(l, w, U, span, np.arange(span.shape[0]), 0, l.shape[0] - 1, np.inf)


@njit(cache=True)
def zmin_pair(l, w, U, key, perm, a, b, cap):
    """Exact Z_min over all windows, searching outward from the window whose pair key u_b-u_a is closest
    to the draw's l_b-l_a. key is sorted ascending, perm maps sorted position -> window row of U.

    Lower bound for any window: |(l_b-l_a) - key| / (w_a + w_b), since (a, b) is one of the pairs in Z.
    cap: only windows with Z < cap are searched for; if none, returns (inf, -1) (censored draw).
    With cap = inf the search is exhaustive and exact.
    Returns (Zmin, row index of best window in U).
    """
    nW = key.shape[0]
    sd = l[b] - l[a]
    wab = w[a] + w[b]
    lo, hi = 0, nW
    while lo < hi:
        mid = (lo + hi) // 2
        if key[mid] < sd:
            lo = mid + 1
        else:
            hi = mid
    best = cap
    bi = -1
    r = lo
    left = lo - 1
    go_r = True
    go_l = True
    while go_r or go_l:
        if go_r:
            if r >= nW:
                go_r = False
            elif abs(key[r] - sd) / wab >= best:
                go_r = False
            else:
                z = _z_one_bounded(l, w, U, perm[r], best)
                if z < best:
                    best = z
                    bi = perm[r]
                r += 1
        if go_l:
            if left < 0:
                go_l = False
            elif abs(key[left] - sd) / wab >= best:
                go_l = False
            else:
                z = _z_one_bounded(l, w, U, perm[left], best)
                if z < best:
                    best = z
                    bi = perm[left]
                left -= 1
    if bi < 0:
        return np.inf, -1
    return best, bi


def best_pair(w):
    """Pair (a, b), a < b, with the smallest w_a + w_b (tightest pruning bound)."""
    m = len(w)
    pairs = [(w[a] + w[b], -(b - a), a, b) for a in range(m) for b in range(a + 1, m)]
    _, _, a, b = min(pairs)
    return a, b


def zmin_fast(l, w, W):
    a, b = best_pair(w)
    key, perm = W.pair_index(a, b)
    return zmin_pair(np.asarray(l, float), np.asarray(w, float), W.U, key, perm, a, b, np.inf)


@njit(parallel=True, cache=True)
def _zmin_batch_pair(L, w, U, key, perm, a, b, cap):
    D = L.shape[0]
    out = np.empty(D)
    for d in prange(D):
        out[d] = zmin_pair(L[d], w, U, key, perm, a, b, cap)[0]
    return out


def zmin_batch(L, w, W, cap=np.inf):
    """Z_min for each row of L (D x m), windows W (a Windows object). Rows with Z_min >= cap return inf."""
    a, b = best_pair(w)
    key, perm = W.pair_index(a, b)
    return _zmin_batch_pair(np.ascontiguousarray(L), np.ascontiguousarray(w, dtype=np.float64), W.U, key, perm,
                            a, b, float(cap))


def null_pval(z, zs, cap=None, pilot=None):
    """p = (k+1)/(N+1) against a sorted null zs (float32, censored draws stored as inf).

    If the null was censored at cap (AMENDMENTS A1) and z >= cap, the exact pilot sample is used instead
    (such p-values are >= ~0.05 and flagged 'pilot'). Returns (k, N, p, basis).
    """
    zf = np.float32(z)
    if cap is not None and np.isfinite(cap) and zf >= np.float32(cap):
        k = int(np.searchsorted(pilot, zf, side="right"))
        return k, len(pilot), (k + 1) / (len(pilot) + 1), "pilot"
    k = int(np.searchsorted(zs, zf, side="right"))
    return k, len(zs), (k + 1) / (len(zs) + 1), "full"


def zmin_bruteforce(l, w, U):
    """Independent numpy implementation (no pruning), for tests."""
    l = np.asarray(l, float)
    w = np.asarray(w, float)
    m = len(l)
    best = np.zeros(U.shape[0])
    for a in range(m):
        for b in range(a + 1, m):
            v = np.abs((l[b] - l[a]) - (U[:, b] - U[:, a])) / (w[a] + w[b])
            best = np.maximum(best, v)
    i = int(np.argmin(best))
    return float(best[i]), i


def frac_delta(l, w, u, z):
    """Fractional deviation max_k |P_k/(c s_k) - 1| at the Z-optimal common scale c."""
    a = np.asarray(l) - np.asarray(u)
    w = np.asarray(w)
    c = np.max(a - z * w)  # Chebyshev centre (lower edge of the common intersection)
    c2 = np.min(a + z * w)
    c = 0.5 * (c + c2)  # both equal at the optimum up to rounding
    return float(np.max(np.abs(np.expm1(a - c))))


def match_run(P, sig, entries):
    """Best dictionary match for a run of periods (sorted ascending)."""
    P = np.asarray(P, float)
    w = np.asarray(sig, float) / P
    l = np.log(P)
    l = l - l[0]
    W = windows_for(entries, len(P))
    if W.U.shape[0] == 0:
        return dict(Z=np.inf, delta=np.nan, seq="", j=-1, terms=[])
    z, i = zmin_fast(l, w, W)
    sid, j, terms = W.describe(i)
    return dict(Z=float(z), delta=frac_delta(l, w, W.U[i], z), seq=sid, j=int(j),
                terms=[int(t) for t in terms])


# ----------------------------------------------------------------------------- resonances

RES = sorted({Fraction(p, q) for p in range(1, 8) for q in range(1, 8) if p > q})
RES_VAL = np.array([float(r) for r in RES])
RES_ORDER = np.array([r.numerator - r.denominator for r in RES])
RES_LABEL = ["%d:%d" % (r.numerator, r.denominator) for r in RES]
assert len(RES) == 17


def nearest_res(ratio):
    """Index of nearest p/q (by |Delta|) and Delta = ratio/(p/q) - 1."""
    ratio = np.atleast_1d(np.asarray(ratio, float))
    d = ratio[:, None] / RES_VAL[None, :] - 1.0
    idx = np.argmin(np.abs(d), axis=1)
    return idx, d[np.arange(len(ratio)), idx]


# ----------------------------------------------------------------------------- null draws


def null_A_logs(rng, ratio_pool, w, D):
    """D x n relative log-periods: iid ratios from pool, then multiplicative noise w_k."""
    n = len(w)
    lr = np.log(rng.choice(ratio_pool, size=(D, n - 1), replace=True))
    L = np.zeros((D, n))
    L[:, 1:] = np.cumsum(lr, axis=1)
    L += np.log1p(np.asarray(w)[None, :] * rng.standard_normal((D, n)))
    return L


def delta_pools(ratio_pool):
    """Per resonance index: array of Deltas whose nearest p/q is that resonance; plus by order; plus all."""
    idx, dl = nearest_res(ratio_pool)
    by_res = {k: dl[idx == k] for k in range(len(RES))}
    by_order = {o: dl[RES_ORDER[idx] == o] for o in set(RES_ORDER.tolist())}
    return by_res, by_order, dl


def pool_for(res_idx, pools, min_size=20):
    by_res, by_order, alld = pools
    if len(by_res[res_idx]) >= min_size:
        return by_res[res_idx], "res"
    o = RES_ORDER[res_idx]
    if len(by_order.get(o, [])) >= min_size:
        return by_order[o], "order"
    return alld, "all"


def null_B_logs(rng, P, pools, w, D):
    """Keep the system's nearest resonances; redraw each Delta from the catalogue pool for that p/q."""
    P = np.asarray(P, float)
    n = len(P)
    ridx, _ = nearest_res(P[1:] / P[:-1])
    lr = np.empty((D, n - 1))
    src = []
    for k in range(n - 1):
        pool, s = pool_for(ridx[k], pools)
        src.append(s)
        lr[:, k] = np.log(RES_VAL[ridx[k]]) + np.log1p(rng.choice(pool, size=D, replace=True))
    L = np.zeros((D, n))
    L[:, 1:] = np.cumsum(lr, axis=1)
    L += np.log1p(np.asarray(w)[None, :] * rng.standard_normal((D, n)))
    return L, src


def runs_of(n, mmin=3):
    return [(s, m) for m in range(mmin, n + 1) for s in range(0, n - m + 1)]


def seed_for(master, key):
    h = 0
    for ch in key:
        h = (h * 131 + ord(ch)) % (2 ** 61 - 1)
    return [master, h]
