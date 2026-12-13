"""Null A and null B draws for every scored system (FREEZE.md section 6). Reads only w_k, n and the catalogue
pools; never the system's own match statistic. Saves sorted float32 null Z_min per run to results/nulls/.

Run: python3 -I src/nulls.py data/raw results [cat ...]
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import catalogues as C  # noqa: E402
import core  # noqa: E402

MASTER = 20261213
CHUNK = 200_000
PILOT = 20_000      # AMENDMENTS A1: first PILOT draws exact; the rest censored at the pilot's CAP_Q quantile
CAP_Q = 0.05


def null_runs(L, w, entries, runs, caps=None):
    """Z_min for every run (s, m) on the columns of L. Returns dict 'sm' -> array (inf = censored)."""
    out = {}
    for s, m in runs:
        W = core.windows_for(entries, m)
        Lr = np.ascontiguousarray(L[:, s:s + m])
        cap = np.inf if caps is None else caps[f"{s}_{m}"]
        out[f"{s}_{m}"] = core.zmin_batch(Lr, w[s:s + m], W, cap)
    return out


def draw_null(kind, key, P, w, pool, pools, entries, runs, N, salt="", caps=None):
    """Returns ({run: sorted float32 null, censored draws = inf}, srcB, caps, {run: sorted exact pilot}).

    caps=None: the first PILOT draws are exact and set cap = their CAP_Q quantile per run.
    caps given: all draws censored at those caps (used for the 10x extensions, which only need the tail).
    """
    rng = np.random.default_rng(core.seed_for(MASTER, f"{key}|{kind}{salt}"))
    acc = {f"{s}_{m}": [] for s, m in runs}
    src = None
    done = 0
    pilot = {}
    while done < N:
        D = min(CHUNK, N - done)
        if caps is None:
            D = min(PILOT, N)
        if kind == "A":
            L = core.null_A_logs(rng, pool, w, D)
        else:
            L, src = core.null_B_logs(rng, P, pools, w, D)
        res = null_runs(L, w, entries, runs, caps)
        if caps is None:
            pilot = {k: np.sort(v.astype(np.float32)) for k, v in res.items()}
            caps = {k: float(np.quantile(v, CAP_Q)) for k, v in res.items()}
        for k, v in res.items():
            acc[k].append(v.astype(np.float32))
        done += D
    return {k: np.sort(np.concatenate(v)) for k, v in acc.items()}, src, caps, pilot


def main(raw, res, cats):
    census = json.load(open(os.path.join(res, "census.json")))
    N = census["N_draw"]
    entries = core.load_dictionary(os.path.join(os.path.dirname(__file__), "..", "dictionary",
                                                "dictionary.json"))["entries"]
    os.makedirs(os.path.join(res, "nulls"), exist_ok=True)
    for cat in cats:
        fn, loader = C.LOADERS[cat]
        sysd, _ = C.systems(loader(os.path.join(raw, fn)))
        pool = C.ratio_pool(sysd)
        pools = core.delta_pools(pool)
        items = list(sysd.items())
        if os.environ.get("NULLS_REVERSE") == "1":  # a second worker can walk the list from the other end
            items = items[::-1]
        for host, g in items:
            if len(g) < 3:
                continue
            safe = host.replace(" ", "_").replace("/", "_")
            path = os.path.join(res, "nulls", f"{cat}__{safe}.npz")
            if os.path.exists(path):
                continue
            t = time.time()
            P = g.P.to_numpy()
            w = (g.sig / g.P).to_numpy()
            runs = core.runs_of(len(P))
            key = f"{cat}|{host}"
            zA, _, cA, pA = draw_null("A", key, P, w, pool, pools, entries, runs, N)
            zB, srcB, cB, pB = draw_null("B", key, P, w, pool, pools, entries, runs, N)
            tmp = f"{path}.{os.getpid()}.tmp.npz"
            np.savez(tmp, N=N, **{"A_" + k: v for k, v in zA.items()},
                     **{"B_" + k: v for k, v in zB.items()},
                     **{"capA_" + k: v for k, v in cA.items()}, **{"capB_" + k: v for k, v in cB.items()},
                     **{"pilotA_" + k: v for k, v in pA.items()}, **{"pilotB_" + k: v for k, v in pB.items()},
                     srcB=np.array(srcB))
            os.replace(tmp, path)
            print(cat, host, len(P), "%.1fs" % (time.time() - t), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:] or ["archive", "koi", "toi"])
