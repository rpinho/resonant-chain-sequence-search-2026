"""Injection-recovery (FREEZE.md section 9). Uses each host's null A (results/nulls/) and the global threshold.

Run: python3 -I src/injections.py data/raw results CAT
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import catalogues as C  # noqa: E402
import core  # noqa: E402
from nulls import MASTER, draw_null  # noqa: E402

N_PER_N = 250
N_SYNTH = 50
DETUNINGS = [0.0, 1e-4, 1e-3, 1e-2]


def main(raw, res, cat):
    census = json.load(open(os.path.join(res, "census.json")))
    thr, N = census["thr"], census["N_draw"]
    entries = core.load_dictionary(os.path.join(os.path.dirname(__file__), "..", "dictionary",
                                                "dictionary.json"))["entries"]
    fn, loader = C.LOADERS[cat]
    planets = loader(os.path.join(raw, fn))
    sysd, _ = C.systems(planets)
    pool = C.ratio_pool(sysd)
    pools = core.delta_pools(pool)
    wall = (planets.sig / planets.P)[planets.reason == ""].to_numpy()
    rng = np.random.default_rng(core.seed_for(MASTER, f"inject|{cat}"))
    rows = []
    for n in (3, 4, 5, 6):
        W = core.windows_for(entries, n)
        eligible = sorted({W.meta[i][0] for i in range(len(W.meta))})
        by_entry = {}
        for i, (e_idx, j) in enumerate(W.meta):
            by_entry.setdefault(e_idx, []).append(i)
        real = [h for h, g in sysd.items() if len(g) == n]
        hosts = {}
        if len(real) >= 5:
            for h in real:
                hosts[h] = None  # lazily loaded
            pick = [real[i] for i in rng.integers(0, len(real), N_PER_N)]
            host_kind = "real"
        else:
            for i in range(N_SYNTH):
                hosts[f"synth{n}_{i}"] = rng.choice(wall, size=n, replace=True)
            pick = [f"synth{n}_{i}" for i in rng.integers(0, N_SYNTH, N_PER_N)]
            host_kind = "synthetic"
        cache = {}

        def host_null(h):
            if h in cache:
                return cache[h]
            if host_kind == "real":
                safe = h.replace(" ", "_").replace("/", "_")
                f = np.load(os.path.join(res, "nulls", f"{cat}__{safe}.npz"))
                z = (f[f"A_0_{n}"], float(f[f"capA_0_{n}"]), f[f"pilotA_0_{n}"])
                g = sysd[h]
                w = (g.sig / g.P).to_numpy()
            else:
                path = os.path.join(res, "nulls", f"{cat}__{h}.npz")
                w = hosts[h]
                if not os.path.exists(path):
                    zA, _, cA, pA = draw_null("A", f"{cat}|{h}", None, w, pool, pools, entries, [(0, n)], N)
                    np.savez(path, N=N, w=w, **{f"A_0_{n}": zA[f"0_{n}"], f"capA_0_{n}": cA[f"0_{n}"],
                                                f"pilotA_0_{n}": pA[f"0_{n}"]})
                f = np.load(path)
                z = (f[f"A_0_{n}"], float(f[f"capA_0_{n}"]), f[f"pilotA_0_{n}"])
            cache[h] = (z, w)
            return cache[h]

        for t, h in enumerate(pick):
            znull, w = host_null(h)
            e_idx = eligible[rng.integers(len(eligible))]
            wi = by_entry[e_idx][rng.integers(len(by_entry[e_idx]))]
            sid, j, terms = W.describe(wi)
            s = np.array([float(x) for x in terms])
            P1 = np.exp(rng.uniform(np.log(0.5), np.log(20)))
            c = P1 / s[0]
            g = rng.standard_normal(n)
            hh = rng.standard_normal(n)
            for d in DETUNINGS:
                P = c * s * (1 + d * g) * (1 + w * hh)
                order = np.argsort(P, kind="stable")
                Ps, ws = P[order], w[order]
                l = np.log(Ps) - np.log(Ps[0])
                z, bi = core.zmin_fast(l, ws, W)
                k, Nn, p, basis = core.null_pval(z, *znull)
                rows.append(dict(cat=cat, n=n, host=h, host_kind=host_kind, inj=t, seq=sid, j=j,
                                 terms=" ".join(str(x) for x in terms), P1=P1, d=d, Z=z, k_null=k,
                                 N_null=Nn, p=p, p_basis=basis, recovered=bool(p < thr),
                                 reordered=bool((order != np.arange(n)).any()),
                                 best_seq=W.describe(bi)[0],
                                 delta=core.frac_delta(l, ws, W.U[bi], z),
                                 periods=";".join("%.15g" % x for x in Ps),
                                 w=";".join("%.10g" % x for x in ws)))
        print(cat, n, host_kind, "done", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(res, f"injections_{cat}.csv"), index=False)
    print(df.groupby(["n", "d"]).recovered.mean().unstack())


if __name__ == "__main__":
    main(*sys.argv[1:4])
