"""Post-hoc robustness (disclosed in AMENDMENTS A2): re-draw null A and B with an independent seed for the flagged
runs and the known chains' full runs, censored at the original caps; report both p-values.

Run: python3 -I src/robustness.py data/raw results
"""
import json, os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import catalogues as C  # noqa: E402
import core  # noqa: E402
from nulls import draw_null  # noqa: E402

raw, res = sys.argv[1:3]
census = json.load(open(os.path.join(res, "census.json")))
N = census["N_draw"]
entries = core.load_dictionary(os.path.join(os.path.dirname(__file__), "..", "dictionary", "dictionary.json"))["entries"]
lad = pd.read_csv(os.path.join(res, "ladder.csv"))
kc = pd.read_csv(os.path.join(res, "known_chains.csv"))
todo = {(r.cat, r.host, int(r.run_start), int(r.m)) for r in lad.itertuples()}
todo |= {(r.cat, r.host, 0, int(r.n)) for r in kc.itertuples() if r.n >= 3}
rows = []
for cat in ["archive", "koi", "toi"]:
    fn, loader = C.LOADERS[cat]
    sysd, _ = C.systems(loader(os.path.join(raw, fn)))
    pool = C.ratio_pool(sysd)
    pools = core.delta_pools(pool)
    runs = pd.read_csv(os.path.join(res, f"runs_{cat}.csv"))
    for (c, host, s, m) in sorted(t for t in todo if t[0] == cat):
        g = sysd[host]
        P, sig = g.P.to_numpy(), g.sig.to_numpy()
        w = sig / P
        nz = np.load(os.path.join(res, "nulls", f"{cat}__{host.replace(' ', '_').replace('/', '_')}.npz"))
        r0 = runs[(runs.host == host) & (runs.start == s) & (runs.m == m)].iloc[0]
        out = dict(cat=cat, host=host, start=s, m=m, Z=r0.Z, pA_main=r0.pA, pB_main=r0.pB)
        for kind in "AB":
            cap = float(nz[f"cap{kind}_{s}_{m}"])
            if r0.Z >= cap:
                out[f"p{kind}_seed2"] = np.nan
                out[f"note{kind}"] = "Z above cap (p >= ~0.05); not redrawn"
                continue
            M = N * 10 if (r0[f"k{kind}"] < 100) else N
            z, _, _, _ = draw_null(kind, f"{cat}|{host}", P, w, pool, pools, entries, [(s, m)], M,
                                   salt="seed2", caps={f"{s}_{m}": cap})
            k, Nn, p, _ = core.null_pval(r0.Z, z[f"{s}_{m}"])
            out[f"p{kind}_seed2"], out[f"k{kind}_seed2"], out[f"N{kind}_seed2"] = p, k, Nn
        rows.append(out)
        print(out, flush=True)
pd.DataFrame(rows).to_csv(os.path.join(res, "robustness_seed2.csv"), index=False)
