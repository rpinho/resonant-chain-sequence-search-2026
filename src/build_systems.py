"""Apply cuts, write per-planet tables and a system census (no statistic computed here)."""
import json, sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import catalogues as C

raw, out = sys.argv[1], sys.argv[2]
census = {}
for cat, (fn, loader) in C.LOADERS.items():
    pl = loader(os.path.join(raw, fn))
    pl.to_csv(os.path.join(out, f"planets_{cat}.csv"), index=False)
    sysd, dropped = C.systems(pl)
    ns = np.array([len(g) for g in sysd.values()])
    dup = sum(int((np.diff(g.P.to_numpy()) == 0).any()) for g in sysd.values())
    census[cat] = {"rows": int(len(pl)), "valid_planets": int((pl.reason == "").sum()),
                   "cut_reasons": pl.reason.value_counts().to_dict(),
                   "multi_systems": int(len(sysd)), "scored_systems": int((ns >= 3).sum()),
                   "n_hist": {int(k): int((ns == k).sum()) for k in sorted(set(ns.tolist()))},
                   "ratio_pool_size": int(sum(len(g) - 1 for g in sysd.values())),
                   "systems_with_equal_periods": dup}
N_sys = sum(c["scored_systems"] for c in census.values())
census["N_sys"] = N_sys
census["thr"] = 0.01 / N_sys
census["N_draw"] = int(max(200000, np.ceil(20 / census["thr"])))
json.dump(census, open(os.path.join(out, "census.json"), "w"), indent=1)
print(json.dumps(census, indent=1))
