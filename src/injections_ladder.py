"""AMENDMENTS A3 (post-outcome, from referee round 1): carry injections through the frozen ladder.

An injection counts as "unexplained after checks" (the class the upper limit is about) only if it is recovered at
stage 1 (p_A < thr), has m = n >= 4, delta < min(1e-4, smallest known-chain |Delta|), and p_B < thr under the frozen
null B built for the injected periods. The ">= 2 independent period solutions" rung is not modelled (assumed met).
Writes results/injections_ladder.csv and adds eps_full to results/eps_full_table.csv.

Run: python3 -I src/injections_ladder.py data/raw results
"""
import json, os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import catalogues as C  # noqa: E402
import core  # noqa: E402
from nulls import MASTER, CHUNK  # noqa: E402

raw, res = sys.argv[1:3]
census = json.load(open(os.path.join(res, "census.json")))
thr, N = census["thr"], census["N_draw"]
entries = core.load_dictionary(os.path.join(os.path.dirname(__file__), "..", "dictionary", "dictionary.json"))["entries"]
kc = pd.read_csv(os.path.join(res, "known_chains.csv"))
min_known = min(abs(float(x)) for d in kc.Delta.dropna() for x in str(d).split(";"))
dcut = min(1e-4, min_known)


def pB_capped(cat, key, P, w, pools):
    """p_B for observed Z with the search capped at Z_obs (exact count of null draws with Z_min < Z_obs).
    Stops early once the count makes p >= thr."""
    n = len(P)
    W = core.windows_for(entries, n)
    l = np.log(P) - np.log(P[0])
    z_obs, _ = core.zmin_fast(l, w, W)
    rng = np.random.default_rng(core.seed_for(MASTER, f"{key}|B"))
    k, done = 0, 0
    while done < N:
        D = min(CHUNK, N - done)
        L, _ = core.null_B_logs(rng, P, pools, w, D)
        z = core.zmin_batch(L, w, W, cap=z_obs)
        k += int(np.isfinite(z).sum())
        done += D
        if (k + 1) / (N + 1) >= thr:
            return k, done, (k + 1) / (done + 1), True
    return k, N, (k + 1) / (N + 1), False


inj = pd.concat([pd.read_csv(os.path.join(res, f"injections_{c}.csv")) for c in ["archive", "koi", "toi"]])
rows = []
for cat in ["archive", "koi", "toi"]:
    fn, loader = C.LOADERS[cat]
    sysd, _ = C.systems(loader(os.path.join(raw, fn)))
    pools = core.delta_pools(C.ratio_pool(sysd))
    g = inj[inj.cat == cat]
    for r in g.itertuples():
        out = dict(cat=cat, n=r.n, inj=r.inj, d=r.d, recovered=r.recovered, delta=r.delta,
                   pass_m=bool(r.n >= 4), pass_delta=bool(r.delta < dcut), pB=np.nan, pB_early_stop=False)
        if r.recovered and r.n >= 4 and r.delta < dcut:
            P = np.array([float(x) for x in r.periods.split(";")])
            w = np.array([float(x) for x in r.w.split(";")])
            k, NN, p, early = pB_capped(cat, f"{cat}|inj{r.n}_{r.inj}_{r.d}", P, w, pools)
            out.update(pB=p, pB_k=k, pB_N=NN, pB_early_stop=early)
        out["unexplained"] = bool(r.recovered and out["pass_m"] and out["pass_delta"]
                                  and np.isfinite(out["pB"]) and out["pB"] < thr)
        rows.append(out)
    print(cat, "done", flush=True)
df = pd.DataFrame(rows)
df.to_csv(os.path.join(res, "injections_ladder.csv"), index=False)
tab = df.groupby(["cat", "n", "d"]).agg(N=("unexplained", "size"), stage1=("recovered", "mean"),
                                         delta_ok=("pass_delta", "mean"), eps_full=("unexplained", "mean")).reset_index()
pooled = df.groupby(["n", "d"]).agg(N=("unexplained", "size"), stage1=("recovered", "mean"),
                                     delta_ok=("pass_delta", "mean"), eps_full=("unexplained", "mean")).reset_index()
pooled["cat"] = "pooled"
tab = pd.concat([tab, pooled])
tab["delta_cut"] = dcut
tab.to_csv(os.path.join(res, "eps_full_table.csv"), index=False)
print(tab.pivot_table(index=["cat", "n"], columns="d", values="eps_full").to_string())
