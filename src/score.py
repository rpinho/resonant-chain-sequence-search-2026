"""Score every multi-planet system (FREEZE.md sections 5-7). Run AFTER injections.

Run: python3 -I src/score.py data/raw results CAT
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import catalogues as C  # noqa: E402
import core  # noqa: E402
from nulls import draw_null  # noqa: E402

EXTEND_K = 10
EXTEND_FACTOR = 10


def pval(nz, kind, run, z):
    k, N, p, basis = core.null_pval(z, nz[f"{kind}_{run}"], float(nz[f"cap{kind}_{run}"]), nz[f"pilot{kind}_{run}"])
    return k, N, p, basis


def fmt(a, f="%.10g"):
    return ";".join(f % x for x in a)


def main(raw, res, cat):
    census = json.load(open(os.path.join(res, "census.json")))
    N = census["N_draw"]
    entries = core.load_dictionary(os.path.join(os.path.dirname(__file__), "..", "dictionary",
                                                "dictionary.json"))["entries"]
    fn, loader = C.LOADERS[cat]
    sysd, dropped = C.systems(loader(os.path.join(raw, fn)))
    pool = C.ratio_pool(sysd)
    pools = core.delta_pools(pool)
    rows, runrows = [], []
    for host, g in sysd.items():
        P = g.P.to_numpy()
        sig = g.sig.to_numpy()
        w = sig / P
        n = len(P)
        ridx, dl = core.nearest_res(P[1:] / P[:-1])
        row = dict(cat=cat, host=host, n=n, n_dropped=int(dropped.get(host, 0)),
                   planets=";".join(g.planet), periods=fmt(P), sigmas=fmt(sig, "%.10g"),
                   sources=" | ".join(g.source), extra=";".join(g.extra),
                   ratios=fmt(P[1:] / P[:-1], "%.6f"), nearest_res=";".join(core.RES_LABEL[i] for i in ridx),
                   Delta=fmt(dl, "%.3e"))
        if n >= 3:
            safe = host.replace(" ", "_").replace("/", "_")
            nz = np.load(os.path.join(res, "nulls", f"{cat}__{safe}.npz"))
            runs = core.runs_of(n)
            obs = {}
            need = {"A": [], "B": []}
            for s, m in runs:
                r = core.match_run(P[s:s + m], sig[s:s + m], entries)
                kA, NA, pA, bA = pval(nz, "A", f"{s}_{m}", r["Z"])
                kB, NB, pB, bB = pval(nz, "B", f"{s}_{m}", r["Z"])
                obs[(s, m)] = dict(r, kA=kA, pA=pA, kB=kB, pB=pB, NA=NA, NB=NB, basisA=bA, basisB=bB)
                if kA < EXTEND_K:
                    need["A"].append((s, m))
                if kB < EXTEND_K:
                    need["B"].append((s, m))
            for kind in ("A", "B"):
                if need[kind]:
                    caps = {f"{s}_{m}": float(nz[f"cap{kind}_{s}_{m}"]) for s, m in need[kind]}
                    zx, _, _, _ = draw_null(kind, f"{cat}|{host}", P, w, pool, pools, entries, need[kind],
                                            N * EXTEND_FACTOR, salt="x10", caps=caps)
                    for s, m in need[kind]:
                        k, Nx, p, b = core.null_pval(obs[(s, m)]["Z"], zx[f"{s}_{m}"])
                        obs[(s, m)].update({f"k{kind}": k, f"p{kind}": p, f"N{kind}": Nx, f"basis{kind}": "x10"})
            for (s, m), o in obs.items():
                runrows.append(dict(cat=cat, host=host, n=n, start=s, m=m, Z=o["Z"], delta=o["delta"],
                                    seq=o["seq"], j=o["j"], terms=" ".join(map(str, o["terms"])),
                                    kA=o["kA"], NA=o["NA"], pA=o["pA"], basisA=o["basisA"],
                                    kB=o["kB"], NB=o["NB"], pB=o["pB"], basisB=o["basisB"]))
            f = obs[(0, n)]
            best = min(obs.items(), key=lambda kv: (kv[1]["pA"], -kv[0][1], kv[1]["Z"]))
            row.update(Z=f["Z"], delta=f["delta"], seq=f["seq"], j=f["j"], terms=" ".join(map(str, f["terms"])),
                       kA=f["kA"], NA=f["NA"], pA=f["pA"], basisA=f["basisA"], kB=f["kB"], NB=f["NB"], pB=f["pB"],
                       basisB=f["basisB"],
                       srcB=";".join(str(x) for x in nz["srcB"]),
                       best_run_start=best[0][0], best_run_m=best[0][1], best_run_pA=best[1]["pA"],
                       best_run_pB=best[1]["pB"], best_run_seq=best[1]["seq"], best_run_Z=best[1]["Z"],
                       best_run_delta=best[1]["delta"])
        rows.append(row)
        print(cat, host, n, flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(res, f"systems_{cat}.csv"), index=False)
    pd.DataFrame(runrows).to_csv(os.path.join(res, f"runs_{cat}.csv"), index=False)


if __name__ == "__main__":
    main(*sys.argv[1:4])
