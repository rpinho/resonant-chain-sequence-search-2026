"""Evidence ladder, known chains, eps table and upper limits (FREEZE.md sections 8-10).

Run: python3 -I src/ladder.py data/raw results
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import core  # noqa: E402

KNOWN = ["TRAPPIST-1", "Kepler-223", "Kepler-80", "TOI-178", "K2-138", "HD 110067", "TOI-1136"]
CATS = ["archive", "koi", "toi"]
ALIAS = [2, 3, 1 / 2, 1 / 3, 3 / 2, 2 / 3]


def wilson(k, n, z=1.96):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, c - h), min(1.0, c + h))


def eps_table(res):
    inj = pd.concat([pd.read_csv(os.path.join(res, f"injections_{c}.csv")) for c in CATS])
    rows = []
    for (cat, n, d), g in inj.groupby(["cat", "n", "d"]):
        k, N = int(g.recovered.sum()), len(g)
        lo, hi = wilson(k, N)
        rows.append(dict(cat=cat, n=n, d=d, recovered=k, N=N, eps=k / N, lo95=lo, hi95=hi,
                         host_kind=g.host_kind.iloc[0]))
    for (n, d), g in inj.groupby(["n", "d"]):
        k, N = int(g.recovered.sum()), len(g)
        lo, hi = wilson(k, N)
        rows.append(dict(cat="pooled", n=n, d=d, recovered=k, N=N, eps=k / N, lo95=lo, hi95=hi, host_kind="mixed"))
    return pd.DataFrame(rows), inj


def ps_checks(ps, planet, P, sig):
    """Alternative solutions in ps for one archive planet."""
    g = ps[ps.pl_name == planet]
    g = g[pd.to_numeric(g.pl_orbper, errors="coerce") > 0]
    agree, refs_agree, bad = 0, set(), []
    for _, r in g.iterrows():
        Pa = float(r.pl_orbper)
        e = np.nanmean([abs(float(r.pl_orbpererr1)) if pd.notna(r.pl_orbpererr1) else np.nan,
                        abs(float(r.pl_orbpererr2)) if pd.notna(r.pl_orbpererr2) else np.nan])
        if not np.isfinite(e):
            continue
        s = np.hypot(sig, e)
        if abs(Pa - P) <= 3 * s:
            refs_agree.add(str(r.pl_refname))
        elif any(abs(Pa / P / a - 1) < 0.01 for a in ALIAS):
            bad.append("alias %.6g vs %.6g (%s)" % (Pa, P, str(r.pl_refname)[:60]))
        else:
            bad.append("disagree %.6g+-%.2g vs %.6g+-%.2g" % (Pa, e, P, sig))
    return len(refs_agree), bad, len(g)


def main(raw, res):
    census = json.load(open(os.path.join(res, "census.json")))
    thr = census["thr"]
    S = {c: pd.read_csv(os.path.join(res, f"systems_{c}.csv")) for c in CATS}
    R = {c: pd.read_csv(os.path.join(res, f"runs_{c}.csv")) for c in CATS}
    PL = {c: pd.read_csv(os.path.join(res, f"planets_{c}.csv"), keep_default_na=False) for c in CATS}
    ps = pd.read_csv(os.path.join(raw, "ps.csv"), low_memory=False)
    koi_raw = pd.read_csv(os.path.join(raw, "cumulative.csv"), low_memory=False)
    N_runs = sum(len(r) for r in R.values())
    thr_runs = 0.01 / N_runs

    # ---------------- known chains
    arch = S["archive"].set_index("host")
    tic_of = PL["archive"].groupby("host").tic.first()
    kc_rows, kc_deltas = [], []
    for h in KNOWN:
        cands = [("archive", h)]
        kk = PL["koi"][PL["koi"].kepler_name.str.startswith(h + " ")]
        if len(kk):
            cands.append(("koi", kk.host.iloc[0]))
        if h in tic_of.index:
            cands.append(("toi", tic_of[h]))
        for cat, host in cands:
            s = S[cat][S[cat].host == host]
            if not len(s):
                kc_rows.append(dict(chain=h, cat=cat, host=host, n=0, note="no multi-planet system after cuts"))
                continue
            r = s.iloc[0].to_dict()
            d = [float(x) for x in str(r["Delta"]).split(";")]
            if cat == "archive":
                kc_deltas.extend(np.abs(d))
            kc_rows.append(dict(chain=h, cat=cat, host=host, n=r["n"], periods=r["periods"], ratios=r["ratios"],
                                nearest_res=r["nearest_res"], Delta=r["Delta"], Z=r.get("Z"), delta=r.get("delta"),
                                seq=r.get("seq"), terms=r.get("terms"), pA=r.get("pA"), pB=r.get("pB"),
                                best_run_m=r.get("best_run_m"), best_run_pA=r.get("best_run_pA"),
                                best_run_seq=r.get("best_run_seq"), below_thr=bool(r.get("pA", 1) < thr)))
    kc = pd.DataFrame(kc_rows)
    kc.to_csv(os.path.join(res, "known_chains.csv"), index=False)
    min_known = float(np.min(kc_deltas))

    # ---------------- flags and ladder
    lad = []
    for cat in CATS:
        s = S[cat][S[cat].n >= 3]
        r = R[cat]
        flag_full = set(s.host[s.pA < thr])
        flag_run = set(r.host[r.pA < thr_runs])
        for host in sorted(flag_full | flag_run):
            srow = s[s.host == host].iloc[0]
            rr = r[(r.host == host) & (r.pA < (thr if host in flag_full else thr_runs))]
            # the flagged run: full run if flagged, else best (lowest pA, longest) sub-run
            if host in flag_full:
                run = r[(r.host == host) & (r.m == srow.n)].iloc[0]
            else:
                run = rr.sort_values(["pA", "m"], ascending=[True, False]).iloc[0]
            s0, m = int(run.start), int(run.m)
            planets = srow.planets.split(";")[s0:s0 + m]
            P = [float(x) for x in srow.periods.split(";")][s0:s0 + m]
            sig = [float(x) for x in srow.sigmas.split(";")][s0:s0 + m]
            extra = srow.extra.split(";") if isinstance(srow.extra, str) else []
            checks, n_indep = [], []
            for pl, Pk, sk in zip(planets, P, sig):
                if cat == "archive":
                    na, bad, ntot = ps_checks(ps, pl, Pk, sk)
                    n_indep.append(na)
                    checks += [f"{pl}: {b}" for b in bad]
                elif cat == "koi":
                    kr = koi_raw[koi_raw.kepoi_name == pl].iloc[0]
                    fp = [f for f in ["koi_fpflag_nt", "koi_fpflag_ss", "koi_fpflag_co", "koi_fpflag_ec"]
                          if kr[f] == 1]
                    if fp:
                        checks.append(f"{pl}: FP flags {fp}")
                    kn = kr.kepler_name if isinstance(kr.kepler_name, str) else ""
                    a = PL["archive"][PL["archive"].planet == kn]
                    agree = 1
                    if len(a) and a.reason.iloc[0] == "":
                        if abs(float(a.P.iloc[0]) - Pk) <= 3 * np.hypot(sk, float(a.sig.iloc[0])):
                            agree += 1
                        else:
                            checks.append(f"{pl}: archive {kn} period {a.P.iloc[0]} disagrees")
                    n_indep.append(agree)
                else:
                    tic = host
                    a = PL["archive"][(PL["archive"].tic == tic) & (PL["archive"].reason == "")]
                    agree = 1
                    if len(a):
                        dd = np.abs(a.P.astype(float).to_numpy() - Pk)
                        i = int(np.argmin(dd))
                        if dd[i] <= 3 * np.hypot(sk, float(a.sig.iloc[i])):
                            agree += 1
                    n_indep.append(agree)
            pB = float(run.pB)
            delta = float(run.delta)
            # A3 nested check: Z of the exact nearest-resonance chain (p, q <= 7) for the same planets
            Pa, wa = np.array(P), np.array(sig) / np.array(P)
            ridx, _ = core.nearest_res(Pa[1:] / Pa[:-1])
            u = np.concatenate([[0.0], np.cumsum(np.log(core.RES_VAL[ridx]))])
            la = np.log(Pa) - np.log(Pa[0])
            z_res = max(abs((la[b] - la[a]) - (u[b] - u[a])) / (wa[a] + wa[b])
                        for a in range(len(Pa)) for b in range(a + 1, len(Pa)))
            if checks:
                cls = "artefact"
            elif pB >= thr or delta >= min_known:
                cls = "known origin"
            elif m >= 4 and delta < min(1e-4, min_known) and min(n_indep) >= 2:
                cls = "unexplained after checks"
            else:
                cls = "open (fails >=4 planets or independent-confirmation requirement)"
            lad.append(dict(cat=cat, host=host, n=int(srow.n), flagged_by="full" if host in flag_full else "sub-run",
                            run_start=s0, m=m, planets=";".join(planets), periods=";".join("%.10g" % x for x in P),
                            seq=run.seq, terms=run.terms, Z=float(run.Z), delta=delta, pA=float(run.pA),
                            pB=pB, NB=int(run.NB), min_known_absDelta=min_known,
                            indep_solutions_min=int(min(n_indep)), period_checks=" | ".join(checks) or "pass",
                            dispositions=";".join(extra[s0:s0 + m]) if cat != "archive" else "",
                            migration_pB_ge_thr=bool(pB >= thr), migration_delta_ge_min_known=bool(delta >= min_known),
                            migration_explains=bool(pB >= thr or delta >= min_known),
                            res_chain=";".join(core.RES_LABEL[i] for i in ridx), Z_res_chain=float(z_res),
                            sequence_better_than_resonance_chain=bool(float(run.Z) < z_res * (1 - 1e-9)),
                            ladder=cls))
    ladder = pd.DataFrame(lad)
    ladder.to_csv(os.path.join(res, "ladder.csv"), index=False)

    # ---------------- eps and limits
    eps, inj = eps_table(res)
    eps.to_csv(os.path.join(res, "eps_table.csv"), index=False)
    pd.concat([pd.read_csv(os.path.join(res, f"injections_{c}.csv")) for c in CATS]).to_csv(
        os.path.join(res, "injections.csv"), index=False)
    E = {(r.cat, r.n, r.d): r.eps for r in eps.itertuples()}
    req = {c: {d: E[(c, 4, d)] for d in (0.0, 1e-4)} for c in CATS + ["pooled"]}
    req_pass = all(v >= 0.9 for c in req.values() for v in c.values())

    def limit(systems, d):
        e = np.array([E[(c, min(int(n), 6), d)] for c, n in systems])
        return dict(N=len(e), sum_eps=float(e.sum()), f95=float(3.0 / e.sum()) if e.sum() > 0 else None)

    scored = {c: list(zip([c] * int((S[c].n >= 3).sum()), S[c].n[S[c].n >= 3])) for c in CATS}
    # union: archive + KOI/TOI systems not matching a scored archive host
    arch_scored = set(S["archive"].host[S["archive"].n >= 3])
    tic_scored = set(tic_of[tic_of.index.isin(arch_scored)])
    koi_host_to_arch = {}
    for _, row in PL["koi"].iterrows():
        kn = row.kepler_name
        if kn:
            koi_host_to_arch.setdefault(row.host, set()).add(kn.rsplit(" ", 1)[0])
    union = list(scored["archive"])
    n_dup = {"koi": 0, "toi": 0}
    for _, row in S["koi"][S["koi"].n >= 3].iterrows():
        if koi_host_to_arch.get(row.host, set()) & arch_scored:
            n_dup["koi"] += 1
        else:
            union.append(("koi", row.n))
    for _, row in S["toi"][S["toi"].n >= 3].iterrows():
        if row.host in tic_scored:
            n_dup["toi"] += 1
        else:
            union.append(("toi", row.n))
    # A3: period-fingerprint dedupe (>= 2 periods within 2e-3 relative of a scored archive system), plus TOI vs KOI
    def periods_of(cat, host):
        return np.array([float(x) for x in S[cat][S[cat].host == host].periods.iloc[0].split(";")])

    def shares(Pa, Pb, tol=2e-3):
        return sum(bool(np.any(np.abs(Pb / p - 1) < tol)) for p in Pa) >= 2

    arch_P = {h: periods_of("archive", h) for h in arch_scored}
    koi_scored_hosts = list(S["koi"].host[S["koi"].n >= 3])
    koi_P = {h: periods_of("koi", h) for h in koi_scored_hosts}
    union_fp, fp_extra = list(scored["archive"]), {"koi": [], "toi": []}
    koi_in_union, toi_in_union = [], []
    for _, row in S["koi"][S["koi"].n >= 3].iterrows():
        dup_name = bool(koi_host_to_arch.get(row.host, set()) & arch_scored)
        dup_fp = any(shares(koi_P[row.host], P) for P in arch_P.values())
        if dup_fp and not dup_name:
            fp_extra["koi"].append(row.host)
        if not (dup_name or dup_fp):
            union_fp.append(("koi", row.n))
            koi_in_union.append(row.host)
    for _, row in S["toi"][S["toi"].n >= 3].iterrows():
        Pt = periods_of("toi", row.host)
        dup_tic = row.host in tic_scored
        dup_fp = any(shares(Pt, P) for P in arch_P.values()) or any(shares(Pt, koi_P[h]) for h in koi_in_union)
        if dup_fp and not dup_tic:
            fp_extra["toi"].append(row.host)
        if not (dup_tic or dup_fp):
            union_fp.append(("toi", row.n))
            toi_in_union.append(row.host)

    from scipy.stats import chi2

    def poisson_ul(k):
        return float(chi2.ppf(0.95, 2 * (k + 1)) / 2)

    # stage-1 detections (full-system family) per set; Kepler-223 appears in archive and KOI as one system
    s1 = {c: int(((S[c].n >= 3) & (S[c].pA < thr)).sum()) for c in CATS}
    s1["union"] = s1["archive"] + sum(1 for _, r in S["koi"][(S["koi"].n >= 3) & (S["koi"].pA < thr)].iterrows()
                                      if r.host in koi_in_union) + \
        sum(1 for _, r in S["toi"][(S["toi"].n >= 3) & (S["toi"].pA < thr)].iterrows() if r.host in toi_in_union)

    def limit_k(systems, d, k, table):
        e = np.array([table[(c, min(int(n), 6), d)] for c, n in systems])
        ul = poisson_ul(k)
        return dict(N=len(e), sum_eps=float(e.sum()), k_obs=k, poisson_ul=ul,
                    f95=float(ul / e.sum()) if e.sum() > 0 else None)

    sets = dict(scored, union=union, union_fp=union_fp)
    limits, limits_s1, limits_full = {}, {}, {}
    full_path = os.path.join(res, "eps_full_table.csv")
    EF = None
    if os.path.exists(full_path):
        ef = pd.read_csv(full_path)
        EF = {(r.cat, r.n, r.d): r.eps_full for r in ef.itertuples()}
    # A4: model the ">= 2 independent period solutions" rung per real system (r_s = 1 if every planet has >= 2
    # agreeing solutions: archive = distinct agreeing ps references; KOI/TOI = a cut-passing archive counterpart
    # agreeing within 3 sigma). A signpost in a system that fails it could not be classed "unexplained".
    def indep_ok(cat, host):
        r = S[cat][S[cat].host == host].iloc[0]
        pls = r.planets.split(";")
        Ps = [float(x) for x in r.periods.split(";")]
        sg = [float(x) for x in r.sigmas.split(";")]
        for pl, Pk, sk in zip(pls, Ps, sg):
            if cat == "archive":
                if ps_checks(ps, pl, Pk, sk)[0] < 2:
                    return 0
            else:
                if cat == "koi":
                    kn = PL["koi"][PL["koi"].planet == pl].kepler_name.iloc[0]
                    a = PL["archive"][(PL["archive"].planet == kn) & (PL["archive"].reason == "")] if kn else PL["archive"].iloc[0:0]
                else:
                    a = PL["archive"][(PL["archive"].tic == host) & (PL["archive"].reason == "")]
                if not len(a):
                    return 0
                dd = np.abs(a.P.astype(float).to_numpy() - Pk)
                i = int(np.argmin(dd))
                if dd[i] > 3 * np.hypot(sk, float(a.sig.iloc[i])):
                    return 0
        return 1

    rung3 = {}
    for cat in CATS:
        for h in S[cat].host[S[cat].n >= 4]:
            rung3[(cat, h)] = indep_ok(cat, h)
    scored_h = {c: list(zip([c] * int((S[c].n >= 3).sum()), S[c].n[S[c].n >= 3], S[c].host[S[c].n >= 3])) for c in CATS}
    union_hosts = [("archive", h) for h in arch_scored] + [("koi", h) for h in koi_in_union] + \
        [("toi", h) for h in toi_in_union]
    nmap = {(c, h): int(n) for c in CATS for h, n in zip(S[c].host, S[c].n)}

    def limit_full_r3(pairs, d):
        e = np.array([EF[(c, min(nmap[(c, h)], 6), d)] * rung3.get((c, h), 0) for c, h in pairs])
        return dict(N=len(e), sum_eps=float(e.sum()), k_obs=0, poisson_ul=poisson_ul(0),
                    f95=float(poisson_ul(0) / e.sum()) if e.sum() > 0 else None)

    limits_full_r3 = {}
    for d in (0.0, 1e-4):
        limits[str(d)] = {c: limit(scored[c], d) for c in CATS}
        limits[str(d)]["union"] = limit(union, d)
        limits_s1[str(d)] = {k: limit_k(v, d, s1.get(k, s1["union"]), E) for k, v in sets.items()}
        if EF is not None:
            limits_full[str(d)] = {k: limit_k(v, d, 0, EF) for k, v in sets.items()}
            limits_full_r3[str(d)] = {c: limit_full_r3([(c, h) for _, _, h in scored_h[c]], d) for c in CATS}
            limits_full_r3[str(d)]["union_fp"] = limit_full_r3(union_hosts, d)
    # injection host diversity per cell, and a host-level bootstrap 95% interval for n = 4 (A3)
    hosts = inj.groupby(["cat", "n"]).host.nunique().to_dict()
    rng = np.random.default_rng(20261213)
    boot = {}
    for cat in CATS:
        for d in (0.0, 1e-4):
            g = inj[(inj.cat == cat) & (inj.n == 4) & (inj.d == d)]
            per = g.groupby("host").recovered.agg(["sum", "count"])
            hs = per.index.to_numpy()
            vals = []
            for _ in range(2000):
                pick = per.loc[rng.choice(hs, size=len(hs), replace=True)]
                vals.append(pick["sum"].sum() / pick["count"].sum())
            boot[f"{cat}|4|{d}"] = [float(np.quantile(vals, 0.025)), float(np.quantile(vals, 0.975))]
    n_unexpl = int((ladder.ladder == "unexplained after checks").sum()) if len(ladder) else 0
    summary = dict(N_sys=census["N_sys"], thr=thr, N_runs=N_runs, thr_runs=thr_runs,
                   n_multi={c: int(len(S[c])) for c in CATS}, n_scored={c: int((S[c].n >= 3).sum()) for c in CATS},
                   n_flagged=int(len(ladder)),
                   ladder_counts=ladder.ladder.value_counts().to_dict() if len(ladder) else {},
                   n_unexplained=n_unexpl, min_known_absDelta=min_known,
                   eps_n4=req, eps_requirement_pass=bool(req_pass),
                   union_duplicates_removed=n_dup, limits=limits,
                   note_limits=("'limits' = the pre-registered formula 3.0/sum eps(stage 1). 'limits_stage1_poisson' "
                                "counts the observed stage-1 full-system flags as possible signals (Poisson UL). "
                                "'limits_unexplained' uses eps_full (injections carried through the ladder, A3)."),
                   stage1_full_system_flags=s1, limits_unexplained_rung3=limits_full_r3,
                   rung3_pass_n4plus={c: [int(sum(v for (cc, _), v in rung3.items() if cc == c)),
                                          int(sum(1 for (cc, _) in rung3 if cc == c))] for c in CATS}, limits_stage1_poisson=limits_s1, limits_unexplained=limits_full,
                   union_fp_extra_duplicates=fp_extra, union_fp_N=len(union_fp),
                   injection_distinct_hosts={f"{c}|{n}": int(v) for (c, n), v in hosts.items()},
                   eps_n4_host_bootstrap95=boot,
                   known_chains_below_thr=int(kc.below_thr.fillna(False).sum()))
    json.dump(summary, open(os.path.join(res, "summary.json"), "w"), indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:3])
