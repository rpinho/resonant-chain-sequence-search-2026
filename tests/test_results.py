"""Checks on the committed results (independent brute-force Z, limit arithmetic, census consistency)."""
import json, os, sys
import numpy as np
import pandas as pd
import pytest
HERE = os.path.dirname(__file__)
RES = os.path.join(HERE, "..", "results")
sys.path.insert(0, os.path.join(HERE, "..", "src"))
import core

pytestmark = pytest.mark.skipif(not os.path.exists(os.path.join(RES, "summary.json")), reason="no results")
E = core.load_dictionary(os.path.join(HERE, "..", "dictionary", "dictionary.json"))["entries"]


def _brute(P, sig):
    P, sig = np.asarray(P, float), np.asarray(sig, float)
    W = core.windows_for(E, len(P))
    return core.zmin_bruteforce(np.log(P) - np.log(P[0]), sig / P, W.U)[0]


def test_flagged_and_known_chain_Z_bruteforce():
    kc = pd.read_csv(os.path.join(RES, "known_chains.csv"))
    for cat in ["archive", "koi", "toi"]:
        S = pd.read_csv(os.path.join(RES, f"systems_{cat}.csv"))
        hosts = set(kc.host[(kc.cat == cat) & (kc.n >= 3)])
        hosts |= set(S[S.n >= 3].sort_values("pA").host.head(5))
        for h in hosts:
            r = S[S.host == h].iloc[0]
            P = [float(x) for x in r.periods.split(";")]
            sig = [float(x) for x in r.sigmas.split(";")]
            # regression: sigmas were once written with 3 significant digits, which broke row-level reproduction
            assert np.isclose(_brute(P, sig), r.Z, rtol=1e-6)


def test_limits_arithmetic():
    s = json.load(open(os.path.join(RES, "summary.json")))
    eps = pd.read_csv(os.path.join(RES, "eps_table.csv"))
    S = pd.read_csv(os.path.join(RES, "systems_archive.csv"))
    n = S.n[S.n >= 3]
    e = eps[(eps.cat == "archive") & (eps.d == 1e-4)].set_index("n").eps
    tot = sum(e[min(int(k), 6)] for k in n)
    assert np.isclose(s["limits"]["0.0001"]["archive"]["sum_eps"], tot)
    assert np.isclose(s["limits"]["0.0001"]["archive"]["f95"], 3.0 / tot)
    assert s["limits"]["0.0001"]["archive"]["N"] == 275


def test_threshold_and_counts():
    c = json.load(open(os.path.join(RES, "census.json")))
    assert c["N_sys"] == c["archive"]["scored_systems"] + c["koi"]["scored_systems"] + c["toi"]["scored_systems"]
    assert np.isclose(c["thr"], 0.01 / c["N_sys"])
    inj = pd.read_csv(os.path.join(RES, "injections.csv"))
    assert len(inj) == 3 * 1000 * 4
    assert (inj.groupby(["cat", "n", "d"]).size() == 250).all()


def test_eps_full_rules_and_limits():
    # A3 regression: the zero-count limit must not be applied to stage-1 eps when stage-1 flags exist
    s = json.load(open(os.path.join(RES, "summary.json")))
    x = pd.read_csv(os.path.join(RES, "injections_ladder.csv"))
    thr = s["thr"]
    ok = x.recovered & (x.n >= 4) & (x.delta < 1.52e-5) & (x.pB < thr)
    assert (ok == x.unexplained).all()
    assert not x[x.n == 3].unexplained.any()
    k = s["stage1_full_system_flags"]
    assert k["archive"] == 1 and k["koi"] == 1 and k["toi"] == 0
    a = s["limits_stage1_poisson"]["0.0001"]["archive"]
    assert np.isclose(a["f95"], 4.7438645 / a["sum_eps"], rtol=1e-6)
    assert s["union_fp_N"] == 390


def test_flagged_sequence_equals_resonance_chain():
    l = pd.read_csv(os.path.join(RES, "ladder.csv"))
    assert np.allclose(l.Z, l.Z_res_chain, rtol=1e-9)


def test_rung3_limit_not_larger_than_assumed():
    # A4 regression: modelling the independent-solution rung can only lower sum eps_full
    s = json.load(open(os.path.join(RES, "summary.json")))
    for d in ("0.0", "0.0001"):
        for c in ("archive", "koi", "toi"):
            assert s["limits_unexplained_rung3"][d][c]["sum_eps"] <= s["limits_unexplained"][d][c]["sum_eps"] + 1e-12
    assert s["limits_unexplained_rung3"]["0.0"]["union_fp"]["N"] == 390
