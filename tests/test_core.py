import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import core

D = core.load_dictionary(os.path.join(os.path.dirname(__file__), "..", "dictionary", "dictionary.json"))
E = D["entries"]


def test_dictionary_frozen():
    assert D["n_entries"] == 202
    assert D["last_of_first_200"] == "A000926"
    assert D["oeis_stripped_sha256"].startswith("c30e5b95")
    ids = {e["id"] for e in E}
    for a in ["A000027", "A000040", "A000045", "A000124", "A000290", "A000217", "A000079", "A000108"]:
        assert a in ids


def test_pruned_equals_bruteforce():
    rng = np.random.default_rng(1)
    for m in (3, 4, 5, 6):
        W = core.windows_for(E, m)
        for _ in range(300):
            ratios = np.exp(rng.uniform(np.log(1.05), np.log(4), m - 1))
            l = np.concatenate([[0], np.cumsum(np.log(ratios))])
            w = 10 ** rng.uniform(-7, -2, m)
            z1, i1 = core.zmin_pruned(l, w, W.U, W.span)
            z2, i2 = core.zmin_bruteforce(l, w, W.U)
            assert np.isclose(z1, z2, rtol=1e-12, atol=0)


def test_exact_sequence_gives_zero_and_scale_free():
    P = 3.7 * np.array([2, 3, 5, 7, 11.0])  # primes
    r = core.match_run(P, P * 1e-6, E)
    assert r["Z"] < 1e-6 and r["delta"] < 1e-12
    W = core.windows_for(E, 5)
    assert any(W.describe(i)[2] == [2, 3, 5, 7, 11] for i in range(len(W.meta)))


def test_z_is_chebyshev_fit():
    # Z equals the smallest common-scale tolerance in units of w
    rng = np.random.default_rng(2)
    W = core.windows_for(E, 4)
    for _ in range(50):
        i = rng.integers(len(W.meta))
        u = W.U[i]
        w = 10 ** rng.uniform(-6, -3, 4)
        l = u + w * rng.normal(0, 3, 4)
        z = core._z_one(l, w, W.U, i)
        a = l - u
        lo, hi = np.max(a - z * w), np.min(a + z * w)
        assert lo <= hi + 1e-12
        z2 = z * (1 - 1e-6)
        assert np.max(a - z2 * w) > np.min(a + z2 * w)


def test_nearest_res():
    idx, d = core.nearest_res([1.5 * 1.001, 2.0, 1.25 * 0.99, 9.0])
    assert core.RES_LABEL[idx[0]] == "3:2" and np.isclose(d[0], 0.001)
    assert core.RES_LABEL[idx[1]] == "2:1" and d[1] == 0
    assert core.RES_LABEL[idx[2]] == "5:4"
    assert core.RES_LABEL[idx[3]] == "7:1"


def test_pair_pruned_and_batch_equal_bruteforce_heterogeneous_errors():
    # Regression for the slow (0, m-1)-span pruning when the end planet has a large error (55 Cnc-like).
    rng = np.random.default_rng(3)
    pool = np.exp(rng.uniform(np.log(1.05), np.log(50), 2000))
    for m in (3, 4, 5, 6, 7):
        W = core.windows_for(E, m)
        for _ in range(40):
            w = 10 ** rng.uniform(-7, -1.5, m)
            L = core.null_A_logs(rng, pool, w, 25)
            zb = core.zmin_batch(L, w, W)
            for d in range(L.shape[0]):
                z1, i1 = core.zmin_fast(L[d], w, W)
                z2, i2 = core.zmin_bruteforce(L[d], w, W.U)
                assert np.isclose(z1, z2, rtol=1e-12, atol=0)
                assert np.isclose(zb[d], z2, rtol=1e-12, atol=0)


def test_censored_null_pvalues_match_exact_in_tail():
    # AMENDMENTS A1: censoring at the pilot 5% quantile must not change any p below the cap.
    import nulls
    rng = np.random.default_rng(5)
    pool = np.exp(rng.uniform(np.log(1.1), np.log(6), 1500))
    pools = core.delta_pools(pool)
    w = np.array([2e-6, 5e-5, 1e-6, 3e-4])
    runs = core.runs_of(4)
    zc, _, caps, pilot = nulls.draw_null("A", "test|x", None, w, pool, pools, E, runs, 60000)
    rng2 = np.random.default_rng(core.seed_for(nulls.MASTER, "test|x|A"))
    L1 = core.null_A_logs(rng2, pool, w, nulls.PILOT)
    L2 = core.null_A_logs(rng2, pool, w, 60000 - nulls.PILOT)
    for s, m in runs:
        W = core.windows_for(E, m)
        ze = np.sort(np.concatenate([core.zmin_batch(L[:, s:s + m], w[s:s + m], W) for L in (L1, L2)]).astype(np.float32))
        key = f"{s}_{m}"
        cap = caps[key]
        for q in (1e-4, 1e-3, 0.01, 0.03, 0.2, 0.6):
            z = float(np.quantile(ze, q))
            k1, N1, p1, b = core.null_pval(z, zc[key], cap, pilot[key])
            k2, N2, p2, _ = core.null_pval(z, ze)
            if b == "full":
                assert k1 == k2 and N1 == N2
            else:
                assert z >= cap and p1 > 0.02
