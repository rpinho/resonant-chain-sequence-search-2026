import os, sys
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import catalogues as C


def test_toi_cuts(tmp_path):
    df = pd.DataFrame({
        "TIC ID": [1, 1, 1, 1, 1, 1], "TOI": [1.01, 1.02, 1.03, 1.04, 1.05, 1.06],
        "TFOPWG Disposition": ["PC", "FP", "", "", "APC", "CP"],
        "TESS Disposition": ["PC", "PC", "PC", "FP", "PC", "PC"],
        "Period (days)": [2.0, 3.0, 4.0, 5.0, 6.0, 20.0], "Period (days) err": [1e-5] * 6,
        "Sectors": ["1", "1", "1", "1", "1", "1,2"], "Planet Name": [""] * 6})
    p = tmp_path / "t.csv"
    df.to_csv(p, index=False)
    out = C.load_toi(p)
    # PC ok; TFOPWG FP dropped; blank TFOPWG falls back to TESS PC (kept) / FP (dropped); APC dropped;
    # P=20 d with 2 sectors -> Nest = 2.74 < 3 dropped
    assert list(out.reason) == ["", "disposition", "", "disposition", "disposition", "Nest<3"]


def test_archive_sigma_and_cuts(tmp_path):
    df = pd.DataFrame({
        "pl_name": list("abcde"), "hostname": ["h"] * 5, "tic_id": ["TIC 1"] * 5, "sy_pnum": [5] * 5,
        "pl_letter": list("bcdef"), "pl_orbper": [1.0, 2.0, 3.0, 4.0, None],
        "pl_orbpererr1": [1e-4, None, 0.5, 1e-4, 1e-4], "pl_orbpererr2": [-3e-4, None, -0.5, -1e-4, -1e-4],
        "pl_orbperlim": [0, 0, 0, 0, 0], "pl_orbper_reflink": ["<a href=x>Ref A</a>"] * 5,
        "pl_controv_flag": [0, 0, 0, 1, 0], "discoverymethod": ["Transit"] * 5, "disc_facility": ["K"] * 5,
        "tran_flag": [1] * 5, "cb_flag": [0] * 5})
    p = tmp_path / "a.csv"
    df.to_csv(p, index=False)
    out = C.load_archive(p)
    assert abs(out.sig.iloc[0] - 2e-4) < 1e-15
    assert list(out.reason) == ["", "no_error", "frac_err>1e-2", "controversial", "no_period"]
    assert out.source.iloc[0] == "pscomppars: Ref A"
