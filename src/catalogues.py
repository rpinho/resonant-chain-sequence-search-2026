"""Apply the frozen period quality cuts (FREEZE.md section 3) and build systems per catalogue."""
import re

import numpy as np
import pandas as pd

MAX_FRAC_SIG = 1e-2
TESS_SECTOR_DAYS = 27.4


def _sigma(e1, e2):
    a = np.abs(pd.to_numeric(e1, errors="coerce"))
    b = np.abs(pd.to_numeric(e2, errors="coerce"))
    s = pd.concat([a, b], axis=1).mean(axis=1, skipna=True)
    return s


def _reason(df, conds):
    """conds: list of (name, boolean Series that must be True). First failing name, '' if all pass."""
    r = pd.Series("", index=df.index, dtype=object)
    for name, ok in conds:
        r[(r == "") & ~ok.fillna(False).astype(bool)] = name
    return r


def _strip_html(s):
    if not isinstance(s, str):
        return ""
    return re.sub(r"<[^>]+>", "", s).strip()


def load_archive(path):
    df = pd.read_csv(path, low_memory=False)
    P = pd.to_numeric(df.pl_orbper, errors="coerce")
    sig = _sigma(df.pl_orbpererr1, df.pl_orbpererr2)
    lim = pd.to_numeric(df.pl_orbperlim, errors="coerce").fillna(0)
    contr = pd.to_numeric(df.pl_controv_flag, errors="coerce").fillna(0)
    out = pd.DataFrame({
        "cat": "archive", "host": df.hostname.astype(str), "planet": df.pl_name.astype(str),
        "P": P, "sig": sig, "source": "pscomppars: " + df.pl_orbper_reflink.map(_strip_html),
        "tic": df.tic_id.astype(str), "kepler_name": "", "extra": df.discoverymethod.astype(str),
    })
    out["reason"] = _reason(out, [
        ("no_period", P > 0), ("period_limit", lim == 0), ("controversial", contr == 0),
        ("no_error", sig > 0), ("frac_err>1e-2", sig / P <= MAX_FRAC_SIG)])
    return out


def load_koi(path):
    df = pd.read_csv(path, low_memory=False)
    P = pd.to_numeric(df.koi_period, errors="coerce")
    sig = _sigma(df.koi_period_err1, df.koi_period_err2)
    ntr = pd.to_numeric(df.koi_num_transits, errors="coerce")
    out = pd.DataFrame({
        "cat": "koi", "host": "KIC " + df.kepid.astype(str), "planet": df.kepoi_name.astype(str),
        "P": P, "sig": sig, "source": "cumulative: " + df.kepoi_name.astype(str),
        "tic": "", "kepler_name": df.kepler_name.fillna("").astype(str),
        "extra": df.koi_disposition.astype(str) + ";ntr=" + ntr.astype(str),
    })
    out["reason"] = _reason(out, [
        ("disposition", df.koi_disposition.isin(["CONFIRMED", "CANDIDATE"])),
        ("ntransits<3", ntr >= 3), ("no_period", P > 0), ("no_error", sig > 0),
        ("frac_err>1e-2", sig / P <= MAX_FRAC_SIG)])
    return out


def load_toi(path):
    df = pd.read_csv(path, low_memory=False)
    tf = df["TFOPWG Disposition"].fillna("").astype(str).str.strip()
    ts = df["TESS Disposition"].fillna("").astype(str).str.strip()
    disp = tf.where(tf != "", ts)
    P = pd.to_numeric(df["Period (days)"], errors="coerce")
    sig = np.abs(pd.to_numeric(df["Period (days) err"], errors="coerce"))
    nsec = df["Sectors"].fillna("").astype(str).map(lambda s: len([x for x in s.split(",") if x.strip()]))
    nest = nsec * TESS_SECTOR_DAYS / P
    out = pd.DataFrame({
        "cat": "toi", "host": "TIC " + df["TIC ID"].astype(str), "planet": "TOI-" + df["TOI"].astype(str),
        "P": P, "sig": sig, "source": "ExoFOP TOI " + df["TOI"].astype(str),
        "tic": "TIC " + df["TIC ID"].astype(str), "kepler_name": df["Planet Name"].fillna("").astype(str),
        "extra": disp + ";nsec=" + nsec.astype(str),
    })
    out["reason"] = _reason(out, [
        ("disposition", disp.isin(["PC", "CP", "KP"])), ("no_period", P > 0), ("no_error", sig > 0),
        ("frac_err>1e-2", sig / P <= MAX_FRAC_SIG), ("Nest<3", nest >= 3)])
    return out


def systems(planets):
    """Dict host -> sorted DataFrame of valid planets (>= 2), plus count of dropped planets per host."""
    ok = planets[planets.reason == ""]
    dropped = planets[planets.reason != ""].groupby("host").size()
    out = {}
    for host, g in ok.groupby("host", sort=True):
        if len(g) >= 2:
            g = g.sort_values("P", kind="stable").reset_index(drop=True)
            out[host] = g
    return out, dropped


def ratio_pool(sysd):
    r = []
    for g in sysd.values():
        P = g.P.to_numpy()
        r.extend((P[1:] / P[:-1]).tolist())
    return np.array(r)


LOADERS = {"archive": ("pscomppars.csv", load_archive), "koi": ("cumulative.csv", load_koi),
           "toi": ("toi_exofop.csv", load_toi)}
