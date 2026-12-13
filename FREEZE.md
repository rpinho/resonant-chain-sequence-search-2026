# FREEZE — pre-registration (written 2026-12-13, before any planetary period was read)

SETI Commons problem `cg2-exoarchive-resonant-chain-integer-sequences`
(https://seticommons.org/problems/cg2-exoarchive-resonant-chain-integer-sequences). Idea: Clement, Raymond, Veras &
Kipping 2022 (arXiv:2204.14259). The problem text is in `SETI_COMMONS_PROBLEM.md`.

What had been looked at before this file was committed: the TAP column names of `pscomppars`, `ps` and `cumulative`,
the header line of the ExoFOP TOI CSV, the row count of `cumulative`, and the OEIS files (used to build the dictionary).
No period, error or disposition value of any planet or candidate had been read.

Later changes go in `AMENDMENTS.md`, dated and marked pre-outcome or post-outcome.

## 1. Hypothesis

H1 (the signpost hypothesis tested here): some multi-planet system has adjacent orbital periods proportional to
consecutive terms of an integer sequence in the frozen dictionary (arbitrary starting term, common scale), more
precisely than the catalogue's own period-ratio distribution produces by chance.
H0: every system's best dictionary match is consistent with systems drawn from the catalogue's empirical
adjacent period-ratio distribution (null A), and, for any system that is not, with the empirical offsets Delta from
the nearest resonance (null B, the natural migration explanation).

## 2. Data (queried 2026-12-13; files go to `data/raw/` with sha256 in `data/raw/MANIFEST.txt`)

TAP endpoint `https://exoplanetarchive.ipac.caltech.edu/TAP/sync`, format csv:

- Q1 `select pl_name,hostname,tic_id,sy_pnum,pl_letter,pl_orbper,pl_orbpererr1,pl_orbpererr2,pl_orbperlim,pl_orbper_reflink,pl_controv_flag,discoverymethod,disc_facility,tran_flag,cb_flag from pscomppars`
- Q2 `select pl_name,hostname,default_flag,pl_refname,pl_orbper,pl_orbpererr1,pl_orbpererr2,pl_orbperlim,soltype,pl_controv_flag from ps where pl_orbper is not null`
  (alternative period solutions, used only for period checks)
- Q3 `select kepid,kepoi_name,kepler_name,koi_disposition,koi_pdisposition,koi_score,koi_count,koi_num_transits,koi_period,koi_period_err1,koi_period_err2,koi_fpflag_nt,koi_fpflag_ss,koi_fpflag_co,koi_fpflag_ec from cumulative`
- Q4 ExoFOP TOI table: `https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv`

## 3. Period quality cuts (per planet), and system definition

Period uncertainty sigma = mean of the available |err1|, |err2| (at least one must be present and > 0).

- Archive (Q1): pl_orbper > 0; pl_orbperlim = 0 or null; pl_controv_flag = 0; sigma > 0; sigma/P <= 1e-2.
- KOI (Q3): koi_disposition in {CONFIRMED, CANDIDATE} (FALSE POSITIVE dropped); koi_num_transits >= 3;
  koi_period > 0; sigma > 0; sigma/P <= 1e-2.
- TOI (Q4): effective disposition = TFOPWG Disposition if non-blank, else TESS Disposition; keep only PC, CP, KP
  (drops FP, FA, APC, EB, V, IS, O and blanks); Period > 0; Period err > 0; sigma/P <= 1e-2;
  estimated number of transits N_est = n_sectors x 27.4 d / P >= 3, n_sectors = number of entries in `Sectors`
  (a proxy for the ">= 3 transits" rule; the TOI table has no transit count).
- The archive table has no transit count either; for it the >= 3 transit / RV rule is replaced by the sigma/P cut
  and by the period checks of section 8 on any flagged system. This is a known weakness.

A system = all planets passing the cuts that share a host (archive: hostname; KOI: kepid; TOI: TIC ID), sorted by
period. Multi-planet = >= 2 valid planets (listed, feed the ratio pools, Delta reported). Scored = >= 3 valid planets.
Planets failing cuts are dropped from the system, which can break adjacency; the number dropped is listed.
Each catalogue is scored separately (archive, KOI, TOI), each against its own null pools.

## 4. Dictionary (frozen in `dictionary/dictionary.json`, built by `src/build_dictionary.py`)

- Named: A000027 positive integers, A000040 primes, A000045 Fibonacci, A000124 lazy caterer, A000290 squares,
  A000217 triangular numbers, A000079 powers of 2, A000108 Catalan numbers.
- Plus the first 200 OEIS sequences in A-number order having >= 8 DISTINCT listed terms t with 1 <= t < 100.
  ("At least 8 terms below 100" read as distinct positive terms, so constant or two-valued sequences do not
  qualify.) The 200th is A000926. A000079 and A000108 are not among the 200 (only 7 and 5 distinct terms below 100)
  and are added as named; the union has 202 entries.
- Source: OEIS stripped.gz downloaded 2026-12-13 (header "Last Modified: December 13 04:51 UTC 2026"),
  sha256 c30e5b956a6086970edf18e4b5e66b3ffb9c9f46dfdef635971c8604c3044453; names.gz
  sha256 0605ff516a6cbe0cdaf5bac17caaa93e14ec581052a2e44fb03ab362e385bcb0. All listed terms are kept.
- A window = m consecutive listed terms s_j..s_(j+m-1) with s_j > 0 and strictly increasing. Window counts:
  m=3: 6,704 (188 sequences); m=4: 6,289 (173); m=5: 6,043; m=6: 5,839; m=7: 5,654; m=8: 5,497.

## 5. Statistic

For a run of m >= 3 adjacent planets with periods P_k and fractional errors w_k = sigma_k/P_k, and a window s of
length m, with l_k = ln P_k and u_k = ln s_(j+k):

    Z(run, s) = max over pairs i<k of |(l_i - l_k) - (u_i - u_k)| / (w_i + w_k)

This is exactly the smallest Z such that one common scale c puts every |ln P_k - ln(c s_(j+k))| <= Z w_k (weighted
Chebyshev fit of the scale; no free parameter besides c and j). Z is the largest deviation in units of the period
uncertainties. The match statistic is Z_min = min over all windows of length m in the dictionary.
Also reported (descriptive): the fractional deviation at the best window, delta = max_k |P_k/(c s_(j+k)) - 1| with c
the Z-optimal scale, and the best sequence id and starting index.

- Primary statistic: the full run (all n valid planets of the system).
- Secondary family: every adjacent sub-run of length 3..n ("number of planets matched" = m of the best sub-run).
- Delta per adjacent pair: Delta = (P_(k+1)/P_k)/(p/q) - 1 for the nearest p/q (by |Delta|) among fractions
  p/q > 1 in lowest terms with p, q <= 7 (17 ratios: 2,3,4,5,6,7, 3/2,5/2,7/2, 4/3,5/3,7/3, 5/4,7/4, 6/5,7/5, 7/6).

## 6. Null models (per system, per catalogue)

- Null A (primary): draw n-1 adjacent ratios iid with replacement from the pool of ALL adjacent ratios of valid
  planets in multi-planet systems of the same catalogue (the system's own ratios included); P_1 = 1; multiply each
  period by (1 + w_k g_k), g_k ~ N(0,1), with the system's own w_k; compute Z_min with the system's w_k.
- Null B (migration / natural-chain null): keep the system's own nearest resonances p/q for each adjacent pair; draw
  each Delta from the catalogue pool of Deltas of pairs with the same nearest p/q if that pool has >= 20 members,
  else from pairs of the same order (p - q) if >= 20, else from all pairs; ratio = (p/q)(1 + Delta); same noise and w.
- Draws: N_draw = max(200,000, ceil(20/thr)) per system and null; for a run with fewer than 10 null draws at or
  below the observed Z, extend that null to 10 x N_draw. p = (k + 1)/(N + 1), k = number of null Z_min <= observed.
- Seeds: numpy default_rng, seed derived from a fixed master seed 20261213 and the system key (recorded).
- Sub-runs use the same draws restricted to the run's planets (each sub-run's marginal null is the correct one).

## 7. Thresholds and trials

- N_sys = number of scored systems (>= 3 valid planets) summed over the three catalogues (duplicates across
  catalogues counted). Global threshold thr = 0.01 / N_sys on p_A of the full run: "below the global threshold".
- The dictionary look-elsewhere (all windows, all starting terms) is inside Z_min and therefore inside the null.
- Secondary family: thr_runs = 0.01 / N_runs (all adjacent runs of length >= 3 over all scored systems).
- Null B is a diagnostic applied to every system; it does not create flags on its own.

## 8. Evidence ladder (applied to every system with p_A < thr, primary or secondary family)

1. artefact: any matched planet fails a period check — a KOI/TOI candidate with an FP flag or a non-PC/CP/KP
   disposition elsewhere; the period disagrees by > 3 sigma (sigma = sum in quadrature) or by an integer/half-integer
   factor with another solution in `ps` or another catalogue; controversial flag; or the match depends on a planet
   whose period is known to be from <= 2 transits.
2. known origin: natural resonance capture explains the match — p_B >= thr (the system is not unusual given the
   catalogue's observed offsets from resonance), or the matched fractional deviation delta is not smaller than the
   smallest |Delta| among the adjacent pairs of the seven known natural chains (section 9).
3. unexplained after checks: a match over >= 4 planets with p_A < thr and p_B < thr, delta < min(1e-4, the smallest
   known-chain |Delta|), and every matched period confirmed by >= 2 independent solutions (different references in
   `ps`, or archive + KOI/TOI) agreeing within 3 sigma. Reported with a request for TTV and RV follow-up.
   Nothing is called artificial.

## 9. Controls

- Natural-mimic control: TRAPPIST-1, Kepler-223, Kepler-80, TOI-178, K2-138, HD 110067, TOI-1136 scored from the
  archive (and KOI/TOI where present) with p_A, p_B, Z_min, delta and every Delta reported, whatever their p.
- Injection-recovery, run BEFORE real flags are read: per catalogue, 1,000 systems, 250 for each n = 3, 4, 5, 6.
  Host error profile w_k: a randomly chosen (with replacement) real scored system of that catalogue with exactly n
  valid planets, if the catalogue has >= 5 such systems; otherwise a synthetic host whose w_k are drawn iid from the
  catalogue's valid planets (50 synthetic hosts per such (catalogue, n), injections spread over them). Sequence:
  uniform over dictionary entries with >= 1 window of length n; window uniform among that entry's windows; scale
  log-uniform with P_1 in [0.5, 20] d. Periods P_k = c s_(j+k) (1 + d g_k)(1 + w_k h_k), g, h ~ N(0,1), for
  detuning d in {0, 1e-4, 1e-3, 1e-2}; the same g, h, sequence and scale for all four d. Null A for each host
  computed with the recipe above. Recovered = p_A < thr. eps reported per catalogue x n x d with binomial 95%
  intervals.
- Requirement: eps >= 0.9 for n = 4 at d <= 1e-4 (d = 0 and d = 1e-4), per catalogue and pooled. If it fails, the
  failure is recorded as an amendment and the limit uses the measured eps.
- Code check: a pruned (sorted-span) search and an independent brute-force search must give identical Z_min on
  random systems (tests/).

## 10. Upper limit

With no system classed "unexplained after checks": f < 3.0 / sum_s eps_s at d = 1e-4 (and, separately, d = 0),
eps_s = eps(catalogue, min(n_s, 6), d). Primary: archive systems with >= 3 valid planets. Also per catalogue, and
for the union (archive + KOI systems not matching a scored archive host via kepler_name + TOI systems not matching
a scored archive host via TIC; KOI/TOI overlap not removed). N stated with each limit.

## 11. Outputs

`results/systems_<cat>.csv` (every multi-planet system: periods, errors, period source, Delta, Z_min, delta, best
sequence, p_A, p_B, ladder class), `results/injections.csv`, `results/eps_table.csv`, `results/known_chains.csv`,
`results/summary.json`, `REPORT.md`. `run_all.sh` reproduces everything from the queries.
