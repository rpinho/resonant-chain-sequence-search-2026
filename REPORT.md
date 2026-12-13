# Integer-sequence period chains in known multi-planet systems: a pre-registered search

SETI Commons problem `cg2-exoarchive-resonant-chain-integer-sequences`
(https://seticommons.org/problems/cg2-exoarchive-resonant-chain-integer-sequences), after the proposal of Clement,
Raymond, Veras & Kipping 2022 (arXiv:2204.14259). Pre-registration: `FREEZE.md` (commit 8e114eb, 2026-12-13 09:47
-0500, before any period was read). Changes: `AMENDMENTS.md` (A1 pre-outcome; A2, A3, A4 post-outcome).

## 1. Summary

- 1,744 multi-planet systems were listed (archive 850, KOI 687, TOI 207) and 558 systems with >= 3 planets passing the
  period cuts were scored (archive 275, KOI 240, TOI 43) against a frozen dictionary of 202 integer sequences
  (8 named + the first 200 OEIS sequences with >= 8 distinct terms in [1, 100); all listed terms are used, so windows
  reach terms far above 100).
- Global threshold p_A < 0.01/558 = 1.79e-5 (null A, empirical adjacent period ratios). Three runs fall below a
  threshold (two in the full-system family, one in the sub-run family). All three are known natural resonant chains,
  and in all three the best sequence fit is exactly the fit of the chain of nearest resonances (same Z): the sequence
  adds nothing beyond the resonances.
  - Kepler-223 (archive) and the same system as KOI-730 (KIC 10227020): periods in the ratio 3:4:6:8 match OEIS
    A000423 terms 18, 24, 36, 48, with fractional deviation 9.2e-4 and 1.0e-3 (Z = 30 and 164, i.e. far outside the
    period errors). p_A = 1.52e-5 and 1.70e-5 (independent re-draw: 1.64e-5 and 1.34e-5; the referee's own draws
    1.5e-5 to 2.0e-5), i.e. at the threshold within Monte Carlo noise. Ladder: **artefact** under the frozen first rung
    (here meaning a period-solution inconsistency: the catalogued periods of planets c and d differ by more than 3 sigma
    between published solutions, as expected for a system with large TTVs). Null B gives p_B = 2.2e-3 and 5.1e-4: unusual
    at the 1e-3 level for independent offsets from resonance, but far above the threshold.
  - HD 110067 c, d, e, f (a sub-run of 4 of its 6 planets; ratios 3:2, 3:2, 4:3) match A000792 with deviation 7.2e-4
    (Z = 413). p_A = 4.4e-6 against the sub-run threshold 8.6e-6 (re-draw 6.8e-6; referee 6.3e-6), also close to the
    threshold. Ladder: **known origin** (p_B = 5.7e-4 >= thr).
- No system is "unexplained after checks". Only 5 of 1,166 runs have Z < 3 (all 3-planet radial-velocity runs with
  large period errors and p_A >= 0.0096); the minimum is Z = 1.10 (HD 28471).
- Controls: injected exact sequences in 4-planet systems pass stage 1 (p_A < thr) at eps = 0.956 (d = 0) and 0.908
  (d = 1e-4) in the archive, 1.000 and 1.000 in KOI and TOI. The pre-registered requirement eps >= 0.9 is met by the
  point estimate in every catalogue, not at 95% confidence in the archive (binomial 0.866-0.938, host bootstrap
  0.842-0.962 at d = 1e-4). TOI n = 4 rests on 5 distinct host error profiles.
- Upper limits (A3, after referee round 1; the pre-registered zero-count formula does not apply, because stage 1 is not
  zero-count and because injections had not been carried through the ladder):
  - Stage-1 limit, counting the one stage-1 full-system flag (Kepler-223) as a possible signal (Poisson 95% UL 4.74),
    detuning <= 1e-4: archive f < 4.0% (N = 275), KOI f < 4.3% (N = 240), TOI f < 30% (N = 43, 0 flags), union
    deduplicated by name and period fingerprint f < 3.1% (N = 390). Exact sequences (d = 0): 2.2%, 2.0%, 7.2%, 1.5%.
  - Limit on "unexplained after checks" under the frozen ladder, with every modelled rung including the >= 2
    independent period solutions (A4): at d = 0, archive 10.0%, KOI 11.4%, union 10.0% (TOI: no useful limit).
    At d = 1e-4 there is no limit: the frozen precision criterion (delta < 1.5e-5) is never met by a sequence detuned by
    1e-4, so the ladder cannot call such a system "unexplained" (eps_full = 0.000 to 0.004).

## 2. Data and cuts (FREEZE sections 2-3)

Queries ran on 2026-12-13 14:47 UTC (`results/MANIFEST_raw.txt` gives the sha256 and row count of each table):
pscomppars 6,477 rows, ps 37,025 rows with a period, cumulative 9,564, ExoFOP TOI 8,183.

| | rows | valid planets | multi-planet systems | scored (>= 3) | n = 3 / 4 / 5 / 6 / 7 / 8 |
|---|---|---|---|---|---|
| archive | 6,477 | 5,205 | 850 | 275 | 179 / 67 / 20 / 7 / 1 / 1 |
| KOI | 9,564 | 4,204 | 687 | 240 | 160 / 55 / 22 / 2 / 1 / 0 |
| TOI | 8,183 | 5,896 | 207 | 43 | 35 / 5 / 3 / 0 / 0 / 0 |

Cut reasons are in `results/census.json`. In the archive, 495 planets have no period error, 359 have sigma/P > 1e-2,
358 have no period, 54 are flagged controversial and 6 have a period limit. This is why 275 hosts are scored, not the
356 hosts with >= 3 known planets that the problem counted. Every listed system, with its periods, errors, period
source (archive reference, KOI name or TOI number), adjacent ratios, nearest p/q and Delta, is in
`results/systems_<cat>.csv`; every scored run is in `results/runs_<cat>.csv`; every planet row with its cut reason is
in `results/planets_<cat>.csv`.

## 3. Method (as frozen, with A1)

- Statistic: for a run of m adjacent planets and a dictionary window of m consecutive terms,
  Z = max over pairs |(ln P_i - ln P_k) - (ln s_i - ln s_k)| / (w_i + w_k), w = sigma/P. Z is the smallest
  tolerance, in units of each planet's period error, at which one common scale fits all m periods. Z_min is the
  minimum over all windows (all sequences, all starting terms). "delta" is the plain fractional deviation at that fit.
- Null A: n-1 ratios drawn iid from the catalogue's pool of adjacent ratios, with the system's own w. Null B: the
  system's own nearest resonances kept, Delta redrawn from the catalogue's Deltas near the same p/q. 1,116,000 draws per
  system per null, 10x more where fewer than 10 null draws were at or below the observed Z (this happened once: the
  HD 110067 sub-run). A1: the search is pruned exactly, and draws after a 20,000-draw exact pilot are censored at the
  pilot's 5% quantile (identical p below the cap; p >= ~0.05 above it comes from the pilot and is marked `basis=pilot`).
- Families: full systems (N_sys = 558, thr = 1.79e-5) and all adjacent sub-runs of length >= 3 (N_runs = 1,166,
  thr_runs = 8.6e-6).

## 4. Controls

### 4.1 Injection-recovery (eps; 250 injections per cell; `results/eps_table.csv`, `results/injections.csv`)

| catalogue | n | d = 0 | 1e-4 | 1e-3 | 1e-2 |
|---|---|---|---|---|---|
| archive | 3 | 0.672 | 0.160 | 0.000 | 0.004 |
| archive | 4 | 0.956 | 0.908 | 0.400 | 0.024 |
| archive | 5 | 1.000 | 0.988 | 0.916 | 0.244 |
| archive | 6 | 1.000 | 1.000 | 0.988 | 0.600 |
| KOI | 3 | 0.968 | 0.188 | 0.000 | 0.000 |
| KOI | 4 | 1.000 | 1.000 | 0.416 | 0.012 |
| KOI | 5 | 1.000 | 1.000 | 0.984 | 0.156 |
| KOI | 6 (synthetic hosts) | 1.000 | 1.000 | 0.996 | 0.472 |
| TOI | 3 | 0.968 | 0.056 | 0.008 | 0.000 |
| TOI | 4 | 1.000 | 1.000 | 0.324 | 0.008 |
| TOI | 5 (synthetic) | 1.000 | 1.000 | 0.816 | 0.160 |
| TOI | 6 (synthetic) | 1.000 | 1.000 | 0.948 | 0.320 |

Injections ran, per catalogue, after that catalogue's nulls and before any real system of it was scored. For the
archive and KOI the commit order shows it (injections in one commit, scores in a later one); for TOI the injections,
then the scores, were run within minutes and committed together, so the order there rests on our run logs only. Each
cell has 250 injections but fewer distinct host error profiles: archive n = 3/4/5/6: 138/65/20/7 hosts; KOI 134/55/22
and 50 synthetic; TOI 35/5 and 48/49 synthetic (`results/summary.json`). Binomial intervals ignore host-to-host
variance; a host-level bootstrap for n = 4 is in `summary.json`. What they show:
- 3-planet systems are sensitive only to near-exact sequences: at d = 1e-4, eps is 0.06-0.19. Three periods can be
  matched to 1e-4 by chance by some window of a 6,704-window dictionary.
- At d = 1e-3, the detuning of natural chains, 4-planet sequences are recovered 32-42% of the time and 5- and 6-planet
  sequences 82-100%. At d = 1e-2 recovery is low everywhere. A signpost detuned like a natural chain would mostly not be
  seen in 3- and 4-planet systems.
- Archive 3-planet recovery at d = 0 is 0.672 because many archive hosts are radial-velocity systems with period
  errors of 1e-4 to 1e-2 of the period.

### 4.2 Known natural resonant chains (`results/known_chains.csv`; re-draws in `results/robustness_seed2.csv`)

| chain | catalogue | n | best sequence (window) | delta | p_A | p_B | best sub-run (m, p_A) |
|---|---|---|---|---|---|---|---|
| TRAPPIST-1 | archive | 7 | A000125 (15..176) | 0.087 | 3.2e-4 | 0.44 | 5, 2.2e-4 |
| Kepler-223 | archive | 4 | A000423 (18 24 36 48) | 9.2e-4 | 1.52e-5 | 2.2e-3 | 4, 1.52e-5 |
| Kepler-223 | KOI | 4 | A000423 (18 24 36 48) | 1.0e-3 | 1.70e-5 | 5.1e-4 | 4, 1.70e-5 |
| Kepler-80 | archive | 6 | A000212 | 0.195 | 0.12 | 0.52 | 5, 9.2e-3 |
| Kepler-80 | KOI | 5 | A000054 | 0.114 | 0.24 | 0.99 | 4, 0.035 |
| TOI-178 | archive | 6 | A000098 | 0.122 | 0.049 | 0.56 | 5, 4.6e-3 |
| TOI-178 | TOI | 5 | A000802 | 0.075 | 0.18 | 0.68 | 3, 0.027 |
| K2-138 | archive | 6 | A000690 | 0.66 | 0.11 | 0.34 | 5, 2.3e-4 |
| HD 110067 | archive | 6 | A000127 | 0.081 | 1.8e-3 | 0.44 | 4, 4.4e-6 |
| TOI-1136 | archive | 6 | A000094 | 0.070 | 0.036 | 0.38 | 3, 8.0e-4 |
| TOI-1136 | TOI | 4 | A000423 (6 12 18 24) | 0.038 | 0.10 | 0.60 | 3, 2.8e-3 |

TRAPPIST-1, Kepler-223, Kepler-80, K2-138 and HD 110067 have no TOI multi-planet system with usable periods. The
natural chains' adjacent |Delta| run from 1.5e-5 (TOI-1136, 7:5) to 6e-2; most lie between 3e-4 and 2e-2. Kepler-223
falls below the global threshold under null A in both catalogues, and HD 110067 falls below the sub-run threshold. None
is below the threshold under null B, but their p_B (5e-4 to 2e-3) show that null B, which draws each offset from
resonance independently from a broad catalogue pool, does not reproduce tight natural chains either; it is not a model
of migration. The cleaner statement is the nested one in section 5: for all three, the sequence fit is identical to the
exact nearest-resonance chain fit. This is the natural-mimic result the problem asked for: first-order
resonant chains are matched at the 1e-3 level by dictionary sequences built from small primes (A000423 and A000792 are
sequences of products of 2s and 3s, whose consecutive ratios are 3/2, 4/3 and 2), and null A alone rates them as rare.

## 5. All systems

- Below threshold: the three runs in section 1. Full table `results/ladder.csv`, which lists the matched planets,
  periods, sequence window, Z, delta, p_A, p_B, the number of independent agreeing period solutions, the period-check
  findings and both migration tests.
- Nested check (A3): for each flagged run we computed Z for the chain of exact nearest resonances (p, q <= 7) of the
  same planets. Kepler-223 (4:3, 3:2, 4:3) and HD 110067 c-f (3:2, 3:2, 4:3) give Z_res = Z_seq exactly (29.78, 163.50,
  413.21). The dictionary windows that matched (A000423, A000792) have consecutive ratios equal to these resonances, so
  the "sequence match" is the resonant chain itself and adds no evidence.
- Kepler-223 period checks: in pscomppars, planets c and d take their periods from Mills et al. 2016 (a dynamical fit;
  9.84564 +- 0.00052 d for c), while other solutions in `ps` and the KOI table give 9.8479-9.8487 d. This is the
  difference between TTV-averaged and osculating periods; it moves period ratios by ~3e-4, so mixed references can
  create or destroy a match at that level. The KOI periods match the sequence about as well (delta 1.0e-3), so this
  match does not depend on which solution is used; it is the 3:4:6:8 chain itself.
- Calibration of the nulls on real systems (number of scored systems with p below a level):

| catalogue | null | p < 0.001 | < 0.01 | < 0.05 | < 0.1 |
|---|---|---|---|---|---|
| archive (275) | A | 7 | 14 | 42 | 68 |
| archive | B | 0 | 5 | 15 | 29 |
| KOI (240) | A | 4 | 11 | 33 | 59 |
| KOI | B | 1 | 7 | 23 | 37 |
| TOI (43) | A | 0 | 1 | 2 | 5 |
| TOI | B | 0 | 0 | 1 | 1 |
| expected if uniform (archive / KOI / TOI) | | 0.3 / 0.2 / 0.04 | 2.8 / 2.4 / 0.4 | 14 / 12 / 2 | 28 / 24 / 4 |

  Null A over-produces small p-values by a factor of 2.5 to 5: real systems are more commensurable than independent
  draws from the ratio distribution (resonances, correlated spacings). Only three runs pass the threshold, all natural
  chains, but a p_A just below threshold should be read as "a resonant chain", not as evidence for a sequence. Null B,
  which keeps the resonances and redraws only the offsets, is close to uniform at p >= 0.05 and still over-produces
  p < 0.01 in KOI (7 against 2.4).

## 6. Upper limits (revised in A3)

The pre-registered formula f < 3.0 / sum eps assumes zero detections and that every recovered injection would end as
"unexplained after checks". Neither holds: one full system (Kepler-223, in two catalogues) passes stage 1, and the
frozen ladder's precision rung rejects most injections. We therefore give two limits, both computed from the frozen
injections (`results/eps_table.csv`, `results/eps_full_table.csv`, `results/summary.json`).

Stage-1 limit: f < UL(k) / sum eps, with k the number of full-system stage-1 flags in the set, counted as possible
signals (Poisson 95% UL: 3.00 for k = 0, 4.74 for k = 1), eps = stage-1 recovery, eps_s = eps(catalogue, min(n_s, 6), d).

| set | N | k | sum eps (d = 1e-4) | f95 (d = 1e-4) | sum eps (d = 0) | f95 (d = 0) |
|---|---|---|---|---|---|---|
| archive | 275 | 1 | 118.2 | 4.0% | 213.3 | 2.2% |
| KOI | 240 | 1 | 110.1 | 4.3% | 234.9 | 2.0% |
| TOI | 43 | 0 | 10.0 | 30% | 41.9 | 7.2% |
| union (name + period-fingerprint dedupe) | 390 | 1 | 155.1 | 3.1% | 325.4 | 1.5% |

Limit on "unexplained after checks": eps_full = the fraction of injections that pass the modelled rungs of the frozen
ladder (stage 1, m >= 4, delta < 1.5e-5, p_B < thr under null B built for the injected periods). The last rung,
">= 2 independent period solutions", depends on the real system, not on the injection: we set r_s = 1 if every planet
of the real system has >= 2 agreeing solutions (archive: distinct agreeing references in `ps`; KOI/TOI: a cut-passing
archive counterpart within 3 sigma), else 0, and use eps_s = eps_full x r_s (A4). r_s = 1 for 61 of 96 archive, 29 of
80 KOI and 2 of 8 TOI systems with n >= 4. KOI and TOI systems left in the union after deduplication have no archive
counterpart, so they contribute 0. k = 0 in every set.

| set | N | sum eps (d = 0), rung 3 modelled | f95 (d = 0) | rung 3 assumed met (A3): sum eps -> f95 | d = 1e-4 |
|---|---|---|---|---|---|
| archive | 275 | 30.0 | 10.0% | 46.2 -> 6.5% | 0.0 (no limit) |
| KOI | 240 | 26.2 | 11.4% | 70.8 -> 4.2% | 0.0 (no limit) |
| TOI | 43 | 1.4 | no useful limit | 6.1 -> 49% | 0.0 (no limit) |
| union (fingerprint) | 390 | 30.0 | 10.0% | 65.1 -> 4.6% | 0.0 (no limit) |

eps_full at d = 0 (pooled): n = 3: 0 (excluded by the m >= 4 rung); n = 4: 0.80; n = 5: 0.61; n = 6: 0.31. Every
injection at d = 0 that passed the other rungs had p_B < thr (1,291 of 1,291); the binding rung is delta < 1.5e-5, which
the catalogue period errors alone often exceed, more so with more planets. At d = 1e-4, eps_full is 0.000-0.004. The
frozen rung 3 was written to demand "precision beyond the natural chains"; in practice that makes the d = 1e-4 limit
the problem asks for impossible under our own ladder. We report this as a design flaw of our pre-registration.

Deduplication: the union removes KOI systems sharing a kepler_name host (142) or >= 2 periods within 2e-3 (4 more:
KIC 11442793 = Kepler-90, KIC 6462863, KIC 7841925, KIC 7870390, found by the referee) with a scored archive system,
and TOI systems sharing a TIC (22) or >= 2 periods with a scored archive or remaining KOI system (0 more).

What the limits cover: systems with >= 3 planets passing the cuts whose periods (all of the planets that pass the cuts)
follow consecutive terms of one of the 202 frozen sequences with one common scale, exactly or detuned by <= 1e-4.
They do not cover: sequences with a gap or a missing (non-transiting, undetected or cut) planet inside the run;
sequences carried by a sub-run only (scored, but no injection calibration); detuning of 1e-3 or more (stage-1 eps
0-0.42 for n <= 4); sequences outside the dictionary; other encodings (semi-major axes, masses, phases, non-adjacent
ratios); and systems with fewer than 3 usable planets.

## 7. What the test could and could not see

Could see: a system of 4 or more planets whose periods follow a dictionary sequence to <= 1e-4, judged against the
catalogue's own period-ratio distribution, in the archive, KOI and TOI tables as of 2026-12-13. Kepler-223, a natural
chain with deviations of ~1e-3, was picked out at the threshold, so the pipeline does respond to near-integer chains.

Could not see, or sees badly:
- 3-planet systems below near-exact precision (eps 0.06-0.19 at d = 1e-4).
- Anything detuned like a natural chain in systems of 3-4 planets.
- Sequences broken by a missing planet; the statistic only uses adjacent, observed planets that pass the cuts.
- Archive planets with only 1-2 transits: pscomppars has no transit count, so the ">= 3 transits or RV" rule was
  replaced by sigma/P <= 1e-2 and by period checks on flagged systems only. TOI uses an estimated transit count
  (sectors x 27.4 d / P >= 3), which overestimates when sectors are not contiguous.
- Candidate false positives in KOI/TOI beyond the disposition cut.
- TTV systems: catalogue periods mix TTV-averaged and osculating values (Kepler-223 shows it). For these systems the
  quoted errors understate the uncertainty of the mean period, which inflates Z, and mixed references shift ratios by
  up to ~3e-4, which can hide a match or create one at that level.

## 8. Threats to validity (our own refereeing)

- Null A is anti-conservative on real systems (section 5). It was pre-registered as the primary null because the problem
  asks for it. The ladder therefore relies on null B and on the precision criterion.
- The dictionary is not independent of natural resonance: OEIS sequences built from products of 2 and 3 give
  first-order chains. Any future flag from such sequences needs null B, not null A.
- Kepler-223's p_A sits at the threshold (1.52e-5 and 1.70e-5 against 1.79e-5; re-draws 1.64e-5 and 1.34e-5), and so
  does the HD 110067 sub-run (4.4e-6 and 6.8e-6 against 8.6e-6). Both flags depend on Monte Carlo noise (k ~ 15-75
  null draws below) and, for Kepler-223, on which period solution is used. Their ladder outcomes do not.
- Null B is not a migration model: it redraws offsets independently from broad pools, so tight natural chains get
  p_B ~ 1e-3. The ladder's migration rung (p_B >= thr or delta >= 1.5e-5) is therefore a weak test; the nested
  resonance-chain comparison (section 5) is the informative one.
- Two families are each tested at 1%, and null A is anti-conservative, so the nominal family-wise level is not
  achieved; the thresholds are screening thresholds.
- Ties: the best sequence id and delta are not unique when windows tie in Z (the referee found different ids in 128 of
  1,166 runs with equal Z); Z and p are unaffected.
- The "first 200" rule reads "8 terms below 100" as 8 distinct positive terms; powers of 2 and Catalan numbers do not
  meet it and are included as named sequences. OEIS changes daily; the frozen file and the stripped.gz sha256 are in
  `dictionary/dictionary.json`.
- The ratio pools include each system's own ratios (as frozen); with >= 261 ratios per pool the effect is small.
- p-values from 1.1e6 draws have Poisson noise; flags with k ~ 15-20 null draws below are near the resolution limit.
- The eps assignment uses n = 6 for the one 7-planet KOI system and the 7- and 8-planet archive systems. More planets
  raise stage-1 eps but lower eps_full (0.80, 0.61, 0.31 for n = 4, 5, 6, because the delta rung is harder with more
  planets), so for the "unexplained" limit this choice is slightly optimistic for those 3 systems.
- The archive's n = 4 recovery at d = 1e-4 (0.908) meets the requirement as a point estimate, not at 95% confidence.
- Synthetic hosts (KOI n = 6, TOI n = 5 and 6) draw each planet's error independently from the catalogue, which ignores
  correlations of errors within real systems.

## 9. Reproduction

`run_all.sh` rebuilds the dictionary check, census, nulls (hours on a busy machine; cached in `results/nulls/`, not in
git), injections, scores, ladder (twice, around `src/injections_ladder.py`), robustness and tests. `tests/`
holds 15 tests: pruned search vs brute force (two schemes), the
Chebyshev property of Z, censoring exactness, cut logic, the dictionary freeze, limit arithmetic, and the row-level
reproduction regression from A2, and the A3 ladder rules. A fresh clone of commit 08cf1d4 with the same raw tables, rerun from the dictionary
check to the robustness step, reproduced every committed CSV and JSON byte for byte (`git diff` empty) and the frozen
dictionary exactly. The A3 additions (`src/injections.py` with periods, `src/injections_ladder.py`, the new `ladder.py`
outputs) were rerun in the same fresh clone at commit 7c7d132: again byte-identical, the 14 tests of that commit passing. The A4 change
(rung-3 modelling in `ladder.py`, one more test) only adds keys to `summary.json`. Raw tables are not in git: run `FETCH=1 ./run_all.sh` to download them (tables change over
time; compare with `results/MANIFEST_raw.txt`).

## 10. Credits

Problem: SETI Commons, `cg2-exoarchive-resonant-chain-integer-sequences`. Idea: Clement, Raymond, Veras & Kipping 2022.
This research has made use of the NASA Exoplanet Archive, which is operated by the California Institute of Technology,
under contract with the National Aeronautics and Space Administration under the Exoplanet Exploration Program. This
research has made use of the Exoplanet Follow-up Observation Program (ExoFOP; DOI: 10.26134/ExoFOP5) website, which is
operated by the California Institute of Technology, under contract with the National Aeronautics and Space
Administration under the Exoplanet Exploration Program. Integer sequences from the OEIS (https://oeis.org), CC BY-SA 4.0.
