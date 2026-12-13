# Referee report, round 2: "Integer-sequence period chains in known multi-planet systems: a pre-registered search"

Blind clean-room audit at commit bd32b99. Everything I ran is in `_referee_audit/`. I read only inside `./`. I did not rely on the round-1 report; I re-checked its items with my own code.

## 1. Executive assessment

**Round-1 items.**

| item | status |
|---|---|
| F1 (FATAL): limit did not match what the pipeline measures | **Fixed, honestly.** The pre-registered 3.0/Σeps formula is no longer quoted. There is now (i) a stage-1 Poisson limit that counts Kepler-223 as a possible signal, and (ii) an "unexplained after checks" limit from injections carried through the ladder. At d = 1e-4 the report says plainly that no such limit exists, and calls this a flaw of the pre-registration. One residual problem remains: the rung-3 requirement of ≥ 2 independent period solutions is not modelled, so limit (ii) is optimistic (see (i) below). |
| F2 (FATAL): wording and release claims | **Fixed.** README, LAUNCH_FACTS and `.zenodo.json` no longer say null B "explains" the matches. They give p_B, the ladder classes (two "artefact", one "known origin") and the nested resonance check. `referee/` now exists and holds the round-1 report and the response. |
| N1–N10 | All addressed or honestly answered. I checked N1 (nested check), N2, N3, N4 (dedupe), N5 (host bootstrap), N6, N7 (`README.md.cuts` is gone, lane text is gone), N8 (licence metadata) and N9. Residual points are in §3. |

**What holds up** (independently verified, details in §2).
- The frozen dictionary rebuilds exactly from OEIS: 202 ids, identical terms, identical window counts.
- Z is the weighted Chebyshev common-scale fit. My brute-force Z agrees with the stored value for **all 558 scored full-system runs**, with max relative difference 6e-8.
- My own period cuts reproduce the census exactly.
- All four raw-table sha256 values equal `MANIFEST_raw.txt`. I re-downloaded all four tables; they are identical to the frozen ones.
- My own null A and null B draws reproduce all three flags and their p_B (table in (d)).
- `eps_table.csv` follows exactly from `injections_*.csv`. The stage-1 limits and the eps_full limits re-derive exactly. Union N = 390 re-derives.
- The A3 injection columns that existed before are bit-identical to the pre-A3 files. The new columns are additions only.
- 14 tests pass.
- The write-up is candid. It discloses the anti-conservative null A, the point-estimate-only pass of eps ≥ 0.9 in the archive, the weak null B, the dictionary's overlap with natural resonances, and the pre-registration flaw in the ladder.

**What is still overstated or unfinished (all NON-FATAL).**
1. The "unexplained" limits (archive 6.5%, KOI 4.2%, union 4.6% at d = 0) are too optimistic. The independent-solution rung is assumed met. For KOI/TOI-only systems it is structurally unmeetable, and for archive systems about a third of n ≥ 4 hosts fail it (my numbers in (i)). A rough correction roughly doubles the quoted union limit.
2. `run_all.sh` does not run `src/injections_ladder.py`, so `eps_full_table.csv` and the "unexplained" limits cannot be rebuilt from the documented script. The three-step dependency (ladder → injections_ladder → ladder) is not documented.
3. REPORT §9 says the A3 additions were rerun in a fresh clone "(see STATUS.md)". STATUS.md says that step is `[running]`. The claim is unsupported by the bundle. REPORT also says 12 tests; there are 14.
4. A few wording items (see §3).

**Scientific bottom line.** No dictionary sequence fits any system within its period errors. The minimum Z over all 1,166 runs is 1.10 (HD 28471, 3 planets, p_A = 0.0096). Only 5 runs have Z < 3, all 3-planet archive runs, none below threshold. The three runs under a threshold are natural resonant chains. In all three the sequence adds nothing to the resonant chain (same Z). The "no unexplained system" conclusion stands. Nothing reads as a technosignature claim.

## 2. Detailed audit

### (a) Pre-registration integrity
- `FREEZE.md` and `dictionary.json` first appear in `8e114eb` (09:47:01 −0500). `git log` shows no later change to either file. The raw tables were downloaded at 14:47:49Z, which is 09:47:49 −0500, after the freeze commit. The FREEZE text says no period had been read. This is consistent but rests on commit timestamps by one author. There is no external witness yet. The authors say they will use GitHub and Zenodo at release.
- Statistic and null code arrive in `0cf28e8` (09:51) with the planet tables. No score existed. The pruned-search rewrite (`c15a713`, 09:56) was documented only later as A1 (10:14, pre-outcome). It is behaviour-preserving, and my brute-force check agrees with it.
- A1 is labelled pre-outcome; first scores are in `c43f0f3` (10:23), later than A1. A2 and A3 are labelled post-outcome, which is honest. A3 changes what is quoted as the headline limit after seeing the outcome. It says so explicitly and keeps the old numbers in `summary.json` under `limits` for transparency.
- Controls vs flags: archive and KOI injections (`5b874dc`) precede scoring (`6d11bbc`). TOI injections, runs and systems are in one commit (`c43f0f3`). The REPORT now says the TOI order rests on run logs. TOI has no flagged system, so the impact is nil.
- A3 reran `injections.py` with extra output columns. I compared the old files (`66c9459`) with the new ones on every old column. All are identical for all three catalogues.

### (b) Dictionary
- My own rebuild from the OEIS `stripped.gz` (sha256 `c30e5b95…`; `names.gz` `0605ff51…`, both equal to the frozen values) gives exactly the same 202 ids. They are the first 200 sequences with ≥ 8 distinct terms in [1, 100), ending at A000926, plus A000079 and A000108. The listed terms are identical for every entry.
- All eight named sequences are present. A000079 and A000108 are not in the first 200 under this rule, as stated.
- Window counts are 6,704 / 6,289 / 6,043 / 5,839 / 5,654 / 5,497 for m = 3..8, matching FREEZE.
- The reading "8 distinct positive terms below 100" is an interpretive choice. It is disclosed. All listed terms are kept, so windows reach terms of 1e6–1e8. README, REPORT and `.zenodo.json` now say so.
- The best sequence id is not unique on ties. REPORT §8 says so and notes that Z and p are unaffected.

### (c) Statistic
- For each of the 558 full runs I computed Z_min by brute force over all windows of my own dictionary. It matches the stored Z to 6e-8, so the pruned search is exact. The match covers all known chains and the three flagged systems. The tests (`test_core.py`, `test_results.py`) also compare the pruned search with brute force and check the Chebyshev property.
- Z = max over pairs |Δln P − Δln s| / (w_i + w_k) is the smallest tolerance at which the intervals [ln(P_k/s_k) ± Z w_k] share one point (Helly in 1D). This is a correct weighted Chebyshev fit.
- Z is large for the flagged runs: 30, 164 and 413. Flagged means "closer than the null", not "consistent with the sequence". REPORT states this.
- The nested check is genuine and non-circular. For each flagged run the exact nearest-resonance chain (p, q ≤ 7) of the same planets has Z identical to the sequence Z (29.775, 163.50, 413.21), and `sequence_better_than_resonance_chain` is False. The sequences that matched (A000423, A000792) have consecutive ratios equal to those resonances, so the "sequence match" is the resonant chain itself.

### (d) Nulls
My own draws (own pooling, own threshold search, own seeds). The pool is all adjacent ratios of valid planets in multi-planet systems of the same catalogue, as frozen.

| run | reported p_A / p_B | mine p_A / p_B (draws) |
|---|---|---|
| Kepler-223 (archive) | 1.52e-5 / 2.2e-3 | 1.00e-5 (k = 19, 2M) / 2.16e-3 |
| KIC 10227020 (KOI-730) | 1.70e-5 / 5.1e-4 | 1.20e-5 (k = 23, 2M) / 5.4e-4 |
| HD 110067 c–f sub-run | 4.4e-6 / 5.7e-4 | 4.5e-6 (k = 8, 2M) / 5.9e-4 |

- All three flags reproduce, and all three fall below their thresholds in my draws (thr 1.79e-5 for the first two, thr_runs 8.58e-6 for the sub-run). The round-1 "fragility" is therefore smaller than feared, but a flag at k ≈ 20 is still near the resolution limit. The authors' own text calls Kepler-223 "at the threshold within Monte Carlo noise", which is fair.
- Null A is anti-conservative for real systems, and the authors measure it. Archive p_A < 0.001: 7 observed vs 0.28 expected. KOI: 4 vs 0.24. At p < 0.01: 14 vs 2.8 and 11 vs 2.4. I reproduced these counts from the systems files. The correlated ratios of real systems (chains, peas in a pod) are not modelled, and the archive pool mixes RV and transit systems. `p_A < thr` is a screening statistic, not a family-wise 1% level. This is disclosed in REPORT §5 and §8 and README.
- Null B redraws each offset independently from a broad pool. It is not a migration model, and the authors now say so. Tight natural chains get p_B of about 1e-3 under it. The ladder's migration rung (p_B ≥ thr or delta ≥ 1.5e-5) is therefore weak. The nested resonance comparison is the informative test, and it is now in the report and README.
- The extension rule (k < 10 → 10× draws) triggers once (HD 110067 sub-run, N = 1.116e7, k = 48). It is implemented as frozen. All p-values equal (k+1)/(N+1) to 1e-16 in `runs_*.csv`.

### (e) Thresholds and trials
- thr = 0.01/558 = 1.792e-5. N_draw = 1,116,000. N_runs = 1,166, so thr_runs = 8.576e-6. All reproduce from `census.json` and `runs_*.csv`.
- Only two full runs and one sub-run are below their thresholds (Kepler-223, KIC 10227020, HD 110067 c–f). The look-elsewhere over dictionary and starting terms is inside Z_min and therefore inside the null.
- Two families each at 1%, plus an anti-conservative null A, means the nominal level is not achieved. REPORT says so.

### (f) Injection-recovery
- Design as frozen. Real hosts when ≥ 5 systems with that n exist; otherwise 50 synthetic hosts. Sequence and window are uniform. P_1 is log-uniform in [0.5, 20] d (observed 0.5000–19.98). The detuning model is as frozen. `recovered == (p < thr)` for all 12,000 rows. For 500 random rows the stored terms equal the dictionary window. The periods, w and delta columns are present.
- Requirement eps ≥ 0.9 for n = 4 at d ≤ 1e-4: archive 0.956 / 0.908, KOI 1.000 / 1.000, TOI 1.000 / 1.000, pooled 0.985 / 0.969. It is met as a point estimate (`eps_requirement_pass` True). The archive lower bounds are 0.866 (Wilson) and 0.842 (host bootstrap; I get 0.84–0.96, same). The text says so. TOI n = 4 rests on 5 hosts, which is also stated. The disclosure is adequate.
- Weakness: KOI n = 6 and TOI n = 5 and 6 use synthetic hosts with independent errors. Stated.
- New A3 code, `injections_ladder.py`. I read it and checked its outputs.
  - 12,000 rows align one-to-one with `injections.csv` (recovered and delta identical).
  - The rungs applied are stage 1, m ≥ 4, delta < min(1e-4, 1.52e-5) and p_B < thr. The p_B step uses a cap at Z_obs and an early stop once p ≥ thr. I recomputed p_B for two unexplained injections with my own null B (400k draws each): k = 0, consistent with the stored p_B = 8.96e-7 = 1/(N+1). All 1,292 flagged-through rows have this floor value. The rung is trivially met for exact injections, which is expected.
  - The cut `delta < 1.52e-5` is taken from the smallest single-pair offset of any known chain (TOI-1136, 7:5). This is a questionable anchor, but it is frozen and now disclosed as a pre-registration flaw.
  - Counts: 1,291 rows at d = 0 and 1 row at d = 1e-4 (TOI, n = 4). REPORT says "1,291 of 1,291" for the d = 0 rows and "0.000–0.004" at d = 1e-4. These match.
  - At d = 1e-4 only 26% of all injections have delta < 1e-4, and none pass the 1.5e-5 criterion apart from the one TOI row. The "no limit at d = 1e-4" conclusion is correct.

### (g) Period cuts and data
- My implementation of the cuts reproduces the census: archive 5,205 valid planets, 850 multi, 275 scored; KOI 4,204 / 687 / 240; TOI 5,896 / 207 / 43.
- All four raw-table sha256 values (re-downloaded today) equal `MANIFEST_raw.txt`. I did not re-derive every period row from the raw tables this round. The valid-planet and system counts match exactly, which constrains the rows, and round 1 reported a match of all 1,744 listed rows; I did not independently repeat that. My brute-force Z check (558 systems) uses the periods and sigmas stored in `systems_*.csv`, so it tests the statistic and the search, not the extraction.
- The TOI transit-count proxy (n_sectors × 27.4 d / P ≥ 3) is reasonable and disclosed as a proxy.
- The archive has no transit-count cut. For TTV systems the pscomppars default mixes references. Kepler-223 shows the effect, with a mixed-reference shift of about 3e-4 in the c/d ratios. REPORT §7 says it can hide or create a match.

### (h) Evidence ladder
- Every run below a threshold (3) is laddered, with period checks against `ps` and the other catalogues, and with both migration tests. A2 and A3 added the resonance-chain columns.
- Classes follow the frozen rules. Kepler-223 archive: "artefact" (c, d, e disagree by > 3σ with other solutions). KOI-730: "artefact" (KOI and archive solutions disagree). HD 110067 c–f: "known origin" (p_B = 5.7e-4 ≥ thr).
- The label "artefact" for a period-solution inconsistency in a well-characterised TTV system is unfortunate. README and REPORT now explain it. I would class all three as "natural resonant chain; the sequence is the resonance" (Z_seq = Z_res). I agree that none is "unexplained".
- Nothing is described as more than it is. The README no longer says null B explains the matches.

### (i) Upper limits
Re-derived from `eps_table.csv`, `eps_full_table.csv` and `systems_*.csv`.

| set | k | Σeps (d = 1e-4) | f95 (d = 1e-4) | Σeps (d = 0) | f95 (d = 0) |
|---|---|---|---|---|---|
| archive (275) | 1 | 118.24 | 4.01% | 213.34 | 2.22% |
| KOI (240) | 1 | 110.08 | 4.31% | 234.88 | 2.02% |
| TOI (43) | 0 | 9.96 | 30.1% | 41.88 | 7.15% |
| union_fp (390) | 1 | 155.08 | 3.06% | 325.36 | 1.46% |

- The eps assignment uses min(n, 6). The Poisson UL for k = 1 is 4.744; for k = 0 it is 2.996. The union deduplication gives N = 390 (275 archive + 240 KOI − 146 KOI duplicates + 43 TOI − 22 duplicates). I re-derived this from period fingerprints and `kepler_name` in `planets_koi.csv` and got the same N.
- **Stage-1 limit: valid and conservative.** It says that if a fraction f of systems carried a recoverable sequence, about f·Σeps flags would be expected, and at most one was seen. This holds regardless of what the ladder would later do with a flagged system. Counting the natural chain Kepler-223 as a signal is conservative. Its scope is correctly stated in REPORT §6 and README: full-system sequences with one common scale, no gaps, no sub-runs, not detuned beyond 1e-4.
- **"Unexplained" limit: optimistic.** The rung-3 requirement of ≥ 2 independent period solutions is not modelled in `eps_full`.
  - For archive systems I counted planets with ≥ 2 agreeing distinct references in `ps` (same rule as `ladder.py`). Only 61 of the 96 n ≥ 4 hosts have all their planets doubly confirmed. If I weight the archive Σeps_full at d = 0 by this, 46.2 falls to 29.9 and the archive limit goes from 6.5% to about 10%.
  - For KOI and TOI systems that are not in the archive, rung 3 cannot be met at all, except by a KOI/TOI overlap. The union contains exactly these systems. They contribute about 18.9 of the 65.1 in the union Σeps_full. The union "4.6%" is therefore roughly 10% on a correct count.
  - REPORT §6 says the rung is "not modelled and assumed met", so this is disclosed. It is not wrong to quote the numbers as best-case, but the text should say that for KOI and TOI-only systems and for about a third of archive systems "assumed met" is false. README does not quote these limits.
- REPORT §8 says "more planets only raise eps" for the n > 6 assignment. This is true for stage-1 eps, but false for eps_full (0.80 → 0.61 → 0.31 for n = 4, 5, 6). It affects 3 systems and the numerical effect is negligible, but the sentence is wrong for the "unexplained" limit.

### (j) REPORT and README numbers against results
All headline numbers match: counts, thresholds, p-values, the eps tables, both sets of limits, the calibration table, the known-chain table, and the Z range (min 1.10, five runs with Z < 3, all archive 3-planet runs, p_A ≥ 0.0096). Mismatches:
1. REPORT §9: "12 tests". There are 14 (7 + 2 + 5).
2. REPORT §9 says the A3 additions were rerun in a fresh clone "(see STATUS.md)". STATUS.md lists that step and referee round 2 as `[running]`. The claim is not supported by anything in the bundle.
3. REPORT's header line mentions only A1 and A2 as amendments; A3 exists.
4. STATUS.md summary line still quotes the superseded limits "archive 2.5%, KOI 2.7%, TOI 30%, union 1.9%". They are labelled with the original wording and appear next to the A3 line, but they conflict with the revised numbers. These are the numbers the A3 amendment says are "no longer quoted".
5. REPORT §6 says "1,291 of 1,291" for rows passing the other rungs. That is the d = 0 subset only (1,292 rows overall), a trivial point.

### (k) Release hygiene
- No local paths, usernames, tokens or secrets found in code, results or JSON. The git author is a GitHub noreply address. The author's name and ORCID are deliberate attribution. `README.md.cuts` and the lane/orchestrator text are gone. `.gitignore` still lists `logs/` and `README.md.cuts` (harmless).
- Credits present: NASA Exoplanet Archive and ExoFOP acknowledgements (with DOI), OEIS with CC BY-SA 4.0 for the dictionary (LICENSE exception, CITATION.cff licence list, `.zenodo.json` notes), SETI Commons and Clement et al. 2022. One point: `.zenodo.json` has `"license": "cc-by-4.0"` for the record, with the exception only in `notes`. That is acceptable.
- AI involvement: "AI agents (Claude) did the analysis; I directed it. A separate AI model refereed it in a clean room; … No human expert has reviewed it." This is truthful, and the `referee/` record now exists. It would be clearer to say that the referee is also a Claude instance (the response file does say so).
- Technosignature framing: none. FREEZE says "Nothing is called artificial". "Signpost" appears only in the hypothesis framing. LAUNCH_FACTS keeps a "Never say" list, which is internal guidance but harmless.
- `run_all.sh` omits `src/injections_ladder.py` and `src/robustness.py`.

## 3. Required fixes

**FATAL**
- None. Both round-1 FATAL items are resolved.

**NON-FATAL (fix before release)**
1. Make the "unexplained" limit honest about rung 3. Either model the independent-solution rung (for archive hosts use the actual ≥ 2 agreeing references; for KOI/TOI-only hosts set eps_full = 0), or state next to the numbers that they are best-case and give a corrected figure. My rough correction is archive ≈ 10% and union ≈ 10% at d = 0.
2. Add `src/injections_ladder.py` (and the second `ladder.py` pass, and `robustness.py`) to `run_all.sh`, in the order ladder → injections_ladder → ladder. Document the circular dependency. As it stands the headline "unexplained" limit cannot be rebuilt with the documented script.
3. Correct REPORT §9: remove or substantiate the A3 fresh-clone claim (STATUS says it is still running), and change "12 tests" to 14.
4. Remove the superseded limits from STATUS.md, or label them as superseded.
5. Fix the sentence "more planets only raise eps" so it covers only the stage-1 limit, and add a header mention of A3 in REPORT.
6. State that the referee is also a Claude instance (README, `.zenodo.json`).
7. External timestamp: push or tag the repository at release so the freeze order is externally checkable.
8. Optional: clean `.gitignore` of entries for files that do not exist.

VERDICT: ACCEPT
