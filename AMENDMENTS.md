# AMENDMENTS

## A1 — 2026-12-13, pre-outcome (no observed match statistic of any real system had been computed)

Null generation was too slow on the shared machine (load average ~230): an exhaustive Z_min search for 4-planet
runs took ~60 s per 1.1e6 draws per null. Changes, all to the implementation of the frozen null, none to its
definition:

1. The search is pruned on the planet pair with the smallest w_a + w_b (instead of the outermost pair) and stops
   evaluating a window as soon as one pair exceeds the current best. Both are exact (tests compare with brute force).
2. Censoring: per run and per null, the first 20,000 draws (the pilot) are computed exactly; their 5% quantile is the
   cap; the remaining draws only record whether Z_min < cap (exact value) or not (stored as +inf). Any p-value whose
   observed Z is below the cap is identical to the uncensored one (k counts only draws with Z_min <= Z_obs < cap;
   test `test_censored_null_pvalues_match_exact_in_tail`). If Z_obs >= cap, p is taken from the exact pilot
   (20,000 draws) and marked `basis=pilot`; such p are >= ~0.05 and cannot be near any threshold. The 10x extensions
   use the same caps.
3. Nulls generated before this change (90 systems, by the exhaustive search) were deleted and regenerated with the new
   scheme so that a fresh run reproduces every array.
Thresholds, N_draw, seeds, pools, statistic and ladder are unchanged.

## A2 — 2026-12-13, post-outcome (after the scores and ladder were seen)

1. Output precision (bug): `systems_*.csv` first wrote period errors with 3 significant digits, so a row could not be
   reproduced exactly from the file (Z differed by 0.2%). Now written with 10 digits; all other columns were
   bit-identical after the rerun. Regression test: `tests/test_results.py::test_flagged_and_known_chain_Z_bruteforce`.
2. Ladder reporting: the frozen rule stops at the first rung that applies, so the two Kepler-223 rows were classed
   "artefact" (their periods disagree between solutions) and the migration explanation was not shown for them. The
   ladder table now also reports, for every flagged row, the two migration tests (p_B >= thr; delta >= the smallest
   known-chain |Delta|). Classes are unchanged.
3. Robustness (not pre-registered): null A and B re-drawn with an independent seed for every flagged run and every
   known-chain full run (`src/robustness.py`, `results/robustness_seed2.csv`; 10x draws where the main k < 100).
4. Calibration check (not pre-registered): the fraction of real systems with p below 0.001/0.01/0.05/0.1 under each null
   (REPORT section 5). Null A is anti-conservative for real systems; this is reported, not corrected.
5. Deliverable format: the problem asks for a notebook; the pipeline is a set of scripts (`run_all.sh`) instead.

## A3 — 2026-12-13, post-outcome (responses to blind referee round 1, `referee/r1_REFEREE_REPORT.md`)

1. Upper limit (referee F1, FATAL). The pre-registered f < 3.0 / sum eps assumed zero detections and that a recovered
   injection would be classed "unexplained". Neither holds. Added (a) a stage-1 limit that counts the observed
   full-system stage-1 flags as possible signals (Poisson UL), and (b) `src/injections_ladder.py`, which carries every
   injection through the modelled rungs of the frozen ladder (m >= 4, delta < min(1e-4, smallest known-chain |Delta|),
   p_B < thr with a null B built for the injected periods; the independent-solution rung is not modelled) and gives
   eps_full and a limit on "unexplained". Result: at d = 1e-4 the frozen ladder can never call an injection
   "unexplained", so no such limit exists; we report this as a flaw of the pre-registration. The pre-registered numbers
   stay in `summary.json` under `limits` for transparency and are no longer quoted as results.
   `src/injections.py` now also writes each injection's periods, w and delta; the other columns were bit-identical
   after the rerun.
2. Wording (referee F2, FATAL for release). README/LAUNCH_FACTS/.zenodo.json no longer say null B "explains" the
   matches or that such offsets are "common"; the ladder classes are stated; the referee record is in `referee/`.
3. Nested check (referee N1): `ladder.py` computes, for each flagged run, Z of the exact nearest-resonance chain of the
   same planets; it equals the sequence Z in all three cases.
4. Union deduplication (N4): period-fingerprint matching added (>= 2 periods within 2e-3); 4 more KOI duplicates
   removed (union N 394 -> 390).
5. Injection host diversity and a host-level bootstrap interval for n = 4 (N5).
6. Text: Z range of flagged runs and minimum Z (N2); HD 110067 Monte Carlo fragility (N3); TOI control order rests on
   logs, not commits (N6); hygiene (N7, N8); qualified comparison with natural-chain offsets and dictionary term range
   (N9); "artefact" explained as period-solution inconsistency (N10).

## A4 — 2026-12-13, post-outcome (responses to blind referee round 2, verdict ACCEPT)

1. The ">= 2 independent period solutions" rung is now modelled in the "unexplained" limit, per real system (r_s),
   instead of assumed met. Limits at d = 0 become archive 10.0%, KOI 11.4%, union 10.0% (were 6.5%, 4.2%, 4.6%).
   New keys in `summary.json`: `limits_unexplained_rung3`, `rung3_pass_n4plus`. Nothing else changed.
2. `run_all.sh` now runs ladder -> injections_ladder -> ladder -> robustness, so every quoted number rebuilds.
3. Text: REPORT section 9 (14 tests; A3 fresh-clone rerun recorded), n > 6 eps caveat for eps_full, A3/A4 in the
   header, STATUS cleaned of superseded limits, referee identified as a Claude Sonnet instance.
