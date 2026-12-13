# Response to referee round 1 (verdict REVISE)

Referee: blind clean-room AI agent (Claude Sonnet), bundle at commit debfc2b. Changes are recorded in AMENDMENTS.md A3.

| item | response |
|---|---|
| F1 (FATAL) limit | Agreed. Added a stage-1 limit with the observed stage-1 flags counted as possible signals (Poisson UL) and an "unexplained" limit from injections carried through the frozen ladder (`src/injections_ladder.py`, `results/eps_full_table.csv`). The ladder's delta < 1.5e-5 rung makes a d = 1e-4 "unexplained" limit impossible; stated as a pre-registration flaw. n = 3 systems contribute 0 to eps_full. The zero-count numbers are no longer quoted. |
| F2 (FATAL) wording | Fixed in README, LAUNCH_FACTS, .zenodo.json and REPORT: no "null B explains / common"; p_B values given; ladder classes stated; this `referee/` record added. |
| N1 null B / nested test | Added Z of the exact nearest-resonance chain for each flagged run: identical to the sequence Z in all three cases (REPORT section 5). Null B described as not a migration model. |
| N2 Z range | Added (flags Z = 30-413; minimum over all runs 1.10; 5 runs with Z < 3). |
| N3 HD 110067 fragility | Added with the re-draw values. |
| N4 dedupe | Period-fingerprint matching added; the 4 KOI systems you found are removed (N 394 -> 390); no extra TOI/KOI overlap under our rule. |
| N5 host diversity | Distinct hosts per cell and a host-level bootstrap interval for n = 4 added. |
| N6 TOI order / timestamp | Text softened. External timestamping happens at release (GitHub + Zenodo); we cannot add it earlier. |
| N7 hygiene | README.md.cuts removed from the bundle, LAUNCH_FACTS lane text removed, STATUS updated, .gitignore cleaned, fresh-clone result recorded. |
| N8 licence metadata, data/raw | CITATION.cff and .zenodo.json name the CC BY-SA 4.0 exception; README documents `FETCH=1`. |
| N9 comparison / dictionary range | The single-pair 1.5e-5 comparison was removed from README/LAUNCH_FACTS; the dictionary description says terms go far above 100. |
| N10 "artefact" | Kept as the frozen class name, explained as a period-solution inconsistency in README and REPORT. |
| Ties in best sequence | Noted in REPORT section 8 (Z and p unaffected). |
