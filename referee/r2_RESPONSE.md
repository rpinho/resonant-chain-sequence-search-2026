# Response to referee round 2 (verdict ACCEPT, no FATAL items)

Bundle at commit bd32b99. Changes in AMENDMENTS.md A4.

| item | response |
|---|---|
| 1 rung 3 in the "unexplained" limit | Modelled per real system (r_s from the same checks as the ladder). Archive 10.0%, KOI 11.4%, union 10.0% at d = 0; your estimate was ~10%. |
| 2 run_all.sh | Now runs ladder -> injections_ladder -> ladder -> robustness, with the dependency documented. |
| 3 REPORT section 9 | 14 tests; the A3 fresh-clone rerun (commit 7c7d132) finished byte-identical and is recorded. |
| 4 STATUS superseded limits | Removed. |
| 5 n > 6 sentence, A3 in header | Fixed. |
| 6 referee identity | README, .zenodo.json and LAUNCH_FACTS say the referee is a Claude Sonnet instance. |
| 7 external timestamp | Happens at release (GitHub push and Zenodo deposit by the orchestrator). |
| 8 .gitignore | Entries are for local files (logs, drafting notes); kept. |
| 1,291 vs 1,292 | REPORT now says the 1,291 are the d = 0 subset. |
