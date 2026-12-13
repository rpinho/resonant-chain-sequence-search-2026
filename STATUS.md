# STATUS — C_resonant_sequences (SETI Commons cg2-exoarchive-resonant-chain-integer-sequences)

2026-12-13
- [done] FREEZE.md + frozen dictionary committed (8e114eb, 09:47 -0500) before any period was read.
- [done] Catalogue queries (data/raw/MANIFEST.txt, 14:47 UTC). Census: archive 850 multi / 275 scored, KOI 687 / 240,
  TOI 207 / 43; N_sys = 558, thr = 1.79e-5, N_draw = 1,116,000 per null.
- [done] A1 (pre-outcome): exact faster search, pilot + censored nulls.
- [done] Nulls; injections per catalogue before scoring that catalogue. eps(n=4, d<=1e-4): archive 0.956/0.908,
  KOI 1/1, TOI 1/1 -> requirement met.
- [done] Scoring, ladder: 3 runs below threshold (Kepler-223 archive + KOI: artefact / migration explains;
  HD 110067 c-f sub-run: known origin). 0 unexplained. (First limits superseded by A3/A4; see REPORT section 6.)
- [done] A2 (post-outcome): sigma precision bug -> test; migration columns; seed-2 robustness; calibration table.
- [done] REPORT.md, README.md, LICENSE, CITATION.cff, .zenodo.json, LAUNCH_FACTS.md.
- [done] Fresh clone of 08cf1d4 (full rerun incl. all nulls, injections, scoring, ladder, robustness): every
  committed CSV/JSON identical byte for byte; dictionary rebuild identical. (Some background workers were killed by an
  external SIGTERM on the shared machine and were restarted; outputs are deterministic.)
- [done] Referee round 1: REVISE (2 FATAL: limit definition, release wording). Addressed in A3 (59c6206).
- [done] Fresh-clone rerun of the A3 steps at 7c7d132: byte-identical, tests pass.
- [done] Referee round 2: ACCEPT, no FATAL. Non-fatal fixes applied in A4 (rung-3 modelled in the "unexplained"
  limit: archive 10.0%, KOI 11.4%, union 10.0% at d = 0; run_all.sh order; text).
- Headline limits (stage 1, Kepler-223 counted, d <= 1e-4): archive 4.0%, KOI 4.3%, TOI 30%, union 3.1% (N = 390).
- [done] Cross-check with the Antigravity harness logs (keyword search, 2026-12-13): no run of this question found;
  no comparison section needed.
- [done] Release bundle ready (no push, no upload; orchestrator does both).
