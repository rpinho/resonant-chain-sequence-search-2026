# LAUNCH_FACTS — resonant-chain integer-sequence search (SETI Commons cg2-exoarchive-resonant-chain-integer-sequences)

Facts any announcement may use. Nothing else.

- Repo (suggested): https://github.com/rpinho/resonant-chain-sequence-search-2026 . DOI: pending (Zenodo).
- What: pre-registered test of the Clement, Raymond, Veras & Kipping 2022 idea (arXiv:2204.14259) that planets could
  be placed in a resonant chain whose periods follow an integer sequence. Answers SETI Commons problem
  cg2-exoarchive-resonant-chain-integer-sequences.
- Data: NASA Exoplanet Archive pscomppars + ps, Kepler KOI cumulative, ExoFOP TOI table, all queried 2026-12-13.
- 1,744 multi-planet systems listed; 558 with >= 3 planets passing the period cuts scored (archive 275, KOI 240, TOI 43).
- Dictionary: 202 integer sequences (8 named + first 200 OEIS sequences with >= 8 distinct terms in 1..99), frozen and
  committed before any period was read. Any starting term, common scale.
- Threshold: p < 0.01/558 = 1.8e-5 against each system's own null (catalogue period ratios).
- Three matches pass a threshold, all known natural resonant chains: Kepler-223 (archive and KOI; 3:4:6:8, matches
  OEIS A000423 to ~0.1%, p at the threshold) and four planets of HD 110067 (matches A000792 to 0.07%, also near its
  threshold).
- In all three, the sequence fits exactly as well as the plain resonant chain (same Z): the sequence adds nothing.
- Ladder classes: Kepler-223 "artefact" (published period solutions disagree; large TTVs), HD 110067 "known origin".
- No system is unexplained after checks.
- Injection-recovery, 4-planet systems, detuning <= 1e-4: 0.91-1.00 per catalogue (requirement 0.9 met as point
  estimate; archive 95% interval at 1e-4 is 0.87-0.94). At natural-chain detuning (1e-3): 0.32-0.42 for 4 planets.
- 95% upper limits (Kepler-223 counted as a possible signal), detuning <= 1e-4: archive 4.0% (N = 275), KOI 4.3%
  (N = 240), TOI 30% (N = 43), union 3.1% (N = 390). Exact sequences: archive 2.2%, union 1.5%.
- The pre-registered ladder is too strict to give a limit on "unexplained" systems at detuning 1e-4 (stated as a flaw);
  at detuning 0 that limit is about 10% (archive, union).
- Limits were revised after referee round 1 (amendment A3).
- Scope of the limit: sequences using every observed planet of a system, from this dictionary, one common scale.
  Missing planets, other encodings and sub-run-only sequences are not covered.
- The period-ratio null gives too many small p-values on real systems (2.5-5x at p < 0.01); disclosed.
- Review: blind AI referee (Claude Sonnet) in a clean room, two rounds: round 1 REVISE (2 fatal: limit definition,
  release wording), round 2 ACCEPT with no fatal issues (referee/). Not peer-reviewed; no human expert reviewed it.
- Made by: AI agents (Claude) did the analysis; Ricardo directed it.
- Credit: SETI Commons (problem), Clement, Raymond, Veras & Kipping 2022 (idea), NASA Exoplanet Archive, ExoFOP, OEIS.

Never say: "alien", "artificial", "signal", "candidate technosignature", "confirmed", "debunked", "rules out aliens",
"first search" (unqualified; say "we found no earlier test of known systems"), "proves", "it works".
