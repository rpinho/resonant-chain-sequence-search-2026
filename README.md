# Do any known planetary systems spell out an integer sequence?

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25161944.svg)](https://doi.org/10.5281/zenodo.25161944)

The question: could a society line up planets so their orbital periods follow a number sequence, like the primes or
the Fibonacci numbers, as a signpost that lasts billions of years? Clement, Raymond, Veras & Kipping (2022,
[arXiv:2204.14259](https://arxiv.org/abs/2204.14259)) showed such systems can stay stable. Nobody had checked the
known systems. This repo answers SETI Commons problem
[`cg2-exoarchive-resonant-chain-integer-sequences`](https://seticommons.org/problems/cg2-exoarchive-resonant-chain-integer-sequences).

We listed every multi-planet system in the NASA Exoplanet Archive, the Kepler KOI table and the TESS TOI list
(1,744 systems, queried 2026-12-13). The 558 systems with at least 3 planets that pass our period cuts were matched
against a frozen dictionary of 202 integer sequences (8 named ones plus the first 200 OEIS sequences with at least 8
distinct terms below 100; all listed terms are used, many far above 100), any starting term, any scale. Each system
was compared with fake systems drawn from its own catalogue's period ratios (null A) and from its own resonances with
resampled offsets (null B).

## What we found

**No system is unexplained.**
- Three matches pass the pre-registered threshold. All three are known natural resonant chains, and in all three the
  sequence fits exactly as well as the chain of plain resonances, so the sequence adds nothing:
  - Kepler-223, in both the archive and the KOI table. Its periods are in the ratio 3:4:6:8, which matches OEIS
    A000423 (18, 24, 36, 48) to about 0.1%. That is still 30 to 160 times the period errors. It sits right at the
    threshold (p = 1.5e-5 and 1.7e-5 against 1.8e-5). Our ladder classes it as an "artefact" in the narrow sense that
    published solutions of its periods disagree, which is expected for a system with large timing variations.
  - Four of the six planets of HD 110067 (ratios 3:2, 3:2, 4:3), matching A000792 to 0.07%. Also near its threshold.
    Classed "known origin".
  - Null B rates them as unusual at the 1-in-500 to 1-in-2,000 level, far from the threshold. Null B is a crude model
    of migration, so we don't read much into that either way.
- If we plant exact sequences in real 4-planet systems, we recover 91% to 100% of them at a detuning of 1e-4 or less.
  At the 1e-3 detuning of natural chains we recover only 32% to 42%, and 3-planet systems are hard at any detuning
  above zero.
- 95% upper limits on the fraction of systems carrying a dictionary sequence, counting Kepler-223 as a possible
  signal, at detuning <= 1e-4: archive 4.0% (275 systems), KOI 4.3% (240), TOI 30% (43), all three combined without
  duplicates 3.1% (390). For exact sequences: 2.2%, 2.0%, 7.2%, 1.5%.
- Our own pre-registered ladder turned out too strict to support a limit at detuning 1e-4: it can only call a system
  "unexplained" if every period fits to 1.5e-5. See `REPORT.md` section 6.

## What this is and isn't

- **It is not peer-reviewed.** AI agents (Claude) did the analysis; I directed it. A separate AI model (another
  Claude instance, Claude Sonnet, with no access to our context) refereed it in a clean room over two rounds; its reports and our responses are in `referee/`. No human expert has reviewed it.
- The limits only cover sequences that use every observed planet of a system, from this dictionary, with one common
  scale. A missing or undetected planet breaks the match. Other encodings are not tested.
- The period-ratio null (A) gives too many small p-values on real systems, because real systems are more resonant
  than random draws. We say so in `REPORT.md` section 5.
- The dictionary is not independent of physics. Sequences of products of 2 and 3 look like first-order resonant chains.
- The upper limits were revised after the first referee round (`AMENDMENTS.md`, A3).

## Files

- `REPORT.md`: the full write-up, with every table.
- `FREEZE.md`: pre-registration, committed before any period was read. `AMENDMENTS.md`: A1 (before outcome, faster
  exact search and censored nulls), A2 and A3 (after outcome; A3 answers the first referee round).
- `dictionary/dictionary.json`: the frozen dictionary with OEIS ids and terms.
- `src/`, `run_all.sh`: code, from the TAP queries to the ladder (`FETCH=1 ./run_all.sh` downloads the tables;
  they change over time). `tests/`: checks, including every bug we found.
- `results/`: every system with periods, errors, sources and scores (`systems_*.csv`, `runs_*.csv`), the ladder
  (`ladder.csv`), known chains, injections, eps table, limits (`summary.json`).
- `referee/`: referee reports and our responses. `LAUNCH_FACTS.md`: the facts in one place.
- `results/ladder.csv` has the ladder class of every system below a threshold; systems above it have no class.

## Credits

- Problem: SETI Commons, `cg2-exoarchive-resonant-chain-integer-sequences`.
- Idea: Clement, Raymond, Veras & Kipping 2022.
- This research has made use of the NASA Exoplanet Archive, which is operated by the California Institute of
  Technology, under contract with the National Aeronautics and Space Administration under the Exoplanet Exploration
  Program.
- This research has made use of the Exoplanet Follow-up Observation Program (ExoFOP; DOI: 10.26134/ExoFOP5) website,
  which is operated by the California Institute of Technology, under contract with the National Aeronautics and Space
  Administration under the Exoplanet Exploration Program.
- Integer sequences: the OEIS (https://oeis.org). `dictionary/dictionary.json` is OEIS data under CC BY-SA 4.0.
- License: CC BY 4.0 (see `LICENSE` for the exception above).
