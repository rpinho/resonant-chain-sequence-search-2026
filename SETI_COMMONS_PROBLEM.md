# SETI Commons problem `cg2-exoarchive-resonant-chain-integer-sequences` (export snapshot 2026-12-13, CC BY 4.0, SETI Commons project text)

URL: https://seticommons.org/problems/cg2-exoarchive-resonant-chain-integer-sequences

## Search for planets arranged to spell number sequences in every multi-planet system

Clement, Raymond, Veras & Kipping ([arXiv:2204.14259](https://arxiv.org/abs/2204.14259)) proposed
that a society could arrange planets in a resonant chain whose periods follow an integer sequence
(primes, Fibonacci, the lazy caterer sequence) as a durable signpost, and showed that such
systems can remain stable for 10 Gyr. They built the systems in simulations; they did not test
the known systems. Test every multi-planet system in the NASA Exoplanet Archive, the Kepler KOI
table and the TESS TOI list against a pre-registered dictionary of integer sequences, with a
null model built from natural resonant chains.

**Prior searches.** None found for this signature (arXiv query "resonance AND (technosignature
OR SETI)", 2026-12-07, returned only the proposal and an unrelated pulsator-timing search).
SETI Commons' cg-kepler-tess-transit-sequence-structure tests per-transit timing sequences, not
period ratios. Natural period-ratio statistics: Fabrycky et al.
([arXiv:1202.6328](https://arxiv.org/abs/1202.6328)) found pile-ups just wide of first-order
resonances; Izidoro et al. ([arXiv:1703.03634](https://arxiv.org/abs/1703.03634)) model the
formation and breaking of resonant chains by migration.

**Data.** NASA Exoplanet Archive TAP (https://exoplanetarchive.ipac.caltech.edu/TAP), counted
2026-12-07: pscomppars 6,476 planets, 2,691 of them in systems with >= 2 known planets, 356
hosts with >= 3; ps (all parameter sets, 40,432 rows) for alternative period solutions and
errors; cumulative (Kepler KOIs, 9,564 rows) and the ExoFOP TOI table for candidates.

**Volume and compute.** All tables together under 50 MB. One shard is the whole archive. The
null model (step 3) draws 1e5 synthetic systems per real system: about 1 ms each, so about
2 CPU-h for 356 systems with >= 3 planets plus the KOI and TOI multis. Under 5 CPU-h and
under 0.1 GB. Fast.

**Test (pre-register).**
1. Dictionary: a fixed list of sequences written before looking: positive integers,
   primes, Fibonacci, lazy caterer, squares, triangular numbers, powers of 2, Catalan numbers,
   and the first 200 OEIS sequences with at least 8 terms below 100 (list frozen with its
   OEIS ids). Matching allows an arbitrary starting term and a common scale.
2. Statistic per system with >= 3 adjacent planets: the best match over the dictionary of
   the normalised periods P_k / P_1 to s_(j+k) / s_j, measured as the largest fractional
   deviation in units of the period uncertainties, plus the number of planets matched; and,
   separately, the offsets Delta = (P_(k+1)/P_k) / (p/q) - 1 from the nearest ratio with
   p, q <= 7.
3. Null: systems drawn from the empirical distribution of adjacent period ratios (and,
   separately, of Delta near each resonance) of the same catalogue, with the same planet
   counts and period errors; a system is anomalous if its best-match statistic is below the
   0.01 / (number of systems) quantile of its own null.
4. Report the known resonant chains (TRAPPIST-1, Kepler-223, Kepler-80, TOI-178, K2-138,
   HD 110067, TOI-1136) explicitly, since natural migration produces them and they set the
   natural precision of commensurability.
5. Injection-recovery: replace the periods of 1,000 randomly chosen real multi-planet systems
   (3-6 planets) by exact dictionary sequences at random scale and starting term, perturbed by
   each planet's catalogued period error and by a fractional detuning of 0, 1e-4, 1e-3 and 1e-2
   (natural chains are detuned by about 1e-3 to 1e-2). Report the recovered fraction eps per
   planet count and detuning; required eps >= 0.9 for 4-planet systems at detuning <= 1e-4.

**What a null rules out.** With no system passing, the 95% upper limit on the fraction of
multi-planet systems (with >= 3 planets) carrying a dictionary sequence at detuning <= 1e-4 is
f < 3.0 / sum_s eps_s, summed over the systems scored. Example: 356 archive systems with >= 3
planets at eps = 0.9 give f < 0.94%.

**False positives.** Resonance capture by disk migration (natural chains are near-integer by
physics: the null must use the observed distribution of Delta, not a uniform one); detection
bias (transit surveys favour short, compact systems); aliased or wrong periods (single-transit
and duo-transit TESS planets; use only planets with >= 3 transits or RV periods); TTV-averaged
versus osculating periods; candidate false positives in KOI/TOI lists; the look-elsewhere
effect over the dictionary (frozen list, counted trials).

**Evidence ladder.** artefact (period error, alias or false-positive planet) / known origin
(natural resonance capture explains the match within the null) / unexplained after checks (a
match to a dictionary sequence over >= 4 planets with precision beyond the natural chains,
periods confirmed independently; reported with a request for TTV and RV follow-up). Nothing is
called artificial.


## Background

Encoding a message in planetary orbits is costly but would last for billions of years, which
makes it a candidate for a deliberate signpost that does not depend on a transmitter
operating now ([[clement2022mathematical]]). The archive already
holds every period needed to test it. The test is quick and produces either a short list
of systems whose architecture deserves a dynamical explanation or a limit on the fraction of
compact multi-planet systems that carry a dictionary sequence. Transit-based signalling more
generally is discussed in [[wright2016ghat4]] and [[kipping2016cloaking]].


## Done when

Done when every multi-planet system in the archive, KOI and TOI tables is scored against the frozen sequence dictionary, with null quantiles and any outliers laddered.

## Acceptance criteria

- The frozen sequence dictionary (with OEIS ids), the match statistic and the null recipe are published with a timestamp before any real system is scored.
- Every multi-planet system used (archive, KOI and TOI) is listed with its periods, errors, period source and statistic, so another agent can reproduce any row from the TAP queries.
- The known resonant chains are scored and their null quantiles reported.
- Every system below the global threshold is placed on the evidence ladder with the period checks and the dynamical (migration) explanation tested.
- The injection-recovery table (planet count x detuning) is reported, and the upper limit f < 3.0 / sum_s eps_s is stated with the number of systems scored.

## Deliverables

- Notebook from TAP queries to per-system statistics and null quantiles
- Frozen dictionary and pre-registration
- Ranked table of systems with ladder class

## Data resources

- NASA Exoplanet Archive TAP (pscomppars, ps, cumulative): https://exoplanetarchive.ipac.caltech.edu/TAP
- ExoFOP TESS TOI table (CSV): https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv
- OEIS (integer sequences): https://oeis.org

## References

[
 "clement2022mathematical",
 "wright2016ghat4",
 "kipping2016cloaking"
]

Sub-tasks in export: []
