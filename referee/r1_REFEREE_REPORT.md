# Referee report: "Integer-sequence period chains in known multi-planet systems: a pre-registered search"

Referee round 1 (blind, clean room). Everything I ran is in `_referee_audit/`. I did not read anything outside `./`.

## 1. Executive assessment

**What holds up.** The measurement side is sound and honestly built.
- The frozen dictionary rebuilds bit-for-bit from OEIS. The OEIS file sha256 values match the frozen ones, and the same 202 ids and the same terms come out.
- Z is exactly the weighted Chebyshev fit of one common scale. My independent brute-force code reproduces `Z_min` for **all 1,166 scored runs** to a relative difference of at most 2.3e-7, with no exhaustive-vs-pruned discrepancy.
- My own implementation of the period cuts reproduces the census exactly (5,205 / 4,204 / 5,896 valid planets; 850 / 687 / 207 systems; 275 / 240 / 43 scored). Periods and sigmas of all **1,744 listed systems** match `systems_*.csv` to 1e-8.
- My own null A and null B draws (own pooling, own Z-threshold search, other seeds) reproduce `p_A` and `p_B` for all 11 known-chain runs and for all three flagged runs. Details are in section (d).
- Limits, eps table, calibration table and census numbers re-derive from the results files.
- The 12 tests pass.
- The write-up is unusually candid about weaknesses. These include the anti-conservative null A, the point-estimate pass of eps ≥ 0.9 in the archive, TTV periods, and the missing-planet blind spot.

**What fails or is overstated.**
1. **The 95% upper limit is not what the pre-registered pipeline measures (FATAL, F1).**
   - eps is defined as the chance that the first stage, `p_A < thr`, is passed.
   - "Zero detections" is defined as zero systems classed *unexplained after checks*, which is a much stricter requirement.
   - Under the frozen ladder (FREEZE §8 rung 3), an injected sequence can only be called "unexplained" if it has ≥ 4 planets and `delta < min(1e-4, 1.5e-5) = 1.5e-5`. It must also have `p_B < thr` and ≥ 2 independent period solutions.
   - A sequence detuned by the limit's own reference value, 1e-4, essentially never passes (≈ 0.2–1% in my simulation).
   - 3-planet systems can never pass, yet they supply a large part of Σeps: 28.6 of 118 for the archive at d = 1e-4, and 120 of 213 at d = 0.
   - Equivalently, the true detection efficiency of the full pipeline is far below the eps used, and the limits (2.5%, 2.7%, 30%, 1.9%) are too small by a large factor.
   - Alternatively, two or three systems *were* "detected" at the `p_A` stage (Kepler-223 ×2, HD 110067 sub-run). The zero-count Poisson limit is then not the applicable one.
2. **Wording and release claims that the data contradict (FATAL for release as written, F2).**
   - The README says "Null B explains all three: offsets from resonance like these are common in the catalogues". The measured `p_B` are 2.2e-3, 5.1e-4 and 5.7e-4, i.e. roughly 1 in 450–2,000. These are not "common".
   - `p_B` is above the global threshold only because the threshold is 1.8e-5.
   - Two of the three runs are classed "artefact" in the ladder, not "known origin". The README does not say so.
   - The README, LAUNCH_FACTS and `.zenodo.json` state that a clean-room referee reviewed the work and point to `referee/`. That directory does not exist in the bundle.
3. **The null-B "migration explanation" is weak (NON-FATAL but important).**
   - Null B redraws each offset Δ independently from a broad catalogue pool (several 1e-2). It cannot reproduce a tight chain with Δ ~ 1e-3.
   - The ladder's test of the migration explanation is then "`p_B ≥ 0.01/N`" or "delta ≥ 1.5e-5". Almost any match passes this, so the rule has almost no discriminating power.
   - The correct reading is simpler. A000423 (18, 24, 36, 48) and A000792 (…, 4:6:9:12) are just the 3:2 / 4:3 resonant ratios, and the sequence fit is worse than or equal to the offsets from resonance. The dictionary adds no information beyond the resonances.
4. **The Kepler-223 flag is Monte-Carlo-fragile.**
   - My independent draws give `p_A` = 1.5e-5 (3M draws) and 2.0e-5 (600k draws). The threshold is 1.79e-5.
   - The HD 110067 sub-run gives 6.3e-6 against a threshold of 8.6e-6, with a Poisson interval reaching about 1e-5.
   - The flag status is not a stable result. This is noted in REPORT §8 for Kepler-223 but not for the sub-run.

The headline *scientific* result is that no system has a dictionary sequence fitting within errors. The minimum Z over all runs is 1.1 (a 3-planet run at 0.8%), and the flagged runs have Z of 30 to 413. The "no unexplained system" conclusion therefore stands, but it is a weaker statement than the one the limit advertises.

**Verdict: REVISE** (details and fix list in §3).

---

## 2. Detailed audit

### (a) Pre-registration integrity
- `git log`: FREEZE.md and `dictionary.json` were committed in `8e114eb` (09:47:01 −0500). `MANIFEST_raw.txt` says the tables were downloaded at 14:47:49Z, which is 09:47:49 −0500, i.e. 48 s *after* the freeze commit. This is consistent with the "no period read" claim.
- FREEZE.md was never modified after the first commit.
- The statistic and null recipe are frozen as **text** in FREEZE §5–6. The code appears in `0cf28e8` (09:51), together with the cut planet tables, so the data had been read by then. No scored values existed.
- The pruned-search change (`c15a713`, 09:56) is a code change that was not recorded as an amendment until A1 (10:14). It is behaviour-preserving, and my brute-force check confirms that.
- A1 is labelled pre-outcome. The first system-level scores are in `c43f0f3` (10:23), after A1 (`198df87`, 10:14). That is plausible, and it cannot be refuted from git.
- Timestamps are local commit dates by one author. There is no external witness (tag, remote, Zenodo, OSF). The SETI Commons acceptance criterion asks for "a timestamp before any real system is scored". The release should be pushed or tagged so that the order is externally checkable. (NON-FATAL)
- **Controls before flags.**
  - Archive and KOI: injections were committed in `5b874dc`, before scoring in `6d11bbc`. Verified by commit order.
  - TOI: `c43f0f3` contains `injections_toi.csv`, `runs_toi.csv` and `systems_toi.csv` in one commit. REPORT §4.1 says the order is visible "in `git log`". For TOI it is not. TOI has no flagged system, so the impact is nil, but the statement should be softened.
- A2 is correctly labelled post-outcome and discloses that a precision bug was fixed, that the ladder reporting changed (classes unchanged), and that robustness and calibration checks were not pre-registered.

### (b) Dictionary
- My own rebuild from `stripped.gz` (sha256 `c30e5b95…`) gives exactly the same 202 ids (200 + `A000079` + `A000108`), the same last id `A000926`, and identical terms for all entries. All eight named sequences are present (`A000079` and `A000108` are not in the first 200 under this rule, as stated).
- The frozen rule is reproducible and implemented as written.
- The rule is an interpretive choice. The problem says "at least 8 terms below 100". The authors read it as 8 *distinct* positive terms in [1, 100). Alternative readings give different dictionaries. Counting non-distinct terms in [1, 100) overlaps the frozen set in only 154 of 200, and ends at `A000630`. Counting any term < 100 overlaps in only 133 of 200.
- This is disclosed in REPORT §8. It is not a flaw, but results are conditional on that reading.
- "All listed terms are kept", so windows reach terms of 1e6–1e8 (for example `A000792`: 708588 1062882 …, `A000014`: 41602425 …). Such windows contain arbitrary 2^a·3^b ratios, which makes the dictionary effectively a superset of small-integer resonant ratios. This is frozen and counted in the null, but the README's "terms below 100" description undersells it.
- The "best sequence" is not unique on ties. In 128 of 1,166 runs my argmin differs in id from the reported one, always with Z equal to within 1e-5. Z is robust, while `seq` and `delta` are descriptive and can differ on ties (12 runs show different `delta`).
- None of this affects the flagged runs or the known chains, where seq and delta agree.

### (c) Statistic
- Z = max over pairs |Δ ln P − Δ ln s| / (w_i + w_k) is exactly the minimal tolerance for which the intervals [ln(P_k/s_k) ± Z·w_k] have a common intersection (Helly in 1D). I verified this independently: `cheb_ok` is true for all 1,166 runs.
- The search in `core.zmin_pair` sorts windows by the key of the most precise pair and stops when the lower bound |key − sd|/(w_a+w_b) ≥ best. This bound is valid, so the search is exact.
- Independent brute-force check: 1,166 runs, max relative difference in Z 2.3e-7 (float32 / 10-digit rounding), including all 11 known chains and the three flags. Examples: Kepler-223 archive Z = 29.775190 both ways; HD 110067 (c–f) 413.2092; KIC 10227020 163.5019.
- Observed Z values are very large. The minimum over 1,166 runs is 1.10 (HD 28471, 3 planets, p_A = 0.0096). Only 5 runs have Z < 3. The flagged chains have Z of 30 to 413, i.e. 30–400σ away from an exact sequence. "Flagged" therefore means "closer than the null", not "consistent with a sequence". REPORT should say this explicitly.

### (d) Nulls
- **Reproduced independently** (own pooling, own search, new seeds):

| run | reported p_A / p_B | mine p_A / p_B (draws) |
|---|---|---|
| Kepler-223 archive | 1.52e-5 / 2.2e-3 | 1.53e-5 (k = 45, 3M) / 2.1e-3 |
| KIC 10227020 (KOI-730) | 1.70e-5 / 5.1e-4 | 1.27e-5 (k = 37) / 5.3e-4 |
| HD 110067 sub-run c–f | 4.4e-6 / 5.7e-4 | 6.3e-6 (k = 18, 3M) / 6.3e-4 |
| TRAPPIST-1 | 3.2e-4 / 0.44 | 3.1e-4 / 0.43 |
| Kepler-80 (archive, KOI) | 0.12, 0.24 / 0.52, 0.99 | 0.12, 0.24 / 0.52, 0.99 |
| TOI-178 (archive, TOI) | 0.049, 0.18 / 0.56, 0.68 | 0.049, 0.18 / 0.56, 0.68 |
| K2-138 | 0.11 / 0.34 | 0.11 / 0.34 |
| HD 110067 full | 1.8e-3 / 0.44 | 1.8e-3 / 0.44 |
| TOI-1136 (archive, TOI) | 0.036, 0.10 / 0.38, 0.60 | 0.036, 0.099 / 0.39, 0.61 |

  I also reproduced the 600k-draw Kepler-223 numbers (k = 11, p = 2.0e-5; KOI k = 4). The threshold 1.79e-5 sits inside the Monte-Carlo interval of both flags.
- The extension rule (k < 10 → 10× draws) is implemented as stated. It uses fresh draws, so the extended p is only mildly biased by conditional stopping. The seed-2 redraw is in `robustness_seed2.csv`.
- **Fairness of null A.**
  - It draws iid adjacent ratios, with the system's own errors, from the catalogue pool. The pool mixes 2-planet systems, chains and peas-in-a-pod, and includes each system's own ratios.
  - Real systems have correlated ratios (resonant chains, uniform spacing). The null therefore underestimates how often a real system is *jointly* commensurable.
  - The calibration table confirms this, and I recomputed it from `systems_*.csv`. Archive p_A < 0.001: 7 observed vs 0.28 expected. KOI: 4 vs 0.24. At p < 0.01: 14 vs 2.8 and 11 vs 2.4.
  - Null A is therefore not a valid p-value for real systems, and the threshold 0.01/N does not mean a family-wise 1% error. The write-up discloses this. The consequence is that `p_A < thr` is a screening statistic only.
  - Transit detection bias is partly absorbed into the pool, but the pool also mixes RV and transit systems in the archive.
- **Fairness of null B as a test of the migration explanation.**
  - It keeps each pair's nearest p/q and redraws Δ independently from the catalogue pool for that p/q. That pool covers a wide range of Δ (up to a few 1e-2), and the draws are independent between pairs.
  - A real captured chain has small and correlated Δ (Kepler-223: 3.5e-5, 1.4e-3, 3.8e-4). Null B can therefore only say "an independent-offset system rarely gets this close". It does not model migration.
  - The resulting p_B of ~5e-4–2e-3 for the three flags says that null B, taken seriously, disfavours the "typical offsets" explanation at p ≈ 1e-3. The ladder escapes this only because the bar is 1.8e-5.
  - The simplest valid statement is that the three matches *are* the first-order resonances (3:2, 4:3). The sequence fit is not better than the resonance offsets (delta 9.2e-4 against the pair offsets 3.5e-5, 1.4e-3, 3.8e-4), so it adds no evidence. I recommend a nested test: is the sequence fit significantly better than the best small-integer-ratio fit?

### (e) Thresholds and trials
- thr = 0.01/558 = 1.792e-5 (N_sys = 275 + 240 + 43, duplicates counted) ✓. `N_draw` = ⌈20/thr⌉ = 1,116,000 ✓.
- The look-elsewhere over sequences and starting terms is inside Z_min, and therefore inside the null ✓.
- Sub-run family: N_runs = 1,166 equals the number of rows in `runs_*.csv` ✓, so thr_runs = 8.58e-6 ✓. This is a conservative Bonferroni, since runs of one system are strongly correlated and the m = n runs are also in the first family.
- The two families are tested at 1% each, so the joint level is up to 2%. Combined with the anti-conservative null A, nominal 1% is not achieved. This is minor but should be said.
- p-value resolution: at threshold, k ≈ 20 events. Both flags have k ≈ 15–45 and are not stable (see §1.4).

### (f) Injection-recovery
- **Design as frozen:** per catalogue, 4,000 injections (1,000 per n; four detunings on shared draws) ✓. Real hosts when ≥ 5 systems with that n exist, otherwise 50 synthetic hosts ✓. I verified that KOI n = 6 (2 real) and TOI n = 5 and 6 (3 real, 0 real) use synthetic hosts. Sequence selection, log-uniform P1 ∈ [0.5, 20] d and the detuning model match the code.
- `recovered == (p < thr)` for all 12,000 rows. `eps_table.csv` equals my groupby exactly.
- **Weakness in the host sample.** TOI n = 4 uses only 5 distinct real hosts, and archive n = 4 uses 65. The binomial CI is computed on 250 injections as if independent, so the CI understates the host-to-host variance. This applies especially to TOI, and eps = 1.000 there rests on 5 hosts.
- **Requirement eps ≥ 0.9 (n = 4, d ≤ 1e-4).** Archive 0.956 and 0.908, KOI 1.000, TOI 1.000, pooled 0.985 and 0.969. It is met as a **point estimate**; the archive lower 95% bound is 0.866. FREEZE says "If it fails, the failure is recorded as an amendment". The authors treat it as met, which is defensible, and the CI is reported honestly. I would say "met at the point estimate, not at 95% confidence" in the README summary too (it is only in the body).
- **Main problem (F1).** eps is the recovery at `p_A < thr`. It is not the probability of being classed "unexplained after checks". Simulating the frozen ladder's `delta` criterion with each real 4-planet host's own errors and the injected detuning gives:

| catalogue | d | P(delta < 1.5e-5) | P(delta < 1e-4) |
|---|---|---|---|
| archive | 0 | 0.55 | 0.73 |
| archive | 1e-4 | 0.006 | 0.36 |
| KOI | 1e-4 | 0.002 | 0.49 |
| TOI | 1e-4 | 0.010 | 0.51 |

  The ladder requires `delta < min(1e-4, 1.5e-5) = 1.5e-5`, so at d = 1e-4 the chance of "unexplained" is about 1% or less. At d = 0 it is 0.55 (archive) to 1.0 (TOI). On top of that, the frozen rung 3 needs m ≥ 4 (excluding all n = 3 systems) and ≥ 2 independent solutions (KOI/TOI systems need an archive counterpart).

### (g) Period cuts and data
- Cuts are as frozen (my implementation reproduces the census exactly). I re-downloaded `pscomppars`, `cumulative` and the TOI table; the sha256 values equal `MANIFEST_raw.txt` (same day, so no drift). I did not re-download `ps` (see Limitations below).
- Spot-check (more than the requested 10 rows): all 1,744 `systems_*.csv` rows match my periods and sigmas. Examples are Kepler-223 b–e (7.38449, 9.84564, 14.78869, 19.72567 d), HD 110067 b–g, TOI-178 and K00730.01–.04.
- **TOI transit-count proxy.** `n_sectors × 27.4 / P ≥ 3` is a reasonable proxy and is disclosed. It overestimates when sectors are not contiguous. It cannot check single-sector TOIs well.
- **Archive.** pscomppars has no transit-count cut. The `sigma/P ≤ 1e-2` cut is the only guard. Only the flagged systems get the `ps` cross-check. Mixed references and TTV-averaged versus osculating periods are real, and Kepler-223 shows that, as the report notes. The mixed-reference effect can create or destroy a commensuration, and not only "hide a match" as REPORT §7 says. Using Mills 2016 for c and d against 9.8479–9.8487 d elsewhere changes ratios by ~3e-4.
- **Errors.** Mean of |err1| and |err2| is as frozen. The treatment of w as the fractional error in ln P is fine.

### (h) Evidence ladder
- Every system below a threshold (3 runs) is laddered. The ladder includes period checks (`ps` and cross-catalogue) and both migration tests (A2.2).
- The classes follow the frozen rules. Kepler-223 (archive) is "artefact" because planets c, d and e disagree by more than 3σ with other `ps` solutions. KOI-730 is "artefact" because the archive and KOI solutions disagree.
- Calling a real, well-characterised planet system an "artefact" is a poor label for TTV-averaged versus osculating period differences. "Period-solution inconsistency" would be more accurate. The text explains this, but the README's one-line summary does not.
- HD 110067 is "known origin" (`p_B = 5.7e-4 ≥ thr`), which is subject to the caveat in §(d).
- I would **not** class anything as "unexplained". I would class Kepler-223 and HD 110067 as "natural resonant chain: sequence match is the resonance itself", with the reasoning given in §(d).
- Over-description: "Null B explains all three" is unsupported at p_B ≈ 5e-4–2e-3.

### (i) Upper limit
- Re-derived from `eps_table.csv` and `systems_*.csv`: archive Σeps = 118.24 (f < 2.54%) and 213.34 at d = 0 (1.41%). KOI 110.08 (2.73%) and 234.88 (1.28%). TOI 9.96 (30.1%) and 41.88 (7.16%). Union N = 394 with Σeps 157.46 (1.91%). The n > 6 → eps(6) rule is used as stated. Archive n ≥ 4 only: f < 3.35% at d = 1e-4 (3.0/89.6) ✓. All reported numbers match.
- **Dedupe.** The rule (kepler_name for KOI, TIC for TOI) removes 142 KOI and 22 TOI systems. A period fingerprint (≥ 2 shared periods within 2e-3) finds **4 further KOI duplicates** it misses (KIC 11442793 = KOI-351; KIC 6462863 = KOI-94; KIC 7841925 = HD 108236; KIC 7870390 = Kepler-244), and one TOI/KOI overlap. N is overstated by about 5 (394 → ≈ 389). The effect is below 2% of f and does not change the quoted precision, but the dedup claim should be softened.
- **Scope.** REPORT §6 correctly lists what the limit does not cover (gaps, sub-runs, d ≥ 1e-3, other encodings). It does *not* state that the limit assumes every recovered injection ends on the ladder as "unexplained", which is false here (F1). The statement "the fraction of catalogued systems … carrying a dictionary sequence … detuned by ≤ 1e-4" is therefore not what has been constrained. What is constrained is the fraction that would give `p_A < thr`, and that fraction is not a zero-count here (two flags).

### (j) REPORT and README numbers against results
All headline numbers match the results files: counts (1,744; 558; 275/240/43), thresholds (1.79e-5, 8.6e-6), p-values, eps tables, limits (2.5/2.7/30/1.9% and 1.4/1.3/7.2/0.91%), calibration table, and known-chain table. Mismatches and issues:
1. REPORT §9 says the fresh-clone result is "recorded in STATUS.md". STATUS.md is stale (it still says nulls are "running" and injections are "next") and records no fresh-clone result.
2. README / LAUNCH_FACTS: "Null B explains all three … common in the catalogues" against p_B = 2.2e-3 / 5.1e-4 / 5.7e-4 (see F2).
3. README and LAUNCH_FACTS say all three are known natural chains and "explained". The ladder classes are two "artefact" and one "known origin"; the README does not give the classes.
4. README: "No match is anywhere near as precise as the closest natural commensurability (1.5e-5, in TOI-1136)". This compares a single-pair offset from 7:5 with a multi-planet `delta` that includes measurement noise. It is not a like-for-like comparison.
5. README says `referee/` exists. It does not.
6. REPORT §4.1: "commit order in `git log`" is not true for TOI (same commit).
7. REPORT §8 notes Kepler-223 is fragile, but not the HD 110067 sub-run (see §1.4).

### (k) Release hygiene
- **No local paths, usernames or secrets** found in code, results or JSON (grep for `/Users`, `/Volumes`, `/home`, key, token, password). Git author is a GitHub noreply address. Author name and ORCID in `CITATION.cff`, `.zenodo.json` and `LICENSE` are deliberate attribution.
- **Internal provenance leaks.**
  - `README.md.cuts` lists sibling projects, "his published repo text", and copy-source notes on how the README was composed.
  - `LAUNCH_FACTS.md` contains "Lane rule … the orchestrator decides" and a "Never say" list.
  - Both are internal process notes and should be removed from a public bundle.
  - `STATUS.md` is stale.
  - `.gitignore` references `run_inj_after_nulls.sh` and `logs/`, which do not exist.
- **Credits.** NASA Exoplanet Archive, ExoFOP (DOI 10.26134/ExoFOP5), OEIS with CC BY-SA 4.0, SETI Commons and Clement et al. 2022 are all present. A `LICENSE` exception covers the OEIS dictionary.
- **Licence metadata.** `.zenodo.json` and `CITATION.cff` say plain CC BY 4.0 for the whole record. The dictionary (and OEIS terms echoed in `results/*.csv`) is CC BY-SA 4.0. The metadata should mention the exception. The `SETI_COMMONS_PROBLEM.md` licence claim comes from its own header and cannot be checked here.
- **AI-involvement statement.** "AI agents (Claude) did the analysis; I directed it" is clear. The statement that "a separate AI model refereed it in a clean room (see `referee/`)" is not backed by anything in the bundle and cannot be accurate until this report is included. README is in first person while LAUNCH_FACTS says "Ricardo directed it".
- **Technosignature framing.** No claim of artificial origin. FREEZE says "Nothing is called artificial". The title and keywords are fine for a null result. "Signpost" appears in framing text only.
- **Missing deliverable.** The problem asks for a notebook and a ranked table with ladder class. The authors disclose the first (A2.5). `systems_*.csv` has no ladder-class column for the unflagged systems, which is acceptable if stated.
- `run_all.sh` expects `data/raw/` (not shipped, and `FETCH=1` is needed). This is not documented in README.

### Limitations of this audit
- I did not regenerate all null caches (hours). I regenerated the three flagged runs and all 11 known-chain full runs with independent code.
- I did not re-download `ps` (37,025 rows) and did not independently re-run the `ps` period checks. I accept the ladder's printed numbers for Kepler-223. They match the Mills et al. 2016 / KOI values as I recall them from the literature.
- My F1 simulation of `delta` uses the injection model with each real host's errors. It is an estimate and is not drawn from the stored injection periods, which are not saved.

---

## 3. Required fixes

**FATAL**
- **F1 (limit).** Either (i) recompute eps as the probability that an injection ends up classed "unexplained after checks" (apply rungs 1–3 to injected systems, including `p_B`, m ≥ 4, independent-solution requirement, and the `delta < 1.5e-5` criterion), or (ii) state plainly that the limit counts the first stage only, and treat Kepler-223 ×2 and HD 110067 as detections of that stage (Poisson 95% upper limit for 2–3 events is 6.3–7.8 / Σeps). In either case drop "f < 1.9%" as a headline, and state that the d = 1e-4 limit cannot be turned into an "unexplained" limit under the frozen ladder. Also report that n = 3 systems can never be "unexplained" under the frozen ladder, so their eps must not enter the limit as defined.
- **F2 (release claims).** Remove or correct "Null B explains all three / common in the catalogues" (p_B ≈ 5e-4–2e-3). State the ladder classes (two "artefact", one "known origin") in the README. Remove the `referee/` reference and the "refereed" claim until the referee record is in the bundle, or add that record.

**NON-FATAL**
- N1. Replace the weak migration test (`p_B ≥ 0.01/N` or `delta ≥ 1.5e-5`) with a nested comparison against the best small-integer-ratio fit, or at least state that these three matches are the 3:2 / 4:3 resonances and add no evidence beyond them.
- N2. State in REPORT §1 that flagged runs have Z of 30–413 (i.e. not consistent with an exact sequence), and that the minimum Z over all runs is 1.1.
- N3. Mention the Monte-Carlo fragility of the HD 110067 sub-run flag (my p = 6.3e-6 against 8.6e-6) alongside Kepler-223, with the independent re-draws.
- N4. Fix the dedupe (add period-fingerprint matching, or state 4+ residual duplicates), and note one KOI/TOI overlap.
- N5. Report TOI/archive host-sample size next to eps (TOI n = 4: 5 hosts; KOI n = 6 and TOI n = 5, 6: synthetic). Use a host-level bootstrap for CIs.
- N6. Soften "commit order in git log" for the TOI injections, and push or tag the repository so the freeze timestamp is externally verifiable.
- N7. Remove `README.md.cuts`, the "lane/orchestrator" text in `LAUNCH_FACTS.md` and stale STATUS.md content, and fix the nonexistent `.gitignore` entries. Record the fresh-clone result or drop the sentence in REPORT §9.
- N8. Note the CC BY-SA 4.0 exception in `.zenodo.json` and `CITATION.cff`. Document the `data/raw` requirement (and `FETCH=1`) in README.
- N9. Qualify README's "1.5e-5" comparison (single-pair offset against multi-planet delta with measurement noise), and describe the dictionary as including terms far above 100.
- N10. Replace the "artefact" label for the TTV period-solution difference with a clearer name, or explain it in the README summary.

VERDICT: REVISE
