# Pre-registration: prospective PDB test of law v5 and of the derived constant c, live archive (Phase 24)

Written 25 December 2026, **before any candidate list was downloaded and before any structure in
the set defined below was measured**. Seed **20261225**.

## Honest statement of what this is

This is the **third** look at the same question. The two earlier attempts both came out
underpowered and are reported as **NOT EVALUABLE**, and they stay that way:

* **Phase 15** (`PREREGISTRATION_prospective_02Dec2026.md`): name filter (`CYCLIC`, `CYCLO`,
  `MACROCYC`, `LASSO`, `CYCLOTIDE`, `DEPSIPEPTIDE`), deposited after 1 January 2024, wwPDB AWS
  snapshot 20260101. 250 candidates, 7 qualifying structures. Criteria RP1-RP5 NOT EVALUABLE.
* **Phase 16** (`PREREGISTRATION_prospective_wide_02Dec2026.md`): geometry first, no name filter,
  same snapshot and window. 2,228 candidates, 45 qualifying chains, **16** after one per sequence.
  Criteria RW1-RW5 NOT EVALUABLE.

Phase 16 pre-registered that there would be no third attempt **at the same set**, on the reasoning
that the selection rule, and not the archive, had been the limit. That reasoning no longer applies
to a *later* archive: the question is now being asked of structures that did not exist in the
source phases 15 and 16 drew from. This document therefore registers a new test over a new,
disjoint time window, with the selection rule, the measurement protocol, the thresholds and the
minimum set size **copied unchanged** from Phase 16 so that nothing here can be tuned to the
answer. Phases 15 and 16 are not amended, not widened and not pooled into the pass/fail decision.

## Why the source is the live archive and not a newer snapshot

The wwPDB AWS mirror bucket `pdbsnapshots` (us-west-2) was listed on 25 December 2026. Its
snapshot prefixes end at `20260415`, and that prefix holds **only** `pub/pdb/validation_reports/`:
it serves neither `data/structures/` nor `derived_data/`. The newest snapshot carrying coordinates
and index files is **20260101**, which is the very snapshot phases 15 and 16 used. There is
therefore no newer snapshot to rerun against, and the only longer archive available is the live
one. This test uses the **live RCSB/wwPDB archive as served on 25 December 2026** through
`search.rcsb.org` (candidate list) and `files.rcsb.org` (coordinates). The snapshot actually used
is named in the result file and in any text reporting it.

## Set construction, fixed in advance

1. **Window.** Entries whose `rcsb_accession_info.initial_release_date` is on or after
   **1 January 2026**. Every such entry was released after the 20260101 snapshot was taken, so no
   structure in this set could have been seen by Phase 15 or Phase 16, and none could have
   influenced the law, which was fixed on 2 December 2026 from pre-2024 structures.
2. **Candidate narrowing, geometry-first in spirit, no name filter of any kind.** Within that
   window, keep every entry having at least one **protein** polymer entity whose
   `entity_poly.rcsb_sample_sequence_length` is between **8 and 60** residues. This is the same
   length window Phase 16 took from `pdb_seqres.txt.gz`; it is applied here through the search API
   only because the live archive publishes no equivalent flat file. Nothing is selected on name,
   title, keyword, ligand, method or resolution.
3. **Fetch** each candidate entry, PDB format (`.pdb.gz`) where it exists and mmCIF
   (`.cif.gz`) otherwise, stream it, extract CA coordinates and discard the file.
4. **Geometry rule, unchanged from Amendment 7 and Phase 16.** Keep a chain when it has 8 to 60 CA
   atoms, sequential CA-CA distances with min >= 2.7 A and max <= 4.0 A, and (first, last) CA
   distance <= 5.0 A. One chain per distinct deposited sequence across the whole set.
5. **Exclusions, by identifier, before measurement.** The original 9 (9CDT, 9CDU, 9HGC, 9HGD,
   9CDZ, 1SFI, 1JBL, 1NB1, 1K48), the 89 of the January 2024 population
   (`phase9_pdb_population.csv`), the 7 of Phase 15 and the 16 of Phase 16. In practice the window
   makes all of these impossible; the exclusion is applied anyway and the overlap reported as zero
   or as whatever it is.
6. **Nothing is excluded on the basis of its measured share.**
7. **Floor, unchanged at 20.** If fewer than **20** structures qualify, every criterion below is
   reported **NOT EVALUABLE**, the descriptive numbers are published as descriptive only, and the
   test stops. The selection rule will **not** be widened afterwards, the window will not be
   lengthened afterwards, and no descriptive result will be reported as a pass. There will be no
   fourth attempt at this question from this container.

Measurement protocol is Amendment 7's, unchanged, as executed by `phase15_prospective_pdb.py` and
`phase16_prospective_wide.py`: per structure, noise levels t = 0.3, 0.45, 0.6, 0.75, 0.9 with 64
draws each, radius of gyration as the noise scale, bond-only share by `phase7_multi_restraint.measure`
with 400 draws, v5 prediction by `phase7b_multi_restraint_v5.f5`, derived c and r by `geometry`.

## Pre-registered criteria

Thresholds are copied verbatim from Phase 16, so all of them are transfer tests of intervals fixed
before this window existed.

* **LP1.** v5 within 10% of the measured bond-only share for **>= 90%** of structures.
* **LP2.** Among rings of 10 or more residues, all-terms closure share below 0.2 for **>= 80%**.
* **LP3.** Derived c = sqrt(1 - rho) within **[1.05, 1.25]** for **>= 90%** of structures.
* **LP4.** Spearman correlation between v5 and the measured bond-only share **>= 0.80**.
* **LP5.** The identity of Phase 14 holds to **<= 1e-6** on every draw.
* **LP6 (independence, descriptive, no pass/fail).** Sequence clusters by the Phase 17 method,
  global Needleman-Wunsch identity (match +1, mismatch -1, gap -2) over the shorter sequence,
  **complete linkage at 0.70**, which replaced the unstable LCS/single-linkage method RW6 used.
  The cluster count is the effective sample size and is reported as such, for this set and pooled
  with the January 2024 population of 89 structures in 40 clusters. Every criterion above is also
  reported per cluster alongside per structure, whatever it shows.

## Known limits, stated before the run

Geometry alone cannot tell a true covalent head-to-tail cycle from a chain whose ends merely sit
within 5 A, so this set will include some non-covalent near-closures; that limitation is carried
over unfixed from Amendment 7 and Phase 16. CA-only, as before. Sequences shorter than 8 or longer
than 60 residues are out of scope. A release window of under one year is short, and the previous
two attempts suggest the yield of head-to-tail macrocycle chains per year of archive is low; if
this set is small again, that is a fact about the archive and not about the law, and it will be
said that way. Nothing here is a claim about design success.
