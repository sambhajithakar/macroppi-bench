# Pre-registration: prospective PDB test (Phase 15)

Written 2 December 2026, **before the candidate list was built and before any structure was
measured**. Companion to `PREREGISTRATION_theory_12Nov2026.md` (Amendment 7 used a 1 January 2024
wwPDB mirror) and to `PREREGISTRATION_parameterfree_02Dec2026.md`.

## Why

Amendment 7 tested law v5 on 89 head-to-tail macrocycles from a **1 January 2024** mirror. Those
89 are not a held-out set in the strict sense: the law was developed while they were available.
A genuinely prospective set is the macrocycles **deposited after that mirror was cut**, which
could not have influenced the law. This is that test.

## Set construction, fixed in advance

1. Source: wwPDB AWS mirror snapshot **20260101**, `derived_data/index/entries.idx` for names and
   accession dates, `derived_data/pdb_seqres.txt.gz` for sequences, per-entry `.ent.gz` coordinates.
2. **Accession date strictly after 1 January 2024**, so every entry is new relative to the
   Amendment 7 mirror.
3. Name filter, applied to the COMPOUND and HEADER fields, case-insensitive, matching any of:
   `CYCLIC`, `CYCLO`, `MACROCYC`, `LASSO`, `CYCLOTIDE`, `DEPSIPEPTIDE`.
4. Geometry rule, identical to Amendment 7: CA-CA sequential distances with min >= 2.7 A and
   max <= 4.0 A, and the (first, last) CA distance <= 5.0 A.
5. Chain length 8 to 60 CA atoms. One chain per distinct SEQRES sequence. Any PDB ID already in
   the Amendment 7 set of 89, or in the original 9 structures, is excluded.
6. If fewer than 20 structures qualify, the test is **reported as underpowered** and its criteria
   are reported as not evaluable. It is not widened afterwards to reach a number.

Measurement protocol is Amendment 7's, unchanged: `EnergyParams()` all terms for the all-terms
share over 5 noise levels x 64 draws; `EnergyParams(k_angle=0, k_steric=0)` with 400 draws for the
bond-only share against v5. Seed 20261214.

## Pre-registered criteria

* **RP1 (v5 out of sample).** v5 within 10% of the measured bond-only share for **>= 90%** of the
  prospective structures. Amendment 7 got 84 of 89, 94%.
* **RP2 (the refutation, prospectively).** Among prospective rings of 10 or more residues, the
  all-terms closure share is below 0.2 for **>= 80%**. Amendment 7 got 74 of 74. A fail is reported
  as a fail; it would narrow the scope of the refutation, not void it.
* **RP3 (does the derived constant transfer).** The derived c = sqrt(1 - rho) lies in
  **[1.05, 1.25] for >= 90%** of prospective structures. That interval is taken from the range seen
  on the 89 (1.116 to 1.201, `phase14_pdb_identity.csv`) and widened; it is therefore a test of
  transfer, and the measured range is reported whatever it is.
* **RP4 (ranking).** Spearman correlation between v5 and the measured bond-only share **>= 0.80**.
  Amendment 7 got 0.961.
* **RP5 (independence correction, descriptive, no pass/fail).** The 89 are dominated by cyclotide
  and SFTI-1 families. For the 89, the prospective set, and the two pooled, report the statistics
  again after collapsing each sequence-similarity cluster (single-linkage at >= 70% identity over
  the shorter sequence, computed with our own code) to one member chosen as the shortest PDB ID.
  Whatever the cluster-level numbers are, they are reported beside the per-structure ones, and the
  paper quotes the cluster-level count as the effective sample size.

## What is not claimed

Nothing about design success rates, nothing about CP-Composer, no wet-lab claim. Name-based
selection may miss cyclic entries that do not say so in their title, and that limit is stated with
the result. CA-only geometry as before.
