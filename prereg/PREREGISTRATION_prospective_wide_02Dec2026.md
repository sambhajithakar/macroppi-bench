# Pre-registration: geometry-first prospective PDB test (Phase 16)

Written 2 December 2026, **after Phase 15 returned an underpowered set of 7 structures and before
any structure in the set defined below was measured**. This is not a widening of Phase 15: Phase 15
stands as reported, underpowered, and its criteria stay NOT EVALUABLE. This is a separate test with
a different, broader selection rule, pre-registered here in full before it runs.

## Why a second test

Phase 15 selected candidates by name (`CYCLIC`, `CYCLO`, ...). Of 250 named entries deposited after
1 January 2024, 239 had no chain passing the head-to-tail geometry rule: the names belong mostly to
large complexes containing a cyclic *ligand*, not a cyclic peptide *chain*. The name filter, not the
PDB, is what made the set small. Dropping it entirely and selecting on geometry alone removes that
bottleneck and removes a selection step that Amendment 7 listed as a limitation.

## Set construction, fixed in advance

1. Source: wwPDB AWS mirror snapshot **20260101**. Accession date strictly after 1 January 2024
   from `derived_data/index/entries.idx`, giving 22,517 entries.
2. From `pdb_seqres.txt.gz`, keep every entry having at least one **protein** chain of **8 to 60**
   residues: 2,228 entries, 8,149 such chains. **No name filter of any kind.**
3. Fetch each of those 2,228 entries, PDB format where it exists and mmCIF otherwise, stream it,
   extract CA coordinates and discard the file.
4. Keep a chain when it passes the Amendment 7 geometry rule unchanged: 8 to 60 CA atoms,
   sequential CA-CA distances with min >= 2.7 A and max <= 4.0 A, and (first, last) CA distance
   <= 5.0 A. One chain per distinct SEQRES sequence across the whole set.
5. Exclude nothing on the basis of its measured share. The 89 of Amendment 7 and the original 9
   cannot appear, being pre-2024. The 7 structures of Phase 15 will appear; the overlap is reported.
6. **If fewer than 20 structures qualify, the criteria are again reported as NOT EVALUABLE.** There
   will be no third attempt at the same question.

Measurement protocol is Amendment 7's, unchanged, seed **20261215**.

## Pre-registered criteria

* **RW1.** v5 within 10% of the measured bond-only share for **>= 90%** of structures.
* **RW2.** Among rings of 10 or more residues, all-terms closure share below 0.2 for **>= 80%**.
* **RW3.** Derived c = sqrt(1 - rho) within **[1.05, 1.25] for >= 90%** of structures. The interval
  is from the 2024 set and is unchanged from Phase 15, so this is a transfer test.
* **RW4.** Spearman correlation between v5 and the measured bond-only share **>= 0.80**.
* **RW5.** The identity of Phase 14 holds to **<= 1e-6** on every draw.
* **RW6 (independence).** Sequence clusters at >= 70% LCS identity, single linkage, as Phase 15.
  The cluster count is the effective sample size and is reported as such, for this set and pooled
  with the 2024 set. Descriptive, no pass/fail, reported whatever it shows.

## Known limits, stated before the run

Geometry alone cannot tell a true covalent head-to-tail cycle from a chain whose ends merely sit
within 5 A, so this set will include some non-covalent near-closures; that is the same limitation
Amendment 7 carried and it is not fixed here. CA-only as before. Sequences shorter than 8 or longer
than 60 residues are out of scope. Nothing here is a claim about design success.
