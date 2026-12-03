# Pre-registration: a sharp spectral bound on q, and the non-dominance side of the theorem (Phase 21)

Written 3 December 2026, **before the run**. Follows
`PREREGISTRATION_parameterfree_02Dec2026.md`, which established
share = r / (r + sqrt(1-q)) as an exact identity with c = sqrt(1-q), and its addendum RC7, where the
candidate bound c <= sqrt(3/2) was **refuted** on 5,380 of 37,600 draws (max c = 1.34625). After
that refutation the paper's position was: c <= sqrt(2) is proved from q >= -1, no tighter bound is
known, and the no-dominance side (an r below which closure *cannot* dominate) is **empirical only**,
quoted as r < 0.6755 measured.

This pre-registration tests a derivation that replaces both of those gaps with a proof.

## The derivation being tested

Let the chain carry N = n-1 sequential bonds. Write delta_i for the signed strain of bond i and u_i
for its unit vector, and set **v_i := delta_i u_i in R^3**. By the definition of q already used
throughout (`phase14_parameterfree_c.geometry`),

    q = ( sum_{i=1}^{N-1} v_i . v_{i+1} ) / ( sum_{i=1}^{N} |v_i|^2 ).

The numerator is the quadratic form of the **path-graph adjacency matrix** A on N nodes, blockwise
over the three Cartesian components: sum_i v_i . v_{i+1} = (1/2) sum_{ij} A_{ij} v_i . v_j. So q is a
Rayleigh quotient of A/2, and q lies between its extreme eigenvalues. The spectrum of the path on N
nodes is 2 cos(k pi / (N+1)), k = 1..N, and N+1 = n, so

    **-cos(pi/n) <= q <= cos(pi/n)**,

and therefore, with 1 -+ cos(pi/n) = 2 sin^2(pi/2n) and 2 cos^2(pi/2n),

    **sqrt(2) sin(pi/2n) <= c <= sqrt(2) cos(pi/2n).**

Two consequences, both parameter-free and both about quantities already computable without sampling:

* **(Upper, dominance.)** r > sqrt(2) cos(pi/2n) implies share > 1/2. Strictly stronger than the
  paper's r > sqrt(2), though only slightly: the factor is 0.9808 at n = 8 and 0.9988 at n = 64.
* **(Lower, non-dominance.)** **r < sqrt(2) sin(pi/2n) implies share < 1/2**, and more generally
  share <= r / (r + sqrt(2) sin(pi/2n)) for every configuration. This side currently has no
  theorem at all in the paper, only the measured 0.6755.

**Sharpness.** Both endpoints are attained by configurations that exist, not merely by free vectors:
a collinear chain (every cos theta_i = 1) with bond strains delta_i proportional to sin(i pi / n)
attains q = +cos(pi/n), and the same chain with delta_i proportional to (-1)^i sin(i pi / n) attains
q = -cos(pi/n). Both are ordinary point sets in R^3 with prescribed bond lengths. If this holds, then
**no constant tighter than sqrt(2) cos(pi/2n) can bound c over chain configurations**, which settles
the question RC7 left open rather than leaving it to a larger sample.

The eigenvalue identity and the two attaining profiles were checked against random vectors as a
check on the algebra before this file was written; that is derivation, not the confirmatory run.
Everything below is the confirmatory run and is reported whichever way it lands.

## Pre-registered criteria

Seed 20261218 for new draws. Existing CSVs are re-used **as deposited**, with no new draws added to
them. Each criterion is pass/fail from a committed CSV. A fail is reported as a fail and nothing is
retuned.

* **QB1 (the bound holds, per draw).** Every draw in the deposited `phase14_identity.csv`,
  `phase18_tight_bound.csv`, `phase19_m_restraint_identity.csv`, `phase20_all_terms.csv`,
  `phase14_pdb_identity.csv` and `phase20_all_terms_pdb.csv` that carries q or c, tested
  individually, never on a cell mean: this is the error that lost the RC7 tail.
  **Pass: zero violations of sqrt(2) sin(pi/2n) <= c <= sqrt(2) cos(pi/2n) beyond 1e-9.**
  A single violation fails the criterion and the theorem is reported as refuted.
* **QB2 (fresh draws, including the extremes of the grid).** Fresh closed rings and open chains,
  n in {8, 10, 12, 16, 20, 24, 32, 48, 56, 64}, sigma_x in {0, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2,
  6.4, 12.8}, 100 draws per cell, seed 20261218, disjoint from Phases 14 and 18.
  **Pass: zero violations beyond 1e-9.**
* **QB3 (sharpness of the upper endpoint).** The collinear sine-profile chain, n in
  {5, 8, 12, 13, 20, 33, 64}. **Pass: measured q within 1e-12 of +cos(pi/n) at every n.**
* **QB4 (sharpness of the lower endpoint).** The alternating-sign sine profile.
  **Pass: measured q within 1e-12 of -cos(pi/n) at every n.**
* **QB5 (numerical search cannot beat the bound).** For each n in {8, 12, 20, 32}, 20 restarts of a
  local maximisation of q over free coordinates from random starts.
  **Pass: no run exceeds +cos(pi/n) + 1e-9, and the best run reaches at least 0.99 cos(pi/n)**, so
  the bound is shown to be approached and not merely respected.
* **QB6 (how loose the bound is on real rings, reported not predicted).** The slack
  c_measured / (sqrt(2) sin(pi/2n)) on the 89 real macrocycles and on the closed-ring draws, reported
  as a ratio by ring size. **No pass condition.** This is the honest cost of the theorem and it is
  reported in full whatever it is, including if the proved threshold turns out to be so far below the
  measured minimum that it is of no practical use.
* **QB7 (registered prediction about closed rings specifically).** The bound is sharp over chain
  configurations; closed rings are a strict subset. **Registered prediction: closed-ring draws stay
  strictly inside the bound at every n, with max c / (sqrt(2) cos(pi/2n)) below 0.98.** If closed
  rings reach the endpoint, the prediction failed and the sharpness statement must be reported as
  holding for chains and for closed rings alike.

## What is not claimed

Not a first analysis of a closure term: MacroGuide (arXiv:2602.14977) proves a closed-form theorem
about its own closure guidance target. The claim here is narrower and different in kind: a sharp
two-sided bound on the gradient-norm share's one geometric input.

No tighter bound is claimed **for closed rings**; the proof is over chain configurations, and the
closed-ring sub-range stays empirical, as QB6 and QB7 record. No guidance schedule follows from this
and none is proposed; closure-aware schedules failed in RS2 to RS4. Angle and steric terms are
outside the two-term identity as before, so the bound applies to the two-term share, and the
all-terms share follows only through the exact relation of Eq 9. Synthetic rings are simulations and
are labelled as such.
