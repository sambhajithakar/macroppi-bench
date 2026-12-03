# Plan file, Phase 23: the restraint graph's Laplacian brackets the gradient share

**Written 3 December 2026, before the Phase 23 code existed.** Seed 20261220.
Criteria LG0 to LG9 below are fixed by this file. Each is recorded whichever way it lands.
This file supersedes nothing: Sections 2.6 and 5.1 of the manuscript are locked and are not
touched by this phase.

## Disclosure, up front

Before writing this file I checked the linear algebra below numerically on random graphs and
random vectors only, in a scratchpad script `laplacian_derivation.py`
(`||Cv||^2 = v^T (C^T C) v`, the spectra of the five named topologies, and the closed forms for
the path graph). No molecular code, no force field and no coordinate of any structure entered
that check. So what preceded the tests here is the theorem and the criteria, not the draws.
LG2 additionally re-tests the theorem against CSVs that already existed, namely
`phase19_m_restraint_identity.csv`; that is a check of a new theorem against old data and is
labelled as such, exactly as Phase 21's QB1 was.

## The theorem under test

Let G be a group of m pairwise two-body distance energy terms, term k acting between atoms
a_k and b_k with signed scalar force f_k along the unit vector u_k. Let C be the signed
incidence matrix of the **restraint graph** of G (atoms by terms, -1 at a_k, +1 at b_k), and
write v_k = f_k u_k. Then

    (1)  ||grad E_G||^2 = v^T (C^T C) v

and, with this project's convention ||grad E_G||^2 = 2 (sum_k f_k^2) (1 + p_G),

    (2)  1 + p_G = v^T (C^T C) v / (2 |v|^2),

so 1 + p_G is half a Rayleigh quotient of C^T C and

    (3)  sqrt(lam_min(C^T C)/2)  <=  c_G  <=  sqrt(lam_max(C^T C)/2),    c_G := sqrt(1 + p_G).

Because C^T C and C C^T share their nonzero spectrum, those eigenvalues are the nonzero
eigenvalues of the restraint graph's **Laplacian** L_G = C C^T. Two consequences are used:

    (4)  lam_max(L_G) <= max over terms (a,b) of (d_a + d_b),   d_a = number of terms at atom a,
         hence  c_G <= sqrt( max(d_a + d_b) / 2 ),

a bound that needs no eigenvalue computation at all, and

    (5)  if the restraint graph contains a cycle then C^T C is singular, lam_min = 0, and the
         lower end of (3) is trivial. The lower end is informative only for a forest.

Named corollaries, to be checked rather than assumed:

| topology | nonzero Laplacian spectrum | bracket on c_G |
|:--|:--|:--|
| path P_n, the n-1 sequential bonds of an n-residue chain | 4 sin^2(k pi / 2n), k = 1..n-1 | sqrt(2) sin(pi/2n) to sqrt(2) cos(pi/2n) |
| perfect matching, m restraints, no shared atoms | 2, with multiplicity m | exactly 1 |
| star K_{1,m}, m restraints at one anchor | 1 (m-1 times) and m+1 | 1/sqrt(2) to sqrt((m+1)/2) |
| cycle C_n, the ring with its closure bond | 4 sin^2(k pi / n) | 0 to sqrt(2) for even n |

The path row is the bound already in Section 2.8. If the theorem is right, Section 2.8 is the
degree-two forest case of (3), and the constant sqrt(2) in "r > sqrt(2) guarantees dominance" is
the square root of the largest number of sequential bonds meeting at one atom, by (4).

## What would make this worth reporting, and what would sink it

It is worth reporting if (3) holds per draw for restraint topologies the paper has not used,
if it reproduces Section 2.8 exactly, and if the matching case removes the one measured quantity
left in the m-restraint law. It is sunk if (3) is violated on any single draw, if it fails to
reproduce Section 2.8, or if LG5 fails, because then the generalisation is not a generalisation.

## Criteria

Every bound is tested **per draw, never on a cell mean**. Tolerances are absolute unless stated.

**LG0, gate.** The generic pairwise gradient of `phase22_group_identity.group_norm` reproduces
this project's own bond and steric gradients to 1e-10 on every size tested. If LG0 fails,
LG1 to LG9 are void and nothing is reported.

**LG1, the identity.** Equation (1) holds with worst relative error <= 1e-10 over every group
tested: sequential bonds, closure, steric, Urey-Bradley 1-3 pairs, random restraint sets of
sizes 2, 5 and 12, perfect matchings of sizes 2 to 6, stars of sizes 2 to 6, and double stars.
PASS or FAIL.

**LG2, the bracket.** Equation (3) holds for every group of LG1 on every draw, tolerance 1e-12
on each end. Zero violations required. Additionally re-checked against the 11,456 deposited draws
in `phase19_m_restraint_identity.csv`, whose restraint graphs are rebuilt from the recorded
n, m and shared columns and whose p is recorded: zero violations required there too. FAIL if one
draw violates either end.

**LG3, the degree bound.** Equation (4) holds on every draw of every group, zero violations.

**LG4, containment of Section 2.8.** For the sequential bond group, sqrt(lam_min/2) equals
sqrt(2) sin(pi/2n) and sqrt(lam_max/2) equals sqrt(2) cos(pi/2n) to 1e-12, for every ring size
tested. FAIL otherwise, and in that case the generalisation must not be described as containing
the existing theorem.

**LG5, prediction: a disjoint restraint set needs nothing measured.** For a perfect-matching
restraint group, p_G = 0 and c_G = 1 to 1e-12 on every draw, synthetic and on real macrocycle
coordinates. If it holds, then r_m = lambda W / (s_b sqrt(n-1)) exactly for disjoint restraints,
with the measured cross term p removed rather than estimated. Expected to hold: the deposited
`phase19` rows with shared = False record p = 0.000000 in all 5,696 of them, which is a
retrospective indication and is disclosed here as such. FAIL if any draw gives |c_G - 1| > 1e-10.

**LG6, prediction: shared anchors raise the threshold.** For star restraint groups with m = 1 to 6
at one anchor, (a) measured c_G lies inside [1/sqrt(2), sqrt((m+1)/2)] on every draw, and
(b) the per-m median of c_G is increasing in m, Spearman correlation >= 0.9 over the six values.
FAIL if any draw leaves the interval, or if the Spearman is below 0.9. If it holds, the dominance
threshold for a restraint set sharing one anchor grows about as sqrt(m), so adding restraints at
the same atom makes dominance **harder** per unit restraint force, which is the opposite of the
naive reading of the bicycle's larger share.

**LG7, pre-registered to fail.** The bracket is applied to the genuine three-body angle group,
with its restraint graph taken over the 1-3 pairs. Criterion: the angle group's measured
||grad E_angle|| / sqrt(2 sum f^2) falls **outside** that bracket on at least 1% of draws.
A pass here means the three-body exclusion is real, as Section 4.7 states. If instead it stays
inside on every draw, that is the finding and will be reported in those words, and the claim in
Section 4.7 will be re-examined rather than defended.

**LG8, slack, descriptive.** Per topology and per ring size: measured c_G divided by each end of
its bracket, on synthetic draws and on real macrocycle coordinates, the interval width, and the
fraction of groups whose lower end is trivial under (5). No pass or fail. Recorded whichever way
it lands, as Phase 21's QB6 was.

**LG9, scope: does the practical constant transfer off macrocycles?** Selection rule, fixed here:
from the same January 2024 wwPDB snapshot used by Phase 9, read `pdb_seqres`, and in ascending
PDB ID order take entries with exactly one protein chain of 60 to 200 residues that parse to a
contiguous C-alpha trace with every consecutive distance in 3.4 to 4.2 Angstrom and an end-to-end
distance above 12 Angstrom, so that the chain is **not** a macrocycle; keep the first 30 that
qualify. These are open chains, not rings, and no closure restraint is placed on them.
Criterion: the median of the measured c_bond over those chains, under the same noise protocol used
for the macrocycles, lies in 1.0 to 1.3, the window reported for macrocycles (synthetic average
1.1133, real 1.1751). FAIL if the median falls outside 1.0 to 1.3, and in that case the finding is
that the constant does not transfer, which is reported as such and would narrow the paper rather
than widen it. If the snapshot index or the coordinates cannot be fetched, LG9 is recorded
**NOT EVALUABLE** and no other data source is substituted. The 30-chain floor is fixed here and
will not be moved afterwards.

## What this phase may not do

- It may not touch Sections 2.6 or 5.1, which are locked and checked verbatim.
- It may not propose a guidance schedule derived from the bound. Closure-aware schedules were
  tested in RS2 to RS4 and were not supported.
- It may not claim priority for analysing a closure term. MacroGuide (arXiv:2602.14977) proved a
  closed-form theorem about its own closure guidance target first.
- It may not fold back the material deliberately cut from this paper.
- It may not report an effective sample size larger than the 40 sequence clusters where the
  89-macrocycle population is involved.
- If a criterion fails, the failure is reported and the criterion is not relaxed.

---

## Amendment 1 to LG9, written 3 December 2026 before the LG9 run

**What prompted it.** The selection rule above was applied to the January 2024 snapshot's
`pdb_seqres` and returned 25,313 qualifying entries, whose ascending PDB ID order begins
`101m, 102l, 102m, 103l, 103m, 104m, 105m, 106m, 107l, 107m`. Those are myoglobin and lysozyme
point mutants. Taking the first 30 in ID order would give 30 chains drawn from a handful of
distinct sequences, so the effective sample size would be far below 30 and the median would be a
statement about two proteins rather than about open chains. That is the same mistake the
89-macrocycle population already taught this project, where the honest figure is 40 sequence
clusters rather than 89 structures.

**What was seen before this amendment was written.** Only the sequence metadata in `pdb_seqres`:
PDB IDs, chain IDs, molecule types and chain lengths. **No coordinate was parsed, no noise draw
was taken and no value of c was computed** before this amendment was written. The LG9 code had
been written but not run.

**The change.** One chain per unique SEQRES sequence, keeping the lowest PDB ID in each sequence
group, and then the rule above unchanged: ascending PDB ID order, the first 30 that pass the
geometric filter. The floor of 30 is not moved and the 1.0 to 1.3 window is not moved.

**Both are reported.** The run reports the median c_bond under the amended rule and, separately,
under the rule exactly as first registered, so the effect of the amendment is visible rather than
asserted. If the two disagree about the 1.0 to 1.3 window, both numbers are reported and the
amended one is the criterion.

---

## Amendment 2, criterion LG10, written 3 December 2026 before the LG10 run

**Why it was added.** The compliance pass recorded that an editor can read this paper as being
about a C-alpha toy force field. The group identity of Section 2.7 covers any group of pairwise
two-body distance terms, and the two dominant nonbonded terms of a standard additive force field,
**Lennard-Jones and Coulomb, are exactly that**: each is a function of one interatomic distance
alone, acting between two atoms. So the identity should hold for them, on all-atom coordinates,
with nothing new derived. If it does, then in a standard additive force field the terms that fall
**outside** the identity are only the angle, dihedral, improper and CMAP terms, and the claim stops
being about a coarse-grained model. That is worth stating and worth checking rather than asserting.

**LG10.** On the all-atom heavy-atom coordinates of the deposited macrocycles, parsed from the same
January 2024 snapshot files, build three groups: the Lennard-Jones 12-6 group over all heavy-atom
pairs within 10 Angstrom, the Coulomb group over all heavy-atom pairs, and their union. Parameters
are arbitrary by design, because the identity is parameter-free: a single epsilon and sigma for
every pair, and partial charges drawn from a seeded normal distribution. Criteria, per draw and
never on a mean:

- (a) The identity holds for each of the three groups, worst relative error <= 1e-10.
- (b) The Laplacian bracket of LG2 holds for each of the three groups, zero violations at 1e-12.
- (c) **Pre-registered to fail:** applied to a genuine three-body or four-body term the identity
  must fail. This is already established for the angle term in Section 4.7 and is not re-run here;
  LG10 claims nothing about dihedrals, which are four-body and are stated as outside.

What LG10 does **not** establish, stated before the run so it is not claimed afterwards: it does
not validate the force field, it does not make the paper's own measured shares all-atom, and it
does not remove the C-alpha limitation from the measurements in Sections 4.1 to 4.6. It bears only
on which **functional forms** the identity covers. If it fails, the claim that the identity reaches
real nonbonded terms is withdrawn.

### Amendment 2a, written 3 December 2026 before the LG10 run

Two implementation points, fixed before running and recorded because they change what is computed.

1. **Pair-set size is capped.** The independent check of the cross term costs memory in m squared,
   so "all heavy-atom pairs" is replaced by **the 2,500 shortest heavy-atom pairs within 10 Angstrom
   for the Lennard-Jones group and the 1,200 shortest for the Coulomb group**, with the union group
   taking the Lennard-Jones pair set and the sum of both forces. The identity makes no reference to
   which pairs are in a group, so this changes nothing that LG10 claims; it keeps the two groups'
   restraint graphs different from each other, which is what the bracket is being tested on.
2. **The bracket is computed from the smaller side.** C^T C is m by m, while the Laplacian C C^T is
   atoms by atoms, and the two share their nonzero spectrum, so the eigenvalues are taken from the
   Laplacian and the zero eigenvalues of C^T C are restored by multiplicity. This is the same
   bracket, computed the cheap way, and it is asserted equal to the Phase 23 routine on small
   random graphs before LG10 is evaluated.
