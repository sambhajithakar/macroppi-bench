# Pre-registration: one group identity, and which energy terms it absorbs (Phase 22)

Written 3 December 2026, **before the run**. Follows
`PREREGISTRATION_m_restraint_02Dec2026.md` (the m-restraint cross term p) and
`PREREGISTRATION_all_terms_02Dec2026.md` (the exact all-terms relation with e).

The paper currently carries two distinct geometric quantities: **q**, the nearest-neighbour
correlation of consecutive bond strains, appearing only as c = sqrt(1-q) on the bond side; and **p**,
the cross term over restraints that share an atom, appearing only on the restraint side. It also
carries exactly one calibrated number, **e\* = 0.0804**, needed when the angle and steric terms are
present and e has not been measured.

## The derivation being tested

**(A) q and p are the same quantity.** For any set G of pairwise two-body distance terms with signed
force magnitudes f_k and unit vectors u_k, the m-restraint algebra already in the paper gives

    ||g_G||^2 = 2 ( sum_{k in G} f_k^2 ) ( 1 + p_G ),
    p_G := ( sum_{k != l in G} gamma_{kl} f_k f_l (u_k . u_l) ) / ( 2 sum_k f_k^2 ),

with gamma_{kl} = sum_i c_{ik} c_{il}, zero unless the two terms share an atom. Apply this to the
sequential-bond group. Bonds (i, i+1) and (i+1, i+2) share exactly one atom, with
gamma = (+1)(-1) = -1, so

    **p_bond = - q, and c = sqrt(1-q) = sqrt(1 + p_bond).**

So q is not an independent quantity: it is the bond group's own cross term with a sign. If this is
an identity rather than a coincidence, the theory collapses from two expressions to one:

    **share = lambda_R sqrt( W_R^2 (1 + p_R) ) / ( lambda_R sqrt( W_R^2 (1 + p_R) )
                                                 + lambda_B sqrt( W_B^2 (1 + p_B) ) ),**

one group identity in which every result the paper reports (single restraint, m restraints, any
pairwise potential, the ring chain itself) is a special case, with no privileged role for the
sequential chain.

**(B) which terms this absorbs.** The expression needs only that each term in each group is a
pairwise two-body function of one interatomic distance. Two terms the paper currently places outside
the two-term identity qualify:

* the **steric** term, which is already a pairwise function of |x_i - x_j|;
* a **Urey-Bradley** bending term, a harmonic on the 1-3 distance |x_i - x_{i+2}|, which is the
  standard pairwise representation of backbone bending.

A **genuine angle term**, harmonic in the CA-CA-CA angle itself as this project's force field uses,
is three-body and does **not** qualify. The tested claim is therefore a statement about which force
fields are covered, not a claim that the angle term can be made to disappear: a force field with
Urey-Bradley bending is a different force field from one with an angle term, and the comparison
below reports how different.

## Pre-registered criteria

Seed 20261219. Synthetic rings and the 89 real macrocycles of `phase9_pdb_population.csv`. Each
criterion is pass/fail from a committed CSV. A fail is reported as a fail; nothing is retuned.

* **UB1 (group identity).** ||g_G||^2 against 2 (sum f_k^2)(1 + p_G) for arbitrary pairwise groups:
  sequential bonds, random pair sets of size 2 to 12 with and without shared atoms, and mixed
  potential forms within one group. n in {12, 16, 22, 30, 40}, sigma_x in {0, 0.1, 0.4, 1.6}.
  **Pass: >= 99.9% of draws with relative error <= 1e-10.**
* **UB2 (q = -p_bond).** The deposited definition of q from `phase14_parameterfree_c.geometry`
  against -p_bond computed by the group formula, per draw.
  **Pass: max absolute difference <= 1e-10 over all draws.** A fail means (A) is wrong and UB3 to
  UB6 are void.
* **UB3 (steric in closed form).** The project defines the share as one group's gradient norm over
  the **sum of the per-group norms**, so a pairwise term is absorbed by computing *its own* group
  norm in closed form, not by merging it into the bond group, which would redefine the share.
  Amendment written 3 December 2026 before the run, after reading `shares()` in
  `phase14_parameterfree_c.py`; UB3 and UB4 below are stated in those terms and the earlier wording
  of this bullet, which spoke of merging terms into one base group, is superseded.
  UB3: groups {bond, closure, steric}, angle off, every norm from the group identity, against the
  project's own measured share. **Pass: >= 99.9% of draws within 1e-6**, no calibrated constant.
* **UB4 (Urey-Bradley bending in closed form).** Groups {bond, closure, steric, Urey-Bradley}, the
  genuine angle term replaced by a harmonic on the 1-3 distance with b_UB = 2 b0 sin(theta0/2) and
  k_UB = k_angle / (b0 cos(theta0/2))^2, the small-displacement match to the angle stiffness, over
  the same cyclic 1-3 atom triples the angle term uses. Every one of the four norms in closed form.
  **Pass: >= 99.9% of draws within 1e-6**, with no calibrated constant and no e\*.
* **UB5 (the true angle term stays outside, reported as the boundary).** The same expression applied
  to a force field with the project's genuine three-body angle term.
  **Registered prediction: it fails, with residuals far above 1e-6.** If instead it holds, the
  report says the three-body exclusion was unnecessary and the paper's caveat is wrong. The residual
  distribution is reported either way.
* **UB6 (how different the two force fields are, reported not predicted).** The relative difference
  between the genuine angle gradient and the Urey-Bradley gradient on the same coordinates, and the
  difference in the resulting measured share. **No pass condition.** This is the honest price of UB4
  and is reported in full, including if it shows the two force fields differ enough that UB4 says
  little about the force field the paper actually uses.
* **UB7 (real coordinates).** UB2, UB3 and UB4 repeated on noised coordinates of the 89 real
  macrocycles, five noise levels, 40 draws each. **Pass: the same thresholds as UB2 to UB4.**

## What is not claimed

No claim that e\* can be dropped from the paper's own force field: UB4 covers force fields whose
bending is Urey-Bradley, and the paper's CA model uses an angle term. No claim of greater physical
realism for either form. No claim about design success and no guidance schedule: closure-aware
schedules failed in RS2 to RS4. Synthetic rings are simulations and are labelled as such.
