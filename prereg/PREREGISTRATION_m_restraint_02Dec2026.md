# Pre-registration: the m-restraint and general-potential forms of the identity (Phase 19)

Written 2 December 2026, **before the run**. Follows
`PREREGISTRATION_parameterfree_02Dec2026.md`, which established, for one harmonic restraint and
harmonic sequential bonds, that share = r / (r + sqrt(1-q)) exactly with c = sqrt(1-q) measurable.
Theory v4 failed historically on exactly this m-restraint generalisation, which is why it is
pre-registered rather than asserted.

## The derivation being tested

**(A) m restraints.** Let restraint k act on atom pair (a_k, b_k) with violation V_k and unit
vector u_k, weight lambda shared. Writing c_{ik} = +1 if atom i is a_k, -1 if b_k, 0 otherwise,

    ||g_restraint||^2 = 4 k^2 lambda^2 sum_i || sum_k c_{ik} V_k u_k ||^2
                      = 8 k^2 lambda^2 (sum_k V_k^2) (1 + p),
    p := ( sum_{k != l} gamma_{kl} V_k V_l (u_k . u_l) ) / ( 2 sum_k V_k^2 ),
    gamma_{kl} := sum_i c_{ik} c_{il}   (zero unless restraints k and l share an atom).

So with W := sqrt(sum_k V_k^2),

    **share = r_m / (r_m + sqrt(1-q)),   r_m = lambda W sqrt(1+p) / (s_b sqrt(n-1)).**

For restraint sets with no shared atom, p = 0 and W is the plain root-sum-of-squares. The bicycle
and disulfide topologies the paper reports do share atoms, so p is the term that decides whether the
root-sum-of-squares form is enough.

**(B) general pairwise potentials.** Nothing above uses harmonicity. For any restraint potential
phi_k(d) and any sequential-bond potential psi_j(d), replacing each harmonic force magnitude 2k V by
the actual force magnitude |phi_k'(d_k)| and each 2k d_j by |psi_j'(d_j)| gives the same identity,
with q computed from the signed bond forces instead of the signed strains. The claim is therefore
that the identity is a statement about **pairwise two-body additivity**, not about harmonic springs.

## Pre-registered criteria

Seed 20261217. Synthetic rings, labelled simulation. Each is pass/fail from a committed CSV.
A fail is reported as a fail; nothing is tuned until it passes.

* **RM1 (m-restraint identity).** n in {12, 16, 22, 30, 40}, m in {1, 2, 3, 4, 5, 6}, both
  disjoint-atom and shared-atom restraint sets, 200 draws per cell.
  **Pass: >= 99.9% of draws within 1e-6** of the measured share.
* **RM2 (is p needed).** On shared-atom sets only, the naive form with p set to 0.
  **Registered prediction: it deviates by more than 0.01 on at least 20% of those draws.** If it
  deviates less, the report says p is negligible in practice and the plain root-sum-of-squares form
  suffices; either outcome is reported as found.
* **RM3 (general potentials).** Four restraint functional forms: harmonic k(d-b)^2; quartic
  k(d^2-b^2)^2, the squared ring term MacroGuide uses; flat-bottomed, zero within 1 A of b and
  harmonic outside; and linear k|d-b|. **Pass: >= 99.9% of draws within 1e-6** under the
  force-magnitude form of the identity.
* **RM4 (flat-bottom sanity).** When every restraint sits inside its flat region the measured share
  is exactly 0. **Pass: all such draws below 1e-12.**
* **RM5 (lambda* in closed form).** lambda* = sqrt(1-q) s_b sqrt(n-1) / (W sqrt(1+p)) against
  lambda* found by bisection on the measured share. **Pass: >= 95% of cells within 1%.**
* **RM6 (gradient code agreement).** The generic two-body gradient written for RM3 must agree with
  this project's existing `_bond_energy_grad` in the harmonic case to **<= 1e-10**, so RM1 to RM5
  are not testing a fresh untested implementation against itself. A fail voids RM3 to RM5.

## What is not claimed

No claim that any of this improves design success, and no guidance schedule follows from it:
closure-aware schedules failed in RS2 to RS4. Angle and steric terms are excluded from the two-term
identity by construction; with them present the expression is an upper bound (RC6), and that is
unchanged here. Synthetic rings are simulations.
