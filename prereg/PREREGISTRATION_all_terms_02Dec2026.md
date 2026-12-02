# Pre-registration: how tight is the all-terms bound (Phase 20)

Written 2 December 2026, **before the run**. Follows
`PREREGISTRATION_parameterfree_02Dec2026.md` (RC6 established only that the two-term expression is
an *upper* bound once angle and steric terms are present) and
`PREREGISTRATION_m_restraint_02Dec2026.md`. The paper's measured numbers live in the all-terms case,
so "upper bound" is the weakest remaining joint.

## The step being tested

Write A = ||g_restraint||, B = ||g_bond||, C = ||g_angle|| + ||g_steric||. The measured all-terms
share is A / (A + B + C) and the two-term identity gives share_2 = A / (A + B). Setting
**e := C / B**, one line of algebra gives

    **1 / share_all = 1 + (1 / share_2 - 1) (1 + e)**

so the all-terms share is **exact** once one further measurable scalar, e, is known. RC6's bound is
the special case e >= 0. The open question, and the only one that can fail, is whether e is
predictable without computing the angle and steric gradients, because if it is then the all-terms
case has a closed form too.

**Registered expectation about mechanism.** Bond strains grow with the noise level while angle
deviations are bounded by the geometry of a triple, so e should *fall* as noise rises and the bound
should be tightest at high noise and loosest at low noise. If instead e rises with noise the stated
mechanism is wrong and is withdrawn.

## Pre-registered criteria

Grid: n in {8, 10, 12, 16, 20, 24, 32, 48, 64}, closed rings, sigma_x in
{0, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2}, 120 draws per cell, seed 20261219. Plus the 88 real
macrocycles of Amendment 7 under Amendment 7's own noising protocol. Each is pass/fail from a
committed CSV; a null is reported as a null.

* **RA1 (the relation).** >= 99.9% of draws within 1e-6 of the measured all-terms share. A fail
  means the implementation, not the algebra, is wrong and everything below is void.
* **RA2 (how loose the bound is).** Report the median and 95th percentile of
  share_2 - share_all over the whole grid. Criterion: the bound is tight, meaning the gap is
  <= 0.02, for **>= 50%** of draws. **Registered prediction: this will FAIL** — the bound is
  expected to be loose, which is why the step is being taken. Either way the measured gap is
  reported.
* **RA3 (a closed form with one calibrated number).** Take the median e per ring size on
  n in {12, 16, 24} only, fit a single scalar e* as the median of those, and use it, **refitted
  nowhere else**, to predict share_all on the **held-out sizes** n in {8, 10, 20, 32, 48, 64}.
  **Pass: >= 90% of held-out draws within 0.02.** A pass gives the paper an all-terms formula; the
  report must then say plainly that e* is calibrated, unlike c, so the all-terms formula is not
  parameter-free even though the two-term identity is.
* **RA4 (the noise mechanism).** **Pass: mean e at the largest sigma_x is below 0.1, mean e is
  monotonically non-increasing over the top four noise levels, and the gap share_2 - share_all is
  <= 0.02 for >= 90% of draws at the largest sigma_x.** A fail withdraws the mechanism above.
* **RA5 (real structures, nothing refitted).** On the 88 real macrocycles, report e, and test the
  same e* from RA3 without refitting. **Pass: >= 90% of structures within 0.02.** A fail is reported
  as the formula not transferring to real coordinates, and the all-terms case stays a bound there.

## Limits restated, since they do not change

The identity requires terms that are **pairwise two-body functions of a distance**. **Angle terms
are three-body and stay outside it**; that is exactly why they are absorbed into the single measured
scalar e rather than derived. Nothing here claims anything about design success, and no guidance
schedule follows: closure-aware schedules failed in RS2 to RS4. Synthetic rings are simulations.
