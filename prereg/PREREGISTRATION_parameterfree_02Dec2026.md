# Pre-registration: a parameter-free closure constant (Phase 14)

Written 2 December 2026, **before any of the runs below were executed**. Companion to
`PREREGISTRATION_theory_12Nov2026.md` (Amendments 1-11). Nothing in this file is a result.

## Background and the problem being attacked

Two laws are in hand.

* **v5** (Amendment 6): share = sqrt(2)*lambda*sqrt(sum_j (s*chi_j - b_j)^2) / (that + sqrt((3n-4)*E[(s*chi-b0)^2])),
  with nothing fitted. Tested on synthetic rings and 89 PDB macrocycles.
* **The regime law** (Amendments 10-11): with r = V / (s_b * sqrt(n-1)), share = r / (r + c),
  where **c = 1.10 was fitted by least squares on n = 16 only**. This single fitted constant is
  the reason the regime law cannot be called parameter-free, and it is the target here.

V = | ||x_{n-1} - x_0|| - b0 | is the closure violation, s_b = rms of (bond length - b0) over the
n-1 sequential bonds, n the number of CA atoms.

## The derivation being tested (D1)

For the energy used throughout Amendments 10-11 (`EnergyParams(k_angle=0, k_steric=0)`, so the
gradient has exactly two terms, `bond` over the n-1 sequential bonds and `closure` over the one
ring-closing bond, both harmonic with the same k and b0):

Write delta_j = ||x_{j+1} - x_j|| - b0 for the sequential bonds, u_j for their unit vectors, and
theta_i for the angle between consecutive bond vectors at interior atom i.

The closure gradient touches two atoms with equal and opposite force of magnitude 2k*V, so

    ||g_closure|| = 2k * V * sqrt(2).

The bond gradient at atom i is 2k*(delta_{i-1} u_{i-1} - delta_i u_i), so

    ||g_bond||^2 = 4k^2 * ( 2*sum_j delta_j^2 - 2*sum_i delta_{i-1} delta_i cos(theta_i) )
                 = 8k^2 * sum_j delta_j^2 * (1 - rho),
    rho := sum_{i interior} delta_{i-1} delta_i cos(theta_i) / sum_j delta_j^2.

Since sum_j delta_j^2 = (n-1) s_b^2, dividing through gives

    **share = ||g_cl|| / (||g_cl|| + ||g_bond||) = r / (r + sqrt(1 - rho)),  i.e. c = sqrt(1 - rho).**

rho is read off the structure (bond-length deviations and consecutive bond angles). Nothing is
fitted. Two consequences are registered as predictions, not as results:

* **Sufficient condition.** Cauchy-Schwarz gives sum delta_{i-1} delta_i <= sum delta_j^2, and
  cos(theta) >= -1, so rho >= -1 and therefore c <= sqrt(2). Hence **r > sqrt(2) implies
  share > 0.5**, with no assumption about chemistry, force constant or noise level.
* **Necessary condition is conditional.** rho <= cos(theta_min) requires a bound on the CA-CA-CA
  pseudo-angle, so any "r below X cannot dominate" statement is conditional on that bound and must
  be written as conditional.

## Pre-registered criteria

Each is a pass/fail decided by a committed CSV. A fail is reported as a fail and not rescued.

* **RC1 (the identity).** Regenerate the Amendment 10 grid at a **new seed (20261213)** and extend
  it to ring sizes outside the fitted range: n in {8, 10, 12, 16, 20, 24, 32, 48, 64}, families
  closed ring and open chain, sigma_x in {0, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2}, 120 draws per
  cell. **Pass: >= 99.9% of draws have |share_measured - r/(r + sqrt(1-rho))| <= 1e-6.**
  Fail: the derivation above is wrong and is withdrawn.
* **RC2 (sufficient condition).** **Pass: no draw with r > sqrt(2) has share <= 0.5**, and at least
  50 draws have r > sqrt(2) so the test is not empty. If fewer than 50 such draws exist the test is
  reported as not evaluable.
* **RC3 (the fitted constant superseded, out of sample).** On the **held-out ring sizes only**
  (n in {8, 10, 20, 32, 48, 64}, closed-ring family, all sigma_x), compare the derived c = sqrt(1-rho)
  against the fitted c = 1.10 refitted nowhere, by mean absolute error in predicted share.
  **Pass: derived MAE <= 0.2 * fitted MAE.** A pass means the fitted constant is superseded, not
  merely matched.
* **RC4 (real structures, nothing refitted).** On the 89 PDB macrocycles of Amendment 7, under the
  same bond-only energy and the same 400 draws, **pass: >= 95% of structures have
  |share_measured - r/(r+sqrt(1-rho))| <= 0.02**. This is the out-of-sample test that matters,
  because these are real coordinates and the law was never fitted to them.
* **RC5 (what the constant actually is).** The ensemble mean of sqrt(1-rho) over noised closed rings
  is reported whatever it comes out as, alongside 1.10. If it is not within 0.05 of 1.10 the report
  says the fitted value was ensemble-specific, and does not claim the two agree.
* **RC6 (honest scope: all terms on).** With angle and steric terms restored
  (`EnergyParams()` defaults), the identity cannot hold because two further terms enter the
  denominator. Registered prediction: the derived expression becomes an **upper bound** on the
  measured all-terms share. **Pass: >= 95% of draws have share_allterms <= r/(r+sqrt(1-rho)) + 0.01.**
  A fail means the quantity is not a bound and must not be presented as one.

## What is not claimed

No claim about CP-Composer's 0% success rate. No claim that any schedule improves design success.
No wet-lab claim. Synthetic rings and open chains are simulations and are labelled as such.

---

## Addendum, 2 December 2026, written before the run it describes

The novelty-audit thread reached the same identity independently (`NOVELTY_AUDIT_02Dec2026.md`
section 2) and added a claim this file did not make: the nearest-neighbour strain correlation q
tends to **-1/2** in the high-noise Gaussian limit, so **c -> sqrt(3/2) = 1.22474** from below,
which would be a tighter sufficient condition than the rigorous c <= sqrt(2) of RC2. That thread
labelled it a limit plus numerics, not a theorem, and said it needed pre-registering. Registered
here, tested at a **fresh seed 20261216** on draws not used in RC1 to RC6.

* **RC7 (tighter sufficient condition).** Over the same grid at the new seed plus the 88 real PDB
  macrocycles: **pass if no draw has c > sqrt(3/2)**, with at least 10,000 draws. A single
  exceedance fails it, and the bound is then reported as false rather than softened. Note in advance
  that RC2's c <= sqrt(2) is a theorem and stands either way; only the tighter constant is at stake.
* **RC8 (the -1/2 limit).** At the highest noise level of the grid, the mean of q over closed rings
  is **within 0.05 of -0.5**. A fail means the limit is approached more slowly than claimed and the
  sqrt(3/2) constant is asymptotic only.
* **RC9 (the empirical lower side).** The smallest c observed is reported whatever it is. No lower
  bound on c is claimed as a theorem; any "r below X cannot dominate" statement stays empirical,
  which is the side the refutation needs, and must say so.
