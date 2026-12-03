# MacroPPI-Bench v1.7 — data and code for *Generative AI for Macrocyclic Peptides at Cancer and Other Interfaces: One Refuted Mechanism and One Inconclusive Filter Test*

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23370597.svg)](https://doi.org/10.5281/zenodo.23370597)

This archive contains everything needed to reproduce every number, table and figure in the
manuscript. It is pure Python 3 (NumPy, Matplotlib, pandas). No GPU, no force-field package and
no licensed software are required; the full set of analyses runs in minutes on a laptop CPU.

## Contents

```
data/
  tier1_designs.csv                   MacroPPI-Bench Tier 1 seed: 10 designs with
                                      published binding values, with provenance per row.
                                      (The 65 synthesised designs / 26 binders / 6 targets
                                      in the manuscript are tallied from the three source
                                      papers; per-design records exist for one campaign.)
  tier1_rfpeptides_per_design.csv      All 77 RFpeptides designs joined from the published
                                      Supporting Information to synthesis and binding
                                      outcome: four in-silico filter scores, synthesis
                                      status, censoring flag, screen and characterised
                                      binder flags, affinity, purity, sequence.
scripts/
  phase1_closure.py                   Experiment A — closure-share diagnostic on head-to-tail
                                      macrocycles, with the force-field scaling and
                                      term-removal sensitivity sweeps.
  phase1_sensitivity.py               Experiment A sensitivity table, regenerated (see below).
  phase1_chemistries.py               Experiment B — the same diagnostic for disulfide and
                                      bicycle topologies.
  extract_rfpeptides_si.py            Rebuilds tier1_rfpeptides_per_design.csv from the
                                      published Supporting Information PDF. Aborts if the
                                      extracted counts disagree with the counts the source
                                      paper states independently of its tables.
  phase2_retrospective.py             Experiment C — within-target pooled AUROC for the four
                                      published filters, stratified bootstrap and label
                                      permutation null.
  phase3_power.py                     Simulated power of the retrospective test (seed 20261027);
                                      writes results/phase3_power.csv. Simulation, not measured data.
  figure4_retrospective.py            Figure 3 of the manuscript.
  curate_chembl_macrocycles.py        Tier 2 harvester (not used for any manuscript result).
tests/
  test_phase1_gradients.py            Analytic-gradient checks for the Ca potential.
  test_classify.py                    Macrocycle classifier reference cases.
results/                              Every output file the manuscript cites, as generated.
figures/                              The three manuscript figures at 300 dpi.
```

## Reproducing the manuscript

```
# Section 4.1 — closure-share diagnostic, head-to-tail (downloads structures on first run)
python3 scripts/phase1_closure.py --out results --seed 0

# Section 4.2 — disulfide and bicycle topologies
python3 scripts/phase1_chemistries.py --pdb-dir <directory of .ent files> --out results

# Section 4.3 — published filters, bootstrap and permutation null
python3 scripts/phase2_retrospective.py --designs data/tier1_rfpeptides_per_design.csv \
    --outdir results --n-boot 10000 --n-perm 10000 --seed 20261013

# Figure 3
python3 scripts/figure4_retrospective.py --result results/experiment_c_retrospective.json \
    --designs data/tier1_rfpeptides_per_design.csv --out results/figure4_retrospective.png
```

`phase1_closure.py` downloads the structures it needs into `--cache` (default `pdb_cache/`); if
RCSB is unreachable, the same accessions can be fetched from the wwPDB AWS mirror and passed with
`--local-dir`. `phase1_chemistries.py` reads the disulfide structures (1SFI, 1JBL, 1NB1, 1K48)
from a directory of `.ent` files obtained the same way. Each script's docstring carries the
command line exactly as it was run.

All stochastic steps are seeded. Rerun on 27 Oct 2026 (NumPy 2.5.3, structures from the wwPDB AWS snapshot of 1 Jan 2026), `phase1_closure.py --seed 0 --samples 128`, `phase1_chemistries.py` and `phase2_retrospective.py` reproduce the deposited outputs byte for byte. The Experiment A sensitivity table (`results/experiment_a_sensitivity.csv`) was produced by an earlier script that was not deposited; `phase1_sensitivity.py` regenerates it (`results/experiment_a_sensitivity_rerun.csv`, agreeing within 0.002 in every condition).

`extract_rfpeptides_si.py` additionally requires the Supporting Information PDF of Rettie et al.,
*Nat. Chem. Biol.* (2025), which is not redistributed here — the script regenerates the joined
table from the publisher's or PubMed Central's copy.

## Structural data

Coordinates are taken from the wwPDB under accession codes 9CDT, 9CDU, 9CDV, 9HGC, 9HGD, 9CDZ,
1SFI, 1JBL, 1NB1 and 1K48, and are not redistributed here.

## Licence

Code is released under the MIT Licence (LICENSE-CODE). Data files curated by us — the two CSVs
and the result files — are released under CC BY 4.0 (LICENSE-DATA). Third-party data retain the
licences of their sources.

## Citing

Archived at https://doi.org/10.5281/zenodo.23370597 (concept DOI; always resolves to the
newest version). Machine-readable metadata is in CITATION.cff.

## Additions in v1.3 and v1.4 (13 Nov 2026): closure-share law, population test, identification bounds, latent test
All numbers in the accompanying manuscript's Sections 4.5 and 4.6 regenerate from these scripts and results; each experiment's rule was written to `docs/PREREGISTRATION_theory_12Nov2026.md` (Amendments 1 to 8) before it was run. This plan was not lodged in an external registry, so it is internally pre-specified only. Simulations are labelled as such.

| Script | What it does | Output (`results/`) | Seed |
|---|---|---|---|
| `phase4_theory.py`, `phase5_theory_v2_schedule.py` | Closure-share law v1, v2 (both failed their rules), open-chain share, closure-aware schedule (not supported) | `phase4_theory.csv`, `phase5_*.csv` | see script |
| `phase6_theory_v3.py` | Jensen-corrected law v3 on new ring sizes | `phase6_theory_v3.csv` | see script |
| `phase7_multi_restraint.py` | v4, multi-restraint law (failed its rules) | `phase7_multi_restraint.csv`, `phase7_real_descriptive.csv` | 20261205 |
| `phase7b_multi_restraint_v5.py` | v5, native-length correction, new sizes | `phase7b_multi_restraint_v5.csv` | 20261207 |
| `phase8_bounds.py` | Identification bounds for the 38 untested designs and decision-level utility | `phase8_bounds.csv`, `phase8_utility.csv` | 20261206 |
| `phase9_pdb_population.py` | 89 head-to-tail macrocycles from the 1 Jan 2024 wwPDB snapshot | `phase9_pdb_population.csv` | 20261208 |
| `phase10_latent_closure.py` | Closure share through the decoder of the published CP-Composer autoencoder (CPU); needs github.com/jdp22/CP-Composer_final (code and `checkpoints/autoencoder.pth`) and `torch_scatter_shim.py` | `phase10_latent_closure.csv` | 20261209 |
| `phase11_sampler_closure.py` | Closure share along reverse-diffusion trajectories of the published CP-Composer denoiser (energy guidance only, CPU, 60 trajectories); same third-party code and checkpoints (`checkpoints/version_325`) as phase10 | `phase11_sampler_closure.csv`, `phase11_sampler_steps.csv` | 20261210 |
| `figure5_law_bounds.py` | Figures 4 and 5 | `figures/figure4_law.*`, `figure5_bounds.*` | none |

`phase10_latent_closure.py` uses a third-party model that is not redistributed here; the autoencoder is the authors' published one and nothing was trained by us.

## Additions in v1.5 (2 Dec 2026): a parameter-free closure constant and its extensions

Sections 4.7 to 4.9 of the accompanying manuscript regenerate from these scripts and results. Each
experiment's rule was written to the pre-registration named in its row, in `prereg/`, before the run.
As for v1.3 and v1.4, this plan was not lodged in an external registry, so it is internally
pre-specified only. The synthetic grids are simulations and are labelled as such in each script's
docstring; the PDB parts use real coordinates.

| Script | What it does | Output (`results/`) | Pre-registration | Seed |
|---|---|---|---|---|
| `phase14_parameterfree_c.py` | Tests whether the regime law's fitted constant is derivable: `share = r / (r + sqrt(1 - rho))` with the constant read off the structure and nothing fitted, on a synthetic grid and on the PDB macrocycle population | `phase14_identity.csv`, `phase14_pdb_identity.csv` | `PREREGISTRATION_parameterfree_02Dec2026.md` (RC1-RC6) | 20261213 |
| `phase19_m_restraint_identity.py` | The same identity for m simultaneous restraints, and for a general pairwise potential with each harmonic force magnitude replaced by `abs(phi'(d))`; includes the closed-form `lambda*` check | `phase19_m_restraint_identity.csv`, `phase19_lam_star.csv` | `PREREGISTRATION_m_restraint_02Dec2026.md` (RM1-RM6) | 20261217, 20261218 |
| `phase20_all_terms.py` | How tight the two-term expression is as a bound once the angle and steric terms are on, and whether the all-terms share is itself closed form | `phase20_all_terms.csv`, `phase20_all_terms_pdb.csv` | `PREREGISTRATION_all_terms_02Dec2026.md` (RA1-RA5) | 20261219 |

```
python3 scripts/phase14_parameterfree_c.py [--procs 4] [--pdb-dir <directory of .ent files>]
python3 scripts/phase19_m_restraint_identity.py [--procs 4]
python3 scripts/phase20_all_terms.py [--procs 4] [--pdb-dir <directory of .ent files>]
```

`phase14_parameterfree_c.py` and `phase20_all_terms.py` take the same directory of `.ent` files as
the earlier phases and read the structure list from `results/phase9_pdb_population.csv`; without
`--pdb-dir` only the synthetic parts run. The three scripts import from `phase1_closure.py`,
`phase5_theory_v2_schedule.py` and each other, so they are run from `scripts/`.
## Additions in v1.6 (3 Dec 2026): the sharp bound on c, and one group identity

Two results that close gaps left open at v1.5. Each was pre-registered in `prereg/` before its run;
as before, the plan is internally pre-specified only and was not lodged in an external registry.
Synthetic grids are simulations and are labelled as such in each script's docstring.

| Script | What it does | Output (`results/`) | Pre-registration | Seed |
|---|---|---|---|---|
| `phase21_spectral_bound.py` | Proves and tests the sharp spectral bound on `q`: `q` is the Rayleigh quotient of the path-graph adjacency on the n-1 bonds, giving `-cos(pi/n) <= q <= cos(pi/n)` and so `sqrt(2) sin(pi/2n) <= c <= sqrt(2) cos(pi/2n)`, with the non-dominance side (`r < sqrt(2) sin(pi/2n)` implies `share < 1/2`) now proved rather than measured. Re-checks the v1.5 deposited draws against the bound as well as fresh ones | `phase21_deposited_bound.csv`, `phase21_fresh_bound.csv`, `phase21_extremes.csv`, `phase21_ascent.csv`, `phase21_slack_by_n.csv` | `PREREGISTRATION_q_spectral_bound_03Dec2026.md` (QB1-QB7) | 20261218 |
| `phase22_group_identity.py` | Shows the bond-side `q` and the restraint-side `p` are one quantity: for any group of pairwise two-body distance terms, `norm(g_G)^2 = 2 (sum_k f_k^2)(1 + p_G)`, and for the sequential-bond group `p_bond = -q`, so `c = sqrt(1-q) = sqrt(1+p_bond)`. Also measures which energy terms the identity absorbs | `phase22_group_identity.csv` | `PREREGISTRATION_group_identity_03Dec2026.md` (UB1-UB7) | 20261219 |

```
python3 scripts/phase21_spectral_bound.py [--procs 4]
python3 scripts/phase22_group_identity.py [--procs 4] [--pdb-dir <directory of .ent files>]
```

`phase21_spectral_bound.py` re-reads the deposited v1.5 result files from `results/` and does not
regenerate them. Both scripts import from `phase1_closure.py`, `phase5_theory_v2_schedule.py` and
`phase14_parameterfree_c.py`, so they are run from `scripts/`.

The earlier refutation of the candidate bound `c <= sqrt(3/2)` is recorded as RC7 in the addendum to
`prereg/PREREGISTRATION_parameterfree_02Dec2026.md`; `phase21` supersedes it with the proved bound.
## Additions in v1.7 (4 Dec 2026): the Laplacian bracket, and two scripts that should have been here earlier

| Script | What it does | Output (`results/`) | Pre-registration | Seed |
|---|---|---|---|---|
| `phase23_laplacian_bracket.py` | The restraint graph's Laplacian brackets the gradient share: with `C` the signed incidence matrix of the group, `norm(g_G)^2 = v^T (C^T C) v`, so `sqrt(lam_min/2) <= c_G <= sqrt(lam_max/2)` over the Laplacian's nonzero eigenvalues, together with the degree bound `c_G <= sqrt(max_terms (d_a + d_b)/2)` | `phase23_laplacian_bracket.csv`, `phase23_angle_and_lg4.csv`, `phase23_slack_by_group.csv`, `phase23_open_chain_c_amended.csv`, `phase23_open_chain_c_asregistered.csv` | `PREREGISTRATION_laplacian_bracket_03Dec2026.md` (LG0-LG9) | 20261220 |
| `phase23b_nonbonded_groups.py` | Criterion LG10: the same identity on real nonbonded terms, all-atom heavy-atom coordinates. Force-field parameters are arbitrary by design, since the identity is parameter-free; this bears on functional form only and does not make the paper's measured shares all-atom | `phase23b_nonbonded_groups.csv` | same file, Amendment 2 | 20261221 |

LG9 was amended before its run, and **both rules are reported**: `phase23_open_chain_c_amended.csv`
under the amended rule and `phase23_open_chain_c_asregistered.csv` under the rule exactly as first
registered, so the effect of the amendment is visible rather than hidden. The amendment and what had
been seen when it was written are recorded in the pre-registration itself.

### Two earlier scripts and their outputs, added here

`phase12_regime_law.py` and `phase13_sampler_regime.py` are named in the Methods of the theory
manuscript as the sources for the reduced form and its sampler test, but neither they nor their
outputs had been deposited in any release up to v1.6. They are added here, with
`phase12_regime_law.csv`, `phase12_regime_bins.csv`, `phase13_sampler_regime.csv` and
`phase13_sampler_regime_steps.csv`. Nothing about them is new work; this release is where they
become public. `phase13_sampler_regime.py` needs the same third-party CP-Composer code and
checkpoints as `phase11_sampler_closure.py`.

```
python3 scripts/phase23_laplacian_bracket.py [--procs 4] [--pdb-dir DIR] [--chains-csv F]
python3 scripts/phase23b_nonbonded_groups.py --pdb-dir DIR [--procs 4]
python3 scripts/phase12_regime_law.py
python3 scripts/phase13_sampler_regime.py
```