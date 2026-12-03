#!/usr/bin/env python3
"""Phase 22: one group identity, and which energy terms it absorbs.

Pre-registered in ../prereg/PREREGISTRATION_group_identity_03Dec2026.md (UB1-UB7).
Seed 20261219. SIMULATION for the synthetic grid; real coordinates for the PDB part.

For any group G of pairwise two-body distance terms with signed force magnitudes f_k and
unit vectors u_k,
    ||g_G||^2 = 2 (sum_k f_k^2) (1 + p_G),
    p_G = sum_{k!=l} gamma_kl f_k f_l (u_k . u_l) / (2 sum_k f_k^2),
and for the sequential-bond group p_bond = -q, so c = sqrt(1-q) = sqrt(1+p_bond).

python3 phase22_group_identity.py [--procs 4] [--pdb-dir DIR]
"""
import argparse, math, os, sys
import numpy as np, pandas as pd
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase1_closure import (EnergyParams, Topology, decomposed_gradient, synthetic_ring,
                            noise, parse_ca, _bond_energy_grad, _steric_energy_grad,
                            _angle_energy_grad)
from phase14_parameterfree_c import geometry

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
P = EnergyParams()
SIZES = (12, 16, 22, 30, 40)
SIGMAS = (0.0, 0.1, 0.4, 1.6)
DRAWS = 60
B_UB = 2.0 * P.b0 * math.sin(P.theta0 / 2.0)
K_UB = P.k_angle / (P.b0 * math.cos(P.theta0 / 2.0)) ** 2


# ----------------------------------------------------------------- generic pairwise group

def group_norm(x, pairs, force):
    """(||g||, sum f^2, p) for a pairwise group, p the shared-atom cross term.

    Vectorised: gamma = C^T C with C the signed incidence matrix, so
    ||g||^2 = sum_kl gamma_kl f_k f_l (u_k.u_l) = 2 sum f^2 (1 + p).
    """
    pairs = np.asarray(pairs, dtype=int)
    if len(pairs) == 0:
        return 0.0, 0.0, 0.0, np.zeros_like(x)
    i, j = pairs[:, 0], pairs[:, 1]
    dvec = x[j] - x[i]
    d = np.linalg.norm(dvec, axis=1)
    u = dvec / np.maximum(d, 1e-12)[:, None]
    f = force(d)
    m = len(pairs)
    C = np.zeros((len(x), m))
    C[i, np.arange(m)] = -1.0
    C[j, np.arange(m)] = +1.0
    g = C @ (f[:, None] * u)
    gam = C.T @ C
    G = (f[:, None] * u) @ (f[:, None] * u).T
    sf2 = float(np.sum(f ** 2))
    cross = float(np.sum(gam * G) - 2.0 * sf2)
    p = cross / (2.0 * sf2) if sf2 > 1e-30 else 0.0
    nrm = math.sqrt(max(2.0 * sf2 * (1.0 + p), 0.0))
    return nrm, sf2, p, g


def f_bond(d):
    return 2.0 * P.k_bond * (d - P.b0)


def f_steric(d):
    out = np.zeros_like(d)
    v = d < P.r_steric
    out[v] = -2.0 * P.k_steric * (P.r_steric - d[v])
    return out


def f_ub(d):
    return 2.0 * K_UB * (d - B_UB)


def groups(n):
    top = Topology(n)
    seq = [(k, k + 1) for k in range(n - 1)]
    clo = [(n - 1, 0)]
    ster = [tuple(p) for p in top.steric_pairs]
    ub = [((i - 1) % n, (i + 1) % n) for i in range(n)]
    return top, seq, clo, ster, ub


# ----------------------------------------------------------------- one draw

def one(a):
    n, sx, seed, src = a
    rng = np.random.default_rng(seed)
    if isinstance(src, str):
        x = synthetic_ring(n, rng) + rng.normal(scale=sx, size=(n, 3))
    else:
        x = src
        n = len(x)
    top, seq, clo, ster, ub = groups(n)

    # --- UB1: arbitrary pairwise groups, incl. mixed random sets
    worst_rel = 0.0
    rng2 = np.random.default_rng(seed + 7)
    test_groups = [seq, clo, ster]
    for msize in (2, 5, 12):
        pl = set()
        while len(pl) < msize:
            i2, j2 = sorted(int(v) for v in rng2.choice(n, size=2, replace=False))
            if abs(i2 - j2) >= 2:
                pl.add((i2, j2))
        test_groups.append(sorted(pl))
    for gp in test_groups:
        nrm, _, _, g = group_norm(x, gp, f_bond)
        direct = float(np.linalg.norm(g))
        worst_rel = max(worst_rel, abs(nrm - direct) / max(direct, 1e-12))

    # --- UB2: q = -p_bond
    _, _, p_bond, _ = group_norm(x, seq, f_bond)
    q = geometry(x)["rho"]
    d_q = abs(q + p_bond)

    # --- group norms in closed form
    n_bond, _, _, _ = group_norm(x, seq, f_bond)
    n_clo, _, _, _ = group_norm(x, clo, f_bond)
    n_ster, _, _, _ = group_norm(x, ster, f_steric)
    n_ub, _, _, _ = group_norm(x, ub, f_ub)

    # --- UB3: measured share with angle off, from the project's own code
    t = decomposed_gradient(x, top, None, EnergyParams(k_angle=0.0), lam_closure=1.0)
    nm = {k: float(np.linalg.norm(gg)) for k, (_, gg) in t.items()}
    meas3 = nm["closure"] / sum(nm.values())
    pred3 = n_clo / (n_clo + n_bond + n_ster)

    # --- UB4: the Urey-Bradley force field, measured directly
    _, g_b = _bond_energy_grad(x, np.array(seq)[:, 0], np.array(seq)[:, 1], P.k_bond, P.b0)
    _, g_c = _bond_energy_grad(x, np.array(clo)[:, 0], np.array(clo)[:, 1], P.k_bond, P.b0)
    _, g_s = _steric_energy_grad(x, top.steric_pairs, P.k_steric, P.r_steric)
    _, _, _, g_u = group_norm(x, ub, f_ub)
    den4 = sum(float(np.linalg.norm(v)) for v in (g_b, g_c, g_s, g_u))
    meas4 = float(np.linalg.norm(g_c)) / den4
    pred4 = n_clo / (n_clo + n_bond + n_ster + n_ub)

    # --- UB5: the genuine three-body angle term, pairwise formula applied to 1-3 pairs
    _, g_a = _angle_energy_grad(x, top.triples, P.k_angle, P.theta0)
    n_a_true = float(np.linalg.norm(g_a))
    n_a_pair, _, _, _ = group_norm(x, ub, f_ub)
    den5 = float(np.linalg.norm(g_b)) + float(np.linalg.norm(g_c)) + \
        float(np.linalg.norm(g_s)) + n_a_true
    meas5 = float(np.linalg.norm(g_c)) / den5
    pred5 = n_clo / (n_clo + n_bond + n_ster + n_a_pair)

    # --- UB6: how different the two force fields are
    rel_grad = float(np.linalg.norm(g_u - g_a) / max(n_a_true, 1e-12))

    return dict(n=n, sigma_x=sx, src=("R" if isinstance(src, str) else "PDB"),
                ub1_rel=worst_rel, d_q=d_q, q=q, p_bond=p_bond,
                meas3=meas3, pred3=pred3, res3=meas3 - pred3,
                meas4=meas4, pred4=pred4, res4=meas4 - pred4,
                meas5=meas5, pred5=pred5, res5=meas5 - pred5,
                n_angle_true=n_a_true, n_ub=n_ub, rel_grad_ub_vs_angle=rel_grad,
                share_gap_ub_vs_angle=meas4 - meas5)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--pdb-dir"); o = ap.parse_args()
    print("=" * 78)
    print("Phase 22  one group identity   (prereg UB1-UB7, seed 20261219)")
    print(f"          Urey-Bradley: b_UB = {B_UB:.4f} A, k_UB = {K_UB:.4f} kcal/mol/A^2")
    print("=" * 78)

    # UB0: the generic machinery must reproduce the project's own gradients first
    rng = np.random.default_rng(20261219)
    worst_b = worst_s = 0.0
    for n in SIZES:
        x = synthetic_ring(n, rng) + rng.normal(scale=0.5, size=(n, 3))
        top, seq, clo, ster, ub = groups(n)
        _, _, _, g1 = group_norm(x, seq, f_bond)
        _, g2 = _bond_energy_grad(x, np.array(seq)[:, 0], np.array(seq)[:, 1], P.k_bond, P.b0)
        worst_b = max(worst_b, float(np.abs(g1 - g2).max()))
        _, _, _, g3 = group_norm(x, ster, f_steric)
        _, g4 = _steric_energy_grad(x, top.steric_pairs, P.k_steric, P.r_steric)
        worst_s = max(worst_s, float(np.abs(g3 - g4).max()))
    print(f"UB0  generic gradient vs project code: bond {worst_b:.2e}, steric {worst_s:.2e}; "
          f"threshold 1e-10 -> {'PASS' if max(worst_b, worst_s) <= 1e-10 else 'FAIL (UB1-UB7 void)'}")
    if max(worst_b, worst_s) > 1e-10:
        return

    ss = np.random.SeedSequence(20261219)
    jobs = [(n, sx, int(ss.spawn(1)[0].generate_state(1)[0]), "R")
            for n in SIZES for sx in SIGMAS for _ in range(DRAWS)]
    with Pool(o.procs) as pool:
        df = pd.DataFrame(pool.map(one, jobs, chunksize=8))

    # UB7: real coordinates
    rows = []
    if o.pdb_dir:
        ref = pd.read_csv(os.path.join(OUT, "phase9_pdb_population.csv"))
        rngp = np.random.default_rng(20261219)
        pj = []
        for rec in ref.itertuples():
            p = os.path.join(o.pdb_dir, f"{rec.pdb}.ent")
            if not os.path.exists(p):
                p = os.path.join(o.pdb_dir, f"{str(rec.pdb).lower()}.ent")
            if not os.path.exists(p):
                continue
            try:
                x0 = parse_ca(p, rec.chain)
            except Exception:
                continue
            if len(x0) != int(rec.n):
                continue
            rg = float(np.sqrt(((x0 - x0.mean(0)) ** 2).sum(1).mean()))
            for t in (0.3, 0.45, 0.6, 0.75, 0.9):
                for d_ in range(8):
                    pj.append((len(x0), t, int(rngp.integers(1, 2**31)),
                               noise(x0, t, rngp, scale=rg)))
        with Pool(o.procs) as pool:
            rows = [r for r in pool.map(one, pj, chunksize=8) if r]
        print(f"     real coordinates: {len(rows)} draws from {len(pj)} jobs")
    allm = pd.concat([df, pd.DataFrame(rows)], ignore_index=True) if rows else df
    allm.round(12).to_csv(os.path.join(OUT, "phase22_group_identity.csv"), index=False)

    def report(tag, col, thr, frac, label):
        a = allm[col].abs()
        ok = float((a <= thr).mean())
        print(f"{tag}  {label}: max {a.max():.2e}, fraction within {thr:g} = {ok:.5f}  -> "
              f"{'PASS' if ok >= frac else 'FAIL'}")
        return ok >= frac

    report("UB1", "ub1_rel", 1e-10, 0.999, "group identity vs direct gradient norm, relative")
    print(f"UB2  q = -p_bond: max abs difference {allm.d_q.abs().max():.2e}  -> "
          f"{'PASS' if allm.d_q.abs().max() <= 1e-10 else 'FAIL (UB3-UB7 void)'}")
    report("UB3", "res3", 1e-6, 0.999, "steric in closed form, bond+closure+steric share")
    report("UB4", "res4", 1e-6, 0.999, "Urey-Bradley force field, all four norms in closed form")
    a5 = allm.res5.abs()
    print(f"UB5  genuine angle term, pairwise formula applied to it: max abs residual "
          f"{a5.max():.2e}, median {a5.median():.2e}; registered prediction was that this FAILS "
          f"(residual far above 1e-6) -> prediction "
          f"{'HELD' if a5.median() > 1e-6 else 'FAILED: three-body exclusion unnecessary'}")
    print(f"UB6  reported not predicted. Urey-Bradley vs genuine angle gradient, relative "
          f"difference: median {allm.rel_grad_ub_vs_angle.median():.4f}, "
          f"range {allm.rel_grad_ub_vs_angle.min():.4f} to "
          f"{allm.rel_grad_ub_vs_angle.max():.4f}")
    print(f"     resulting share difference: median "
          f"{allm.share_gap_ub_vs_angle.median():+.5f}, max abs "
          f"{allm.share_gap_ub_vs_angle.abs().max():.5f}")
    if rows:
        pdb = allm[allm.src == "PDB"]
        print(f"UB7  real coordinates, {len(pdb)} draws: max |q + p_bond| "
              f"{pdb.d_q.abs().max():.2e}, max |res3| {pdb.res3.abs().max():.2e}, "
              f"max |res4| {pdb.res4.abs().max():.2e}  -> "
              f"{'PASS' if max(pdb.d_q.abs().max(), pdb.res3.abs().max(), pdb.res4.abs().max()) <= 1e-6 else 'FAIL'}")
    else:
        print("UB7  real coordinates: NOT EVALUABLE, no --pdb-dir given")
    print("=" * 78)


if __name__ == "__main__":
    main()
