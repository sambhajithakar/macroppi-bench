#!/usr/bin/env python3
"""Phase 23: the restraint graph's Laplacian brackets the gradient share.

Pre-registered in ../prereg/PREREGISTRATION_laplacian_bracket_03Dec2026.md (LG0-LG9).
Seed 20261220. SIMULATION for the synthetic grid; real coordinates for the PDB parts.

For a group G of pairwise two-body distance terms with signed incidence matrix C and
v_k = f_k u_k,
    ||g_G||^2 = v^T (C^T C) v = 2 (sum f^2)(1 + p_G),
so with c_G = sqrt(1 + p_G),
    sqrt(lam_min(C^T C)/2) <= c_G <= sqrt(lam_max(C^T C)/2),
whose nonzero eigenvalues are those of the restraint graph's Laplacian, and
    c_G <= sqrt(max over terms (d_a + d_b) / 2).

python3 phase23_laplacian_bracket.py [--procs 4] [--pdb-dir DIR] [--chains-csv F]
"""
import argparse, math, os, sys
import numpy as np, pandas as pd
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase1_closure import (EnergyParams, Topology, synthetic_ring, noise, parse_ca,
                            _bond_energy_grad, _steric_energy_grad, _angle_energy_grad)
from phase22_group_identity import group_norm, f_bond, f_steric, f_ub, groups, B_UB, K_UB
from phase14_parameterfree_c import geometry

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
P = EnergyParams()
SIZES = (12, 16, 22, 30, 40)
SIGMAS = (0.0, 0.1, 0.4, 1.6)
DRAWS = 60
TOL_ID = 1e-10        # LG1
TOL_BR = 1e-12        # LG2, LG3, LG4
MSTARS = (1, 2, 3, 4, 5, 6)


# --------------------------------------------------------------- the graph side

def lap_bracket(pairs):
    """(lam_min, lam_max) of C^T C for a pairwise group, and the local degree bound on c.

    C^T C is m x m with 2 on the diagonal and the signed shared-atom pattern off it; its
    nonzero spectrum is that of the restraint graph's Laplacian C C^T. lam_min is 0 exactly
    when the restraint graph has a cycle, and the lower end is then trivial.
    """
    pairs = [tuple(p) for p in pairs]
    m = len(pairs)
    if m == 0:
        return 0.0, 0.0, 0.0
    atoms = sorted({a for p in pairs for a in p})
    idx = {a: i for i, a in enumerate(atoms)}
    C = np.zeros((len(atoms), m))
    for k, (i, j) in enumerate(pairs):
        C[idx[i], k] = -1.0
        C[idx[j], k] = +1.0
    ev = np.linalg.eigvalsh(C.T @ C)
    deg = np.zeros(len(atoms))
    for i, j in pairs:
        deg[idx[i]] += 1
        deg[idx[j]] += 1
    dmax = max(deg[idx[i]] + deg[idx[j]] for i, j in pairs)
    return float(max(ev[0], 0.0)), float(ev[-1]), float(dmax)


def spearman(a, b):
    """Spearman rho without scipy: Pearson on ranks, average ranks for ties."""
    def rank(v):
        v = np.asarray(v, dtype=float)
        order = np.argsort(v, kind="mergesort")
        r = np.empty(len(v), dtype=float)
        r[order] = np.arange(1, len(v) + 1, dtype=float)
        for u in np.unique(v):
            msk = v == u
            if msk.sum() > 1:
                r[msk] = r[msk].mean()
        return r
    ra, rb = rank(a), rank(b)
    ra -= ra.mean(); rb -= rb.mean()
    den = math.sqrt(float(ra @ ra) * float(rb @ rb))
    return float(ra @ rb / den) if den > 0 else float("nan")


def path_closed_form(n):
    """The Section 2.8 ends for the n-1 sequential bonds of an n-residue chain."""
    return math.sqrt(2.0) * math.sin(math.pi / (2 * n)), \
        math.sqrt(2.0) * math.cos(math.pi / (2 * n))


# --------------------------------------------------------------- group builders

def matching_pairs(n, m, rng):
    """m restraints, no two sharing an atom."""
    pairs, used, guard = [], set(), 0
    while len(pairs) < m and guard < 5000:
        guard += 1
        i, j = sorted(int(v) for v in rng.choice(n, size=2, replace=False))
        if i in used or j in used or abs(i - j) < 3:
            continue
        pairs.append((i, j))
        used |= {i, j}
    return pairs


def star_pairs(n, m, rng, anchor=0):
    """m restraints all meeting at one anchor atom."""
    pairs, used, guard = [], {anchor}, 0
    while len(pairs) < m and guard < 5000:
        guard += 1
        j = int(rng.integers(0, n))
        if j in used or abs(j - anchor) < 3:
            continue
        pairs.append(tuple(sorted((anchor, j))))
        used.add(j)
    return pairs


def double_star_pairs(n, m, rng):
    """The phase19 shared=True topology: closure pair plus leaves alternating at its two ends."""
    pairs, used, guard = [(n - 1, 0)], {0, n - 1}, 0
    while len(pairs) < m and guard < 5000:
        guard += 1
        anchor = 0 if len(pairs) % 2 else n - 1
        j = int(rng.integers(3, n - 3))
        if j in used or abs(j - anchor) < 3:
            continue
        pairs.append(tuple(sorted((anchor, j))))
        used.add(j)
    return pairs


def random_pairs(n, m, rng):
    pl, guard = set(), 0
    while len(pl) < m and guard < 5000:
        guard += 1
        i, j = sorted(int(v) for v in rng.choice(n, size=2, replace=False))
        if abs(i - j) >= 2:
            pl.add((i, j))
    return sorted(pl)


# --------------------------------------------------------------- one draw

def test_groups(x, n, rng):
    """[(label, pairs, force_fn)] for one configuration."""
    top, seq, clo, ster, ub = groups(n)
    gs = [("bond_path", seq, f_bond), ("closure", clo, f_bond),
          ("steric", ster, f_steric), ("ub_cycle", ub, f_ub)]
    for m in (2, 5, 12):
        gs.append((f"random_m{m}", random_pairs(n, m, rng), f_bond))
    for m in MSTARS:
        if m >= 2:
            gs.append((f"matching_m{m}", matching_pairs(n, m, rng), f_bond))
        gs.append((f"star_m{m}", star_pairs(n, m, rng), f_bond))
    for m in (3, 5):
        gs.append((f"doublestar_m{m}", double_star_pairs(n, m, rng), f_bond))
    return top, gs


def one(a):
    n, sx, seed, src = a
    rng = np.random.default_rng(seed)
    if isinstance(src, str):
        x = synthetic_ring(n, rng) + rng.normal(scale=sx, size=(n, 3))
        tag = "R"
    else:
        x = src
        n = len(x)
        tag = "PDB"
    top, gs = test_groups(x, n, rng)
    rows = []
    for label, pairs, force in gs:
        if len(pairs) == 0:
            continue
        nrm, sf2, p, g = group_norm(x, pairs, force)
        direct = float(np.linalg.norm(g))
        rel = abs(nrm - direct) / max(direct, 1e-12)
        lo_l, hi_l, dmax = lap_bracket(pairs)
        c = math.sqrt(max(1.0 + p, 0.0))
        lo, hi = math.sqrt(lo_l / 2.0), math.sqrt(hi_l / 2.0)
        rows.append(dict(n=n, sigma_x=sx, src=tag, group=label, m=len(pairs),
                         sf2=sf2, p=p, c=c, lo=lo, hi=hi, deg_bound=math.sqrt(dmax / 2.0),
                         id_rel=rel,
                         viol_lo=max(lo - c, 0.0), viol_hi=max(c - hi, 0.0),
                         viol_deg=max(c - math.sqrt(dmax / 2.0), 0.0),
                         lower_trivial=int(lo_l <= 1e-12)))
    # LG4: the path ends against the closed form
    lo_l, hi_l, _ = lap_bracket([(k, k + 1) for k in range(n - 1)])
    cf_lo, cf_hi = path_closed_form(n)
    d4 = max(abs(math.sqrt(lo_l / 2.0) - cf_lo), abs(math.sqrt(hi_l / 2.0) - cf_hi))

    # LG7: the genuine three-body angle term against the 1-3 pair graph's bracket
    ub_pairs = [((i - 1) % n, (i + 1) % n) for i in range(n)]
    _, g_a = _angle_energy_grad(x, top.triples, P.k_angle, P.theta0)
    n_a = float(np.linalg.norm(g_a))
    d13 = np.linalg.norm(x[[j for _, j in ub_pairs]] - x[[i for i, _ in ub_pairs]], axis=1)
    sf2_a = float(np.sum(f_ub(d13) ** 2))
    c_a = n_a / math.sqrt(max(2.0 * sf2_a, 1e-30))
    lo_a, hi_a, _ = lap_bracket(ub_pairs)
    lo_a, hi_a = math.sqrt(lo_a / 2.0), math.sqrt(hi_a / 2.0)
    angle_outside = int(c_a < lo_a - 1e-12 or c_a > hi_a + 1e-12)

    return rows, dict(n=n, sigma_x=sx, src=tag, d_lg4=d4, c_angle=c_a,
                      lo_angle=lo_a, hi_angle=hi_a, angle_outside=angle_outside)


# --------------------------------------------------------------- main

def banner(t):
    print("\n" + "-" * 78 + f"\n{t}\n" + "-" * 78)


def report(df, mf, pdb_rows, o):
    # ---- LG1
    banner("LG1  the identity ||g||^2 = v^T (C^T C) v")
    w1 = float(df.id_rel.max())
    print(f"worst relative error over {len(df)} group-draws, {df.group.nunique()} topologies: "
          f"{w1:.2e}; threshold {TOL_ID:g} -> {'PASS' if w1 <= TOL_ID else 'FAIL'}")

    # ---- LG2
    banner("LG2  the bracket sqrt(lam_min/2) <= c <= sqrt(lam_max/2), per draw")
    v2 = int(((df.viol_lo > TOL_BR) | (df.viol_hi > TOL_BR)).sum())
    print(f"violations over {len(df)} group-draws: {v2}; "
          f"worst below {df.viol_lo.max():.2e}, worst above {df.viol_hi.max():.2e} "
          f"-> {'PASS' if v2 == 0 else 'FAIL'}")
    # retrospective on deposited phase19
    p19 = os.path.join(OUT, "phase19_m_restraint_identity.csv")
    if os.path.exists(p19):
        d19 = pd.read_csv(p19)
        bad = n_chk = 0
        cache = {}
        for rec in d19.itertuples():
            key = (int(rec.n), int(rec.m), bool(rec.shared))
            if key not in cache:
                rr = np.random.default_rng(20261220)
                pr = (double_star_pairs(int(rec.n), int(rec.m), rr) if rec.shared
                      else matching_pairs(int(rec.n), int(rec.m), rr))
                if len(pr) != int(rec.m):
                    cache[key] = None
                else:
                    lo_l, hi_l, _ = lap_bracket(pr)
                    cache[key] = (lo_l / 2.0 - 1.0, hi_l / 2.0 - 1.0)   # bracket on p
            if cache[key] is None:
                continue
            plo, phi = cache[key]
            n_chk += 1
            if rec.p < plo - 1e-9 or rec.p > phi + 1e-9:
                bad += 1
        print(f"deposited phase19 draws re-checked: {n_chk} of {len(d19)}, violations {bad} "
              f"-> {'PASS' if bad == 0 else 'FAIL'}")

    # ---- LG3
    banner("LG3  the local degree bound c <= sqrt(max(d_a+d_b)/2)")
    v3 = int((df.viol_deg > TOL_BR).sum())
    print(f"violations over {len(df)} group-draws: {v3}; worst excess {df.viol_deg.max():.2e} "
          f"-> {'PASS' if v3 == 0 else 'FAIL'}")

    # ---- LG4
    banner("LG4  the path ends equal the Section 2.8 closed form")
    w4 = float(mf.d_lg4.max())
    print(f"worst absolute difference over {len(mf)} configurations, sizes "
          f"{sorted(mf.n.unique())}: {w4:.2e}; threshold {TOL_BR:g} "
          f"-> {'PASS' if w4 <= TOL_BR else 'FAIL'}")

    # ---- LG5
    banner("LG5  prediction: a disjoint restraint set needs nothing measured")
    mm = df[df.group.str.startswith("matching_")]
    w5 = float((mm.c - 1.0).abs().max()) if len(mm) else float("nan")
    print(f"matching groups: {len(mm)} draws, worst |c - 1| = {w5:.2e}; "
          f"worst |p| = {mm.p.abs().max():.2e}; threshold 1e-10 "
          f"-> {'PASS' if len(mm) and w5 <= 1e-10 else 'FAIL'}")
    if len(pdb_rows):
        mr = pd.DataFrame(pdb_rows)
        mr = mr[mr.group.str.startswith("matching_")]
        print(f"  on real macrocycle coordinates: {len(mr)} draws, "
              f"worst |c - 1| = {(mr.c - 1.0).abs().max():.2e}")

    # ---- LG6
    banner("LG6  prediction: shared anchors raise the threshold")
    st = df[df.group.str.startswith("star_")].copy()
    st["mm"] = st.group.str.replace("star_m", "").astype(int)
    v6 = int(((st.viol_lo > TOL_BR) | (st.viol_hi > TOL_BR)).sum())
    med = st.groupby("mm").c.median()
    rho6 = spearman(med.index.values.astype(float), med.values) if len(med) > 2 else float("nan")
    print("per-m median c and the predicted interval:")
    for m in sorted(med.index):
        print(f"  m={m}  median c {med[m]:.4f}   predicted [{1/math.sqrt(2):.4f}, "
              f"{math.sqrt((m+1)/2):.4f}]")
    ok6 = v6 == 0 and rho6 >= 0.9
    print(f"interval violations {v6}; Spearman(m, median c) = {rho6:.4f}, threshold 0.9 "
          f"-> {'PASS' if ok6 else 'FAIL'}")

    # ---- LG7
    banner("LG7  pre-registered to fail: the genuine three-body angle term")
    fo = float(mf.angle_outside.mean())
    print(f"angle-term c outside the 1-3 graph bracket on {100*fo:.1f}% of "
          f"{len(mf)} configurations; threshold 1% "
          f"-> {'PASS (three-body exclusion real)' if fo >= 0.01 else 'FAIL (exclusion weaker than stated)'}")
    print(f"  c_angle range {mf.c_angle.min():.4f} to {mf.c_angle.max():.4f}; "
          f"bracket {mf.lo_angle.min():.4f} to {mf.hi_angle.max():.4f}")

    # ---- LG8
    banner("LG8  slack, descriptive, no pass or fail")
    sl = df[df.hi > 1e-12].copy()
    sl["to_hi"] = sl.c / sl.hi
    sl["to_lo"] = np.where(sl.lo > 1e-12, sl.c / sl.lo, np.nan)
    g = sl.groupby("group").agg(draws=("c", "size"), c_med=("c", "median"),
                                to_hi_med=("to_hi", "median"), to_lo_med=("to_lo", "median"),
                                trivial_lo=("lower_trivial", "mean"))
    print(g.round(4).to_string())
    g.to_csv(os.path.join(OUT, "phase23_slack_by_group.csv"))
    if len(pdb_rows):
        pr = pd.DataFrame(pdb_rows)
        pb = pr[pr.group == "bond_path"]
        print(f"\nreal macrocycles, bond path: {len(pb)} draws, median c {pb.c.median():.4f}, "
              f"median c/upper {(pb.c/pb.hi).median():.4f}, "
              f"median c/lower {(pb.c/pb.lo).median():.4f}")

    # ---- LG9
    banner("LG9  scope: does the practical constant transfer off macrocycles?")
    if not (o.chains_csv and o.pdb_dir):
        print("NOT EVALUABLE: the chain list or the snapshot coordinates were not supplied. "
              "No other data source substituted.")
    else:
        for spec in o.chains_csv.split(","):
            label, _, path_csv = spec.partition("=")
            if not path_csv:
                label, path_csv = "amended", label
            if not os.path.exists(path_csv):
                print(f"[{label}] NOT EVALUABLE: {path_csv} missing")
                continue
            ch = pd.read_csv(path_csv)
            rng9 = np.random.default_rng(20261220)
            cs, kept = [], []
            for rec in ch.itertuples():
                path = os.path.join(o.pdb_dir, f"{rec.pdb}.ent")
                if not os.path.exists(path):
                    continue
                try:
                    x0 = parse_ca(path, rec.chain)
                except Exception:
                    continue
                if not (60 <= len(x0) <= 200):
                    continue
                d = np.linalg.norm(x0[1:] - x0[:-1], axis=1)
                if not (d.min() >= 3.4 and d.max() <= 4.2):
                    continue
                if float(np.linalg.norm(x0[-1] - x0[0])) <= 12.0:
                    continue
                kept.append((rec.pdb, rec.chain, len(x0)))
                rg = float(np.sqrt(((x0 - x0.mean(0)) ** 2).sum(1).mean()))
                for t in (0.3, 0.6, 0.9):
                    for _ in range(8):
                        xt = noise(x0, t, rng9, scale=rg)
                        _, _, p, _ = group_norm(xt, [(k, k + 1) for k in range(len(xt) - 1)],
                                                f_bond)
                        cs.append(dict(rule=label, pdb=rec.pdb, chain=rec.chain, n=len(x0),
                                       t=t, c_bond=math.sqrt(max(1.0 + p, 0.0))))
                if len(kept) >= 30:
                    break
            c9 = pd.DataFrame(cs)
            print(f"\n[{label}] {len(kept)} qualifying chains, {len(c9)} draws, "
                  f"ids {[k[0] for k in kept[:6]]} ...")
            if len(kept) < 30:
                print(f"[{label}] NOT EVALUABLE: {len(kept)} chains, below the floor of 30 "
                      f"fixed in the plan file. The floor is not moved.")
            if len(c9):
                c9.to_csv(os.path.join(OUT, f"phase23_open_chain_c_{label}.csv"), index=False)
                medc = float(c9.c_bond.median())
                print(f"[{label}] residues {min(k[2] for k in kept)} to "
                      f"{max(k[2] for k in kept)}; median c_bond {medc:.4f}, "
                      f"IQR {c9.c_bond.quantile(.25):.4f} to {c9.c_bond.quantile(.75):.4f}, "
                      f"range {c9.c_bond.min():.4f} to {c9.c_bond.max():.4f}")
                if len(kept) >= 30:
                    print(f"[{label}] window 1.0 to 1.3 -> "
                          f"{'PASS' if 1.0 <= medc <= 1.3 else 'FAIL (the constant does not transfer)'}")

    print("\n" + "=" * 78)
    print(f"wrote phase23_laplacian_bracket.csv ({len(df)} group-draws), "
          f"phase23_angle_and_lg4.csv, phase23_slack_by_group.csv")
    print("=" * 78)




def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--pdb-dir", help="directory of <id>.ent files from the Jan 2024 snapshot")
    ap.add_argument("--chains-csv", help="LG9 chain list: pdb,chain columns")
    ap.add_argument("--from-csv", action="store_true",
                    help="reuse this run's own deposited CSVs instead of recomputing the grid")
    o = ap.parse_args()
    print("=" * 78)
    print("Phase 23  the restraint graph's Laplacian brackets the share")
    print("          prereg LG0-LG9, seed 20261220")
    print("=" * 78)

    # ---- LG0 gate
    rng = np.random.default_rng(20261220)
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
    gate = max(worst_b, worst_s)
    print(f"LG0  generic gradient vs project code: bond {worst_b:.2e}, steric {worst_s:.2e}; "
          f"threshold 1e-10 -> {'PASS' if gate <= 1e-10 else 'FAIL (LG1-LG9 void)'}")
    if gate > 1e-10:
        return

    if o.from_csv:
        df = pd.read_csv(os.path.join(OUT, "phase23_laplacian_bracket.csv"))
        mf = pd.read_csv(os.path.join(OUT, "phase23_angle_and_lg4.csv"))
        pdb_rows = df[df.src == "PDB"].to_dict("records")
        print(f"\nreusing deposited CSVs: {len(df)} group-draws, {len(mf)} configurations")
        return report(df, mf, pdb_rows, o)

    # ---- synthetic grid
    ss = np.random.SeedSequence(20261220)
    jobs = [(n, sx, int(ss.spawn(1)[0].generate_state(1)[0]), "R")
            for n in SIZES for sx in SIGMAS for _ in range(DRAWS)]
    with Pool(o.procs) as pool:
        res = pool.map(one, jobs, chunksize=8)

    # ---- real macrocycle coordinates
    pdb_rows, pdb_meta = [], []
    if o.pdb_dir:
        ref = pd.read_csv(os.path.join(OUT, "phase9_pdb_population.csv"))
        rngp = np.random.default_rng(20261220)
        pj = []
        for rec in ref.itertuples():
            path = os.path.join(o.pdb_dir, f"{rec.pdb}.ent")
            if not os.path.exists(path):
                continue
            try:
                x0 = parse_ca(path, rec.chain)
            except Exception:
                continue
            if len(x0) != int(rec.n):
                continue
            rg = float(np.sqrt(((x0 - x0.mean(0)) ** 2).sum(1).mean()))
            for t in (0.3, 0.6, 0.9):
                for _ in range(8):
                    pj.append((int(rec.n), t,
                               int(rngp.integers(1, 2 ** 31)),
                               noise(x0, t, rngp, scale=rg)))
        if pj:
            with Pool(o.procs) as pool:
                pres = pool.map(one, pj, chunksize=4)
            for r, mm in pres:
                pdb_rows += r
                pdb_meta.append(mm)
            print(f"\nreal macrocycle coordinates: {len(pj)} draws from "
                  f"{len({tuple(p[3][0]) for p in pj})} structures")

    rows, meta = [], []
    for r, mm in res:
        rows += r
        meta.append(mm)
    df = pd.DataFrame(rows + pdb_rows)
    mf = pd.DataFrame(meta + pdb_meta)
    df.to_csv(os.path.join(OUT, "phase23_laplacian_bracket.csv"), index=False)
    mf.to_csv(os.path.join(OUT, "phase23_angle_and_lg4.csv"), index=False)

    return report(df, mf, pdb_rows, o)


if __name__ == "__main__":
    main()
