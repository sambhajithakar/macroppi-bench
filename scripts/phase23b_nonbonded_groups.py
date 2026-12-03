#!/usr/bin/env python3
"""Phase 23b (criterion LG10): the identity on real nonbonded terms, all-atom.

Pre-registered in ../prereg/PREREGISTRATION_laplacian_bracket_03Dec2026.md, Amendment 2.
Seed 20261221. Real heavy-atom coordinates; force-field parameters are arbitrary by design,
because the identity is parameter-free. This says nothing about the force field's accuracy and
does not make the paper's measured shares all-atom: it bears only on functional form.

python3 phase23b_nonbonded_groups.py --pdb-dir DIR [--procs 4]
"""
import argparse, math, os, sys
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase22_group_identity import group_norm
from phase23_laplacian_bracket import lap_bracket

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
EPS, SIG, CUT = 0.2, 3.4, 10.0          # kcal/mol, Angstrom, Angstrom
COUL = 332.0637                          # kcal mol^-1 A e^-2
SEED = 20261221
TOL_ID, TOL_BR = 1e-10, 1e-12


def parse_heavy(path, chain):
    """Heavy-atom coordinates of one chain, altloc blank or A, first copy only."""
    xs, seen = [], False
    with open(path) as fh:
        for line in fh:
            rec = line[:6]
            if rec in ("TER   ", "ENDMDL"):
                if seen:
                    break
                continue
            if rec not in ("ATOM  ", "HETATM"):
                continue
            if line[21] != chain:
                continue
            if line[16] not in (" ", "A"):
                continue
            el = line[76:78].strip() or line[12:16].strip()[:1]
            if el.upper() in ("H", "D"):
                continue
            seen = True
            xs.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.asarray(xs, dtype=float)


def lap_bracket_fast(pairs, tol=1e-9):
    """The LG2 bracket, taken from the Laplacian C C^T (atoms by atoms) rather than C^T C.

    The two share their nonzero spectrum; C^T C carries m - rank extra zeros, so lam_min is 0
    whenever the restraint graph has a cycle. Asserted equal to phase23.lap_bracket on small
    random graphs before LG10 is evaluated.
    """
    pairs = [tuple(p) for p in pairs]
    m = len(pairs)
    atoms = sorted({a for p in pairs for a in p})
    idx = {a: i for i, a in enumerate(atoms)}
    na = len(atoms)
    L = np.zeros((na, na))
    deg = np.zeros(na)
    for i, j in pairs:
        a, b = idx[i], idx[j]
        L[a, a] += 1.0
        L[b, b] += 1.0
        L[a, b] -= 1.0
        L[b, a] -= 1.0
        deg[a] += 1
        deg[b] += 1
    ev = np.linalg.eigvalsh(L)
    nz = ev[ev > tol]
    lam_max = float(nz.max()) if len(nz) else 0.0
    lam_min = 0.0 if m > len(nz) else float(nz.min())
    dmax = max(deg[idx[i]] + deg[idx[j]] for i, j in pairs)
    return lam_min, lam_max, float(dmax)


def check_fast_agrees():
    rng = np.random.default_rng(SEED)
    worst = 0.0
    for _ in range(40):
        na = int(rng.integers(5, 14))
        m = int(rng.integers(2, 2 * na))
        pl = set()
        while len(pl) < m:
            i, j = sorted(int(v) for v in rng.choice(na, 2, replace=False))
            pl.add((i, j))
        pr = sorted(pl)
        a = lap_bracket(pr)
        b = lap_bracket_fast(pr)
        worst = max(worst, max(abs(a[k] - b[k]) for k in range(3)))
    return worst


def f_lj(d):
    """dE/dd for 12-6 Lennard-Jones, one epsilon and sigma for every pair."""
    sr = SIG / np.maximum(d, 1e-9)
    return 24.0 * EPS * (sr ** 6 - 2.0 * sr ** 12) / np.maximum(d, 1e-9)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb-dir", required=True)
    ap.add_argument("--procs", type=int, default=4)
    o = ap.parse_args()
    print("=" * 78)
    print("Phase 23b  LG10: the identity on real nonbonded terms, all-atom heavy atoms")
    print(f"           seed {SEED}; parameters arbitrary by design (eps {EPS}, sigma {SIG}, "
          f"LJ cutoff {CUT} A)")
    print("=" * 78)

    agree = check_fast_agrees()
    print(f"gate: Laplacian-side bracket vs the Phase 23 routine on 40 random graphs, "
          f"worst difference {agree:.2e} -> {'PASS' if agree <= 1e-9 else 'FAIL (LG10 void)'}")
    if agree > 1e-9:
        return

    ref = pd.read_csv(os.path.join(OUT, "phase9_pdb_population.csv"))
    rng = np.random.default_rng(SEED)
    rows = []
    for rec in ref.itertuples():
        path = os.path.join(o.pdb_dir, f"{rec.pdb}.ent")
        if not os.path.exists(path):
            continue
        x0 = parse_heavy(path, rec.chain)
        if len(x0) < 20:
            continue
        q = rng.normal(scale=0.4, size=len(x0))

        rg = float(np.sqrt(((x0 - x0.mean(0)) ** 2).sum(1).mean()))
        for t in (0.0, 0.3, 0.6):
            x = x0 + rng.normal(scale=t * rg / 10.0, size=x0.shape) if t else x0
            dm = np.linalg.norm(x[:, None, :] - x[None, :, :], axis=2)
            iu = np.triu_indices(len(x), k=1)
            order = np.argsort(dm[iu])
            near = [(int(iu[0][k]), int(iu[1][k])) for k in order if dm[iu][k] <= CUT]
            lj_pairs = near[:2500]
            co_pairs = near[:1200]
            qq = {p: q[p[0]] * q[p[1]] for p in lj_pairs}

            def f_coulomb(d, pairs):
                prod = np.array([qq[p] for p in pairs])
                return -COUL * prod / np.maximum(d, 1e-9) ** 2

            groups = [("lj", lj_pairs, None),
                      ("coulomb", co_pairs, None),
                      ("lj_plus_coulomb", lj_pairs, None)]
            for label, pairs, fn in groups:
                if len(pairs) < 2:
                    continue
                if label == "lj":
                    fn = (lambda d: f_lj(d))
                elif label == "coulomb":
                    fn = (lambda d, _p=pairs: f_coulomb(d, _p))
                elif label == "lj_plus_coulomb":
                    fn = (lambda d, _p=pairs: f_lj(d) + f_coulomb(d, _p))
                nrm, sf2, p, g = group_norm(x, pairs, fn)
                direct = float(np.linalg.norm(g))
                rel = abs(nrm - direct) / max(direct, 1e-12)
                lo_l, hi_l, dmax = lap_bracket_fast(pairs)
                c = math.sqrt(max(1.0 + p, 0.0))
                lo, hi = math.sqrt(lo_l / 2.0), math.sqrt(hi_l / 2.0)
                rows.append(dict(pdb=rec.pdb, chain=rec.chain, atoms=len(x), t=t, group=label,
                                 m=len(pairs), p=p, c=c, lo=lo, hi=hi,
                                 deg_bound=math.sqrt(dmax / 2.0), id_rel=rel,
                                 viol_lo=max(lo - c, 0.0), viol_hi=max(c - hi, 0.0),
                                 viol_deg=max(c - math.sqrt(dmax / 2.0), 0.0)))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "phase23b_nonbonded_groups.csv"), index=False)
    print(f"\n{df.pdb.nunique()} structures, {df.atoms.min()} to {df.atoms.max()} heavy atoms, "
          f"{len(df)} group-draws, largest group {df.m.max()} pairs")
    w = float(df.id_rel.max())
    print(f"\nLG10(a) identity, worst relative error {w:.2e}, threshold {TOL_ID:g} "
          f"-> {'PASS' if w <= TOL_ID else 'FAIL'}")
    v = int(((df.viol_lo > TOL_BR) | (df.viol_hi > TOL_BR)).sum())
    print(f"LG10(b) Laplacian bracket, violations {v} of {len(df)} "
          f"-> {'PASS' if v == 0 else 'FAIL'}")
    print(f"        degree-bound violations {int((df.viol_deg > TOL_BR).sum())}")
    print("\nper group:")
    print(df.groupby("group").agg(draws=("c", "size"), m_med=("m", "median"),
                                  c_med=("c", "median"), c_min=("c", "min"),
                                  c_max=("c", "max"), lo_med=("lo", "median"),
                                  hi_med=("hi", "median")).round(4).to_string())
    print("\nLG10(c) nothing is claimed here about angle, dihedral, improper or CMAP terms; "
          "they are many-body and stay outside the identity.")
    print("=" * 78)


if __name__ == "__main__":
    main()
