#!/usr/bin/env python3
"""Phase 21: the sharp spectral bound on q, and the non-dominance side of the theorem.

Pre-registered in ../prereg/PREREGISTRATION_q_spectral_bound_03Dec2026.md (QB1-QB7).
Seed 20261218 for fresh draws. QB1, QB6 and QB7 re-use deposited CSVs unchanged.

    q is the Rayleigh quotient of A/2, A the path-graph adjacency on n-1 bonds, so
        -cos(pi/n) <= q <= cos(pi/n),
        sqrt(2) sin(pi/2n) <= c = sqrt(1-q) <= sqrt(2) cos(pi/2n),
    and r < sqrt(2) sin(pi/2n) implies share < 1/2.

python3 phase21_spectral_bound.py [--procs 4]
"""
import argparse, math, os, sys
import numpy as np, pandas as pd
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase1_closure import synthetic_ring
from phase5_theory_v2_schedule import open_chain, B0
from phase14_parameterfree_c import geometry

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
SIGMAS = (0.0, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 6.4, 12.8)
SIZES = (8, 10, 12, 16, 20, 24, 32, 48, 56, 64)
DRAWS = 100
TOL = 1e-9


def c_lo(n):
    return math.sqrt(2.0) * math.sin(math.pi / (2.0 * n))


def c_hi(n):
    return math.sqrt(2.0) * math.cos(math.pi / (2.0 * n))


# ------------------------------------------------------------------ QB3/QB4 extremes

def collinear_chain(n, alternating):
    """n atoms on a line, bond strains following +-sin(i pi / n).

    Every consecutive pair of bond unit vectors is parallel, so cos(theta) = 1 and q is
    the pure strain correlation. The sine profile is the Perron vector of the path graph.
    """
    i = np.arange(1, n)                      # n-1 bonds
    delta = np.sin(i * np.pi / n)
    if alternating:
        delta = delta * ((-1.0) ** i)
    lengths = B0 + delta
    x = np.zeros((n, 3))
    x[1:, 2] = np.cumsum(lengths)
    return x


# ------------------------------------------------------------------ QB5 ascent

def q_of(x):
    return geometry(x)["rho"]


def ascend_q(n, seed, iters=400, step=0.05):
    """Plain numerical-gradient ascent on q over free coordinates. No scipy here."""
    rng = np.random.default_rng(seed)
    x = synthetic_ring(n, rng) + rng.normal(scale=0.6, size=(n, 3))
    best = q_of(x)
    h = 1e-5
    for it in range(iters):
        g = np.zeros_like(x)
        base = q_of(x)
        for a in range(n):
            for b in range(3):
                xp = x.copy(); xp[a, b] += h
                g[a, b] = (q_of(xp) - base) / h
        gn = np.linalg.norm(g)
        if gn < 1e-12:
            break
        trial = x + (step / gn) * g * max(1.0, np.linalg.norm(x))
        qt = q_of(trial)
        if qt > base:
            x, best = trial, qt
        else:
            step *= 0.5
            if step < 1e-8:
                break
    return float(best)


# ------------------------------------------------------------------ QB2 fresh draws

def one(a):
    fam, n, sx, seed = a
    rng = np.random.default_rng(seed)
    x = (synthetic_ring(n, rng) if fam == "R" else open_chain(n, rng)) + rng.normal(scale=sx, size=(n, 3))
    g = geometry(x)
    c = g["c_derived"]
    return dict(fam=fam, n=n, sigma_x=sx, q=g["rho"], c=c, r=g["r"],
                c_lo=c_lo(n), c_hi=c_hi(n),
                viol=bool(c < c_lo(n) - TOL or c > c_hi(n) + TOL),
                frac_hi=c / c_hi(n), slack_lo=c / c_lo(n))


# ------------------------------------------------------------------ QB1 deposited CSVs

DEPOSITED = [
    ("phase14_identity.csv", "c_derived", "rho", "fam"),
    ("phase18_tight_bound.csv", "c_derived", "rho", "fam"),
    ("phase19_m_restraint_identity.csv", "c", "q", None),
    ("phase20_all_terms.csv", "c_derived", None, None),
    ("phase14_pdb_identity.csv", "c_derived", None, None),
    ("phase20_all_terms_pdb.csv", None, None, None),
]


def check_deposited():
    rows = []
    for fn, ccol, qcol, famcol in DEPOSITED:
        path = os.path.join(OUT, fn)
        if not os.path.exists(path):
            rows.append(dict(source=fn, n_rows=0, note="missing"))
            continue
        df = pd.read_csv(path)
        if ccol is None or ccol not in df.columns:
            rows.append(dict(source=fn, n_rows=len(df), note="no c column, not evaluable"))
            continue
        d = df[["n", ccol] + ([qcol] if qcol and qcol in df.columns else [])
               + ([famcol] if famcol and famcol in df.columns else [])].copy()
        d = d.rename(columns={ccol: "c"})
        if qcol and qcol in df.columns:
            d = d.rename(columns={qcol: "q"})
        d["source"] = fn
        d["fam"] = d[famcol] if (famcol and famcol in d.columns) else "R"
        d["c_lo"] = d["n"].map(c_lo)
        d["c_hi"] = d["n"].map(c_hi)
        d["viol"] = (d["c"] < d["c_lo"] - TOL) | (d["c"] > d["c_hi"] + TOL)
        rows.append(d[["source", "fam", "n", "c", "c_lo", "c_hi", "viol"]
                      + (["q"] if "q" in d.columns else [])])
    frames = [r for r in rows if isinstance(r, pd.DataFrame)]
    notes = [r for r in rows if not isinstance(r, pd.DataFrame)]
    return (pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()), notes


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--procs", type=int, default=4)
    o = ap.parse_args()
    print("=" * 78)
    print("Phase 21  sharp spectral bound on q   (prereg QB1-QB7, seed 20261218)")
    print("=" * 78)

    # ---------------- QB1
    dep, notes = check_deposited()
    dep.round(10).to_csv(os.path.join(OUT, "phase21_deposited_bound.csv"), index=False)
    nv = int(dep.viol.sum()) if len(dep) else -1
    print(f"QB1  deposited draws tested per draw: {len(dep)} rows from "
          f"{dep.source.nunique() if len(dep) else 0} CSVs; violations = {nv}  -> "
          f"{'PASS' if nv == 0 else 'FAIL: theorem refuted'}")
    for n_ in notes:
        print(f"     {n_['source']}: {n_['note']}")
    if len(dep):
        print("     by source: " + ", ".join(
            f"{s} {int(g.viol.sum())}/{len(g)}" for s, g in dep.groupby("source")))

    # ---------------- QB2
    ss = np.random.SeedSequence(20261218)
    jobs = [(f, n, sx, int(ss.spawn(1)[0].generate_state(1)[0]))
            for f in ("R", "O") for n in SIZES for sx in SIGMAS for _ in range(DRAWS)]
    with Pool(o.procs) as pool:
        fresh = pd.DataFrame(pool.map(one, jobs, chunksize=40))
    fresh.round(10).to_csv(os.path.join(OUT, "phase21_fresh_bound.csv"), index=False)
    nv2 = int(fresh.viol.sum())
    print(f"QB2  fresh draws {len(fresh)} (seed 20261218, disjoint from Phases 14 and 18); "
          f"violations = {nv2}  -> {'PASS' if nv2 == 0 else 'FAIL: theorem refuted'}")
    print(f"     q observed [{fresh.q.min():+.6f}, {fresh.q.max():+.6f}]; "
          f"c observed [{fresh.c.min():.6f}, {fresh.c.max():.6f}]")

    # ---------------- QB3, QB4
    ext = []
    for n in (5, 8, 12, 13, 20, 33, 64):
        for alt in (False, True):
            q = q_of(collinear_chain(n, alt))
            tgt = -math.cos(math.pi / n) if alt else math.cos(math.pi / n)
            ext.append(dict(n=n, alternating=alt, q=q, target=tgt, abs_err=abs(q - tgt)))
    ext = pd.DataFrame(ext)
    ext.round(14).to_csv(os.path.join(OUT, "phase21_extremes.csv"), index=False)
    up = ext[~ext.alternating]; dn = ext[ext.alternating]
    print(f"QB3  collinear sine chain vs +cos(pi/n): max abs error {up.abs_err.max():.2e}  -> "
          f"{'PASS' if up.abs_err.max() <= 1e-12 else 'FAIL'}")
    print(f"QB4  alternating sine chain vs -cos(pi/n): max abs error {dn.abs_err.max():.2e}  -> "
          f"{'PASS' if dn.abs_err.max() <= 1e-12 else 'FAIL'}")

    # ---------------- QB5
    asc = []
    for n in (8, 12, 20, 32):
        for k in range(20):
            qb = ascend_q(n, 20261218 + 1000 * n + k)
            asc.append(dict(n=n, restart=k, q_best=qb, bound=math.cos(math.pi / n),
                            frac=qb / math.cos(math.pi / n)))
    asc = pd.DataFrame(asc)
    asc.round(10).to_csv(os.path.join(OUT, "phase21_ascent.csv"), index=False)
    over = int((asc.q_best > asc.bound + TOL).sum())
    reach = asc.groupby("n").frac.max()
    ok5 = over == 0 and bool((reach >= 0.99).all())
    print(f"QB5  ascent over free coordinates, 20 restarts per n: exceedances = {over}; "
          f"best fraction of the bound reached per n = "
          + ", ".join(f"n={n} {v:.4f}" for n, v in reach.items())
          + f"  -> {'PASS' if ok5 else 'FAIL'}")

    # ---------------- QB6
    pool_rows = pd.concat([
        dep.assign(src="deposited")[["src", "fam", "n", "c"]],
        fresh.assign(src="fresh")[["src", "fam", "n", "c"]],
    ], ignore_index=True)
    pool_rows["slack_lo"] = pool_rows.c / pool_rows.n.map(c_lo)
    pool_rows["frac_hi"] = pool_rows.c / pool_rows.n.map(c_hi)
    pdbrows = pool_rows[pool_rows.fam == "PDB"]
    pdb14 = pd.read_csv(os.path.join(OUT, "phase14_pdb_identity.csv"))
    pdb14["slack_lo"] = pdb14.c_derived / pdb14.n.map(c_lo)
    by_n = pool_rows.groupby("n")[["slack_lo", "frac_hi"]].agg(["min", "median", "max"])
    by_n.round(4).to_csv(os.path.join(OUT, "phase21_slack_by_n.csv"))
    print("QB6  slack, reported not predicted. c_measured / proved lower bound:")
    print(f"     all draws: median {pool_rows.slack_lo.median():.2f}x, "
          f"min {pool_rows.slack_lo.min():.2f}x, max {pool_rows.slack_lo.max():.2f}x")
    if len(pdbrows):
        print(f"     real-structure draws (phase18 PDB rows, n={len(pdbrows)}): median "
              f"{pdbrows.slack_lo.median():.2f}x, min {pdbrows.slack_lo.min():.2f}x")
    print(f"     the 89 real macrocycles (phase14_pdb_identity): median "
          f"{pdb14.slack_lo.median():.2f}x, min {pdb14.slack_lo.min():.2f}x, "
          f"max {pdb14.slack_lo.max():.2f}x")
    print("     c / proved upper bound, all draws: median "
          f"{pool_rows.frac_hi.median():.4f}, max {pool_rows.frac_hi.max():.4f}")
    print(by_n.round(3).to_string())

    # ---------------- QB7
    rings = pool_rows[pool_rows.fam == "R"]
    mx = float(rings.frac_hi.max())
    print(f"QB7  registered prediction: closed rings stay strictly inside, max c / upper bound "
          f"< 0.98. Observed max {mx:.4f} over {len(rings)} closed-ring draws  -> "
          f"{'PASS' if mx < 0.98 else 'FAIL: closed rings reach the endpoint'}")
    print("=" * 78)


if __name__ == "__main__":
    main()
