#!/usr/bin/env python3
"""Phase 18: the tighter sqrt(3/2) bound on c, and the -1/2 strain-correlation limit.
Pre-registered in ../prereg/PREREGISTRATION_parameterfree_02Dec2026.md (addendum, RC7-RC9).
Fresh seed 20261216, draws disjoint from Phase 14. SIMULATION plus the 88 real macrocycles.
python3 phase18_tight_bound.py [--procs 4] [--pdb-dir DIR]"""
import argparse, math, os, sys
import numpy as np, pandas as pd
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase1_closure import EnergyParams, Topology, decomposed_gradient, synthetic_ring, noise, parse_ca
from phase5_theory_v2_schedule import open_chain
from phase14_parameterfree_c import geometry, shares
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
LIMIT = math.sqrt(1.5)
SIGMAS = (0.0, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 6.4, 12.8)
SIZES = (8, 10, 12, 16, 20, 24, 32, 48, 56, 64)
DRAWS = 100

def one(a):
    fam, n, sx, seed = a
    rng = np.random.default_rng(seed)
    x = (synthetic_ring(n, rng) if fam == "R" else open_chain(n, rng)) + rng.normal(scale=sx, size=(n, 3))
    g = geometry(x); s = shares(x, n)
    return dict(fam=fam, sigma_x=sx, n=n, rho=g["rho"], c_derived=g["c_derived"], r=g["r"],
                share_bond=s["bond"], over_limit=g["c_derived"] > LIMIT)

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--pdb-dir"); o = ap.parse_args()
    ss = np.random.SeedSequence(20261216)
    jobs = [(f, n, sx, int(ss.spawn(1)[0].generate_state(1)[0]))
            for f in ("R", "O") for n in SIZES for sx in SIGMAS for _ in range(DRAWS)]
    with Pool(o.procs) as pool:
        df = pd.DataFrame(pool.map(one, jobs, chunksize=40))
    rows = []
    if o.pdb_dir:
        ref = pd.read_csv(os.path.join(OUT, "phase9_pdb_population.csv"))
        rng = np.random.default_rng(20261216)
        for rec in ref.itertuples():
            p = os.path.join(o.pdb_dir, f"{rec.pdb}.ent")
            if not os.path.exists(p): continue
            try: x0 = parse_ca(p, rec.chain)
            except Exception: continue
            if len(x0) != int(rec.n): continue
            rg = float(np.sqrt(((x0 - x0.mean(0)) ** 2).sum(1).mean()))
            for t in (0.3, 0.45, 0.6, 0.75, 0.9):
                for _ in range(40):
                    g = geometry(noise(x0, t, rng, scale=rg))
                    rows.append(dict(fam="PDB", sigma_x=t, n=len(x0), rho=g["rho"],
                                     c_derived=g["c_derived"], r=g["r"], share_bond=np.nan,
                                     over_limit=g["c_derived"] > LIMIT))
    allm = pd.concat([df, pd.DataFrame(rows)], ignore_index=True) if rows else df
    allm.round(8).to_csv(os.path.join(OUT, "phase18_tight_bound.csv"), index=False)
    print("=" * 78)
    print(f"RC7  c <= sqrt(3/2) = {LIMIT:.5f}")
    print(f"     {len(allm)} draws ({len(df)} synthetic, {len(rows)} real-structure); "
          f"exceedances = {int(allm.over_limit.sum())}; max c = {allm.c_derived.max():.6f}  -> "
          f"{'PASS' if (not allm.over_limit.any()) and len(allm) >= 10000 else 'FAIL or too few draws'}")
    print("RC8  mean q at the highest noise level, closed rings; target -0.5 +/- 0.05")
    hi = df[(df.fam == 'R') & (df.sigma_x == max(SIGMAS))]
    print(f"     sigma_x = {max(SIGMAS)}: mean q = {hi.rho.mean():.4f} over {len(hi)} draws  -> "
          f"{'PASS' if abs(hi.rho.mean() + 0.5) <= 0.05 else 'FAIL'}")
    print("     q and c by noise level, closed rings:")
    print(df[df.fam == 'R'].groupby('sigma_x')[['rho', 'c_derived', 'r']].mean().round(4).to_string())
    print("RC9  smallest c observed (no theorem claimed on this side)")
    print(f"     min c = {allm.c_derived.min():.4f} (synthetic {df.c_derived.min():.4f}"
          + (f", real {pd.DataFrame(rows).c_derived.min():.4f}" if rows else "") + ")")
    print(f"     so an empirical 'cannot dominate' threshold is r < {allm.c_derived.min():.4f}, "
          f"empirical only; the theorem is r > sqrt(2) implies dominance")
    print("=" * 78)

if __name__ == "__main__":
    main()
