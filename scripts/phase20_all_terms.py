#!/usr/bin/env python3
"""Phase 20: how tight is the all-terms bound, and is the all-terms share closed form?

Pre-registered in ../prereg/PREREGISTRATION_all_terms_02Dec2026.md (RA1-RA5).
Seed 20261219. Synthetic rings are SIMULATION; the 88 are real coordinates.

    e = (||g_angle|| + ||g_steric||) / ||g_bond||
    1/share_all = 1 + (1/share_2 - 1)(1 + e)

python3 phase20_all_terms.py [--procs 4] [--pdb-dir DIR]
"""
import argparse, os, sys
import numpy as np, pandas as pd
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase1_closure import (EnergyParams, Topology, decomposed_gradient, synthetic_ring,
                            noise, parse_ca)
from phase14_parameterfree_c import geometry

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
SIZES = (8, 10, 12, 16, 20, 24, 32, 48, 64)
CALIB = (12, 16, 24)
HELD_OUT = (8, 10, 20, 32, 48, 64)
SIGMAS = (0.0, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2)
DRAWS = 120


def terms(x, n):
    top = Topology(n)
    t = decomposed_gradient(x, top, None, EnergyParams(), lam_closure=1.0)
    nm = {k: float(np.linalg.norm(g)) for k, (_, g) in t.items()}
    A, B = nm["closure"], nm["bond"]
    C = nm["angle"] + nm["steric"]
    g = geometry(x)
    share_2 = g["r"] / (g["r"] + g["c_derived"])
    e = C / B if B > 1e-30 else np.inf
    share_all = A / (A + B + C) if (A + B + C) > 0 else 0.0
    pred = 1.0 / (1.0 + (1.0 / share_2 - 1.0) * (1.0 + e)) if share_2 > 0 else 0.0
    return dict(n=n, r=g["r"], c_derived=g["c_derived"], share_2=share_2,
                share_all=share_all, e=e, pred_exact=pred,
                resid_exact=share_all - pred, gap=share_2 - share_all,
                angle_frac=nm["angle"] / B if B > 1e-30 else np.inf,
                steric_frac=nm["steric"] / B if B > 1e-30 else np.inf)


def with_estar(share_2, estar):
    return 1.0 / (1.0 + (1.0 / share_2 - 1.0) * (1.0 + estar)) if share_2 > 0 else 0.0


def one(args):
    n, sx, seed = args
    rng = np.random.default_rng(seed)
    x = synthetic_ring(n, rng) + rng.normal(scale=sx, size=(n, 3))
    return dict(sigma_x=sx, **terms(x, n))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--pdb-dir")
    o = ap.parse_args()

    ss = np.random.SeedSequence(20261219)
    jobs = [(n, sx, int(ss.spawn(1)[0].generate_state(1)[0]))
            for n in SIZES for sx in SIGMAS for _ in range(DRAWS)]
    with Pool(o.procs) as pool:
        df = pd.DataFrame(pool.map(one, jobs, chunksize=40))
    df = df[np.isfinite(df.e)].copy()
    df.round(8).to_csv(os.path.join(OUT, "phase20_all_terms.csv"), index=False)
    pd.set_option("display.width", 200)

    print("=" * 80)
    ok1 = int((df.resid_exact.abs() <= 1e-6).sum())
    print(f"RA1 exact relation: {ok1} of {len(df)} within 1e-6 ({100*ok1/len(df):.3f}%); "
          f"max |resid| {df.resid_exact.abs().max():.2e}; threshold 99.9% -> "
          f"{'PASS' if ok1/len(df) >= 0.999 else 'FAIL (everything below void)'}")
    if ok1 / len(df) < 0.999:
        return

    tight = float((df.gap <= 0.02).mean())
    print(f"RA2 how loose the bound is: median gap {df.gap.median():.4f}, "
          f"95th percentile {df.gap.quantile(0.95):.4f}, max {df.gap.max():.4f}")
    print(f"    gap <= 0.02 for {100*tight:.1f}% of draws; criterion >= 50% -> "
          f"{'PASS, the bound is tight' if tight >= 0.50 else 'FAIL as predicted, the bound is loose'}")

    med = df[df.n.isin(CALIB)].groupby("n").e.median()
    estar = float(med.median())
    print(f"RA3 one calibrated scalar from n in {CALIB} only: per-size medians "
          f"{med.round(4).to_dict()}, e* = {estar:.4f}")
    ho = df[df.n.isin(HELD_OUT)].copy()
    ho["pred_estar"] = [with_estar(s, estar) for s in ho.share_2]
    ok3 = int((ho.share_all - ho.pred_estar).abs().le(0.02).sum())
    print(f"    held-out sizes {HELD_OUT}: {ok3} of {len(ho)} within 0.02 "
          f"({100*ok3/len(ho):.1f}%); threshold 90% -> "
          f"{'PASS' if ok3/len(ho) >= 0.90 else 'FAIL'}")
    print(f"    e* is CALIBRATED, unlike c: the all-terms formula is not parameter-free")
    print("    e and gap by ring size:")
    print(df.groupby("n")[["e", "gap", "share_all", "share_2"]].median().round(4).to_string())

    print("RA4 noise mechanism: e should fall as noise rises")
    byn = df.groupby("sigma_x")[["e", "angle_frac", "steric_frac", "gap"]].mean().round(4)
    print(byn.to_string())
    top4 = byn.e.values[-4:]
    hi = df[df.sigma_x == max(SIGMAS)]
    cond = (byn.e.iloc[-1] < 0.1, bool(np.all(np.diff(top4) <= 1e-9)),
            float((hi.gap <= 0.02).mean()) >= 0.90)
    print(f"    mean e at sigma_x = {max(SIGMAS)}: {byn.e.iloc[-1]:.4f} (< 0.1 -> {cond[0]}); "
          f"non-increasing over top four levels -> {cond[1]}; "
          f"gap <= 0.02 there for {100*float((hi.gap <= 0.02).mean()):.1f}% (>= 90% -> {cond[2]})")
    print(f"    RA4 -> {'PASS' if all(cond) else 'FAIL, mechanism withdrawn'}")

    if o.pdb_dir:
        ref = pd.read_csv(os.path.join(OUT, "phase9_pdb_population.csv"))
        rng = np.random.default_rng(20261219)
        rows = []
        for rec in ref.itertuples():
            p = os.path.join(o.pdb_dir, f"{rec.pdb}.ent")
            if not os.path.exists(p):
                continue
            try:
                x0 = parse_ca(p, rec.chain)
            except Exception:
                continue
            if len(x0) != int(rec.n):
                continue
            rg = float(np.sqrt(((x0 - x0.mean(0)) ** 2).sum(1).mean()))
            acc = []
            for t in (0.3, 0.45, 0.6, 0.75, 0.9):
                for _ in range(64):
                    acc.append(terms(noise(x0, t, rng, scale=rg), len(x0)))
            a = pd.DataFrame(acc)
            rows.append(dict(pdb=rec.pdb, chain=rec.chain, n=len(x0),
                             e=a.e.mean(), share_all=a.share_all.mean(),
                             share_2=a.share_2.mean(),
                             gap=a.gap.mean(),
                             max_abs_resid=a.resid_exact.abs().max(),
                             pred_estar=with_estar(a.share_2.mean(), estar)))
        dp = pd.DataFrame(rows)
        dp["err_estar"] = (dp.share_all - dp.pred_estar).abs()
        dp.round(6).to_csv(os.path.join(OUT, "phase20_all_terms_pdb.csv"), index=False)
        ok5 = int((dp.err_estar <= 0.02).sum())
        print(f"RA5 88 real macrocycles, e* not refitted: {ok5} of {len(dp)} within 0.02 "
              f"({100*ok5/len(dp):.1f}%); threshold 90% -> "
              f"{'PASS' if ok5/len(dp) >= 0.90 else 'FAIL, stays a bound on real coordinates'}")
        print(f"    e on real structures: median {dp.e.median():.4f} "
              f"(range {dp.e.min():.4f} to {dp.e.max():.4f}); e* was {estar:.4f}")
        print(f"    exact relation worst draw on real coordinates: {dp.max_abs_resid.max():.2e}")
        print(f"    gap share_2 - share_all on real structures: median {dp.gap.median():.4f}, "
              f"max {dp.gap.max():.4f}")
    print("=" * 80)


if __name__ == "__main__":
    main()
