#!/usr/bin/env python3
"""Phase 14: is the regime law's fitted constant c derivable?

Pre-registered in ../prereg/PREREGISTRATION_parameterfree_02Dec2026.md (RC1-RC6).
SIMULATION for the synthetic grid; real coordinates for the PDB part.
Seed 20261213.

Derivation under test (bond + closure only):
    share = r / (r + sqrt(1 - rho)),   r = V / (s_b sqrt(n-1))
    rho   = sum_i delta_{i-1} delta_i cos(theta_i) / sum_j delta_j^2
so c = sqrt(1 - rho), read off the structure, nothing fitted.

python3 phase14_parameterfree_c.py [--procs 4] [--pdb-dir DIR]
"""
import argparse, os, sys
import numpy as np, pandas as pd
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase1_closure import Topology, EnergyParams, decomposed_gradient, synthetic_ring, noise, parse_ca
from phase5_theory_v2_schedule import open_chain, B0

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
SIGMAS = (0.0, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2)
SIZES = (8, 10, 12, 16, 20, 24, 32, 48, 64)
FITTED_SIZES = (12, 16, 24)          # the range the fitted c = 1.10 came from
HELD_OUT = (8, 10, 20, 32, 48, 64)   # outside it
C_FITTED = 1.10                      # Amendment 11, fitted on n = 16, refitted nowhere here
DRAWS = 120


def geometry(x):
    """V, s_b, r, rho and the derived c, from coordinates alone."""
    d = x[1:] - x[:-1]
    L = np.linalg.norm(d, axis=1)
    delta = L - B0
    u = d / L[:, None]
    cos_t = np.einsum("ij,ij->i", u[:-1], u[1:])          # interior atoms
    num = float(np.sum(delta[:-1] * delta[1:] * cos_t))
    den = float(np.sum(delta ** 2))
    rho = num / den if den > 1e-30 else 0.0
    n = len(x)
    V = abs(float(np.linalg.norm(x[-1] - x[0])) - B0)
    s_b = float(np.sqrt(np.mean(delta ** 2)))
    r = V / (max(s_b, 1e-12) * np.sqrt(n - 1))
    return dict(n=n, V=V, s_b=s_b, r=r, rho=rho, c_derived=float(np.sqrt(max(1.0 - rho, 0.0))),
                mean_cos_theta=float(np.mean(cos_t)))


def shares(x, n):
    """Measured closure share, bond-only and with all terms on."""
    top = Topology(n)
    out = {}
    for tag, p in (("bond", EnergyParams(k_angle=0.0, k_steric=0.0)), ("all", EnergyParams())):
        t = decomposed_gradient(x, top, None, p, lam_closure=1.0)
        nm = {k: float(np.linalg.norm(g)) for k, (_, g) in t.items()}
        out[tag] = nm["closure"] / sum(nm.values())
    return out


def one(args):
    fam, n, sx, seed = args
    rng = np.random.default_rng(seed)
    x = synthetic_ring(n, rng) if fam == "R" else open_chain(n, rng)
    x = x + rng.normal(scale=sx, size=x.shape)
    g = geometry(x)
    s = shares(x, n)
    pred = g["r"] / (g["r"] + g["c_derived"])
    pred_fit = g["r"] / (g["r"] + C_FITTED)
    return dict(fam=fam, sigma_x=sx, **g, share_bond=s["bond"], share_all=s["all"],
                pred_derived=pred, pred_fitted=pred_fit,
                resid_derived=s["bond"] - pred, resid_fitted=s["bond"] - pred_fit,
                bound_slack=pred + 0.01 - s["all"])


def pdb_rows(pdb_dir, rng):
    ref = pd.read_csv(os.path.join(OUT, "phase9_pdb_population.csv"))
    rows = []
    for rec in ref.itertuples():
        path = os.path.join(pdb_dir, f"{rec.pdb}.ent")
        if not os.path.exists(path):
            continue
        try:
            x0 = parse_ca(path, rec.chain)
        except Exception:
            continue
        if len(x0) != int(rec.n):
            continue
        n = len(x0)
        rg = float(np.sqrt(((x0 - x0.mean(0)) ** 2).sum(1).mean()))
        # same protocol as Amendment 7: noised draws across the diffusion window
        accum = []
        for t in (0.3, 0.45, 0.6, 0.75, 0.9):
            for _ in range(80):
                xt = noise(x0, t, rng, scale=rg)
                g = geometry(xt)
                s = shares(xt, n)
                accum.append((s["bond"], g["r"] / (g["r"] + g["c_derived"]),
                              g["r"] / (g["r"] + C_FITTED), g["c_derived"], g["r"], s["all"]))
        a = np.array(accum)
        rows.append(dict(pdb=rec.pdb, chain=rec.chain, n=n, name=rec.name, n_draws=len(a),
                         share_bond=a[:, 0].mean(), pred_derived=a[:, 1].mean(),
                         pred_fitted=a[:, 2].mean(), c_derived=a[:, 3].mean(), r=a[:, 4].mean(),
                         share_all=a[:, 5].mean(),
                         max_abs_resid_draw=np.abs(a[:, 0] - a[:, 1]).max(),
                         abs_resid=abs(a[:, 0].mean() - a[:, 1].mean()),
                         abs_resid_fitted=abs(a[:, 0].mean() - a[:, 2].mean())))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--pdb-dir", default=None)
    o = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)

    ss = np.random.SeedSequence(20261213)
    jobs = [(fam, n, sx, int(ss.spawn(1)[0].generate_state(1)[0]))
            for fam in ("R", "O") for n in SIZES for sx in SIGMAS for _ in range(DRAWS)]
    with Pool(o.procs) as pool:
        df = pd.DataFrame(pool.map(one, jobs, chunksize=40))
    df = df[np.isfinite(df.r) & (df.r > 0)].copy()
    df.round(8).to_csv(os.path.join(OUT, "phase14_identity.csv"), index=False)

    print("=" * 78)
    print("RC1  identity |share - r/(r+sqrt(1-rho))| <= 1e-6")
    ok = int((df.resid_derived.abs() <= 1e-6).sum())
    print(f"     {ok} of {len(df)} draws ({100*ok/len(df):.3f}%); threshold 99.9%; "
          f"max |resid| = {df.resid_derived.abs().max():.3e}  -> "
          f"{'PASS' if ok/len(df) >= 0.999 else 'FAIL'}")

    print("RC2  sufficient condition r > sqrt(2) implies share > 0.5")
    hi = df[df.r > np.sqrt(2)]
    viol = int((hi.share_bond <= 0.5).sum())
    print(f"     {len(hi)} draws with r > sqrt(2); violations = {viol}  -> "
          f"{'NOT EVALUABLE (fewer than 50 draws)' if len(hi) < 50 else ('PASS' if viol == 0 else 'FAIL')}")

    print("RC3  held-out ring sizes, derived vs fitted c = 1.10 (nothing refitted)")
    ho = df[(df.fam == "R") & (df.n.isin(HELD_OUT))]
    mae_d, mae_f = ho.resid_derived.abs().mean(), ho.resid_fitted.abs().mean()
    print(f"     n in {HELD_OUT}, {len(ho)} draws; MAE derived = {mae_d:.6f}, "
          f"MAE fitted = {mae_f:.6f}, ratio = {mae_d/mae_f:.2e}  -> "
          f"{'PASS' if mae_d <= 0.2*mae_f else 'FAIL'}")

    print("RC5  what the constant is: ensemble mean of sqrt(1-rho), closed rings")
    rr = df[df.fam == "R"]
    print(f"     mean c_derived = {rr.c_derived.mean():.4f}  (sd {rr.c_derived.std():.4f}, "
          f"range {rr.c_derived.min():.3f} to {rr.c_derived.max():.3f}); fitted was {C_FITTED}")
    print(f"     agreement within 0.05 of 1.10: "
          f"{'yes' if abs(rr.c_derived.mean()-C_FITTED) <= 0.05 else 'NO - fitted value was ensemble-specific'}")
    print(rr.groupby("n")[["c_derived", "mean_cos_theta", "share_bond"]].mean().round(4).to_string())
    print("     open chains:")
    print(df[df.fam == "O"].groupby("n")[["c_derived", "mean_cos_theta", "share_bond", "r"]].mean().round(4).to_string())

    print("RC6  all terms on: derived expression as an upper bound on the all-terms share")
    okb = int((df.bound_slack >= 0).sum())
    print(f"     {okb} of {len(df)} draws satisfy share_all <= pred + 0.01 ({100*okb/len(df):.2f}%); "
          f"threshold 95%  -> {'PASS' if okb/len(df) >= 0.95 else 'FAIL'}")

    if o.pdb_dir:
        print("=" * 78)
        print("RC4  89 PDB macrocycles, real coordinates, nothing refitted")
        rng = np.random.default_rng(20261213)
        dp = pdb_rows(o.pdb_dir, rng)
        dp.round(6).to_csv(os.path.join(OUT, "phase14_pdb_identity.csv"), index=False)
        ok4 = int((dp.abs_resid <= 0.02).sum())
        print(f"     {len(dp)} structures parsed; within 0.02: {ok4} ({100*ok4/len(dp):.1f}%); "
              f"threshold 95%  -> {'PASS' if ok4/len(dp) >= 0.95 else 'FAIL'}")
        print(f"     max |resid| per structure = {dp.abs_resid.max():.2e}; "
              f"worst single draw = {dp.max_abs_resid_draw.max():.2e}")
        print(f"     fitted c = 1.10 on the same structures: within 0.02 for "
              f"{int((dp.abs_resid_fitted <= 0.02).sum())} of {len(dp)}, "
              f"MAE {dp.abs_resid_fitted.mean():.4f} vs derived {dp.abs_resid.mean():.2e}")
        print(f"     mean c_derived on real noised macrocycles = {dp.c_derived.mean():.4f} "
              f"(range {dp.c_derived.min():.3f} to {dp.c_derived.max():.3f}), mean r = {dp.r.mean():.4f}")
    print("=" * 78)


if __name__ == "__main__":
    main()
