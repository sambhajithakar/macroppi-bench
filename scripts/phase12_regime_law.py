#!/usr/bin/env python3
"""Amendment 10: closure share as a function of r = V / (s_b sqrt(n-1)). SIMULATION. Seed 20261211.
python3 phase12_regime_law.py [--procs 4]"""
import argparse, os, sys
import numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.optimize import minimize_scalar
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase1_closure import Topology, EnergyParams, decomposed_gradient, synthetic_ring
from phase5_theory_v2_schedule import open_chain, B0

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
SIGMAS = (0.0, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2)
SIZES = (12, 16, 24)

def one(args):
    fam, n, sx, seed = args
    rng = np.random.default_rng(seed); p = EnergyParams(k_angle=0.0, k_steric=0.0); top = Topology(n)
    x = synthetic_ring(n, rng) if fam == "R" else open_chain(n, rng)
    x = x + rng.normal(scale=sx, size=x.shape)
    t = decomposed_gradient(x, top, None, p, lam_closure=1.0)
    nm = {k: float(np.linalg.norm(g)) for k, (_, g) in t.items()}
    share = nm["closure"] / sum(nm.values())
    V = abs(float(np.linalg.norm(x[-1] - x[0])) - B0)
    sb = float(np.sqrt(np.mean((np.linalg.norm(x[1:] - x[:-1], axis=1) - B0) ** 2)))
    return dict(fam=fam, n=n, sigma_x=sx, share=share, V=V, s_b=sb, r=V / (max(sb, 1e-9) * np.sqrt(n - 1)))

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--procs", type=int, default=4); o = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    ss = np.random.SeedSequence(20261211)
    jobs = []; k = 0
    for fam in ("R", "O"):
        for n in SIZES:
            for sx in SIGMAS:
                for _ in range(200):
                    jobs.append((fam, n, sx, int(ss.spawn(1)[0].generate_state(1)[0]))); k += 1
    with Pool(o.procs) as pool:
        df = pd.DataFrame(pool.map(one, jobs, chunksize=50))
    df = df[np.isfinite(df.r) & (df.r > 0)]
    df.round(5).to_csv(os.path.join(OUT, "phase12_regime_law.csv"), index=False)
    d16 = df[df.n == 16]
    c = minimize_scalar(lambda c: float(np.mean((d16.share - d16.r / (d16.r + c)) ** 2)), bounds=(1e-3, 1e3), method="bounded").x
    print(f"fitted c (n=16 only) = {c:.4f}; share = 0.5 at r = {c:.4f}; n=16 RMS error {np.sqrt(np.mean((d16.share - d16.r/(d16.r+c))**2)):.4f}")
    edges = np.logspace(-2, 2, 11); rows = []
    for n in (12, 24):
        d = df[df.n == n]
        for lo, hi in zip(edges[:-1], edges[1:]):
            b = d[(d.r >= lo) & (d.r < hi)]
            if len(b) < 20: continue
            mid = float(np.sqrt(lo * hi)); pr = mid / (mid + c)
            rows.append(dict(n=n, r_lo=lo, r_hi=hi, n_draws=len(b), share_meas=float(b.share.mean()), share_pred=pr, abs_err=abs(float(b.share.mean()) - pr)))
    t = pd.DataFrame(rows); t.round(4).to_csv(os.path.join(OUT, "phase12_regime_bins.csv"), index=False)
    pd.set_option("display.width", 200); print(t.round(3).to_string(index=False))
    ok = int((t.abs_err <= 0.05).sum()); print(f"RM1: {ok} of {len(t)} bins within 0.05 ({ok/len(t):.0%}); threshold 90%")
    ring_native = df[(df.fam == "R") & (df.sigma_x == 0.8)]
    print("RM3: mean share and r for ring families by sigma_x"); print(df[df.fam == "R"].groupby("sigma_x")[["share", "r"]].mean().round(3).to_string())
    print("open:"); print(df[df.fam == "O"].groupby("sigma_x")[["share", "r"]].mean().round(3).to_string())

if __name__ == "__main__":
    main()
