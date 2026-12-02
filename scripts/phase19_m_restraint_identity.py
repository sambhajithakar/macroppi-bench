#!/usr/bin/env python3
"""Phase 19: the m-restraint and general-potential forms of the closure identity.

Pre-registered in ../prereg/PREREGISTRATION_m_restraint_02Dec2026.md (RM1-RM6).
SIMULATION (synthetic rings). Seed 20261217.

    share = r_m / (r_m + sqrt(1-q)),   r_m = lambda W sqrt(1+p) / (s_b sqrt(n-1))
    W = sqrt(sum_k V_k^2),   p = sum_{k!=l} gamma_kl V_k V_l (u_k.u_l) / (2 sum_k V_k^2)

and the same with each harmonic force magnitude 2k|d-b| replaced by |phi'(d)|.

python3 phase19_m_restraint_identity.py [--procs 4]
"""
import argparse, os, sys
import numpy as np, pandas as pd
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase1_closure import EnergyParams, synthetic_ring, _bond_energy_grad

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
K, B0, FLAT = 100.0, 3.80, 1.0
SIZES = (12, 16, 22, 30, 40)
MS = (1, 2, 3, 4, 5, 6)
DRAWS = 200


# ------------------------------------------------------------------ potentials
# each returns the force magnitude |phi'(d)| and is paired with a signed version
# used for the gradient, so that gradient and identity cannot disagree by construction.

def force_harmonic(d, b):
    return 2.0 * K * (d - b)


def force_quartic(d, b):
    return 4.0 * K * (d ** 2 - b ** 2) * d / (B0 ** 2)


def force_flat(d, b):
    e = np.where(d > b + FLAT, d - b - FLAT, np.where(d < b - FLAT, d - b + FLAT, 0.0))
    return 2.0 * K * e


def force_linear(d, b):
    return K * np.sign(d - b)


FORCES = dict(harmonic=force_harmonic, quartic=force_quartic,
              flat=force_flat, linear=force_linear)


def pair_gradient(x, pairs, b, force):
    """Gradient of sum_k phi_k(|x_bk - x_ak|), two-body and pairwise additive.
    Returns (gradient, signed force magnitudes, unit vectors)."""
    g = np.zeros_like(x)
    i = np.asarray([p[0] for p in pairs]); j = np.asarray([p[1] for p in pairs])
    dvec = x[j] - x[i]
    d = np.linalg.norm(dvec, axis=1)
    u = dvec / np.maximum(d, 1e-12)[:, None]
    f = force(d, np.asarray(b, dtype=float))
    np.add.at(g, i, -f[:, None] * u)
    np.add.at(g, j, f[:, None] * u)
    return g, f, u


def identity_terms(x, pairs, b, force, lam):
    """r_m, q, c and the predicted share, from geometry and force magnitudes alone."""
    n = len(x)
    seq = [(k, k + 1) for k in range(n - 1)]
    _, fb, ub = pair_gradient(x, seq, [B0] * (n - 1), force_harmonic)
    cos_t = np.einsum("ij,ij->i", ub[:-1], ub[1:])
    den_b = float(np.sum(fb ** 2))
    q = float(np.sum(fb[:-1] * fb[1:] * cos_t)) / den_b if den_b > 1e-30 else 0.0
    _, fr, ur = pair_gradient(x, pairs, b, force)
    W2 = float(np.sum(fr ** 2))
    cross = 0.0
    for k in range(len(pairs)):
        for l in range(len(pairs)):
            if k == l:
                continue
            ck = {pairs[k][0]: -1, pairs[k][1]: +1}
            cl = {pairs[l][0]: -1, pairs[l][1]: +1}
            gam = sum(ck[i] * cl[i] for i in ck if i in cl)
            if gam:
                cross += gam * fr[k] * fr[l] * float(np.dot(ur[k], ur[l]))
    p = cross / (2.0 * W2) if W2 > 1e-30 else 0.0
    # bond side: ||g_bond|| = sqrt(2) sqrt(sum fb^2) sqrt(1-q); restraint side likewise
    # ||g_r|| = sqrt(2) lam sqrt(W2 (1+p)); ||g_b|| = sqrt(2) sqrt(sum fb^2) sqrt(1-q).
    # Dividing through by sqrt(sum fb^2) gives r_m, so share = r_m / (r_m + c) exactly as
    # written in the pre-registration, with sqrt(sum fb^2) = 2k s_b sqrt(n-1) for harmonic
    # bonds, so r_m = lam W sqrt(1+p) / (s_b sqrt(n-1)) when W is in the same force units.
    c = float(np.sqrt(max(1.0 - q, 0.0)))
    scale = np.sqrt(den_b)
    s_b = float(np.sqrt(np.mean(((np.linalg.norm(x[1:] - x[:-1], axis=1)) - B0) ** 2)))
    r_m = lam * np.sqrt(max(W2, 0.0)) * np.sqrt(max(1.0 + p, 0.0)) / scale if scale > 1e-30 else np.inf
    naive = lam * np.sqrt(max(W2, 0.0)) / scale if scale > 1e-30 else np.inf
    return dict(q=q, p=p, W=float(np.sqrt(W2)), s_b=s_b, r_m=r_m, c=c,
                pred=r_m / (r_m + c) if np.isfinite(r_m) else 1.0,
                pred_naive=naive / (naive + c) if np.isfinite(naive) else 1.0)


def measured_share(x, pairs, b, force, lam):
    n = len(x)
    gb, _, _ = pair_gradient(x, [(k, k + 1) for k in range(n - 1)], [B0] * (n - 1), force_harmonic)
    gr, _, _ = pair_gradient(x, pairs, b, force)
    a, c = np.linalg.norm(lam * gr), np.linalg.norm(gb)
    return float(a / (a + c)) if (a + c) > 0 else 0.0


def make_pairs(n, m, shared, rng):
    """m restraint pairs. shared=True forces every extra restraint to share an atom with
    the ring-closing one, as a bicycle does; shared=False keeps all atoms distinct."""
    pairs = [(n - 1, 0)]
    used = {0, n - 1}
    guard = 0
    while len(pairs) < m and guard < 5000:
        guard += 1
        if shared:
            anchor = 0 if len(pairs) % 2 else n - 1
            j = int(rng.integers(3, n - 3))
            if j in used or abs(j - anchor) < 3:
                continue
            pairs.append(tuple(sorted((anchor, j))))
            used.add(j)
        else:
            i, j = sorted(int(v) for v in rng.choice(n, size=2, replace=False))
            if i in used or j in used or abs(i - j) < 3:
                continue
            pairs.append((i, j))
            used |= {i, j}
    return pairs


def one(args):
    n, m, shared, form, sx, seed = args
    rng = np.random.default_rng(seed)
    pep = synthetic_ring(n, rng)
    pairs = make_pairs(n, m, shared, rng)
    if len(pairs) < m:
        return None
    b = [float(np.linalg.norm(pep[i] - pep[j])) for i, j in pairs]
    x = pep + rng.normal(scale=sx, size=pep.shape)
    force = FORCES[form]
    meas = measured_share(x, pairs, b, force, 1.0)
    t = identity_terms(x, pairs, b, force, 1.0)
    d = np.linalg.norm(x[[j for _, j in pairs]] - x[[i for i, _ in pairs]], axis=1)
    inside_flat = bool(np.all(np.abs(d - np.asarray(b)) <= FLAT))
    return dict(n=n, m=m, shared=shared, form=form, sigma_x=sx, share=meas,
                pred=t["pred"], pred_naive=t["pred_naive"], q=t["q"], p=t["p"],
                c=t["c"], r_m=t["r_m"], resid=meas - t["pred"],
                resid_naive=meas - t["pred_naive"], inside_flat=inside_flat)


def lam_star_cell(args):
    """RM5: closed-form lambda* against bisection on the measured share."""
    n, m, shared, seed = args
    rng = np.random.default_rng(seed)
    pep = synthetic_ring(n, rng)
    pairs = make_pairs(n, m, shared, rng)
    if len(pairs) < m:
        return None
    b = [float(np.linalg.norm(pep[i] - pep[j])) for i, j in pairs]
    x = pep + rng.normal(scale=0.4, size=pep.shape)
    t = identity_terms(x, pairs, b, force_harmonic, 1.0)
    closed = t["c"] / t["r_m"] if t["r_m"] > 0 else np.inf
    lo, hi = 1e-4, 1e5
    for _ in range(60):
        mid = np.sqrt(lo * hi)
        if measured_share(x, pairs, b, force_harmonic, mid) < 0.5:
            lo = mid
        else:
            hi = mid
    bisect = float(np.sqrt(lo * hi))
    return dict(n=n, m=m, shared=shared, lam_closed=closed, lam_bisect=bisect,
                rel_err=bisect / closed - 1 if closed > 0 else np.nan)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--procs", type=int, default=4)
    o = ap.parse_args()

    # ---- RM6 first: the generic gradient must match the project's own
    rng = np.random.default_rng(20261217)
    worst = 0.0
    for n in SIZES:
        x = synthetic_ring(n, rng) + rng.normal(scale=0.5, size=(n, 3))
        seq = [(k, k + 1) for k in range(n - 1)]
        g_new, _, _ = pair_gradient(x, seq, [B0] * (n - 1), force_harmonic)
        _, g_old = _bond_energy_grad(x, np.array([p[0] for p in seq]),
                                     np.array([p[1] for p in seq]), K, B0)
        worst = max(worst, float(np.abs(g_new - g_old).max()))
    print("=" * 78)
    print(f"RM6 generic two-body gradient vs _bond_energy_grad: max abs difference {worst:.2e}; "
          f"threshold 1e-10 -> {'PASS' if worst <= 1e-10 else 'FAIL (RM3-RM5 void)'}")
    if worst > 1e-10:
        return

    ss = np.random.SeedSequence(20261217)
    jobs = [(n, m, sh, form, sx, int(ss.spawn(1)[0].generate_state(1)[0]))
            for n in SIZES for m in MS for sh in (False, True)
            for form in FORCES for sx in (0.1, 0.4, 1.0)
            for _ in range(DRAWS // 12)]
    with Pool(o.procs) as pool:
        rows = [r for r in pool.map(one, jobs, chunksize=50) if r]
    df = pd.DataFrame(rows)
    df.round(8).to_csv(os.path.join(OUT, "phase19_m_restraint_identity.csv"), index=False)

    h = df[df.form == "harmonic"]
    ok1 = int((h.resid.abs() <= 1e-6).sum())
    print(f"RM1 m-restraint identity, harmonic: {ok1} of {len(h)} draws within 1e-6 "
          f"({100*ok1/len(h):.3f}%); max |resid| {h.resid.abs().max():.2e}; threshold 99.9% -> "
          f"{'PASS' if ok1/len(h) >= 0.999 else 'FAIL'}")
    print("    by m (shared-atom sets):")
    print(h[h.shared].groupby("m")[["p", "resid"]].agg(
        {"p": "mean", "resid": lambda v: np.abs(v).max()}).round(10).to_string())

    sh = h[h.shared & (h.m > 1)]
    frac = float((sh.resid_naive.abs() > 0.01).mean())
    print(f"RM2 is p needed: on {len(sh)} shared-atom draws with m > 1, the p = 0 form deviates "
          f"by more than 0.01 on {100*frac:.1f}%; registered prediction >= 20% -> "
          f"{'PREDICTION HELD' if frac >= 0.20 else 'PREDICTION DID NOT HOLD, p is negligible'}")
    print(f"    mean p = {sh.p.mean():+.4f} (range {sh.p.min():+.4f} to {sh.p.max():+.4f}); "
          f"max |naive error| = {sh.resid_naive.abs().max():.4f}; "
          f"disjoint-atom sets: max |p| = {h[~h.shared].p.abs().max():.2e}")

    print("RM3 general potentials:")
    allok = True
    for form in FORCES:
        d = df[df.form == form]
        ok = int((d.resid.abs() <= 1e-6).sum())
        allok &= ok / len(d) >= 0.999
        print(f"    {form:9s}: {ok} of {len(d)} within 1e-6 ({100*ok/len(d):.3f}%), "
              f"max |resid| {d.resid.abs().max():.2e}")
    print(f"    threshold 99.9% each -> {'PASS' if allok else 'FAIL'}")

    fl = df[(df.form == "flat") & df.inside_flat]
    if len(fl):
        print(f"RM4 flat-bottom sanity: {len(fl)} draws entirely inside the flat region, "
              f"max share {fl.share.max():.2e}; threshold 1e-12 -> "
              f"{'PASS' if fl.share.max() <= 1e-12 else 'FAIL'}")
    else:
        print("RM4 flat-bottom sanity: no draw had every restraint inside the flat region; "
              "NOT EVALUABLE")

    ss2 = np.random.SeedSequence(20261218)
    jobs2 = [(n, m, shd, int(ss2.spawn(1)[0].generate_state(1)[0]))
             for n in SIZES for m in MS for shd in (False, True)]
    with Pool(o.procs) as pool:
        rows2 = [r for r in pool.map(lam_star_cell, jobs2) if r]
    d5 = pd.DataFrame(rows2)
    d5.round(8).to_csv(os.path.join(OUT, "phase19_lam_star.csv"), index=False)
    ok5 = int((d5.rel_err.abs() <= 0.01).sum())
    print(f"RM5 closed-form lambda*: {ok5} of {len(d5)} cells within 1% "
          f"({100*ok5/len(d5):.0f}%); max rel error {d5.rel_err.abs().max():.2e}; "
          f"threshold 95% -> {'PASS' if ok5/len(d5) >= 0.95 else 'FAIL'}")
    print("=" * 78)


if __name__ == "__main__":
    main()
