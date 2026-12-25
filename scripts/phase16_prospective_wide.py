#!/usr/bin/env python3
"""Phase 16: geometry-first prospective PDB test (no name filter).

Pre-registered in ../prereg/PREREGISTRATION_prospective_wide_02Dec2026.md (RW1-RW6).
Real coordinates, wwPDB AWS mirror snapshot 20260101, accession after 1 Jan 2024.
Seed 20261215.

Stage 1 streams each candidate entry, extracts CA coordinates, applies the Amendment 7
geometry rule and keeps only the qualifying chains. Stage 2 measures them.

python3 phase16_prospective_wide.py --ids short_entries.txt --seqres seqres.gz \
        --cache /tmp/phase16_hits.npz [--procs 8] [--stage both]
"""
import argparse, gzip, io, os, subprocess, sys
import numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase1_closure import EnergyParams, Topology, decomposed_gradient, noise
from phase7_multi_restraint import measure
from phase7b_multi_restraint_v5 import f5
from phase15_prospective_pdb import (ca_from_cif, ca_from_ent, geometry, cluster,
                                     load_seqres, LEN_LO, LEN_HI, ORIGINAL_9)

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
SNAP = "https://pdbsnapshots.s3.amazonaws.com/20260101/pub/pdb/data/structures/divided"
MIN_SET = 20


def _fetch(url):
    p = subprocess.run(["curl", "-s", "--max-time", "180", url], capture_output=True)
    if p.returncode != 0 or len(p.stdout) < 100:
        return None
    try:
        return gzip.decompress(p.stdout).decode("latin-1")
    except Exception:
        return None


def screen(pid):
    """Return [(pid, chain, coords)] for chains passing the geometry rule."""
    lid, mid = pid.lower(), pid.lower()[1:3]
    txt = _fetch(f"{SNAP}/pdb/{mid}/pdb{lid}.ent.gz")
    reader = ca_from_ent
    if txt is None:
        txt = _fetch(f"{SNAP}/mmCIF/{mid}/{lid}.cif.gz")
        reader = ca_from_cif
    if txt is None:
        return ("NOFILE", pid, None)
    tmp = f"/tmp/_p16_{os.getpid()}_{pid}"
    try:
        with open(tmp, "w", encoding="latin-1") as fh:
            fh.write(txt)
        chains = reader(tmp)
    except Exception:
        return ("PARSEFAIL", pid, None)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    hits = []
    for ch, x in sorted(chains.items()):
        if not (LEN_LO <= len(x) <= LEN_HI):
            continue
        d = np.linalg.norm(x[1:] - x[:-1], axis=1)
        if d.min() >= 2.7 and d.max() <= 4.0 and np.linalg.norm(x[-1] - x[0]) <= 5.0:
            hits.append((ch, x))
    return ("OK", pid, hits)


def measure_structure(x0, rng):
    n = len(x0)
    rg = float(np.sqrt(((x0 - x0.mean(0)) ** 2).sum(1).mean()))
    top, p_all = Topology(n), EnergyParams()
    p_b = EnergyParams(k_angle=0.0, k_steric=0.0)
    fs, cs, rs, ids = [], [], [], []
    for t in (0.3, 0.45, 0.6, 0.75, 0.9):
        for _ in range(64):
            xt = noise(x0, t, rng, scale=rg)
            nm = {k: float(np.linalg.norm(g)) for k, (_, g) in
                  decomposed_gradient(xt, top, None, p_all).items()}
            fs.append(nm["closure"] / sum(nm.values()))
            V, s_b, rho, r, c = geometry(xt)
            cs.append(c); rs.append(r)
            nmb = {k: float(np.linalg.norm(g)) for k, (_, g) in
                   decomposed_gradient(xt, top, None, p_b).items()}
            ids.append(nmb["closure"] / sum(nmb.values()) - r / (r + c))
    clo = float(np.linalg.norm(x0[-1] - x0[0]))
    f_bond = measure(x0, [(n - 1, 0)], 1.0, 400, rng, p_b)
    f_t5 = f5(n, rg, [clo])
    return dict(n=n, closure_A=round(clo, 2), f_allterms=float(np.mean(fs)),
                f_bondonly=f_bond, f_T5=f_t5, err_T5=f_bond / f_t5 - 1,
                c_derived=float(np.mean(cs)), r=float(np.mean(rs)),
                max_abs_identity_resid=float(np.max(np.abs(ids))))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ids", required=True)
    ap.add_argument("--seqres", required=True)
    ap.add_argument("--cache", default="/tmp/phase16_hits.npz")
    ap.add_argument("--procs", type=int, default=8)
    ap.add_argument("--stage", choices=["screen", "measure", "both"], default="both")
    o = ap.parse_args()

    ids = [l.strip().upper() for l in open(o.ids) if l.strip()]
    if o.stage in ("screen", "both") and not os.path.exists(o.cache):
        print(f"screening {len(ids)} entries deposited after 1 Jan 2024 ...", flush=True)
        store, stats = {}, {"OK": 0, "NOFILE": 0, "PARSEFAIL": 0}
        with Pool(o.procs) as pool:
            for k, (status, pid, hits) in enumerate(pool.imap_unordered(screen, ids, chunksize=4), 1):
                stats[status] += 1
                if status == "OK":
                    for ch, x in hits:
                        store[f"{pid}|{ch}"] = x
                if k % 200 == 0:
                    print(f"  {k}/{len(ids)}  qualifying chains so far: {len(store)}", flush=True)
        np.savez_compressed(o.cache, **store)
        print(f"screen done: {stats}; qualifying chains {len(store)}")
    if o.stage == "screen":
        return

    z = np.load(o.cache)
    seqres = load_seqres(o.seqres)
    ref89 = pd.read_csv(os.path.join(OUT, "phase9_pdb_population.csv"))
    excluded = set(ref89.pdb.str.upper()) | ORIGINAL_9

    rng = np.random.default_rng(20261215)
    rows, seen = [], {}
    for key in sorted(z.files):
        pid, ch = key.split("|")
        if pid in excluded:
            continue
        x0 = z[key]
        sq = seqres.get((pid, ch), f"__{pid}_{ch}")
        if sq in seen:
            continue
        seen[sq] = pid
        rows.append(dict(pdb=pid, chain=ch, seq=sq, **measure_structure(x0, rng)))
    dfp = pd.DataFrame(rows)

    print("=" * 80)
    print(f"candidate entries screened: {len(ids)}; qualifying chains: {len(z.files)}; "
          f"after one-per-sequence and exclusions: {len(dfp)}")
    if len(dfp) == 0:
        return
    dfp.drop(columns=["seq"]).round(4).to_csv(
        os.path.join(OUT, "phase16_prospective_wide.csv"), index=False)
    ev = len(dfp) >= MIN_SET
    tag = lambda ok: ("PASS" if ok else "FAIL") if ev else "NOT EVALUABLE"
    if not ev:
        print(f"UNDERPOWERED: fewer than {MIN_SET}; RW1-RW4 NOT EVALUABLE")

    ok1 = int((dfp.err_T5.abs() <= 0.10).sum())
    print(f"RW1 v5 within 10%: {ok1} of {len(dfp)} ({100*ok1/len(dfp):.0f}%); "
          f"threshold 90% -> {tag(ok1/len(dfp) >= 0.90)}")
    big = dfp[dfp.n >= 10]
    ok2 = int((big.f_allterms < 0.2).sum())
    print(f"RW2 all-terms share < 0.2, rings of 10+: {ok2} of {len(big)} "
          f"({100*ok2/max(len(big),1):.0f}%); threshold 80% -> "
          f"{tag(len(big) > 0 and ok2/len(big) >= 0.80)}")
    print(f"    all-terms share: median {dfp.f_allterms.median():.3f}, "
          f"max {dfp.f_allterms.max():.3f}, above 0.5: {int((dfp.f_allterms > 0.5).sum())}")
    ok3 = int(dfp.c_derived.between(1.05, 1.25).sum())
    print(f"RW3 derived c in [1.05, 1.25]: {ok3} of {len(dfp)} ({100*ok3/len(dfp):.0f}%); "
          f"threshold 90% -> {tag(ok3/len(dfp) >= 0.90)}")
    print(f"    c range {dfp.c_derived.min():.4f} to {dfp.c_derived.max():.4f}, "
          f"mean {dfp.c_derived.mean():.4f}; r mean {dfp.r.mean():.4f}, max {dfp.r.max():.4f}")
    sp = spearmanr(dfp.f_T5, dfp.f_bondonly)[0]
    print(f"RW4 Spearman(v5, measured) = {sp:.3f}; threshold 0.80 -> {tag(sp >= 0.80)}")
    mx = dfp.max_abs_identity_resid.max()
    print(f"RW5 identity worst draw = {mx:.2e}; threshold 1e-6 -> "
          f"{'PASS' if mx <= 1e-6 else 'FAIL'}")

    print("\nRW6 independence (descriptive)")
    base = pd.concat([
        pd.DataFrame([dict(pdb=r.pdb, chain=r.chain, n=r.n,
                           seq=seqres.get((r.pdb.upper(), r.chain), f"__{r.pdb}"), set="2024",
                           f_allterms=r.f_allterms, f_bondonly=r.f_bondonly, f_T5=r.f_T5,
                           err_T5=r.err) for r in ref89.itertuples()]),
        dfp.assign(set="prospective")[["pdb", "chain", "n", "seq", "set", "f_allterms",
                                       "f_bondonly", "f_T5", "err_T5"]]], ignore_index=True)
    cl = cluster({f"{r.pdb}_{r.chain}": r.seq for r in base.itertuples()})
    base["cluster"] = [cl[f"{r.pdb}_{r.chain}"] for r in base.itertuples()]
    base.drop(columns=["seq"]).round(4).to_csv(
        os.path.join(OUT, "phase16_clusters.csv"), index=False)
    for label, d in (("2024 set of 89", base[base.set == "2024"]),
                     ("prospective (wide)", base[base.set == "prospective"]),
                     ("pooled", base)):
        reps = d.sort_values("pdb").groupby("cluster").first()
        print(f"  {label}: {len(d)} structures, {d.cluster.nunique()} clusters "
              f"(effective n = {d.cluster.nunique()})")
        print(f"    per-structure: v5 within 10% {100*(d.err_T5.abs()<=.10).mean():.0f}%, "
              f"all-terms<0.2 {100*(d.f_allterms<.2).mean():.0f}%, "
              f"median share {d.f_allterms.median():.3f}")
        print(f"    per-cluster:   v5 within 10% {100*(reps.err_T5.abs()<=.10).mean():.0f}%, "
              f"all-terms<0.2 {100*(reps.f_allterms<.2).mean():.0f}%, "
              f"median share {reps.f_allterms.median():.3f}")
        if len(reps) > 2:
            print(f"    per-cluster Spearman = {spearmanr(reps.f_T5, reps.f_bondonly)[0]:.3f}")
    print(f"  largest clusters: {base.cluster.value_counts().head(6).tolist()}")
    print("=" * 80)


if __name__ == "__main__":
    main()
