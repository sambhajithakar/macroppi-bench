#!/usr/bin/env python3
"""Phase 24: prospective PDB test of law v5 and of the derived constant c, live archive.

Pre-registered in ../prereg/PREREGISTRATION_prospective_live_25Dec2026.md (LP1-LP6).
Seed 20261225. Third look at the question phases 15 and 16 left NOT EVALUABLE; see the
plan file for why a third look is registered and what is unchanged from Phase 16.

Source: the live RCSB/wwPDB archive as served on 25 December 2026. The wwPDB AWS mirror's
newest snapshot carrying coordinates is still 20260101, the one phases 15 and 16 used, so
there is no newer snapshot to rerun against.

All analysis code is imported unchanged from phases 15, 16 and 17; only the candidate
source and the fetch layer are new here.

python3 phase24_prospective_live.py --ids candidates.txt --cache /tmp/phase24_hits.npz
"""
import argparse, gzip, json, os, subprocess, sys
import numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase15_prospective_pdb import (ca_from_cif, ca_from_ent, geometry, load_seqres,
                                     measure_structure, head_to_tail, LEN_LO, LEN_HI,
                                     ORIGINAL_9, MIN_SET)
from phase17_independence import nw_identity, linkage_clusters

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
BASE = "https://files.rcsb.org/download"
SEED = 20261225
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
       "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
       "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
       "MSE": "M", "SEC": "U", "PYL": "O"}


def _fetch(url):
    p = subprocess.run(["curl", "-s", "--max-time", "180", url], capture_output=True)
    if p.returncode != 0 or len(p.stdout) < 100:
        return None
    try:
        return gzip.decompress(p.stdout).decode("latin-1")
    except Exception:
        return None


def seqres_from_ent(txt):
    """{chain: one-letter SEQRES sequence} from PDB-format text."""
    out = {}
    for line in txt.splitlines():
        if line.startswith("SEQRES"):
            ch = line[11]
            out.setdefault(ch, []).extend(AA3.get(r, "X") for r in line[19:].split())
    return {k: "".join(v) for k, v in out.items()}


def observed_seq(txt, chain):
    """Fallback sequence: residue names of the CA atoms of one chain, in file order."""
    seq, seen = [], set()
    for line in txt.splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM", "HETATM")) or line[12:16].strip() != "CA":
            continue
        if line[21] != chain:
            continue
        key = line[22:27]
        if key in seen:
            continue
        seen.add(key)
        seq.append(AA3.get(line[17:20].strip(), "X"))
    return "".join(seq)


def seqs_for(pid):
    """(pid, {chain: SEQRES sequence}) for a reference entry, geometry rule not applied."""
    txt = _fetch(f"{BASE}/{pid.lower()}.pdb.gz")
    if txt is None:
        return (pid, {})
    sr = seqres_from_ent(txt)
    for ch in list(sr):
        if not sr[ch]:
            sr[ch] = observed_seq(txt, ch)
    return (pid, {k: v for k, v in sr.items() if v})


def screen(pid):
    """Return (status, pid, [(chain, coords, sequence)]) for chains passing the geometry rule."""
    lid = pid.lower()
    txt, fmt = _fetch(f"{BASE}/{lid}.pdb.gz"), "pdb"
    reader = ca_from_ent
    if txt is None:
        txt, fmt = _fetch(f"{BASE}/{lid}.cif.gz"), "cif"
        reader = ca_from_cif
    if txt is None:
        return ("NOFILE", pid, None)
    tmp = f"/tmp/_p24_{os.getpid()}_{pid}"
    try:
        with open(tmp, "w", encoding="latin-1") as fh:
            fh.write(txt)
        chains = reader(tmp)
    except Exception:
        return ("PARSEFAIL", pid, None)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    sr = seqres_from_ent(txt) if fmt == "pdb" else {}
    hits = []
    for ch, x in sorted(chains.items()):
        if not head_to_tail(x):
            continue
        sq = sr.get(ch) or (observed_seq(txt, ch) if fmt == "pdb" else "")
        hits.append((ch, x, sq))
    return ("OK", pid, hits)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ids", required=True)
    ap.add_argument("--cache", default="/tmp/phase24_hits.npz")
    ap.add_argument("--procs", type=int, default=8)
    ap.add_argument("--stage", choices=["screen", "measure", "both"], default="both")
    o = ap.parse_args()
    seqpath = o.cache + ".seq.json"

    ids = [l.strip().upper() for l in open(o.ids) if l.strip()]
    if o.stage in ("screen", "both") and not os.path.exists(o.cache):
        print(f"screening {len(ids)} entries released on or after 1 Jan 2026 ...", flush=True)
        store, seqs, stats = {}, {}, {"OK": 0, "NOFILE": 0, "PARSEFAIL": 0}
        with Pool(o.procs) as pool:
            for k, (status, pid, hits) in enumerate(
                    pool.imap_unordered(screen, ids, chunksize=4), 1):
                stats[status] += 1
                if status == "OK":
                    for ch, x, sq in hits:
                        store[f"{pid}|{ch}"] = x
                        seqs[f"{pid}|{ch}"] = sq
                if k % 200 == 0:
                    print(f"  {k}/{len(ids)}  qualifying chains so far: {len(store)}", flush=True)
        np.savez_compressed(o.cache, **store)
        json.dump(seqs, open(seqpath, "w"))
        print(f"screen done: {stats}; qualifying chains {len(store)}", flush=True)
    if o.stage == "screen":
        return

    z = np.load(o.cache)
    seqs = json.load(open(seqpath))
    ref89 = pd.read_csv(os.path.join(OUT, "phase9_pdb_population.csv"))
    prev = set()
    for f in ("phase15_prospective.csv", "phase16_prospective_wide.csv"):
        p = os.path.join(OUT, f)
        if os.path.exists(p):
            prev |= set(pd.read_csv(p).pdb.str.upper())
    excluded = set(ref89.pdb.str.upper()) | ORIGINAL_9 | prev
    overlap = sorted({k.split("|")[0] for k in z.files} & excluded)

    rng = np.random.default_rng(SEED)
    rows, seen = [], {}
    for key in sorted(z.files):
        pid, ch = key.split("|")
        if pid in excluded:
            continue
        sq = seqs.get(key) or f"__{pid}_{ch}"
        if sq in seen:
            continue
        seen[sq] = pid
        rows.append(dict(pdb=pid, chain=ch, seq=sq, **measure_structure(z[key], rng)))
    dfp = pd.DataFrame(rows)

    print("=" * 80)
    print("Phase 24, live RCSB archive 25 Dec 2026, release date on or after 1 Jan 2026")
    print(f"candidate entries screened: {len(ids)}; qualifying chains: {len(z.files)}; "
          f"after one-per-sequence and exclusions: {len(dfp)}")
    print(f"overlap with the original 9, the 89, phase 15 and phase 16: "
          f"{len(overlap)} {overlap if overlap else ''}")
    if len(dfp) == 0:
        print(f"UNDERPOWERED: 0 structures, fewer than {MIN_SET}. LP1-LP5 NOT EVALUABLE.")
        return
    dfp.drop(columns=["seq"]).round(4).to_csv(
        os.path.join(OUT, "phase24_prospective_live.csv"), index=False)

    ev = len(dfp) >= MIN_SET
    tag = lambda ok: ("PASS" if ok else "FAIL") if ev else "NOT EVALUABLE"
    if not ev:
        print(f"UNDERPOWERED: fewer than {MIN_SET} structures. LP1-LP4 reported as "
              f"NOT EVALUABLE; numbers below are descriptive only and are not a pass.")

    pd.set_option("display.width", 220)
    print(dfp[["pdb", "chain", "n", "closure_A", "f_allterms", "f_bondonly", "f_T5",
               "err_T5", "c_derived", "r"]].round(3).to_string(index=False))

    ok1 = int((dfp.err_T5.abs() <= 0.10).sum())
    print(f"\nLP1 v5 within 10%: {ok1} of {len(dfp)} ({100*ok1/len(dfp):.0f}%); "
          f"threshold 90% -> {tag(ok1/len(dfp) >= 0.90)}")
    big = dfp[dfp.n >= 10]
    ok2 = int((big.f_allterms < 0.2).sum())
    print(f"LP2 all-terms share < 0.2, rings of 10+: {ok2} of {len(big)} "
          f"({100*ok2/max(len(big),1):.0f}%); threshold 80% -> "
          f"{tag(len(big) > 0 and ok2/len(big) >= 0.80)}")
    print(f"    all-terms share: median {dfp.f_allterms.median():.3f}, "
          f"max {dfp.f_allterms.max():.3f}, above 0.5: {int((dfp.f_allterms > 0.5).sum())}")
    ok3 = int(dfp.c_derived.between(1.05, 1.25).sum())
    print(f"LP3 derived c in [1.05, 1.25]: {ok3} of {len(dfp)} ({100*ok3/len(dfp):.0f}%); "
          f"threshold 90% -> {tag(ok3/len(dfp) >= 0.90)}")
    print(f"    c range {dfp.c_derived.min():.4f} to {dfp.c_derived.max():.4f}, "
          f"mean {dfp.c_derived.mean():.4f}; r mean {dfp.r.mean():.4f}, max {dfp.r.max():.4f}")
    if len(dfp) > 2:
        sp = spearmanr(dfp.f_T5, dfp.f_bondonly)[0]
        print(f"LP4 Spearman(v5, measured) = {sp:.3f}; threshold 0.80 -> {tag(sp >= 0.80)}")
    mx = dfp.max_abs_identity_resid.max()
    print(f"LP5 identity worst draw = {mx:.2e}; threshold 1e-6 -> "
          f"{'PASS' if mx <= 1e-6 else 'FAIL'}")

    # ---- LP6: clusters by the phase 17 method, complete linkage at 0.70, descriptive
    print("\nLP6 independence (descriptive; phase 17 method, complete linkage at 0.70)")
    base = pd.concat([
        ref89.assign(set="2024").rename(columns={"err": "err_T5"})[
            ["pdb", "chain", "n", "set", "f_allterms", "f_bondonly", "f_T5", "err_T5"]],
        dfp.assign(set="prospective_live")[
            ["pdb", "chain", "n", "set", "f_allterms", "f_bondonly", "f_T5", "err_T5"]],
    ], ignore_index=True)
    seq_map = {f"{r.pdb}_{r.chain}": r.seq for r in dfp.itertuples()}
    need = sorted({r.pdb.upper() for r in ref89.itertuples()})
    with Pool(o.procs) as pool:
        for pid, sr in pool.imap_unordered(seqs_for, need, chunksize=2):
            for ch, sq in sr.items():
                seq_map.setdefault(f"{pid}_{ch}", sq)
    keys = [k for k in (f"{r.pdb}_{r.chain}" for r in base.itertuples()) if k in seq_map]
    if len(keys) >= 2:
        ident = np.zeros((len(keys), len(keys)))
        for i, a in enumerate(keys):
            for j in range(i + 1, len(keys)):
                ident[i, j] = ident[j, i] = nw_identity(seq_map[a], seq_map[keys[j]])
        cl = linkage_clusters(keys, ident, 0.70, True)
        base["key"] = [f"{r.pdb}_{r.chain}" for r in base.itertuples()]
        base["cluster"] = base.key.map(cl)
        base.drop(columns=["key"]).round(4).to_csv(
            os.path.join(OUT, "phase24_clusters.csv"), index=False)
        for label, d in (("prospective (live)", base[base.set == "prospective_live"]),
                         ("pooled with the 2024 set", base)):
            d = d.dropna(subset=["cluster"])
            if not len(d):
                continue
            reps = d.sort_values("pdb").groupby("cluster").first()
            print(f"  {label}: {len(d)} structures, {int(d.cluster.nunique())} clusters "
                  f"(effective n = {int(d.cluster.nunique())})")
            print(f"    per-structure: v5 within 10% {100*(d.err_T5.abs()<=.10).mean():.0f}%, "
                  f"all-terms<0.2 {100*(d.f_allterms<.2).mean():.0f}%, "
                  f"median share {d.f_allterms.median():.3f}")
            print(f"    per-cluster:   v5 within 10% {100*(reps.err_T5.abs()<=.10).mean():.0f}%, "
                  f"all-terms<0.2 {100*(reps.f_allterms<.2).mean():.0f}%, "
                  f"median share {reps.f_allterms.median():.3f}")
            if len(reps) > 2:
                print(f"    per-cluster Spearman = "
                      f"{spearmanr(reps.f_T5, reps.f_bondonly)[0]:.3f}")
    else:
        print("  too few sequences to cluster")
    print("=" * 80)


if __name__ == "__main__":
    main()
