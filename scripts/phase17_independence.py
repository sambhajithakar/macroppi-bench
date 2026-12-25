#!/usr/bin/env python3
"""Phase 17: independence correction done properly.

RP5 and RW6 used an LCS-based identity with single linkage. That method is not robust:
on 96 sequences it gave 24 clusters, and on 105 sequences (the same 89 plus a different
prospective set) it gave 1, because LCS without gap penalties is permissive and single
linkage chains clusters together through one permissive pair. This script replaces it and
reports the replacement's sensitivity, so the effective sample size quoted in the paper is
not an artefact of one arbitrary choice.

Method: global Needleman-Wunsch alignment (match +1, mismatch -1, gap -2),
identity = matched residues / length of the shorter sequence. **Complete linkage**, so every
member of a cluster is above the threshold against every other member. Reported at
thresholds 0.50, 0.70 and 0.90, under complete and single linkage, for both sets and pooled.

Descriptive. No pass/fail. Seed-free (deterministic).

python3 phase17_independence.py --seqres seqres.gz --pdb89-dir DIR
"""
import argparse, os, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase15_prospective_pdb import load_seqres

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
MATCH, MISMATCH, GAP = 1.0, -1.0, -2.0


def nw_identity(a, b):
    """Global alignment identity = matches / len(shorter). Deterministic."""
    if not a or not b:
        return 0.0
    na, nb = len(a), len(b)
    # score and match-count DP
    S = np.full((na + 1, nb + 1), -np.inf)
    M = np.zeros((na + 1, nb + 1), dtype=np.int32)
    S[0, :] = GAP * np.arange(nb + 1)
    S[:, 0] = GAP * np.arange(na + 1)
    for i in range(1, na + 1):
        ai = a[i - 1]
        for j in range(1, nb + 1):
            diag = S[i - 1, j - 1] + (MATCH if ai == b[j - 1] else MISMATCH)
            up, left = S[i - 1, j] + GAP, S[i, j - 1] + GAP
            best = max(diag, up, left)
            S[i, j] = best
            if best == diag:
                M[i, j] = M[i - 1, j - 1] + (1 if ai == b[j - 1] else 0)
            elif best == up:
                M[i, j] = M[i - 1, j]
            else:
                M[i, j] = M[i, j - 1]
    return float(M[na, nb]) / min(na, nb)


def linkage_clusters(keys, ident, thresh, complete):
    """Agglomerative clustering from a precomputed identity matrix."""
    groups = [[k] for k in keys]
    idx = {k: i for i, k in enumerate(keys)}
    merged = True
    while merged:
        merged = False
        for a in range(len(groups)):
            for b in range(a + 1, len(groups)):
                vals = [ident[idx[x], idx[y]] for x in groups[a] for y in groups[b]]
                link = min(vals) if complete else max(vals)
                if link >= thresh:
                    groups[a] = groups[a] + groups[b]
                    del groups[b]
                    merged = True
                    break
            if merged:
                break
    return {k: ci for ci, g in enumerate(groups) for k in g}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seqres", required=True)
    o = ap.parse_args()
    seqres = load_seqres(o.seqres)

    ref89 = pd.read_csv(os.path.join(OUT, "phase9_pdb_population.csv"))
    rows = [dict(pdb=r.pdb, chain=r.chain, n=r.n, set="2024", f_allterms=r.f_allterms,
                 f_bondonly=r.f_bondonly, f_T5=r.f_T5, err_T5=r.err) for r in ref89.itertuples()]
    wide_path = os.path.join(OUT, "phase16_prospective_wide.csv")
    if os.path.exists(wide_path):
        for r in pd.read_csv(wide_path).itertuples():
            rows.append(dict(pdb=r.pdb, chain=r.chain, n=r.n, set="prospective",
                             f_allterms=r.f_allterms, f_bondonly=r.f_bondonly,
                             f_T5=r.f_T5, err_T5=r.err_T5))
    df = pd.DataFrame(rows)
    df["key"] = df.pdb + "_" + df.chain
    df["seq"] = [seqres.get((r.pdb.upper(), r.chain), "") for r in df.itertuples()]
    missing = int((df.seq == "").sum())
    df = df[df.seq != ""].reset_index(drop=True)
    print(f"{len(df)} structures with a SEQRES sequence ({missing} dropped for want of one)")

    keys = df.key.tolist()
    seqs = dict(zip(df.key, df.seq))
    print("computing pairwise global-alignment identities ...", flush=True)
    ident = np.eye(len(keys))
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            ident[i, j] = ident[j, i] = nw_identity(seqs[keys[i]], seqs[keys[j]])
    np.save(os.path.join(OUT, "phase17_identity_matrix.npy"), ident)
    print(f"identity matrix: median off-diagonal {np.median(ident[np.triu_indices(len(keys),1)]):.3f}, "
          f"max {ident[np.triu_indices(len(keys),1)].max():.3f}")

    out = []
    for complete in (True, False):
        for th in (0.50, 0.70, 0.90):
            cl = linkage_clusters(keys, ident, th, complete)
            df["cluster"] = [cl[k] for k in df.key]
            for label, d in (("2024", df[df.set == "2024"]),
                             ("prospective", df[df.set == "prospective"]),
                             ("pooled", df)):
                if not len(d):
                    continue
                reps = d.sort_values("pdb").groupby("cluster").first()
                out.append(dict(linkage="complete" if complete else "single", thresh=th,
                                subset=label, n_struct=len(d), n_clusters=d.cluster.nunique(),
                                largest=int(d.cluster.value_counts().iloc[0]),
                                v5_within10_struct=float((d.err_T5.abs() <= .10).mean()),
                                v5_within10_clust=float((reps.err_T5.abs() <= .10).mean()),
                                below02_struct=float((d.f_allterms < .2).mean()),
                                below02_clust=float((reps.f_allterms < .2).mean()),
                                median_share_struct=float(d.f_allterms.median()),
                                median_share_clust=float(reps.f_allterms.median()),
                                spearman_clust=float(spearmanr(reps.f_T5, reps.f_bondonly)[0])
                                if len(reps) > 2 else np.nan))
    res = pd.DataFrame(out)
    res.round(4).to_csv(os.path.join(OUT, "phase17_independence.csv"), index=False)
    pd.set_option("display.width", 250)
    print(res.round(3).to_string(index=False))
    print("\nThe effective sample size to quote is the complete-linkage cluster count at 0.70 "
          "for the pooled set:")
    row = res[(res.linkage == "complete") & (res.thresh == 0.70) & (res.subset == "pooled")].iloc[0]
    print(f"  {int(row.n_struct)} structures -> {int(row.n_clusters)} clusters "
          f"(largest {int(row.largest)}); v5 within 10% per cluster {row.v5_within10_clust:.0%}; "
          f"all-terms share < 0.2 per cluster {row.below02_clust:.0%}")


if __name__ == "__main__":
    main()
