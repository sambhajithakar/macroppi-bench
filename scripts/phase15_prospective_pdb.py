#!/usr/bin/env python3
"""Phase 15: prospective PDB test of law v5 and of the derived constant c.

Pre-registered in ../prereg/PREREGISTRATION_prospective_02Dec2026.md (RP1-RP5).
Real coordinates, wwPDB AWS mirror snapshot 20260101, accession date after 1 Jan 2024,
so no structure here could have influenced the law. Seed 20261214.

python3 phase15_prospective_pdb.py --ent-dir DIR --cif-dir DIR --seqres seqres.gz \
        --cands cands_raw.txt --pdb89-dir DIR
"""
import argparse, gzip, os, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phase1_closure import EnergyParams, Topology, decomposed_gradient, noise, parse_ca
from phase7_multi_restraint import measure
from phase7b_multi_restraint_v5 import f5

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
ORIGINAL_9 = {"9CDT", "9CDU", "9HGC", "9HGD", "9CDZ", "1SFI", "1JBL", "1NB1", "1K48"}
MIN_SET = 20          # below this the test is reported as underpowered (pre-registered)
LEN_LO, LEN_HI = 8, 60


# ---------------------------------------------------------------- coordinate readers

def ca_from_cif(path):
    """{auth_chain: (n,3) CA coordinates}, first model only."""
    cols, chains, in_loop, hdr = None, {}, False, []
    with open(path, encoding="latin-1") as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("_atom_site."):
                in_loop, hdr = True, hdr + [s.split(".", 1)[1]]
                continue
            if in_loop and cols is None:
                cols = {k: i for i, k in enumerate(hdr)}
            if cols is None:
                continue
            if s.startswith(("#", "loop_", "_")) or not s:
                if chains:
                    break
                continue
            f = s.split()
            if len(f) < len(cols) or f[0] not in ("ATOM", "HETATM"):
                continue
            if f[cols["label_atom_id"]].strip('"') != "CA":
                continue
            mdl = cols.get("pdbx_PDB_model_num")
            if mdl is not None and f[mdl] not in ("1", "."):
                continue
            ch = f[cols.get("auth_asym_id", cols["label_asym_id"])]
            try:
                xyz = [float(f[cols["Cartn_x"]]), float(f[cols["Cartn_y"]]), float(f[cols["Cartn_z"]])]
            except ValueError:
                continue
            chains.setdefault(ch, []).append(xyz)
    return {k: np.asarray(v, dtype=float) for k, v in chains.items()}


def ca_from_ent(path):
    chains = {}
    with open(path, encoding="latin-1") as fh:
        for line in fh:
            if line.startswith("ENDMDL"):
                break
            if not line.startswith(("ATOM", "HETATM")) or line[12:16].strip() != "CA":
                continue
            chains.setdefault(line[21], []).append(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return {k: np.asarray(v, dtype=float) for k, v in chains.items()}


def head_to_tail(x):
    if not (LEN_LO <= len(x) <= LEN_HI):
        return False
    d = np.linalg.norm(x[1:] - x[:-1], axis=1)
    return bool(d.min() >= 2.7 and d.max() <= 4.0
                and np.linalg.norm(x[-1] - x[0]) <= 5.0)


# ---------------------------------------------------------------- geometry and shares

def geometry(x, b0=3.8):
    d = x[1:] - x[:-1]
    L = np.linalg.norm(d, axis=1)
    dev = L - b0
    u = d / L[:, None]
    cos_t = np.einsum("ij,ij->i", u[:-1], u[1:])
    den = float(np.sum(dev ** 2))
    rho = float(np.sum(dev[:-1] * dev[1:] * cos_t)) / den if den > 1e-30 else 0.0
    V = abs(float(np.linalg.norm(x[-1] - x[0])) - b0)
    s_b = float(np.sqrt(np.mean(dev ** 2)))
    return V, s_b, rho, V / (max(s_b, 1e-12) * np.sqrt(len(x) - 1)), float(np.sqrt(max(1 - rho, 0.0)))


def measure_structure(x0, rng):
    n = len(x0)
    rg = float(np.sqrt(((x0 - x0.mean(0)) ** 2).sum(1).mean()))
    top, p_all = Topology(n), EnergyParams()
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
                   decomposed_gradient(xt, top, None,
                                       EnergyParams(k_angle=0.0, k_steric=0.0)).items()}
            ids.append(nmb["closure"] / sum(nmb.values()) - r / (r + c))
    clo = float(np.linalg.norm(x0[-1] - x0[0]))
    f_bond = measure(x0, [(n - 1, 0)], 1.0, 400, rng, EnergyParams(k_angle=0.0, k_steric=0.0))
    f_t5 = f5(n, rg, [clo])
    return dict(n=n, closure_A=round(clo, 2), f_allterms=float(np.mean(fs)),
                f_bondonly=f_bond, f_T5=f_t5, err_T5=f_bond / f_t5 - 1,
                c_derived=float(np.mean(cs)), r=float(np.mean(rs)),
                max_abs_identity_resid=float(np.max(np.abs(ids))))


# ---------------------------------------------------------------- clustering (RP5)

def lcs_identity(a, b):
    """len(longest common subsequence) / len(shorter). Gap-free scoring, our own code.
    A crude identity measure, stated as such: it never underestimates divergence less
    than a gapped alignment would, so clusters it forms are not spuriously large."""
    if not a or not b:
        return 0.0
    if len(a) > len(b):
        a, b = b, a
    prev = np.zeros(len(b) + 1, dtype=np.int32)
    for ca in a:
        cur = np.zeros(len(b) + 1, dtype=np.int32)
        for j, cb in enumerate(b, 1):
            cur[j] = prev[j - 1] + 1 if ca == cb else max(prev[j], cur[j - 1])
        prev = cur
    return float(prev[-1]) / len(a)


def cluster(seqs, thresh=0.70):
    """Single linkage on LCS identity. seqs: {key: sequence}. -> {key: cluster id}"""
    keys = list(seqs)
    parent = {k: k for k in keys}

    def find(k):
        while parent[k] != k:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    for i, a in enumerate(keys):
        for b in keys[i + 1:]:
            if find(a) == find(b):
                continue
            if lcs_identity(seqs[a], seqs[b]) >= thresh:
                parent[find(b)] = find(a)
    roots = {}
    return {k: roots.setdefault(find(k), len(roots)) for k in keys}


# ---------------------------------------------------------------- main

def load_seqres(path):
    seq = {}
    with gzip.open(path, "rt", encoding="latin-1") as fh:
        h = None
        for line in fh:
            if line.startswith(">"):
                h = line[1:].split()[0]
            elif h:
                pid, _, ch = h.partition("_")
                seq[(pid.upper(), ch)] = line.strip()
                h = None
    return seq


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ent-dir", required=True)
    ap.add_argument("--cif-dir", required=True)
    ap.add_argument("--seqres", required=True)
    ap.add_argument("--cands", required=True)
    ap.add_argument("--pdb89-dir", required=True)
    o = ap.parse_args()

    rng = np.random.default_rng(20261214)
    seqres = load_seqres(o.seqres)
    ref89 = pd.read_csv(os.path.join(OUT, "phase9_pdb_population.csv"))
    excluded = set(ref89.pdb.str.upper()) | ORIGINAL_9

    names = {}
    for line in open(o.cands, encoding="latin-1"):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2:
            names[f[0].upper()] = f[1]

    n_no_coords = n_name_only = 0
    rows, seen_seq = [], {}
    for pid in sorted(names):
        if pid in excluded:
            continue
        ent = os.path.join(o.ent_dir, f"{pid}.ent")
        cif = os.path.join(o.cif_dir, f"{pid}.cif")
        try:
            chains = ca_from_ent(ent) if os.path.exists(ent) else (
                ca_from_cif(cif) if os.path.exists(cif) else None)
        except Exception:
            chains = None
        if not chains:
            n_no_coords += 1
            continue
        hit = False
        for ch, x0 in sorted(chains.items()):
            if not head_to_tail(x0):
                continue
            sq = seqres.get((pid, ch), f"__{pid}_{ch}")
            if sq in seen_seq:
                continue
            seen_seq[sq] = pid
            hit = True
            rows.append(dict(pdb=pid, chain=ch, seq=sq, name=names[pid][:70],
                             **measure_structure(x0, rng)))
        if not hit:
            n_name_only += 1

    dfp = pd.DataFrame(rows)
    print("=" * 80)
    print(f"candidates named cyclic and deposited after 1 Jan 2024: {len(names)}")
    print(f"  no coordinate file retrievable in either format: {n_no_coords}")
    print(f"  retrieved but no chain passing the head-to-tail geometry rule: {n_name_only}")
    print(f"  PROSPECTIVE SET: {len(dfp)} structures")
    if len(dfp) == 0:
        print("nothing to test; stopping")
        return
    dfp.drop(columns=["seq"]).round(4).to_csv(
        os.path.join(OUT, "phase15_prospective.csv"), index=False)

    if len(dfp) < MIN_SET:
        print(f"UNDERPOWERED: fewer than {MIN_SET} structures. RP1-RP4 reported as NOT EVALUABLE, "
              f"descriptive numbers only.")
    pd.set_option("display.width", 220)
    print(dfp[["pdb", "chain", "n", "f_allterms", "f_bondonly", "f_T5", "err_T5",
               "c_derived", "r"]].round(3).to_string(index=False))

    ev = len(dfp) >= MIN_SET
    tag = lambda ok: ("PASS" if ok else "FAIL") if ev else "NOT EVALUABLE"

    ok1 = int((dfp.err_T5.abs() <= 0.10).sum())
    print(f"\nRP1 v5 within 10%: {ok1} of {len(dfp)} ({100*ok1/len(dfp):.0f}%); "
          f"threshold 90% -> {tag(ok1/len(dfp) >= 0.90)}")

    big = dfp[dfp.n >= 10]
    ok2 = int((big.f_allterms < 0.2).sum())
    print(f"RP2 all-terms share < 0.2 among rings of 10+ residues: {ok2} of {len(big)} "
          f"({100*ok2/max(len(big),1):.0f}%); threshold 80% -> "
          f"{tag(len(big) > 0 and ok2/len(big) >= 0.80)}")
    print(f"    max all-terms share = {dfp.f_allterms.max():.3f}; median = {dfp.f_allterms.median():.3f}")

    ok3 = int(dfp.c_derived.between(1.05, 1.25).sum())
    print(f"RP3 derived c in [1.05, 1.25]: {ok3} of {len(dfp)} ({100*ok3/len(dfp):.0f}%); "
          f"threshold 90% -> {tag(ok3/len(dfp) >= 0.90)}")
    print(f"    measured c range {dfp.c_derived.min():.4f} to {dfp.c_derived.max():.4f}, "
          f"mean {dfp.c_derived.mean():.4f}; mean r = {dfp.r.mean():.4f}")
    print(f"    identity residual, worst single draw over the whole set: "
          f"{dfp.max_abs_identity_resid.max():.2e}")

    sp = spearmanr(dfp.f_T5, dfp.f_bondonly)[0] if len(dfp) > 2 else float("nan")
    print(f"RP4 Spearman(v5, measured) = {sp:.3f}; threshold 0.80 -> {tag(sp >= 0.80)}")

    # ---------------- RP5: independence correction, descriptive
    print("\nRP5 independence correction (descriptive, no pass/fail)")
    old = []
    for rec in ref89.itertuples():
        path = os.path.join(o.pdb89_dir, f"{rec.pdb}.ent")
        sq = seqres.get((rec.pdb.upper(), rec.chain), f"__{rec.pdb}")
        old.append(dict(pdb=rec.pdb, chain=rec.chain, n=rec.n, seq=sq, set="2024",
                        f_allterms=rec.f_allterms, f_bondonly=rec.f_bondonly,
                        f_T5=rec.f_T5, err_T5=rec.err))
    dfo = pd.DataFrame(old)
    dfp2 = dfp.assign(set="prospective")[["pdb", "chain", "n", "seq", "set", "f_allterms",
                                          "f_bondonly", "f_T5", "err_T5"]]
    both = pd.concat([dfo, dfp2], ignore_index=True)
    cl = cluster({f"{r.pdb}_{r.chain}": r.seq for r in both.itertuples()})
    both["cluster"] = [cl[f"{r.pdb}_{r.chain}"] for r in both.itertuples()]
    both.drop(columns=["seq"]).round(4).to_csv(
        os.path.join(OUT, "phase15_clusters.csv"), index=False)

    for label, d in (("2024 set of 89", both[both.set == "2024"]),
                     ("prospective", both[both.set == "prospective"]),
                     ("pooled", both)):
        reps = d.sort_values("pdb").groupby("cluster").first()
        print(f"  {label}: {len(d)} structures in {d.cluster.nunique()} clusters "
              f"(effective n = {d.cluster.nunique()})")
        print(f"    per-structure: v5 within 10% {100*(d.err_T5.abs()<=.10).mean():.0f}%, "
              f"all-terms<0.2 {100*(d.f_allterms<.2).mean():.0f}%, "
              f"median all-terms share {d.f_allterms.median():.3f}")
        print(f"    per-cluster:   v5 within 10% {100*(reps.err_T5.abs()<=.10).mean():.0f}%, "
              f"all-terms<0.2 {100*(reps.f_allterms<.2).mean():.0f}%, "
              f"median all-terms share {reps.f_allterms.median():.3f}")
        if len(reps) > 2:
            print(f"    per-cluster Spearman(v5, measured) = "
                  f"{spearmanr(reps.f_T5, reps.f_bondonly)[0]:.3f}")
    sizes = both.cluster.value_counts()
    print(f"  largest clusters: {sizes.head(5).tolist()} members")
    print("=" * 80)


if __name__ == "__main__":
    main()
