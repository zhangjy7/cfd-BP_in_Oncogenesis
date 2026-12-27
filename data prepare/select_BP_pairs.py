#!/usr/bin/env python3
"""
This script to select the clustered BP pairs.

Takes the output of cluster_BP_pairs.py (Human_ClustAll_mir.csv, Human_Clust_mir.json) and
  1. adds q-values  (Pair_Gene_qV, AreaGene_qV, ClustGene_qV) 
  2. adds the 'Lin' column 
  3. adds TF1_Gene2 / Gene1_TF2: number of clustered genes of BP A (B) that are TFs
  4. optionally adds the pan-tissue correlations Coef.healthy / Coef.cancer
  5. selects the BP pairs
    comb_BPs = ( ClustGene_qV < 0.05  OR  TF1_Gene2*Gene1_TF2 != 0  OR  Pair_TF != 0 )  AND  Lin < 0.05
and update HC_All_mir.csv   the complete table (row i of this file is pair i of Human_Clust_mir.json)
and write  comb_BPs.txt

Usage
  python select_BP_pairs.py --clust-dir out --data-dir datasets --out-dir out \
         [--lin-file Lin.csv] [--corcoef-dir CorCoef --corcoef-prefix CorCoef_cbBP_mir_All2_]
"""
import argparse
import glob
import json
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy import interpolate


def qvalue(pv, pi0=None):
    """Storey q-values, identical algorithm to the notebook's estimate() (numpy-only)."""
    pv = np.asarray(pv, dtype=float)
    assert pv.min() >= 0 and pv.max() <= 1, "p-values must be in [0, 1]"
    m = float(len(pv))
    if pi0 is None:
        if len(pv) < 100:
            pi0 = 1.0
        else:
            lam = np.arange(0, 0.90, 0.01)
            counts = np.array([(pv > l).sum() for l in lam])
            est = counts / (m * (1 - lam))
            pi0 = float(interpolate.splev(lam[-1], interpolate.splrep(lam, est, k=3)))
            pi0 = min(pi0, 1.0)
    order = np.argsort(pv)
    p = pv[order]
    raw = pi0 * m * p / (np.arange(len(p)) + 1.0)
    raw[-1] = min(raw[-1], 1.0)
    q = np.minimum.accumulate(raw[::-1])[::-1]
    out = np.empty_like(q)
    out[order] = q
    return out


def clustered_tf_counts(json_path, gene_coord, tf_names, mir_names):
    """For every pair: number of clustered genes of A (B) whose symbol is a TF (and optionally a microRNA)."""
    name = gene_coord.dropna(subset=["external_gene_name"]).drop_duplicates("ensembl_gene_id")
    name = name.set_index("ensembl_gene_id")["external_gene_name"]
    flag = name.isin(tf_names).astype(int)
    if mir_names:
        flag = flag + name.str.lower().isin(mir_names).astype(int)
    flag = flag.to_dict()
    with open(json_path) as f:
        cg = json.load(f)["Clustered_Gene"]
    ta = np.fromiter((sum(flag.get(g, 0) for g in e["clust_GeneA"]) for e in cg), dtype=int, count=len(cg))
    tb = np.fromiter((sum(flag.get(g, 0) for g in e["clust_GeneB"]) for e in cg), dtype=int, count=len(cg))
    return ta, tb


def read_corcoef(directory, prefix, clust):
    files = glob.glob(os.path.join(directory, prefix + "*.csv"))
    key = lambda f: int(re.findall(r"(\d+)\.csv$", f)[0])
    files = sorted(files, key=key)
    if not files:
        sys.exit("no files %s*.csv in %s" % (prefix, directory))
    cc = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    if len(cc) != len(clust):
        sys.exit("CorCoef files have %d rows, the table has %d" % (len(cc), len(clust)))
    if not (cc["BP2"].values == clust["BP_indexB"].values).all():   # check used in the notebook
        sys.exit("BP2 of the CorCoef files does not match BP_indexB of the table (row order differs)")
    return cc[["Coef.healthy", "Coef.cancer"]]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--clust-dir", default=".", help="folder with Human_ClustAll_mir.csv and Human_Clust_mir.json")
    ap.add_argument("--data-dir", default=".", help="folder with Gene_coord.csv, TFs.txt (and mirRNA_mirbase.txt)")
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--lin-file", help="csv/tsv with a column 'Lin' (one row per pair, same order)")
    ap.add_argument("--corcoef-dir", help="folder with the CorCoef_cbBP_mir_All*_<n>.csv chunks")
    ap.add_argument("--corcoef-prefix", default="CorCoef_cbBP_mir_All2_")
    ap.add_argument("--count-mirna", action="store_true", help="also count microRNAs in TF1_Gene2/Gene1_TF2")
    ap.add_argument("--q-thresh", type=float, default=0.05)
    ap.add_argument("--lin-thresh", type=float, default=0.05)
    a = ap.parse_args()

    t = pd.read_csv(os.path.join(a.clust_dir, "Human_ClustAll_mir.csv"))
    print("pairs:", len(t))

    for col in ["Pair_Gene", "AreaGene", "ClustGene"]:
        t[col + "_qV"] = qvalue(t[col + "_pV"].values)

    if a.lin_file:
        lin = pd.read_csv(a.lin_file, sep=None, engine="python") if not a.lin_file.endswith((".csv", ".txt")) \
            else pd.read_csv(a.lin_file, sep="[,;\t]", engine="python")
        if "Lin" not in lin.columns:
            sys.exit("--lin-file needs a column named 'Lin' (found: %s)" % list(lin.columns))
        if len(lin) != len(t):
            sys.exit("--lin-file has %d rows, the table has %d" % (len(lin), len(t)))
        t.insert(t.columns.get_loc("ClustTF_pV") + 1, "Lin", lin["Lin"].values)
    else:
        print("WARNING: no --lin-file; the condition Lin < %g is not applied" % a.lin_thresh)

    gc = pd.read_csv(os.path.join(a.data_dir, "Gene_coord.csv"))
    tf = pd.read_csv(os.path.join(a.data_dir, "TFs.txt"), sep="\t", dtype=str)
    tf_names = set(tf.loc[tf["DbTF"] == "yes", "gene_symbol"].dropna())
    mir = None
    if a.count_mirna:
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from make_BP_json import mirna_names_from_mirbase
        mir = {x.lower() for x in mirna_names_from_mirbase(os.path.join(a.data_dir, "mirRNA_mirbase.txt"))}
    ta, tb = clustered_tf_counts(os.path.join(a.clust_dir, "Human_Clust_mir.json"), gc, tf_names, mir)
    if len(ta) != len(t):
        sys.exit("Human_Clust_mir.json has %d pairs, the table has %d" % (len(ta), len(t)))
    t["TF1_Gene2"], t["Gene1_TF2"] = ta, tb

    if a.corcoef_dir:
        t = pd.concat([t, read_corcoef(a.corcoef_dir, a.corcoef_prefix, t)], axis=1)

    a1 = t["ClustGene_qV"] < a.q_thresh
    b1 = (t["TF1_Gene2"] * t["Gene1_TF2"]) != 0
    c1 = t["Pair_TF"] != 0
    sel = a1 | b1 | c1
    if "Lin" in t.columns:
        sel &= t["Lin"] < a.lin_thresh
    idx = np.where(sel.values)[0]
    print("ClustGene_qV<%g: %d | TF1_Gene2*Gene1_TF2!=0: %d | Pair_TF!=0: %d | selected: %d"
          % (a.q_thresh, a1.sum(), b1.sum(), c1.sum(), len(idx)))

    os.makedirs(a.out_dir, exist_ok=True)
    t.to_csv(os.path.join(a.out_dir, "HC_All_mir3.csv"), index=False)
    with open(os.path.join(a.out_dir, "comb_BPs.txt"), "w") as f:
        f.write(",".join(map(str, idx)) + "\n")
    print("written HC_All_mir3.csv (%d x %d) and comb_BPs.txt" % t.shape)


if __name__ == "__main__":
    sys.exit(main())
