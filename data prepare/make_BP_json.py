#!/usr/bin/env python3
"""
This script is used to build BPtoGene2.json and BPtoTF2.json

These two files define, for every GO Biological Process (BP), (i) its genes and (ii) its transcription
factors (TFs) and microRNAs, each with genomic coordinates.  They are the main inputs of the BP-pair
clustering (cluster_BP_pairs.py).

Inputs (all in --data-dir unless given as a path)
  GO_human_ENSG_P.txt   ';'-separated, from Data_pre2.R.  Needs columns  GO  and  ensmbl.
  GO_Def.txt            tab-separated GO definitions; columns: GO_ID, GO_Name, GO_Description.
  Gene_coord.csv        gene coordinates (ensembl_gene_id, start_position, end_position, mid,
                        external_gene_name); coordinates carry the chromosome*1e9 offset.
  TFs.txt               TF table (AnimalTFDB-style); rows with DbTF == 'yes' are TFs (column gene_symbol).
  mirRNA_names.txt      microRNA names, one per line with header 'mirRNA_name'. 

Outputs
  BPtoGene2.json   {"Gene_to_BP": [], "BP_to_Gene": [{GO_index, GO_Name, GO_Description,
                                                       Genes, Gene_st, Gene_ed, Gene_mid}, ...]}
  BPtoTF2.json     {"BP_to_TF":   [{GO_index, GO_Name, GO_Description,
                                     TF, TF_st, TF_ed, TF_mid}, ...]}

Rules
  * one entry per GO term of GO_human_ENSG_P (sorted by GO ID); GO terms missing in GO_Def.txt are skipped
  * genes = unique Ensembl IDs annotated to the term that also have coordinates in Gene_coord.csv
  * TFs = those genes whose symbol is a TF (DbTF == 'yes'); microRNA genes (name in the miRNA list,
    case-insensitive) are also included and their interval is widened by 600 bp on each side
  * gene order inside an entry is sorted by Ensembl ID

Usage
  python make_BP_json.py --data-dir datasets --out-dir datasets
"""
import argparse
import json
import os
import sys

import pandas as pd

MIR_PAD = 600

def mirna_names_from_mirbase(path):
    m = pd.read_csv(path, sep="\t", header=None, comment="#")
    m = m[m[1] == "miRNA_primary_transcript"]
    names = []
    for attr in m[5]:
        nm = [a for a in str(attr).split(";") if a.startswith("Name=")][0][5:] 
        if "mir" in nm:
            tail = nm.split("mir", 1)[1]                                      
            names.append("MIR" + tail[1:])                                  
    return names


def load_inputs(a):
    p = lambda f: f if os.path.isabs(f) or os.path.exists(f) else os.path.join(a.data_dir, f)
    go = pd.read_csv(p(a.go_annot), sep=";", dtype=str)
    go = go[["GO", "ensmbl"]].dropna().drop_duplicates()
    gdef = pd.read_csv(p(a.go_def), sep="\t", dtype=str)
    gdef = gdef.iloc[:, :3]
    gdef.columns = ["GO_ID", "GO_Name", "GO_Description"]
    gdef = gdef.drop_duplicates("GO_ID").set_index("GO_ID")

    coord = pd.read_csv(p(a.gene_coord))
    coord = coord[coord["external_gene_name"].notna()].drop_duplicates("ensembl_gene_id", keep="first")
    coord = coord.set_index("ensembl_gene_id")

    tf = pd.read_csv(p(a.tfs), sep="\t", dtype=str)
    tf_names = set(tf.loc[tf["DbTF"] == "yes", "gene_symbol"].dropna())

    mir_file = p(a.mirna_names)
    if os.path.exists(mir_file):
        mir = pd.read_csv(mir_file, sep="\t")["mirRNA_name"].dropna().astype(str).tolist()
    else:
        mir = mirna_names_from_mirbase(p(a.mirbase), a.include_let7)
        print("mirRNA_names.txt not found: derived %d names from %s" % (len(mir), a.mirbase))
    return go, gdef, coord, tf_names, {x.lower() for x in mir}


def clean(v):
    """numpy -> plain python, whole floats keep a decimal point like the original files."""
    return v.item() if hasattr(v, "item") else v


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", default=".")
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--go-annot", default="GO_human_ENSG_P.txt")
    ap.add_argument("--go-def", default="GO_Def.txt")
    ap.add_argument("--gene-coord", default="Gene_coord.csv")
    ap.add_argument("--tfs", default="TFs.txt")
    ap.add_argument("--mirna-names", default="mirRNA_names.txt")
    ap.add_argument("--mirbase", default="mirRNA_mirbase.txt")
    ap.add_argument("--include-let7", action="store_true",
                    help="also treat the let-7 microRNA genes (MIRLET7*) as microRNAs; the published BPtoTF2.json "
                         "does not include them")
    a = ap.parse_args()

    go, gdef, coord, tf_names, mir_names = load_inputs(a)
    go = go[go["ensmbl"].isin(coord.index)]            # only genes with coordinates
    name = coord["external_gene_name"]
    is_tf = name.isin(tf_names)
    is_mir = name.str.lower().isin(mir_names)

    genes_out, tfs_out, skipped = [], [], []
    by_go = {k: sorted(set(v)) for k, v in go.groupby("GO")["ensmbl"]}
    all_go = sorted(go_all for go_all in pd.read_csv(
        a.go_annot if os.path.exists(a.go_annot) else os.path.join(a.data_dir, a.go_annot),
        sep=";", dtype=str)["GO"].dropna().unique())
    for g in all_go:
        if g not in gdef.index:
            skipped.append(g)
            continue
        nm, desc = gdef.loc[g, "GO_Name"], gdef.loc[g, "GO_Description"]
        ids = by_go.get(g, [])
        c = coord.loc[ids] if ids else coord.iloc[0:0]
        genes_out.append({
            "GO_index": g, "GO_Name": nm, "GO_Description": desc, "Genes": ids,
            "Gene_st": [clean(x) for x in c["start_position"]],
            "Gene_ed": [clean(x) for x in c["end_position"]],
            "Gene_mid": [clean(x) for x in c["mid"]]})

        tid, st, ed, mid = [], [], [], []
        for gid in ids:
            r = coord.loc[gid]
            if is_tf[gid]:
                tid.append(gid); st.append(clean(r["start_position"])); ed.append(clean(r["end_position"]))
                mid.append(clean(r["mid"]))
            if is_mir[gid]:
                tid.append(gid); st.append(clean(r["start_position"]) - MIR_PAD)
                ed.append(clean(r["end_position"]) + MIR_PAD); mid.append(clean(r["mid"]))
        tfs_out.append({"GO_index": g, "GO_Name": nm, "GO_Description": desc,
                        "TF": tid, "TF_st": st, "TF_ed": ed, "TF_mid": mid})

    os.makedirs(a.out_dir, exist_ok=True)
    with open(os.path.join(a.out_dir, "BPtoGene2.json"), "w") as f:
        json.dump({"Gene_to_BP": [], "BP_to_Gene": genes_out}, f)
    with open(os.path.join(a.out_dir, "BPtoTF2.json"), "w") as f:
        json.dump({"BP_to_TF": tfs_out}, f)

    nsel = sum(1 for e in genes_out if 25 < len(e["Genes"]) <= 250)
    print("BPs written: %d (skipped, not in GO_Def: %d)" % (len(genes_out), len(skipped)))
    print("BPs with 25 < genes <= 250: %d;  BPs with >=1 TF/miRNA: %d" % (nsel, sum(1 for e in tfs_out if e["TF"])))


if __name__ == "__main__":
    sys.exit(main())
