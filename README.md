---
cfd-BP in Oncologenesis -genomic ***c***lustered but ***f***unctionally ***d***istinct ***B***iological ***P***athways in oncogenesis and cancer staging
---
Code and data are used to generate algorithms and figures in paper: **Gene regulatory networks defined by genome clustering enable cancer identification and tumor grade prediction** 


## 1. Pipeline overview

```
public data (RNA-seq from TCGA / clinical information from TCGA / RNA-seq from GTEx / sample information from GTEx / Gene Ontology / TF list / miRBase / Gene coordinates)
        │
        ▼
 [1] expression pre-processing  (data prepare/Data_pre2.R, data_prep.R)
        │   TPM matrices, per-tissue normalized matrices, sample labels
        ▼
 [2] genomic clustering of BP pairs   (data prepare/cluster_BP_pairs.py)
        │   Human_ClustAll_mir.csv, Human_Clust_mir.json
        ▼
 [3] expression correlation of each BP pair   (prediction/CorCoef.py, CorCoef_all.py)
        │   CorCoef_cbBP_mir_<Tissue>_learn.csv, CorCoef_cbBP_mir_All*.csv
        ▼
 [4] distance of each sample to the cancer / healthy cloud   (prediction/dis_hd.py, dis_hd_PG.py)
        │   Distances/dis_hd_mir_<Tissue>_learn|veri.csv
        ▼
 [5] classification and figures   (prediction/models.py)
            PCA → SVM, confusion matrices, Gleason-grade staging
```

## 2. Repository layout

| Path | Content |
|---|---|
| `datasets/` | Input tables (see section 3) |
| `data prepare/` | Steps [1]–[2]: expression pre-processing and BP-pair clustering |
| `prediction/` | Steps [3]–[5]: correlation features, distance features, classifiers, figures |

## 3. Datasets in `datasets/`

| File | Description |
|---|---|
| `BPtoGene2.json` | For each GO Biological Process: GO index, name and its member genes (gene symbols). Source: GO annotation (human). |
| `BPtoTF2.json` | For each BP: its transcription factors and microRNAs. TFs from `TFs.txt`, microRNAs from `mirRNA_mirbase.txt`. |
| `GeneToBP.json` | Inverse mapping gene → BPs. |
| `Gene_coord.csv` | Genomic coordinates (chromosome, start, end) of each gene (Ensembl/BioMart). |
| `thresh_tissuesPCA_mir_learn.csv` | Per-tissue circle parameters used by `dis_hd.py` to select the cancer-specific region on the PCA plane. |
| `mirRNA_mirbase.txt` | miRBase v22 microRNA table. |

### Large / derived files

| File | Description |
|---|---|
| `Norm_<Tissue>_learn.csv`, `Norm_<Tissue>_veri.csv` | Normalized expression (genes × samples) of the learning (9/10) and independent verification (1/10) samples; one file per cancer type. Column names are sample indices|
| `Norm_Prostate-PG_learn.csv`, `_veri.csv` | Prostate cancer samples split by primary Gleason grade (<4 vs >4; 6/10 learn, 4/10 verify). |
| `Human_ClustAll_mir.csv`, `Human_Clust_mir.json` | Output of step [2]: statistics and p-values for every BP pair and the clustered genes/TFs of each pair. |
| `CorCoef_cbBP_mir_*_learn.csv` | Output of step [3]. |
| `Labels/Label_<TCGA>2.csv`, `TCGA_clinic/TCGA-PRAD/TCGA-PRAD_clinical.csv` | Sample labels and clinical (Gleason) information. |

### Third-party data to download

| Source | Used for |
|---|---|
| GDC / TCGA (RNA-seq counts, clinical) | Cancer expression and Gleason scores |
| GTEx v8 (`GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct`) | Healthy expression |
| Gene Ontology / GOA human annotation | BP definitions → `BPtoGene2.json` |
| `human_gm_info.txt` (gene lengths) | Count → TPM conversion |
| `TFs.txt` | List of human transcription factors. |
| miRBase v22 | List of human microRNAs |

## 4. Scripts

### `data prepare/`
| Script | Purpose | Main inputs → outputs |
|---|---|---|
| `Data_pre2.R`, `data_prep.R` | Read TCGA/GTEx counts, convert to TPM, match genes, build per-tissue matrices. | raw counts → TPM and normalized tables |
| `Clustered_GO.py` | Original (single-file) BP-pair clustering: for every BP pair count genes/TFs lying within 1 Mb, compare with random gene sets (Poisson p-value). | `BPtoGene2.json`, `BPtoTF2.json`, `Gene_coord.csv` → per-pair tables |

### `prediction/`
| Script | Purpose |
|---|---|
| `CorCoef.py` | For each selected BP pair and tissue, correlation features (slope, distance, …) of cancer vs. healthy samples. |
| `CorCoef_all.py` | Same, run over **all** BP pairs in chunks (`CorCoef_cbBP_mir_All2_<chunk>.csv`). |
| `dis_hd.py` | PCA of the correlation features, selection of the cancer-specific region (`thresh_tissuesPCA_mir_learn.csv`), per-sample distance features → `Distances/dis_hd_mir_<name>_learn|veri.csv`. |
| `dis_hd_PG.py` | Same for prostate cancer stratified by Gleason grade. |
| `models.py` | PCA → SVM cancer identification and Gleason-grade staging. |
## 8. Requirements

Python ≥ 3.9 with `numpy`, `pandas`, `scipy`, `scikit-learn`, `matplotlib`; R for the pre-processing scripts.
