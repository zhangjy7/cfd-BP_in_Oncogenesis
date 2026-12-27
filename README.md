---
cfd-BP in Oncologenesis -genomic ***c***lustered but ***f***unctionally ***d***istinct ***B***iological ***P***athways in oncogenesis and cancer staging
---
Code and data are used to generate algorithms and figures in paper: **Gene regulatory networks defined by genome clustering enable cancer identification and tumor grade prediction** 


## 1. Pipeline overview

```
public data (RNA-seq from TCGA / clinical information from TCGA / RNA-seq from GTEx / sample information from GTEx / Gene Ontology / TF list / miRBase / Gene coordinates)
        │
        ▼
 [1] data collection and annotation  (data prepare/data_prep.R, Data_pre2.R, make_BP_json.py)
        │   TCGA counts and clinical tables, gene coordinates, GO annotation, BPtoGene2.json, BPtoTF2.json
        ▼
 [2] genomic clustering of BP pairs   (data prepare/cluster_BP_pairs.py, select_BP_pairs.py)
        │   Human_ClustAll_mir.csv, Human_Clust_mir.json, HC_All_mir.csv, comb_BPs.txt
        ▼
 [3] expression correlation of each BP pair   (prediction/CorCoef.py, CorCoef_all.py)
        │   CorCoef_cbBP_mir_<Tissue>.csv (-> _learn.csv), CorCoef_cbBP_mir_All.csv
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
| `BPtoGene2.json` | For each GO Biological Process (BP): GO index, name and its member genes (Ensembl IDs) with coordinates. Source: GO annotation (human). Created by `make_BP_json.py`. |
| `BPtoTF2.json` | For each BP: its transcription factors and microRNAs with coordinates. TFs from `TFs.txt`, microRNAs from `mirRNA_mirbase.txt`. Created by `make_BP_json.py`. |
| `GeneToBP.json` | Inverse mapping gene → BPs. |
| `GO_Def.txt` | GO term definitions (GO ID, name, description). |
| `Gene_coord.csv` | Genomic coordinates (chromosome, start, end, mid) of each gene (Ensembl/BioMart); coordinates carry a chromosome × 1e9 offset so that all chromosomes lie on one axis. Created by `Data_pre2.R`. |
| `TF_coord.xlsx` | Coordinates of the transcription factors (reference table). |
| `TFs.txt` | List of human transcription factors. |
| `mirRNA_mirbase.txt` | miRBase v22 microRNA table. |
| `TCGA_projects.tsv` | The 33 TCGA projects (input of `data_prep.R`). |
| `gName_TGinsect.txt` | Ensembl IDs of the genes shared by the TCGA and GTEx data (sorted). |
| `name_idx_TCGA.txt`, `name_idx_GTEx.txt` | Row positions of these shared genes in the TCGA and GTEx TPM tables; used to put both datasets in the same gene order. |
| `comb_BPs.txt` | Row indices (into `HC_All_mir.csv`) of the selected cfd-BP pairs, i.e. the output of `select_BP_pairs.py`. |
| `thresh_tissuesPCA_mir_learn.csv` | Per-tissue circle parameters used by `dis_hd.py` to select the cancer-specific region on the PCA plane. |

### Large / derived files

| File | Description |
|---|---|
| `Norm_<Tissue>_learn.csv`, `Norm_<Tissue>_veri.csv` | Normalized expression (genes × samples) of the learning (9/10) and independent verification (1/10) samples; one file per cancer type. Column names are sample indices|
| `Norm_Prostate-PG_learn.csv`, `_veri.csv` | Prostate cancer samples split by primary Gleason grade (<4 vs >4; 6/10 learn, 4/10 verify). |
| `Human_ClustAll_mir.csv`, `Human_Clust_mir.json` | Output of `cluster_BP_pairs.py`: statistics and p-values for every BP pair and the clustered genes/TFs of each pair. |
| `HC_All_mir.csv` | Output of `select_BP_pairs.py`: the table above plus q-values, `Lin`, `TF1_Gene2`, `Gene1_TF2` and (optional) `Coef.healthy`, `Coef.cancer`. Row *i* of this table is pair *i* of `Human_Clust_mir.json`. |
| `GeneMean.csv` | Mean normalized expression of every gene in each tissue (54 GTEx tissues followed by 33 TCGA projects; no header); used by `CorCoef_all.py`. |
| `CorCoef_cbBP_mir_*_learn.csv`, `CorCoef_cbBP_mir_All.csv` | Output of step [3]. |
| `Distances/dis_hd_mir_<name>_learn\|veri.csv` | Output of step [4]. |
| `Labels/Label_<TCGA>2.csv`, `TCGA_clinic/TCGA-PRAD/TCGA-PRAD_clinical.csv` | Sample labels and clinical (Gleason) information. |

### Third-party data to download

| Source | Used for |
|---|---|
| GDC / TCGA (RNA-seq counts, clinical) | Cancer expression and Gleason scores |
| GTEx v8 (`GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct`) | Healthy expression |
| Gene Ontology / GOA human annotation (`goa_human.gaf`, `goa_human_rna.gaf`) | BP definitions → `GO_human_ENSG_P.txt` → `BPtoGene2.json` |
| `human_gm_info.txt` (gene lengths) | Count → TPM conversion |
| `TFs.txt` | List of human transcription factors. |
| miRBase v22 | List of human microRNAs |
| Ensembl BioMart | Gene coordinates (queried by `Data_pre2.R`) |

## 4. Scripts

### `data prepare/`
| Script | Purpose | Main inputs → outputs |
|---|---|---|
| `data_prep.R` | Download TCGA RNA-seq counts, clinical tables and file information (TCGAbiolinks). | `TCGA_projects.tsv` → `GDCdata_counts/`, `<project>_clinical.csv`, `<project>_counts.csv` |
| `Data_pre2.R` | Collect gene information: gene coordinates, gene names, microRNA names, the GO-BP annotation table (protein + RNA) and (optionally) lists of clustered TFs. | Ensembl BioMart, `goa_human*.gaf`, `mirRNA_mirbase.txt`, `TFs.txt` → `Gene_coord.csv`, `Gene_info.csv`, `mirRNA_names.txt`, `GO_human_ENSG_P.txt`, `Clustered_TF.csv` |
| `make_BP_json.py` | Build the BP → genes and BP → TFs/microRNAs tables with coordinates. MicroRNA intervals are widened by 600 bp on each side. | `GO_human_ENSG_P.txt`, `GO_Def.txt`, `Gene_coord.csv`, `TFs.txt`, `mirRNA_names.txt` → `BPtoGene2.json`, `BPtoTF2.json` |
| `cluster_BP_pairs.py` | BP-pair clustering. For every pair of BPs count the genes and TFs/microRNAs lying within 1 Mb of each other, compare with 1000 random gene sets (Poisson p-value) and combine the results. Multi-process and restartable (`--steps nulls,pairs,combine`). | `BPtoGene2.json`, `BPtoTF2.json`, `Gene_coord.csv` (optional `GO_human_ENSG_P.txt`) → `Human_ClustAll_mir.csv`, `Human_pVal_mir.csv`, `Human_Clust_mir.json` |
| `select_BP_pairs.py` | Add q-values, the `Lin` column and the number of clustered TFs, optionally the pan-tissue correlations, and select the cfd-BP pairs: (`ClustGene_qV` < 0.05 or clustered TFs) and `Lin` < 0.05. | `Human_ClustAll_mir.csv`, `Human_Clust_mir.json`, `Lin` file → `HC_All_mir.csv`, `comb_BPs.txt` |

Typical order (run from the repository root):
```bash
Rscript "data prepare/data_prep.R"                    # TCGA download
Rscript "data prepare/Data_pre2.R"                    # gene / GO / microRNA tables
python "data prepare/make_BP_json.py" --data-dir datasets --out-dir datasets
python "data prepare/cluster_BP_pairs.py" --data-dir datasets --out-dir Human_ClustGO --workers 4
python "data prepare/select_BP_pairs.py" --clust-dir Human_ClustGO --data-dir datasets --out-dir Human_ClustGO --lin-file Lin.csv
```
TPM conversion (counts / gene length, scaled per million) and normalization (`log2(TPM + 0.01)`, then every gene z-scored across the samples of a tissue) were done before step [3]; the resulting matrices are the `Norm_*` files listed above.

### `prediction/`
| Script | Purpose |
|---|---|
| `CorCoef.py` | For each selected BP pair (`comb_BPs.txt`) and one tissue, correlation features (Pearson coefficient, difference of means and scales, slope, distance) of cancer vs. healthy samples → `CorCoef_cbBP_mir_<Tissue>.csv`. |
| `CorCoef_all.py` | Pearson correlation of every BP pair across the tissue means in `GeneMean.csv` (healthy: 54 GTEx tissues; cancer: 33 TCGA projects), after removing the clustered and shared genes → `CorCoef_cbBP_mir_All.csv` (`Coef.healthy`, `Coef.cancer`). Used for Figs 1 and 2. |
| `dis_hd.py` | PCA of the correlation features (`CorCoef_cbBP_mir_<name>_learn.csv`), selection of the cancer-specific region (`thresh_tissuesPCA_mir_learn.csv`), per-sample distance features → `Distances/dis_hd_mir_<name>_learn\|veri.csv`. |
| `dis_hd_PG.py` | Same for prostate cancer stratified by Gleason grade. |
| `models.py` | PCA → SVM cancer identification (Figs 4, 5A, S5, S6) and Gleason-grade staging with a neural network (Fig 5B: angiogenesis vs. mitotic cell cycle, Fig 5C, Table S4). |
## 8. Requirements

Python ≥ 3.9 with `numpy`, `pandas`, `scipy`, `scikit-learn`, `matplotlib`, `seaborn`, `tensorflow` (Gleason-grade model in `models.py`); R with `TCGAbiolinks`, `biomaRt`, `dplyr`, `DT`, `SummarizedExperiment`, `mgsa` for the data-preparation scripts.
