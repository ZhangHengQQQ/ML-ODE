# Data Dictionary

This document describes all data files in the `real_data/data/` folder, which are used as input for inferring gene regulatory networks.

---

## 1. Multi-modal Functional Data (`.mat` files)

### Overview
Four MATLAB `.mat` files containing preprocessed multi-modal single-cell functional data for four hematopoietic cell types. Each file contains RNA-seq gene expression profiles and ATAC-seq chromatin accessibility profiles measured over pseudotime.

| File name | Cell type | Full name |
|---|---|---|
| `RNA_ATAC_HSC_real_data.mat` | HSC | Hematopoietic Stem Cells |
| `RNA_ATAC_MasP_real_data.mat` | MasP | Mast cell Progenitors |
| `RNA_ATAC_MkP_real_data.mat` | MkP | Megakaryocyte Progenitors |
| `RNA_ATAC_NeuP_real_data.mat` | NeuP | Neutrophil Progenitors |

### Variables contained in each `.mat` file

Each `.mat` file contains exactly three variables:

| Variable name | Type | Dimensions | Description |
|---|---|---|---|
| `gene_name` | Categorical (string array) | \( G $\times$ 1 \) | HGNC gene symbols. \(G\) is the number of genes, which varies by cell type (see Section 2). Each gene name is a string of up to 8 characters. |
| `RNA_ATAC_data_time` | Continuous (4-D tensor) | \( 500 $\times$ G $\times$ 4 $\times$ 2 \) | Multi-modal functional data tensor. **Dimension 1** (500): number of samples (individual cells); **Dimension 2** \(G\): number of genes; **Dimension 3** (4): number of time points; **Dimension 4** (2): number of modalities — index `1` = RNA-seq expression, index `2` = ATAC-seq chromatin accessibility. Values are float64, non-negative. |
| `time` | Discrete (integer vector) | \( 1 $\times$ 4 \) | Time points at which the functional data are observed. Values: **[2, 3, 4, 7]**, representing four discrete measurement time points. |

<!-- ### Tensor dimension summary for `RNA_ATAC_data_time`

| Dimension | Size | Meaning |
|---|---|---|
| 1 | 500 | Samples (individual cells) |
| 2 | \(G\) | Genes (varies by cell type) |
| 3 | 4 | Time points (t = 2, 3, 4, 7) |
| 4 | 2 | Modalities (1: RNA-seq, 2: ATAC-seq) | -->

### Measurement scales
- **RNA-seq expression (modality 1)**: Continuous, float64, non-negative, range approximately [0, 7.5]
- **ATAC-seq accessibility (modality 2)**: Continuous, float64, non-negative, range approximately [0, 7.5]
- **Time**: Discrete integer, values ∈ {2, 3, 4, 7}

<!-- ### Number of observations
- Number of samples: 500 (all cell types)
- Number of genes (\(G\)): varies by cell type (see Section 2)
- Number of time points: 4
- Number of modalities: 2 -->

---

## 2. Gene Name Lists (`gene_name_*.csv`)

### Overview
CSV files listing the HGNC gene symbols for each cell type. 
### Description of columns

| Column name | Type | Description |
|---|---|---|
| `gene_name` | Categorical (string) | HGNC (HUGO Gene Nomenclature Committee) official gene symbol |

### File list and gene counts

| File name | Cell type | Number of genes |
|---|---|---|
| `gene_name_HSC.csv` | HSC | 64 |
| `gene_name_MasP.csv` | MasP | 72 |
| `gene_name_MkP.csv` | MkP | 50 |
| `gene_name_NeuP.csv` | NeuP | 120 |

### Measurement scale
- Categorical (gene symbol)

---

## 3. Gene Regulatory Network Labels (`label_*.csv`)

### Overview
Sparse binary adjacency matrices representing known (literature-curated) gene regulatory relationships. Each matrix is a square matrix, following the same gene ordering as the corresponding `gene_name_*.csv` file. These serve as ground-truth / gold-standard labels for supervised GRN inference and evaluation.

<!-- ### Description of columns

| Column name | Type | Description |
|---|---|---|
| First column (unnamed header) | Categorical (string) | HGNC gene symbol acting as the row (TF) identifier |
| Remaining 64 columns | Binary (0/1) | Whether a regulatory relationship exists. `1` = known regulation, `0` = no known regulation | -->

### Format
- Matrix shape: \( G $\times$ G \) (square, where \( G \) is the number of genes for that cell type)
- The first column lists the row TF gene symbol; column headers are the target gene symbols
- Values: **Binary** (0 or 1)

### File list (4 databases × 4 cell types = 16 files)

| Database | Description |
|---|---|
| `label_DoRothEA_*.csv` | DoRothEA — curated human TF-target interactions with confidence levels (A–E). Only high-confidence edges (levels A–C) are retained. |
| `label_KEGG_*.csv` | KEGG (Kyoto Encyclopedia of Genes and Genomes) — pathway-derived regulatory interactions. | 
| `label_RegNetwork_*.csv` | RegNetwork — a comprehensive database of transcriptional and post-transcriptional regulatory relationships in human and mouse. | 
| `label_TRRUST_*.csv` | TRRUST (Transcriptional Regulatory Relationships Unraveled by Sentence-based Text mining) — literature-curated human TF-target pairs with mode of regulation. |

### Measurement scale
- Binary (0 = no known regulatory relationship, 1 = known regulatory relationship)

### Number of observations (regulatory edges)
- Varies by database and cell type. The matrix sparsity ranges between 0.5% and 5% (i.e., the proportion of entries equal to 1).

---

## 4. Summary of Data Relationships

```
data/
├── RNA_ATAC_<CellType>_real_data.mat   ← Multi-modal functional data
│   ├── gene_name           (G × 1)         Gene symbols
│   ├── RNA_ATAC_data_time  (500 × G × 4 × 2)  Samples × Genes × Timepoints × Modalities
│   └── time                (1 × 4)         Time points [2, 3, 4, 7]
│
├── gene_name_<CellType>.csv            ← Gene identifiers (redundant with .mat files)
│
└── label_<Database>_<CellType>.csv     ← Known regulatory relationships (labels)
```

**Usage in the analysis pipeline:**
1. The `.mat` files provide the two modalities (RNA + ATAC) of functional data observed over pseudotime.
2. The `gene_name_*.csv` files define which genes are included in the model.
3. The `label_*.csv` files provide the known regulatory interactions used for evaluating the inferred GRN and for incorporating prior knowledge into the model.
