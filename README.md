# Lung Fibrosis scRNA-seq Atlas

Multi-dataset single-cell RNA-seq integration of pulmonary fibrosis data.

## Datasets
- GSE135893 — Nashville cohort, 103 samples
- GSE132771 — IPF/Scleroderma/Normal, 52 samples  
- GSE136831 — Yale IPF Cell Atlas, 86 samples
- Total: 241 samples, 738,621 cells after QC

## Pipeline Order
1. `preprocess_241.py` — QC, normalization, HVG selection
2. `train_scvi_cellbender.py` — scVI batch correction (GPU)
3. `run_analysis_cellbender.py` — neighbors, UMAP, Leiden clustering
4. `07_clustering_annotation_0615.ipynb` — cell type annotation
5. `subcluster_mac.py` — macrophage subclustering

## SGE Submission Scripts
- `submit_preprocess_241.sh` — runs preprocess_241.py
- `submit_scvi_cellbender.sh` — runs train_scvi_cellbender.py (gpu.q)
- `submit_analysis.sh` — runs run_analysis_cellbender.py
- `submit_subcluster.sh` — runs subcluster_mac.py

## Compute
Wynton HPC at UCSF. Conda env: lungfibrosis (scVI/scanpy).
