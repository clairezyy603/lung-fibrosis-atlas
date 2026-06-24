import scanpy as sc
import os

os.makedirs('figures', exist_ok=True)

print("Loading data...")
adata = sc.read_h5ad('processed/GSE_combined_cellbender_scvi.h5ad')
print(adata)

print("Computing neighbors...")
sc.pp.neighbors(adata, use_rep='X_scVI', n_neighbors=30)

print("Computing UMAP...")
sc.tl.umap(adata)

print("Running Leiden...")
sc.tl.leiden(adata, key_added='leiden_1', resolution=1,
             flavor='igraph', n_iterations=2, directed=False)
print(f"Leiden done: {adata.obs['leiden_1'].nunique()} clusters")

sc.pl.umap(adata, color=['dataset', 'disease', 'donor'],
           ncols=3, size=1, save='_cellbender_overview.png', show=False)

adata.write_h5ad('processed/GSE_combined_cellbender_scvi.h5ad')
print("Done!")
