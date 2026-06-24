import scanpy as sc
import scvi
import os
import torch

torch.set_float32_matmul_precision('high')
os.makedirs('processed', exist_ok=True)

print("CUDA available:", torch.cuda.is_available())
print("Loading data...")
adata = sc.read_h5ad('processed/GSE_combined_cellbender_preprocessed.h5ad')
print(adata)

scvi.model.SCVI.setup_anndata(
    adata,
    layer='counts',
    batch_key='donor',
    continuous_covariate_keys=[
        'n_genes_by_counts', 'total_counts',
        'pct_counts_mt', 'pct_counts_ribo', 'pct_counts_hb'
    ]
)

model = scvi.model.SCVI(adata, n_hidden=256, n_layers=2, n_latent=30, gene_likelihood='zinb')

accelerator = 'gpu' if torch.cuda.is_available() else 'cpu'
print(f"Training on: {accelerator}")

model.train(
    max_epochs=200,
    early_stopping=True,
    early_stopping_patience=45,
    train_size=0.9,
    validation_size=0.1,
    batch_size=4096,
    accelerator=accelerator,
)

model.save('processed/scvi_model_cellbender', overwrite=True)
adata.obsm['X_scVI'] = model.get_latent_representation()
adata.write_h5ad('processed/GSE_combined_cellbender_scvi.h5ad')
print("Done! Latent shape:", adata.obsm['X_scVI'].shape)
