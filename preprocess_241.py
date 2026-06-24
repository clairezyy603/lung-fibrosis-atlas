import scanpy as sc
import pandas as pd
import numpy as np
import os

os.makedirs('processed', exist_ok=True)
os.makedirs('figures', exist_ok=True)

# Load metadata
meta = pd.read_csv('/wynton/home/phe/czhang/lungfibro/srr_to_donor.csv')
meta = meta.set_index('run_id')
print(f"Metadata: {meta.shape[0]} samples")
print(meta['disease'].value_counts())

# Load all 241 CellBender filtered h5 files
cellbender_dir = '/wynton/home/phe/czhang/lungfibro/cellbender_output_raw'
adatas = []
failed = []

for f in sorted(os.listdir(cellbender_dir)):
    if not f.endswith('_cellbender_filtered.h5'):
        continue
    sample = f.replace('_cellbender_filtered.h5', '')
    if sample not in meta.index:
        print(f"WARNING: {sample} not in metadata, skipping")
        continue
    try:
        a = sc.read_10x_h5(f'{cellbender_dir}/{f}')
        a.obs['sample_id'] = sample
        a.obs['donor'] = meta.loc[sample, 'donor']
        a.obs['dataset'] = meta.loc[sample, 'dataset']
        a.obs['disease'] = meta.loc[sample, 'disease']
        a.var_names_make_unique()
        adatas.append(a)
    except Exception as e:
        print(f"FAILED: {sample} — {e}")
        failed.append(sample)

print(f"\nLoaded: {len(adatas)}, Failed: {len(failed)}")
if failed:
    print("Failed samples:", failed)

# Concatenate
adata = sc.concat(adatas, label='sample_id',
                  keys=[a.obs['sample_id'][0] for a in adatas],
                  join='inner')
adata.obs_names_make_unique()
print(f"\nCombined: {adata.shape}")
print("Dataset breakdown:\n", adata.obs['dataset'].value_counts())
print("Disease breakdown:\n", adata.obs['disease'].value_counts())

# Flag Scleroderma
n_scleroderma = (adata.obs['disease'] == 'Scleroderma').sum()
print(f"\nWARNING: {n_scleroderma} Scleroderma cells included (GSE132771 only)")
print("Scleroderma is confounded with dataset — treat as secondary group in analysis")

# QC
adata.var['mt'] = adata.var_names.str.startswith('MT-')
adata.var['ribo'] = adata.var_names.str.startswith(('RPS', 'RPL'))
adata.var['hb'] = adata.var_names.str.startswith(('HBA', 'HBB'))
sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=['mt', 'ribo', 'hb'],
    percent_top=None,
    log1p=False,
    inplace=True
)

print(f"\nBefore QC: {adata.shape}")
adata = adata[
    (adata.obs['n_genes_by_counts'] >= 200) &
    (adata.obs['n_genes_by_counts'] <= 6000) &
    (adata.obs['pct_counts_mt'] <= 20)
].copy()
print(f"After QC: {adata.shape}")

# Preserve raw counts
adata.layers['counts'] = adata.X.copy()

# Normalize
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# HVGs
sc.pp.highly_variable_genes(adata, n_top_genes=3000, batch_key='donor')
print(f"HVGs selected: {adata.var['highly_variable'].sum()}")

# Save
adata.write_h5ad('processed/GSE_combined_cellbender_preprocessed.h5ad')
print("\nSaved: processed/GSE_combined_cellbender_preprocessed.h5ad")
print("Done!")
