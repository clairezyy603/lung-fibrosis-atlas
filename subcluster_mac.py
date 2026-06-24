import scanpy as sc
import pandas as pd
import os

os.makedirs('figures', exist_ok=True)

print("Loading macrophage subset...")
mac = sc.read_h5ad('processed/macrophage_subclustered.h5ad')
print(mac.shape)

# Recompute neighbors and UMAP within macrophages only
print("Computing neighbors...")
sc.pp.neighbors(mac, use_rep='X_scVI', n_neighbors=30)

print("Computing UMAP...")
sc.tl.umap(mac)

# Recluster at lower resolution
print("Clustering...")
sc.tl.leiden(mac, resolution=1.0, key_added='leiden_mac',
             flavor='igraph', n_iterations=2, directed=False)
print(f"Macrophage subclusters: {mac.obs['leiden_mac'].nunique()}")

# Plot
sc.pl.umap(mac, color=['leiden_mac', 'disease'], ncols=2, size=2,
           legend_loc='on data', legend_fontsize=8,
           save='_mac_subclusters.png', show=False)

sc.pl.dotplot(mac, var_names=['SPP1', 'MARCO', 'PPARG', 'FCN1',
                               'CD14', 'FCGR3A', 'MRC1', 'CD68',
                               'TREM2', 'APOE', 'C1QA', 'C1QB'],
              groupby='leiden_mac', standard_scale='var',
              save='_mac_markers.png', show=False)

mac.write_h5ad('processed/macrophage_subclustered.h5ad')
print("Done!")
