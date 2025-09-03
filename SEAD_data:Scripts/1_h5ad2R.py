#In terminal
#n
#conda activate py_anndata_env
#cd /scratch/nendresz/SEAD_data/Scripts
#python 1_h5ad2R.py


import anndata as ad
import pandas as pd
import numpy as np
from scipy.io import mmwrite
from scipy.sparse import csr_matrix
import os

# Paths
data_dir = "/project/rrg-shreejoy/nendresz/data/SEAD_DATA"
output_dir = "/scratch/nendresz/SEAD_data/Files"
os.makedirs(output_dir, exist_ok=True)

# Load data
adata = ad.read_h5ad(f"{data_dir}/L2_3_IT.h5ad")
print("✅ Loaded AnnData:", adata.shape)  # Expect (330085 genes, 36412 cells)

# Double-check orientation
print("Number of cells (n_obs):", adata.n_obs)
print("Number of genes (n_vars):", adata.n_vars)
print("First 5 cell IDs:\n", adata.obs_names[:5])

# Chunk size (number of cells per subset)
chunk_size = 100000
n_cells = adata.n_obs  # <-- we are subsetting CELLS

# Loop through cell chunks
for start in range(0, n_cells, chunk_size):
    end = min(start + chunk_size, n_cells)
    print(f"Exporting cells {start} to {end}...")

    # Subset cells for this chunk
    adata_chunk = adata[start:end, :]

    # Export expression matrix: transpose → rows=genes, cols=cells
    mmwrite(
        os.path.join(output_dir, f"L23_expression_matrix_cells_{start}_{end}.mtx"),
        csr_matrix(adata_chunk.X.T)
    )

    # Export matching cell metadata
    adata_chunk.obs.to_csv(
        os.path.join(output_dir, f"L23_cell_metadata_cells_{start}_{end}.csv")
    )

    # Export gene metadata once
    if start == 0:
        adata.var.to_csv(
            os.path.join(output_dir, "L23_gene_metadata.csv")
        )

print("✅ Export completed: all chunks saved successfully!")
