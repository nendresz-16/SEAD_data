library(Matrix)
library(data.table)

setwd("SEAD_data")

# Read matrix
sparse_matrix <- readMM("Files/L23_expression_matrix_cells_0_100000.mtx")

# Read metadata
cell_metadata <- read.csv("Files/L23_cell_metadata_cells_0_100000.csv", row.names = 1)
gene_metadata <- read.csv("Files/L23_gene_metadata.csv", row.names = 1)

# Assign row and column names
rownames(sparse_matrix) <- rownames(gene_metadata)   # genes go to rows
colnames(sparse_matrix) <- rownames(cell_metadata)   # cells go to columns

so <- CreateSeuratObject(counts = sparse_matrix, meta.data = cell_metadata)

# Save
saveRDS(so, "Files/L2_3_cells_chunk1.rds")


# Read matrix
sparse_matrix <- readMM("Files/L23_expression_matrix_cells_100000_200000.mtx")

# Read metadata
cell_metadata <- read.csv("Files/L23_cell_metadata_cells_100000_200000.csv", row.names = 1)
gene_metadata <- read.csv("Files/L23_gene_metadata.csv", row.names = 1)

# Assign row and column names
rownames(sparse_matrix) <- rownames(gene_metadata)   # genes go to rows
colnames(sparse_matrix) <- rownames(cell_metadata)   # cells go to columns

so <- CreateSeuratObject(counts = sparse_matrix, meta.data = cell_metadata)

# Save
saveRDS(so, "Files/L2_3_cells_chunk2.rds")


sparse_matrix <- readMM("Files/L23_expression_matrix_cells_200000_300000.mtx")

# Read metadata
cell_metadata <- read.csv("Files/L23_cell_metadata_cells_200000_300000.csv", row.names = 1)
gene_metadata <- read.csv("Files/L23_gene_metadata.csv", row.names = 1)

# Assign row and column names
rownames(sparse_matrix) <- rownames(gene_metadata)   # genes go to rows
colnames(sparse_matrix) <- rownames(cell_metadata)   # cells go to columns

so <- CreateSeuratObject(counts = sparse_matrix, meta.data = cell_metadata)

# Save
saveRDS(so, "Files/L2_3_cells_chunk3.rds")



sparse_matrix <- readMM("Files/L23_expression_matrix_cells_300000_330085.mtx")

# Read metadata
cell_metadata <- read.csv("Files/L23_cell_metadata_cells_300000_330085.csv", row.names = 1)
gene_metadata <- read.csv("Files/L23_gene_metadata.csv", row.names = 1)

# Assign row and column names
rownames(sparse_matrix) <- rownames(gene_metadata)   # genes go to rows
colnames(sparse_matrix) <- rownames(cell_metadata)   # cells go to columns


so <- CreateSeuratObject(counts = sparse_matrix, meta.data = cell_metadata)

# Save
saveRDS(so, "Files/L2_3_cells_chunk4.rds")



