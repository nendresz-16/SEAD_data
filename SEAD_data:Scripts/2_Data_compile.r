library(Seurat)
setwd("SEAD_data")

# Path to your folder
data_dir <- "/project/rrg-shreejoy/nendresz/data/SEAD_DATA/"

# Load .rds files
astro <- readRDS(file.path(data_dir, "Astro_cells.rds"))
chandelier <- readRDS(file.path(data_dir, "Chandelier_cells.rds"))
endo <- readRDS(file.path(data_dir, "Endo_cells.rds"))
l4_it <- readRDS(file.path(data_dir, "L4_IT_cells.rds"))
l5_6_np <- readRDS(file.path(data_dir, "L5_6_NP_cells.rds"))
l5_et <- readRDS(file.path(data_dir, "L5_ET_cells.rds"))
l5_it <- readRDS(file.path(data_dir, "L5_IT_cells.rds"))
l6_ct <- readRDS(file.path(data_dir, "L6_CT_cells.rds"))
l6_it_car3 <- readRDS(file.path(data_dir, "L6_IT_Car3_cells.rds"))
l6_it <- readRDS(file.path(data_dir, "L6_IT_cells.rds"))
l6b <- readRDS(file.path(data_dir, "L6b_cells.rds"))
lamp5 <- readRDS(file.path(data_dir, "Lamp5_cells.rds"))
lamp5_lhx6 <- readRDS(file.path(data_dir, "Lamp5_Lhx6_cells.rds"))
microglia <- readRDS(file.path(data_dir, "Microglia_PVM_cells.rds"))
oligo <- readRDS(file.path(data_dir, "Oligo_cells.rds"))
opc <- readRDS(file.path(data_dir, "OPC_cells.rds"))
pax6 <- readRDS(file.path(data_dir, "Pax6_cells.rds"))
pvalb <- readRDS(file.path(data_dir, "Pvalb_cells.rds"))
sncg <- readRDS(file.path(data_dir, "Sncg_cells.rds"))
sst <- readRDS(file.path(data_dir, "SST_cells.rds"))
sst_chodl <- readRDS(file.path(data_dir, "Sst_Chodl_cells.rds"))
vip <- readRDS(file.path(data_dir, "VIP_cells.rds"))
vlmc <- readRDS(file.path(data_dir, "VLMC_cells.rds"))

L23c1 <- readRDS("/scratch/nendresz/SEAD_data/Files/L2_3_cells_chunk1.rds")
L23c2 <- readRDS("/scratch/nendresz/SEAD_data/Files/L2_3_cells_chunk2.rds")
L23c3 <- readRDS("/scratch/nendresz/SEAD_data/Files/L2_3_cells_chunk3.rds")
L23c4 <- readRDS("/scratch/nendresz/SEAD_data/Files/L2_3_cells_chunk4.rds")

#SUBSET BY DONOR 
seu_list <- list(
  astro = astro,
  chandelier = chandelier,
  endo = endo,
  l4_it = l4_it,
  l5_6_np = l5_6_np,
  l5_et = l5_et,
  l5_it = l5_it,
  l6_ct = l6_ct,
  l6_it_car3 = l6_it_car3,
  l6_it = l6_it,
  l6b = l6b,
  lamp5 = lamp5,
  lamp5_lhx6 = lamp5_lhx6,
  microglia = microglia,
  oligo = oligo,
  opc = opc,
  pax6 = pax6,
  pvalb = pvalb,
  sncg = sncg,
  sst = sst,
  sst_chodl = sst_chodl,
  vip = vip,
  vlmc = vlmc,
  L23c1 = L23c1,
  L23c2 = L23c2,
  L23c3 = L23c3,
  L23c4 = L23c4
)

# Collect all unique donors across all objects
donor_lists <- lapply(seu_list, function(obj) unique(as.character(obj@meta.data$donor_id)))
all_donors <- sort(unique(unlist(donor_lists)))

length(all_donors)   # Should be 89

set.seed(123)  # For reproducibility

donor_groups <- split(sample(all_donors), cut(seq_along(all_donors), 3, labels = FALSE))

# Check group sizes
sapply(donor_groups, length)


# Create a list to hold the 3 merged objects
grouped_seu <- list()

for (i in seq_along(donor_groups)) {
  cat("\nProcessing Group", i, "...\n")
  
  # Subset each Seurat object for the donors in this group
  subset_list <- lapply(seu_list, function(obj) {
    subset(obj, subset = donor_id %in% donor_groups[[i]])
  })
  
  # Merge all cell types into one Seurat object for this donor group
  merged_obj <- Reduce(function(x, y) merge(x, y), subset_list)
  
  # Store the merged Seurat object
  grouped_seu[[paste0("group", i)]] <- merged_obj
  
  # Save it to disk
  saveRDS(merged_obj, paste0("Files/donor_group_", i, ".rds"))
}




#COMPILE as few subsets as possible maybe 3? 


# Load your Seurat objects
seu1 <- readRDS("/scratch/nendresz/SEAD_data/Files/donor_group_1.rds")
seu2 <- readRDS("/scratch/nendresz/SEAD_data/Files/donor_group_2.rds")
seu3 <- readRDS("/scratch/nendresz/SEAD_data/Files/donor_group_3.rds")

# Merge them
combined <- merge(seu1, y = list(seu2, seu3))

JoinLayers(combined)

# Save merged object
saveRDS(combined, "/scratch/nendresz/SEAD_data/Files/SEAD_obj.rds")



# Ensemble IDs

combined <- readRDS("/scratch/nendresz/SEAD_data/Files/SEAD_obj.rds")

library(Seurat)
library(org.Hs.eg.db)
library(AnnotationDbi)   # needed for mapIds

# Extract current features (Ensembl IDs)
genes <- rownames(combined@assays$RNA)

# Map Ensembl -> HGNC
gene_symbols <- mapIds(
  org.Hs.eg.db,
  keys = genes,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

# Handle NAs: replace with original Ensembl IDs
na_genes <- is.na(gene_symbols)
if (any(na_genes)) {
  warning("Some Ensembl IDs did not map to gene symbols: ", sum(na_genes))
  gene_symbols[na_genes] <- genes[na_genes]
}

# Update rownames in the RNA assay
rownames(combined@assays$RNA) <- gene_symbols[rownames(combined@assays$RNA)]

saveRDS(combined, file = "Files/SEAD_obj_gene_symbols.rds")
