####################################################################
## Prep the workspace

# Load libraries
library(reticulate)
library(anndata)
#library(CHARGE.taxonomy) 
#library(umap)
#library(Matrix)
source("/code/CHARGE_taxonomy_no_scrattch/R/charge_taxonomy.R")

# FOR DEBUGGING ONLY
#devtools::load_all(".")

# Python packages
anndata <- import("anndata", convert = FALSE)
np      <- import("numpy", convert = FALSE)


####################################################################
## Create CHARGE files for the HMBA v0.5 annotation working groups

# Load data
# Open the 20 GB H5AD in backed/read-only mode.
# The expression matrix stays on disk.
adata <- anndata$read_h5ad(
  "../data/wb_subsample/WB_HMBA_Human_AIT_cluster_n50.h5ad",
  backed = "r"
)
# Bring ONLY obs metadata into R.
obs <- py_to_r(adata$obs)

## Read in data subsets
subs <- read.csv("../data/cluster_to_region_map/cluster_to_region_group_mapping.csv")

## Create CHARGE_taxonomy files for the full taxonomy at the subclass level!
keep <- subsampleCells(as.character(obs$subclass),100)
idx  <- as.integer(which(keep) - 1L)   # Python uses zero-based indexing
idx_py <- np$array(idx, dtype = "int64")
ait_subset <- adata$`__getitem__`(idx_py)
ait_subset <- ait_subset$to_memory()

## Change the hierarchy to omit cluster
h <- ait_subset$uns$hierarchy
invisible(h$`__delitem__`("cluster"))

# Write the data subset to disk
ait_subset$write_h5ad("/scratch/subset_AiT.h5ad",compression = "gzip")

## Run CHARGE_taxonomy on the subset
AIT_subset <- anndata::read_h5ad("/scratch/subset_AiT.h5ad")
chargeTaxonomy(AIT.anndata = AIT_subset,
	charge.file.name = paste0("CHARGE_subclasses_human.RData")
)

## Create CHARGE_taxonomy files for all the brain regions!
regs <- c("neocortex", "hypothalamus", "med.temp", "midbrain")
#regs <- c("olfactory.bulb", "cerebellum", "nn", "thalamus", "neocortex", "hypothalamus", "med.temp", "midbrain")
for (reg in regs)
{
	print(reg)
	# Subset the data
	keep <- as.character(obs$cluster) %in% as.character(subs[,"label"])[subs[,reg]]
	idx  <- as.integer(which(keep) - 1L)   # Python uses zero-based indexing
	idx_py <- np$array(idx, dtype = "int64")
	ait_subset <- adata$`__getitem__`(idx_py)
	ait_subset <- ait_subset$to_memory()

	# Write the data subset to disk
	ait_subset$write_h5ad("/scratch/subset_AiT.h5ad",compression = "gzip")

	## Run CHARGE_taxonomy on the subset
	AIT_subset <- anndata::read_h5ad("/scratch/subset_AiT.h5ad")
	chargeTaxonomy(AIT.anndata = AIT_subset,
		charge.file.name = paste0("CHARGE_",reg,"_human.RData")
	)
	gc()
}


####################################################################
## MULTIREGION taxonomy

## Read in the partially subsampled AIT file
SEAAD_adata <- anndata::read_h5ad("../scratch/reference_ait_float64.h5ad")

## Subset the data
keep <- subsampleCells(as.character(SEAAD_adata$obs$supertype),100)
idx  <- as.integer(which(keep) - 1L)   # Python uses zero-based indexing
idx_py <- np$array(idx, dtype = "int64")
ait_subset <- SEAAD_adata$`__getitem__`(idx_py)
ait_subset <- ait_subset$to_memory()

# We want gene symbols
rownames(ait_subset$var) <- ait_subset$var$gene_symbol

## Run the CHARGE_taxonomy code on the multiregion taxonomy
chargeTaxonomy(AIT.anndata = ait_subset,charge.file.name = "CHARGE_SEAAD_multiregion.RData")
gc()


####################################################################
## SPINAL CORD DATA SETS 

all_species = c("human", "macaque", "mouse") 

for(species in all_species){
	print(species)
	file_in <- paste0("../data/HMBA_SpC_AiT_MMC/schmitz_johansen_spc_",species,"_AiT.h5ad")
	file_out <- paste0("CHARGE_SpC_",species,"_10312026.RData")
	
	## Read in AIT file (in backed mode)
	sc_adata <- anndata::read_h5ad(file_in, backed = "r")

	## Subset the data
	keep <- subsampleCells(as.character(sc_adata$obs$cluster),100)
	idx  <- as.integer(which(keep) - 1L)   # Python uses zero-based indexing
	idx_py <- np$array(idx, dtype = "int64")
	ait_subset <- sc_adata$`__getitem__`(idx_py)
	ait_subset <- ait_subset$to_memory()
	
	# Update umap storage location
	ait_subset$uns$default_embedding <- "X_umap_species_integrated"  # This is where the UMAP is stored
	
	# Update colors
	clin <- ait_subset$uns$cluster_info
	cols <- names(ait_subset$uns$hierarchy)
	ait_tmp <- ait_subset
	for (column in cols){
		labels <- unique(clin[,column])
		colors <- ait_subset$uns[[paste0(gsub("cluster_id","cluster",column),"_colors")]][1:length(labels)]
		ait_tmp <- update_h5ad_obs_colors(ait_tmp,column,labels,colors)
	}

	## Run the CHARGE_taxonomy code on the relevant spinal cord taxonomy
	ait_tmp$uns <- ait_tmp$uns[setdiff(names(ait_tmp$uns),"cluster_info")]      # omit cluster_info since I updated obs above
	colnames(ait_tmp$obs) <- gsub("cluster_id","cluster",colnames(ait_tmp$obs)) # names look like "cluster_id_id"
	chargeTaxonomy(AIT.anndata = ait_tmp,charge.file.name = file_out)
	gc()
}

####################################################################
## UPDATED BASAL GANGLIA DATA SETS 

all_species = c("Human", "Macaque", "Marmoset") 

for(species in all_species){
	print(species)
	file_in <- paste0("../data/BG_final_data/",species,"_HMBA_basalganglia_AIT.h5ad")
	file_out <- paste0(species,"_HMBA_basalganglia_AIT_final_CHARGE.RData")
	
	## Read in AIT file (in backed mode)
	sc_adata <- anndata::read_h5ad(file_in, backed = "r")

	## Subset the data
	keep <- subsampleCells(as.character(sc_adata$obs$cluster),100)
	idx  <- as.integer(which(keep) - 1L)   # Python uses zero-based indexing
	idx_py <- np$array(idx, dtype = "int64")
	ait_subset <- sc_adata$`__getitem__`(idx_py)
	ait_subset <- ait_subset$to_memory()
	
	# Macaque file is formatted wrong, so convert to float64
	if(species=="Macaque"){
		src <- "/scratch/subset_AiT.h5ad"
		dst <- "/scratch/subset_AiT_float64.h5ad"
		ait_subset$write_h5ad(src,compression = "gzip")
		py_code <- '
import sys
import anndata as ad
import numpy as np

src, dst = sys.argv[1:3]
adata = ad.read_h5ad(src)

if adata.X is not None:
	adata.X = adata.X.astype(np.float64, copy=False)

if adata.raw is not None and adata.raw.X.dtype != np.dtype("float64"):
	raw = adata.raw.to_adata()
	raw.X = raw.X.astype(np.float64, copy=False)
	adata.raw = raw

with ad.settings.override(allow_write_nullable_strings=True):
    adata.write_h5ad(dst, compression="gzip")
print("Wrote:", dst)
		'
		status <- system2(
			"/opt/conda/bin/python",
			args = c("-c", shQuote(py_code), shQuote(src), shQuote(dst))
		)
		if (status != 0L || !file.exists(dst)) {
			stop("H5AD conversion failed. See the Python output above.")
		}
		ait_tmp <- ait_subset <- anndata::read_h5ad(dst)
	} else {
		# Update colors_info to capture colors (except for Macaque)
		clin <- ait_subset$obs
		cols <- names(ait_subset$uns$hierarchy)[1:4]
		ait_tmp <- ait_subset
		for (column in cols){
			colnames(clin) <- gsub(column,paste0(column,"_label"),colnames(clin))
			colnames(clin) <- gsub(paste0("color_hex_",tolower(column)),paste0(column,"_color"),colnames(clin))
			colnames(clin) <- gsub(paste0("display_order_",tolower(column)),paste0(column,"_id"),colnames(clin))
		}
		ait_tmp$obs <- clin
	}

	## Add cluster colors from the ABC Atlas Access files (since it's not in AIT)
	color_table <- read.csv("/scratch/BG_cluster_colors.csv")
	color_table <- color_table[color_table$species==species,]
	clin  <- ait_tmp$obs
	clin$cluster_label <- clin$cluster_id
	align <- match(clin$cluster_label,color_table$name)
	clin$cluster_id    <- color_table[align,"term_order"]
	clin$cluster_color <- color_table[align,"color_hex_triplet"]
	ait_tmp$obs <- clin

	## Run the CHARGE_taxonomy code on the relevant BG taxonomy
	ait_tmp$uns <- ait_tmp$uns[setdiff(names(ait_tmp$uns),"cluster_info")]  # omit cluster_info since I updated obs above
	chargeTaxonomy(AIT.anndata = ait_tmp,charge.file.name = file_out)
	gc()
}

