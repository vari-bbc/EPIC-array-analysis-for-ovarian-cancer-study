### ---- Code for analyzing EPIC V2 array data for ovarian cancer using Bioconductor package Sesame
# Steps:
# --- 1. Read Idat files
# --- 2. Filtering and QC. 
# --- 3. PCA
# --- 4. DML and DMR
# --- 5. Output


# Step 0: Load libs -------------------------------------------------------
library(sesame)
library(tidyverse)
library(SummarizedExperiment)
library(ggrepel)
library(cowplot)
library(patchwork)
library(readxl)

# create dirs for saving data:
dir.create("data_save")
dir.create("data_save_RDS")
dir.create("res")
dir.create("plots")

# idat files location:
idat_dir <- "/varidata/research/projects/bbc/research/NEPK_20240209_EPIC_VBCS_1119/GEO_submission/final_upload/raw_data"

# sample sheet (Excel) location:
sample_sheet <- "/varidata/research/projects/bbc/research/NEPK_20240209_EPIC_VBCS_1119/github/SampleSheet.xlsx"

# annotation file location1 (EPIC V2 hg38 from Wanding's source):
hg38_annt_loc <- "/varidata/research/projects/bbc/research/NEPK_20240209_EPIC_VBCS_1119/annt/EPICv2.hg38.manifest.gencode.v41.tsv"

# annotation file location2 (downloaded from Noguera-Castells et al. 2023, sup. table 7):
sup_table7 <- "/varidata/research/projects/bbc/research/NEPK_20240209_EPIC_VBCS_1119/annt/Sup_files/Sup_7_table.xlsx"


# beta diff threshold:
beta_thresh = 0.05 # set to 0.1 is good too, depending on biological intepretaion:



# Step 1. Read Idat files-----------------------------------------------------------------

# # check masks for EPIC V2. 
# listAvailableMasks("EPICv2")     
# 
# masks <- c("M_mapping", 
#            "M_nonuniq",
#            "M_SNP_EUR_1pt",
#            "M_SNP_EAS_1pt",
#            "M_1baseSwitchSNP_EUR_1pt",
#            "M_1baseSwitchSNP_EAS_1pt",
#            "M_2extBase_SNP_EUR_1pt", 
#            "M_2extBase_SNP_EAS_1pt")

# sdfs <- openSesame(idat_dir, prep = "", func = NULL)          # SigDF list, no preprocessing
# sdfs <- lapply(sdfs, qualityMask, mask_names = masks)     # custom mask (check ?qualityMask arg name)
# betas <- openSesame(sdfs, prep = "CDPB", collapseToPfx = TRUE)
# 
# # --- remove chrY probes (female cell line; chrY measures background only).
# #     chrX is retained deliberately - see Methods.
# gr   <- sesameData_getManifestGRanges("EPICv2")
# ypfx <- unique(sub("_.*", "", names(gr)[as.character(seqnames(gr)) == "chrY"]))
# 
# n_before <- nrow(betas)
# betas    <- betas[!rownames(betas) %in% ypfx, ]
# c(before = n_before, after = nrow(betas), chrY_removed = n_before - nrow(betas))
# 
# # save the betas:
# saveRDS(betas, file = "data_save/betas.rds")
# 
# # read in sample sheet, only need the first 16 samples, and the first 12 samples were ovarican cancer samples:
# sample_sheet <- read_xlsx("SampleSheet.xlsx", skip = 10, n_max =12) %>%
#   mutate(combo = paste0(Sentrix_ID, "_", Sentrix_Position))
# 
# ### now read into betas that was read from command line.
# betas <- readRDS("data_save/betas.rds")
# 
# # check the colnames and rownames:
# stopifnot(identical(sample_sheet$combo, colnames(betas))) 
# 
# sample_sheet <- sample_sheet %>% column_to_rownames(., var = "combo")
# ## adjust the order
# sample_sheet <- sample_sheet[colnames(betas), ]
# 
# stopifnot(all.equal(rownames(sample_sheet), colnames(betas)))
# 
# ## create the sample sheets for ovarican cancer samples:
# sample_sheet_OC3 <- sample_sheet %>% 
#   dplyr::filter(str_detect(Sample_Name, "^OC3")) %>% 
#   mutate(treatment = gsub("OC3", "", Sample_Name) %>% 
#            gsub("[123]$", "", .)) 
# 
# ## create summerized experiment for OC3:
# data_OC3 <- SummarizedExperiment(assays = list(betas = betas[, rownames(sample_sheet_OC3)]),
#                                  colData = sample_sheet_OC3)
# 
# # save the summarized experiment:
# saveRDS(data_OC3, file = "data_save/data_OC3.rds")


# Step 2. Filtering and QC. -----------------------------------------------------------------
data_OC3 <- readRDS("data_save/data_OC3.rds")
# col1 ="treatment"
# se_ok = (checkLevels(assay(data_OC3), colData(data_OC3)[[col1]]))
# 
# data_check_level = data_OC3[se_ok,]
# 
# # calculate NA's
# missingness_samples <- colSums(is.na(assay(data_check_level)))
# 
# missingness_samples/nrow(data_check_level) * 100
# ## the missingness is pretty low! 



# Step 3. PCA. -----------------------------------------------------------------
#  plot_pca_from_methylation_array <- function(se = se, column_group = column_group, name= name) {
# noNA_rows <- rowSums(is.na(assay(se))) == 0
# 
# nrow(assay(se)) - sum(noNA_rows)
# noNA_data <- se[noNA_rows, ]
# 
# pca <- prcomp(t(assay(noNA_data)))
# pr_comps <- data.frame(pca$x)
# pr_comps$combo <- rownames(pr_comps)
# pr_comps <- pr_comps %>% left_join(colData(se) %>% as.data.frame() %>% rownames_to_column("combo"))
# 
# ## now merge with sample names
# 
# prop_var <- data.frame(t(summary(pca)$importance))
# names(prop_var) = c('sd', 'prop', 'cum')
# prop_var$num = 1:nrow(prop_var)
# 
# pca_plot <- ggplot(pr_comps, aes(x=PC1, y=PC2, color = .data[[column_group]], label = Sample_Name)) +
#   geom_point(size=2)  +
#   theme_bw(12) +
#   xlab(paste0("PC1 (", prop_var$prop[1] * 100, "% variance)" )) +
#   ylab(paste0("PC2 (", prop_var$prop[2] * 100 , "% variance)" )) +
#   geom_text_repel(size = 3, max.overlaps = Inf, show.legend = F) +
#  theme(legend.title = element_blank())
# pca_plot
# 
# save_plot(paste0("plots/PCA_", name, ".pdf"), pca_plot, base_height = 5, base_width = 7.5)
# }
# 
# ## call function -- PCA
# plot_pca_from_methylation_array(se = data_OC3, column_group = "treatment", name = "OC3")


# Step 4. DML and DMR -----------------------------------------------------------------
# source the DML and DMR function:
source("DML_DMR_func.R")

run_DMP_DMR(se = data_OC3,
            col1 ="treatment",
            col2 = NULL,
            ref_col1 = "Scramble",
            col1_interest ="ScrambleCDDP", ### must specific this column name! 
            ref_col2 = NULL,
            name= "CDDP-Scramble")

run_DMP_DMR(se = data_OC3,
            col1 ="treatment",
            col2 = NULL,
            ref_col1 = "ScrambleCDDP",
            col1_interest ="siMAT2ACDDP", ### must specific this column name! 
            ref_col2 = NULL,
            name= "siMAT2ACDDP-CDDP")  ## this is what they are interested:  CDDP vs. siMAT2a+CDDP. Here, ScrambleCDDP is the same as CDDP

run_DMP_DMR(se = data_OC3,
            col1 ="treatment",
            col2 = NULL,
            ref_col1 = "siMAT2A",
            col1_interest ="siMAT2ACDDP", ### must specific this column name! 
            ref_col2 = NULL,
            name= "siMAT2ACDDP-siMAT2A")          ## siMAT2a vs. siMAT2a+CDDP is what they are interested. 

# # Step 5. Output -----------------------------------------------------------------
# ## read in annotation of EPIC v2, hg38:
# annt_Epic2 <- read_tsv(hg38_annt_loc) |>
#   dplyr::rename(., Probe_ID = probeID)
# 
# ## also read in the annotation by Castelles
# annt_Castelle <- read_xlsx(sup_table7,
#                            sheet = "Sheet1",
#                            skip = 1) |>
#   dplyr::select(-c("genesUniq", "
#                    geneNames",
#                    "transcriptIDs",
#                    "distToTSS",
#                    "transcriptTypes",
#                    "CpGchrm",
#                    "probeStrand",
#                    "CpGbeg",
#                    "CpGend"))
# 
# ## combine two annotation files by probe ID
# annt <- annt_Epic2 |>
#   left_join(annt_Castelle, by = c("Probe_ID" = "ProbeID"))
# 
# # add annotation by probe ID with one DMR results:
# DMR <- readRDS("data_save_RDS/")
# 
# # separating hyper and hypo methylated regions:
# hyper <-  DMR |>
#   dplyr::filter(Seg_Est > beta_thresh & Seg_Pval_adj < 0.05) |>
#   left_join(annt)
# 
# hypo <- DMR  |>
#   dplyr::filter(Seg_Est < -beta_thresh & Seg_Pval_adj < 0.05) |>
#   left_join(annt)
# 
# 
# ## save these
# write_tsv(hyper, paste0("data_save/DMR_hyper_beta", beta_thresh, "_padj0.05.tsv"))
# write_tsv(hypo, paste0("data_save/DMR_hypo_beta", beta_thresh, "_padj0.05.tsv"))


