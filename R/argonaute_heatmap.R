
rm(list = ls())

# Load libraries ----

library(dplyr)
library(ComplexHeatmap)

# Load data ----

ube2h_maea_vav_res <- readRDS("data/results/Ube2h_Maea_Vav1_PQ.rds")

# Heatmap with Argonaute pathway components ----

arg_ids <- c("Caprin1",
             "Pan2",
             "Pan3",
             "Cnot1",
             "Cnot2",
             "Cnot3",
             "Cnot4",
             "Cnot7",
             "Cnot9",
             "Cnot10",
             "Cnot11",
             "Csde1",
             "Edc3",
             "Edc4",
             "Dcp1a",
             "Dcp1b",
             "Dcp2",
             "Lsm14a",
             "Ddx6",
             "Tnrc6b",
             "Fmr1",
             "Pum1",
             "Pum2",
             "Fxr2",
             "Rc3h1",
             "Ythdf1",
             "Upf1",
             "Hnrnpa1")


# Get log2FCs for both Maea and Ube2h
arg_df <- ube2h_maea_vav_res %>% 
  dplyr::select(gene_symbol,
                `Ube2h_vav1_ko-Ube2h_vav1_wt_logFC`,
                `Maea_vav1_ko-Maea_vav1_wt_logFC`) %>% 
  dplyr::rename(ube2h_logfc = `Ube2h_vav1_ko-Ube2h_vav1_wt_logFC`,
                maea_logfc = `Maea_vav1_ko-Maea_vav1_wt_logFC`) %>% 
  filter(gene_symbol %in% arg_ids) %>% 
  mutate(gene_symbol = factor(gene_symbol,
                              level = arg_ids)) %>% 
  distinct(gene_symbol, .keep_all = T)


arg_mat <- as.matrix(dplyr::select(arg_df, where(is.numeric)))

rownames(arg_mat) <- arg_df$gene_symbol


col_labs <- paste(stringr::str_to_title(gsub("_logfc", "", colnames(arg_mat))),
                  "- Vav1-Cre")

col_fun = circlize::colorRamp2(c(-1, 0, 1), c("#3B4992FF", "white", "#BB0021FF"))

(figs2i <- Heatmap(arg_mat,
                  heatmap_legend_param = list(
                    col_fun = col_fun,
                    title = "Log2FC(cKO/WT)",
                    title_position = "lefttop-rot",
                    legend_height = unit(4, "cm")
                  ),
                  col = col_fun,
                  border = TRUE,
                  row_title = NULL,
                  column_title = NULL,
                  show_parent_dend_line = FALSE,
                  row_order = rownames(arg_mat)[match(arg_ids, rownames(arg_mat))],
                  column_labels = col_labs,
                  show_column_dend = F,
                  use_raster = T
                  
))

# svg("paper_figures/FigS2I_heatmap_argonaute_ube2h_maea_vav1.svg",
#     width = 2, height = 8)

figs2i

# dev.off()

# Export source data ----

# write.table(arg_df, 
#             "data/source_data_figures/data_ext_fig2i.txt", 
#             sep = "\t",
#             quote = FALSE, 
#             col.names = TRUE, 
#             row.names = FALSE)
